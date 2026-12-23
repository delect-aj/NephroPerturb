#!/usr/bin/env python
"""P0.2: Pure-human renal causal genetics, allele-aligned QTL coloc & LoF constraint.

Integrates exclusively Homo sapiens (taxon 9606) genetic evidence onto the full
HGNC human_genes anchor (never truncated to L1000 12,328):
  1. Susztak Human Kidney Biobank peer-reviewed datasets:
     - Hirohama et al., Nat Med 2025 (human kidney proteome cis-pQTLs, eQTLs,
       coloc & SMR/HEIDI across kidney pQTL/eQTL & multi-outcome CKD traits)
     - Liu et al., Nat Genet 2022 (10,430 kidney eGenes, 443-sample meQTL/eQTM,
       moloc, and 8-layer eGFR GWAS Priority Scorecard)
     - Sheng et al., Nat Genet 2021 (microdissected tubule N=356 & glom N=303
       cell-fraction interaction cf-eQTLs & ci-eQTLs and 6 kidney traits coloc)
     - Optional Figshare Scorecard / proteogenomic workbooks if placed in
       store/annotations/raw/susztak/ (gracefully ingested when present)
  2. Open Targets Platform (pure human):
     - Renal GWAS credible sets + L2G prioritization + QTL colocalisations
       (eQTL / pQTL / sQTL / tuQTL / sc-eQTL) across CKD, eGFR, UACR, DKD,
       IgAN, LN, FSGS, MN, AKI, PKD, creatinine, cystatin C & urate
     - Human natural LoF constraint (gnomAD LOEUF / pLI)
     - Mendelian human renal disease evidence (ClinVar EVA, PanelApp, Orphanet)

Outputs:
  - store/annotations/target_genetics_human.parquet
  - store/annotations/target_trait_coloc.parquet
  - store/annotations/meta/enrich_human_renal_genetics.json
"""
import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (
    OUT,
    RAW,
    build_symbol_entrez_resolver,
    ensure_dirs,
    normalize_entrez_id,
    strip_ensembl_version,
    write_meta,
)

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}

PROTECTIVE_TRAIT_RE = re.compile(
    r"(glomerular filtration|egfr|\bgfr\b)",
    re.I,
)
RISK_TRAIT_RE = re.compile(
    r"(chronic kidney|kidney disease|ckd|diabetic kidney|diabetic nephro|"
    r"iga neph|lupus neph|membranous|focal segmental|polycystic|nephrotic|"
    r"glomeruloneph|renal failure|end stage renal|esrd|acute kidney|acute renal|"
    r"albuminuria|uacr|proteinuria|creatinine|cystatin|urea|\bbun\b|alport|nephritis)",
    re.I,
)
SOLUTE_TRAIT_RE = re.compile(
    r"(urate|uric acid|urine k|urine na|kidney stone|nephrolith|\bsbp\b|blood pressure)",
    re.I,
)
RENAL_BIOSAMPLE_IDS = {
    "UBERON_0001225", "UBERON_0004193", "UBERON_0001228",
    "UBERON_0009773", "UBERON_0002113", "UBERON_0001292",
}
RENAL_TISSUE_RE = re.compile(r"(kidney|renal|glomerul|tubul|podocyte|nephron)", re.I)
IMMUNE_TISSUE_RE = re.compile(
    r"(blood|monocyte|macrophage|t[- ]?cell|b[- ]?cell|lymphocyte|neutrophil|"
    r"leukocyte|nk[- ]?cell|dendritic|pbmc|spleen|immune|treg|cd4|cd8)",
    re.I,
)
IMMUNE_NEPHRO_RE = re.compile(r"(lupus|iga neph|glomeruloneph|nephrotic|membranous)", re.I)


def _clean_allele(a):
    if a is None or (isinstance(a, float) and pd.isna(a)):
        return ""
    s = str(a).strip().upper()
    return s if s and s not in {"NA", "NAN", "NONE", "."} else ""


def _comp_seq(seq: str):
    if not seq or any(ch not in COMPLEMENT for ch in seq):
        return None
    return "".join(COMPLEMENT[ch] for ch in seq)


def is_palindromic(a: str, b: str) -> bool:
    """Return True for strand-ambiguous palindromic allele pairs (e.g. A/T, C/G)."""
    ca = _comp_seq(a)
    return ca is not None and ca == b


def allele_sign(
    ea1, oa1, ea2, oa2, eaf1=None, eaf2=None, assume_same_strand: bool = False
) -> int:
    """Align effect/other alleles between GWAS and QTL studies (+1, -1, or 0).

    Returns +1 if ea1 corresponds to ea2, -1 if alleles are flipped (ea1 == oa2
    & oa1 == ea2), and 0 when mismatched or strand-ambiguous palindromic without
    clear minor/major frequency resolution.
    """
    e1, o1, e2, o2 = _clean_allele(ea1), _clean_allele(oa1), _clean_allele(ea2), _clean_allele(oa2)
    if not (e1 and o1 and e2 and o2) or e1 == o1 or e2 == o2:
        return 0

    pal = is_palindromic(e1, o1)
    if (e1 == e2 and o1 == o2) or (e1 == o2 and o1 == e2):
        base_sign = 1 if (e1 == e2 and o1 == o2) else -1
        if pal and not assume_same_strand:
            if eaf1 is None or eaf2 is None or pd.isna(eaf1) or pd.isna(eaf2):
                return 0
            f1, f2 = float(eaf1), float(eaf2)
            if abs(f1 - 0.5) < 0.08 or abs(f2 - 0.5) < 0.08:
                return 0
            # Verify frequency polarity supports direct (+1) vs flipped (-1) orientation
            same_side = (f1 > 0.5 and f2 > 0.5) or (f1 < 0.5 and f2 < 0.5)
            opp_side = (f1 > 0.5 and f2 < 0.5) or (f1 < 0.5 and f2 > 0.5)
            if base_sign == 1 and same_side:
                return 1
            if base_sign == -1 and opp_side:
                return -1
            return 0
        return base_sign

    if not pal:
        ce1, co1 = _comp_seq(e1), _comp_seq(o1)
        if ce1 and co1:
            if ce1 == e2 and co1 == o2:
                return 1
            if ce1 == o2 and co1 == e2:
                return -1
    return 0


def align_alleles(
    ea1, oa1, ea2, oa2, beta2, eaf1=None, eaf2=None, assume_same_strand: bool = False
):
    """Return allele-aligned beta2, or None if alleles cannot be unambiguously aligned."""
    if beta2 is None or (isinstance(beta2, float) and pd.isna(beta2)):
        return None
    sgn = allele_sign(ea1, oa1, ea2, oa2, eaf1=eaf1, eaf2=eaf2, assume_same_strand=assume_same_strand)
    if sgn == 0:
        return None
    return float(sgn) * float(beta2)


def is_protective_trait(trait_label: str) -> bool | None:
    """Return True if higher trait value means healthier kidney (eGFR), False if risk, None if non-directional solute."""
    txt = str(trait_label or "").strip()
    if not txt:
        return None
    if PROTECTIVE_TRAIT_RE.search(txt):
        return True
    if SOLUTE_TRAIT_RE.search(txt) and not RISK_TRAIT_RE.search(txt):
        return None
    if RISK_TRAIT_RE.search(txt):
        return False
    return None


def risk_direction_from_effects(gwas_beta, qtl_beta, trait_label: str) -> int:
    """Normalized upregulation risk polarity delta_risk in {-1, 0, +1}."""
    if gwas_beta is None or qtl_beta is None:
        return 0
    try:
        gb = float(gwas_beta)
        qb = float(qtl_beta)
    except (TypeError, ValueError):
        return 0
    if not (math.isfinite(gb) and math.isfinite(qb)) or gb == 0.0 or qb == 0.0:
        return 0
    prot = is_protective_trait(trait_label)
    if prot is None:
        return 0
    prod_sign = 1 if (gb * qb) > 0 else -1
    return -prod_sign if prot else prod_sign


def qtl_tissue_weight(is_renal_native: int, qtl_tissue: str, trait_label: str) -> float:
    """Weight renal native QTLs 1.0, immune QTLs in LN/IgAN 0.85, other non-renal 0.50."""
    if int(is_renal_native) == 1:
        return 1.0
    if IMMUNE_TISSUE_RE.search(str(qtl_tissue or "")) and IMMUNE_NEPHRO_RE.search(str(trait_label or "")):
        return 0.85
    return 0.50


def _read_excel_sheet(wb, sheet_name: str, header_token: str) -> pd.DataFrame:
    ws = wb[sheet_name]
    rows = list(ws.iter_rows(values_only=True))
    idx = next(
        i for i, r in enumerate(rows)
        if r and any(str(c).strip() == header_token for c in r if c is not None)
    )
    raw_cols = [
        str(c).replace("\n", " ").strip() if c is not None else f"_col_{j}"
        for j, c in enumerate(rows[idx])
    ]
    seen = {}
    cols = []
    for c in raw_cols:
        if c in seen:
            seen[c] += 1
            cols.append(f"{c}_{seen[c]}")
        else:
            seen[c] = 0
            cols.append(c)
    df = pd.DataFrame(rows[idx + 1:], columns=cols).dropna(how="all")
    return df


def _to_float(val):
    if val is None:
        return None
    if isinstance(val, (int, float)):
        return None if pd.isna(val) or not math.isfinite(float(val)) else float(val)
    s = str(val).strip()
    if not s or s.lower() in {"na", "n/a", "nan", "none", "null", "."}:
        return None
    try:
        v = float(s)
        return v if math.isfinite(v) else None
    except ValueError:
        return None


def _resolve_gene(resolver, symbol=None, ensg=None, valid_eids=None):
    eid = None
    if ensg is not None and not (isinstance(ensg, float) and pd.isna(ensg)):
        eid = resolver.resolve_ensembl(str(ensg))
    if not eid and symbol is not None and not (isinstance(symbol, float) and pd.isna(symbol)):
        eid = resolver.resolve_symbol(str(symbol))
    if eid and (valid_eids is None or eid in valid_eids):
        return eid
    return None


def _load_susztak_table(xlsx_wb, sheet_name, hdr_token, compact_dir: Path, compact_name: str):
    if xlsx_wb is not None and sheet_name in xlsx_wb.sheetnames:
        return _read_excel_sheet(xlsx_wb, sheet_name, hdr_token)
    cp = compact_dir / f"{compact_name}.parquet"
    if cp.exists():
        return pd.read_parquet(cp)
    return None


def ingest_susztak_natmed2025(resolver, coloc_rows: list, gene_acc: dict, sources: dict):
    """Ingest Hirohama et al., Nat Med 2025 human kidney pQTL, eQTL, coloc & SMR."""
    raw_xlsx = RAW / "susztak" / "41591_2025_3872_MOESM3_ESM.xlsx"
    compact_dir = RAW / "susztak_compact"
    wb = None
    if raw_xlsx.exists() and raw_xlsx.stat().st_size > 100_000:
        wb = openpyxl.load_workbook(raw_xlsx, read_only=True, data_only=True)
        sources["hirohama_natmed_2025"] = (
            "https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-025-03872-8/MediaObjects/41591_2025_3872_MOESM3_ESM.xlsx",
            raw_xlsx,
        )

    # 1. Human kidney pQTLs (Table S4 + S5)
    pqtl_best = {}
    for sh, hdr, cname in [
        ("Table S4", "GeneSymbol", "natmed2025_pqtl_s4"),
        ("Table S5", "GeneSymbol", "natmed2025_pqtl_eur_s5"),
    ]:
        df = _load_susztak_table(wb, sh, hdr, compact_dir, cname)
        if df is None:
            continue
        for sym, p_v, b_v in zip(
            df.get("GeneSymbol", pd.Series(dtype=object)),
            df.get("P-value", pd.Series(dtype=object)),
            df.get("Beta_ALT", pd.Series(dtype=object)),
        ):
            eid = _resolve_gene(resolver, symbol=sym, valid_eids=gene_acc)
            if not eid:
                continue
            p = _to_float(p_v)
            beta = _to_float(b_v)
            if p is None or beta is None:
                continue
            prev = pqtl_best.get(eid)
            if prev is None or p < prev[0]:
                pqtl_best[eid] = (p, beta)
    for eid, (p, beta) in pqtl_best.items():
        g = gene_acc[eid]
        g["has_human_kidney_pqtl"] = 1
        g["kidney_pqtl_p"] = p
        g["kidney_pqtl_beta"] = beta
        g["layers"].add("kidney_pqtl")

    # 2. pQTL & eQTL coloc with eGFR (Table S16 & S17) + SMR/HEIDI (Table S20 & S21)
    def _ingest_smr_coloc(smr_df, coloc_df, gene_col, beta_col, evidence_src, study_tag, qtl_tissue):
        h4_by_eid = {}
        if coloc_df is not None:
            key_col = "Protein" if "Protein" in coloc_df.columns else "Gene"
            for _, r in coloc_df.iterrows():
                eid = _resolve_gene(resolver, symbol=r.get(key_col), valid_eids=gene_acc)
                h4 = _to_float(r.get("PP.H4.max")) or _to_float(r.get("PPH4"))
                if eid and h4 is not None:
                    h4_by_eid[eid] = max(h4_by_eid.get(eid, 0.0), h4)
                    gene_acc[eid]["layers"].add("renal_coloc" if h4 >= 0.70 else "renal_qtl")
        if smr_df is not None:
            for _, r in smr_df.iterrows():
                eid = _resolve_gene(
                    resolver,
                    symbol=r.get("Protein") if "Protein" in smr_df.columns else r.get("Gene"),
                    valid_eids=gene_acc,
                )
                if not eid:
                    continue
                gb = _to_float(r.get("GWAS β"))
                qb = _to_float(r.get(beta_col))
                smr_p = _to_float(r.get("SMR P"))
                heidi_p = _to_float(r.get("HEIDI P"))
                # Table S20/S21 report GWAS beta & QTL beta on the same ALT allele column
                aligned_gb = align_alleles(r.get("REF"), r.get("ALT"), r.get("REF"), r.get("ALT"), gb, assume_same_strand=True)
                rdir = risk_direction_from_effects(aligned_gb, qb, "Estimated glomerular filtration rate")
                h4 = h4_by_eid.get(eid)
                if smr_p is not None and smr_p < 1e-4 and (heidi_p is None or heidi_p > 0.01):
                    gene_acc[eid]["layers"].add("smr_heidi")
                coloc_rows.append({
                    "entrez_id": eid,
                    "trait_id": "OBA_0003747",
                    "trait_label": "Estimated glomerular filtration rate (eGFR)",
                    "evidence_source": evidence_src,
                    "source_study": study_tag,
                    "qtl_tissue": qtl_tissue,
                    "is_renal_native_qtl": 1,
                    "ot_l2g_score": None,
                    "coloc_h4": h4,
                    "coloc_h3": None,
                    "risk_dir_with_upreg": rdir,
                })
                if rdir != 0:
                    gene_acc[eid]["dir_votes"].append((rdir, 2.0, "eGFR"))
        for eid, h4 in h4_by_eid.items():
            if not any(x["entrez_id"] == eid and x["source_study"] == study_tag for x in coloc_rows):
                coloc_rows.append({
                    "entrez_id": eid, "trait_id": "OBA_0003747",
                    "trait_label": "Estimated glomerular filtration rate (eGFR)",
                    "evidence_source": evidence_src, "source_study": f"{study_tag}_COLOC",
                    "qtl_tissue": qtl_tissue, "is_renal_native_qtl": 1,
                    "ot_l2g_score": None, "coloc_h4": h4, "coloc_h3": None, "risk_dir_with_upreg": 0,
                })

    s16 = _load_susztak_table(wb, "Table S16", "Protein", compact_dir, "natmed2025_pqtl_coloc_s16")
    s17 = _load_susztak_table(wb, "Table S17", "Gene", compact_dir, "natmed2025_eqtl_coloc_s17")
    s20 = _load_susztak_table(wb, "Table S20", "Target\nSNV", compact_dir, "natmed2025_smr_pqtl_s20")
    s21 = _load_susztak_table(wb, "Table S21", "Target\nSNV", compact_dir, "natmed2025_smr_eqtl_s21")
    _ingest_smr_coloc(s20, s16, "Protein", "pQTL β", "SUSZTAK_PQTL", "NatMed2025_Kidney_pQTL", "Kidney_Cortex_Proteome")
    _ingest_smr_coloc(s21, s17, "Gene", "eQTL β", "SUSZTAK_EQTL_KIDNEY", "NatMed2025_Kidney_eQTL", "Kidney_Cortex")

    # 3. Multi-outcome MR + coloc (Table S26)
    s26 = _load_susztak_table(wb, "Table S26", "Gene Symbol", compact_dir, "natmed2025_mr_coloc_s26")
    if s26 is not None:
        outcome_map = {
            "CKD": ("MONDO_0005300", "Chronic kidney disease", False),
            "eGFR": ("OBA_0003747", "Estimated glomerular filtration rate (eGFR)", True),
            "Urea": ("EFO_0004628", "Blood urea levels", False),
            "Urate": ("EFO_0004531", "Serum urate levels", None),
        }
        for _, r in s26.iterrows():
            out = str(r.get("Outcome") or "").strip()
            if out not in outcome_map:
                continue
            eid = _resolve_gene(resolver, symbol=r.get("Gene Symbol"), valid_eids=gene_acc)
            if not eid:
                continue
            tid, tlab, prot = outcome_map[out]
            study = str(r.get("Study") or "").strip()
            qtl_type = str(r.get("QTL") or "").strip()
            is_native = 1 if study in {"kidney_Susztak", "Kidney_Tubular", "Kidney_Glomeruli"} else 0
            if study == "kidney_Susztak":
                ev_src, tis = "SUSZTAK_PQTL", "Kidney_Cortex_Proteome"
            elif study == "Kidney_Tubular":
                ev_src, tis = "SUSZTAK_EQTL_TUB", "Kidney_Tubule"
            elif study == "Kidney_Glomeruli":
                ev_src, tis = "SUSZTAK_EQTL_GLOM", "Kidney_Glomerulus"
            else:
                ev_src, tis = "HUMAN_PLASMA_PQTL", f"Plasma_{study}"
            mr_b = _to_float(r.get("MR β"))
            h4 = _to_float(r.get("coloc PP"))
            rdir = 0
            if prot is not None and mr_b is not None and mr_b != 0:
                sgn = 1 if mr_b > 0 else -1
                rdir = -sgn if prot else sgn
            if h4 is not None and h4 >= 0.70 and is_native:
                gene_acc[eid]["layers"].add("smr_heidi")
                gene_acc[eid]["layers"].add("renal_coloc")
            coloc_rows.append({
                "entrez_id": eid, "trait_id": tid, "trait_label": tlab,
                "evidence_source": ev_src, "source_study": f"NatMed2025_MR_{study}",
                "qtl_tissue": tis, "is_renal_native_qtl": is_native,
                "ot_l2g_score": None, "coloc_h4": h4, "coloc_h3": None,
                "risk_dir_with_upreg": rdir,
            })
            if rdir != 0 and (h4 or 0) >= 0.65:
                w = 2.0 if is_native else 0.5
                gene_acc[eid]["dir_votes"].append((rdir, w, out))
    if wb is not None:
        wb.close()


def ingest_susztak_liu2022(resolver, coloc_rows: list, gene_acc: dict, sources: dict):
    """Ingest Liu et al., Nat Genet 2022 (kidney eGenes, meQTL/eQTM, moloc & Priority Scorecard)."""
    raw_xlsx = RAW / "susztak" / "41588_2022_1097_MOESM4_ESM.xlsx"
    compact_dir = RAW / "susztak_compact"
    wb = None
    if raw_xlsx.exists() and raw_xlsx.stat().st_size > 1_000_000:
        wb = openpyxl.load_workbook(raw_xlsx, read_only=True, data_only=True)
        sources["liu_natgenet_2022"] = (
            "https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-022-01097-w/MediaObjects/41588_2022_1097_MOESM4_ESM.xlsx",
            raw_xlsx,
        )

    # 1. Kidney eGenes (Table S4 + S5)
    for sh, hdr, cname in [
        ("Table S4", "Gene ID", "liu2022_egene_s4"),
        ("Table S5", "Gene ID", "liu2022_kidneyspec_s5"),
    ]:
        df = _load_susztak_table(wb, sh, hdr, compact_dir, cname)
        if df is None:
            continue
        for sym, ensg in zip(df.get("Gene Symbol", pd.Series(dtype=object)), df.get("Gene ID", pd.Series(dtype=object))):
            eid = _resolve_gene(resolver, symbol=sym, ensg=ensg, valid_eids=gene_acc)
            if eid:
                gene_acc[eid]["layers"].add("kidney_eqtl")

    # 2. meQTL / eQTM & Moloc support (Table S11 & S20)
    s11 = _load_susztak_table(wb, "Table S11", "meQTL CpG", compact_dir, "liu2022_meqtl_eqtm_s11")
    if s11 is not None:
        id_col = next((c for c in s11.columns if "target gene id" in c.lower()), None)
        sym_col = next((c for c in s11.columns if "target gene sym" in c.lower()), None)
        eids = (
            s11[id_col].map(lambda x: resolver.resolve_ensembl(str(x)) if pd.notna(x) else None)
            if id_col else pd.Series(None, index=s11.index)
        )
        if sym_col:
            miss = eids.isna() & s11[sym_col].notna()
            if miss.any():
                eids = eids.where(~miss, s11[sym_col].map(lambda x: resolver.resolve_symbol(str(x))))
        for eid in eids.dropna().unique():
            if eid in gene_acc:
                gene_acc[eid]["has_meqtl_support"] = 1
                gene_acc[eid]["layers"].add("kidney_meqtl")

    s20 = _load_susztak_table(wb, "Table S20", "Leading SNP for moloc test", compact_dir, "liu2022_moloc_s20")
    if s20 is not None:
        ppa_col = "PPA_abc" if "PPA_abc" in s20.columns else ("PPA_a_b_c" if "PPA_a_b_c" in s20.columns else None)
        for sym, ensg, ppa_val in zip(
            s20.get("Gene Symbol", pd.Series(dtype=object)),
            s20.get("Gene", pd.Series(dtype=object)),
            s20.get(ppa_col, pd.Series(dtype=object)) if ppa_col else pd.Series(None, index=s20.index),
        ):
            eid = _resolve_gene(resolver, symbol=sym, ensg=ensg, valid_eids=gene_acc)
            if not eid:
                continue
            gene_acc[eid]["has_meqtl_support"] = 1
            gene_acc[eid]["layers"].add("kidney_meqtl")
            ppa = _to_float(ppa_val)
            if ppa is not None and ppa >= 0.50:
                gene_acc[eid]["layers"].add("renal_coloc")

    # 3. GWAS + eQTL Coloc & SMR (Table S18)
    s18 = _load_susztak_table(wb, "Table S18", "Leading SNP for coloc test", compact_dir, "liu2022_smr_eqtl_s18")
    if s18 is not None:
        for sym, ensg, ref_a, alt_a, h4_v, h3_v, gz_v, eb_v, sp_v, hp_v in zip(
            s18.get("GeneSymbol", pd.Series(dtype=object)),
            s18.get("Gene", pd.Series(dtype=object)),
            s18.get("REF", pd.Series(dtype=object)),
            s18.get("ALT", pd.Series(dtype=object)),
            s18.get("PP.H4.abf", pd.Series(dtype=object)),
            s18.get("PP.H3.abf", pd.Series(dtype=object)),
            s18.get("GWAS_Zscore", pd.Series(dtype=object)),
            s18.get("eQTL_BETA", pd.Series(dtype=object)),
            s18.get("GE.p_SMR", pd.Series(dtype=object)),
            s18.get("GE.p_HEIDI", pd.Series(dtype=object)),
        ):
            eid = _resolve_gene(resolver, symbol=sym, ensg=ensg, valid_eids=gene_acc)
            if not eid:
                continue
            h4 = _to_float(h4_v)
            gz = _to_float(gz_v)
            eb = _to_float(eb_v)
            smr_p = _to_float(sp_v)
            heidi_p = _to_float(hp_v)
            aligned_gz = align_alleles(ref_a, alt_a, ref_a, alt_a, gz, assume_same_strand=True)
            rdir = risk_direction_from_effects(aligned_gz, eb, "Estimated glomerular filtration rate")
            if h4 is not None and h4 >= 0.70:
                gene_acc[eid]["layers"].add("renal_coloc")
            if smr_p is not None and smr_p < 1e-4 and (heidi_p is None or heidi_p > 0.01):
                gene_acc[eid]["layers"].add("smr_heidi")
            if h4 is not None and h4 >= 0.50:
                coloc_rows.append({
                    "entrez_id": eid, "trait_id": "OBA_0003747",
                    "trait_label": "Estimated glomerular filtration rate (eGFR)",
                    "evidence_source": "SUSZTAK_EQTL_KIDNEY",
                    "source_study": "LiuNG2022_eQTL_Coloc_SMR",
                    "qtl_tissue": "Kidney_Cortex", "is_renal_native_qtl": 1,
                    "ot_l2g_score": None, "coloc_h4": h4,
                    "coloc_h3": _to_float(h3_v),
                    "risk_dir_with_upreg": rdir,
                })
                if rdir != 0 and h4 >= 0.65:
                    gene_acc[eid]["dir_votes"].append((rdir, 1.5, "eGFR"))

    # 4. Priority Scorecard (Table S23 & S24, score 1..8)
    for sh, hdr, cname in [
        ("Table S23", "Variant RSID", "liu2022_scorecard_var_s23"),
        ("Table S24", "Variant RSID", "liu2022_scorecard_loci_s24"),
    ]:
        df = _load_susztak_table(wb, sh, hdr, compact_dir, cname)
        if df is None:
            continue
        for sym, ensg, ps_v, eb_v, gz_v, ref_a, alt_a, h4_v, mol_v in zip(
            df.get("Gene Symbol", pd.Series(dtype=object)),
            df.get("Gene ID", pd.Series(dtype=object)),
            df.get("Priority Score", pd.Series(dtype=object)),
            df.get("eQTL beta (ALT)", pd.Series(dtype=object)),
            df.get("GWAS Z score (ALT)", pd.Series(dtype=object)),
            df.get("REF allele", pd.Series(dtype=object)),
            df.get("ALT allele", pd.Series(dtype=object)),
            df.get("coloc (GWAS + eQTL) PP.H4.abf", pd.Series(dtype=object)),
            df.get("moloc (GWAS + eQTL + meQTL) ppas_abc", pd.Series(dtype=object)),
        ):
            eid = _resolve_gene(resolver, symbol=sym, ensg=ensg, valid_eids=gene_acc)
            if not eid:
                continue
            ps = _to_float(ps_v)
            if ps is not None:
                gene_acc[eid]["susztak_priority"] = max(gene_acc[eid]["susztak_priority"], ps)
                if ps >= 3.0:
                    gene_acc[eid]["layers"].add("scorecard")
            eb = _to_float(eb_v)
            gz = _to_float(gz_v)
            h4 = _to_float(h4_v)
            moloc = _to_float(mol_v)
            if moloc is not None and moloc >= 0.50:
                gene_acc[eid]["has_meqtl_support"] = 1
                gene_acc[eid]["layers"].add("kidney_meqtl")
            aligned_gz = align_alleles(ref_a, alt_a, ref_a, alt_a, gz, assume_same_strand=True)
            rdir = risk_direction_from_effects(aligned_gz, eb, "Estimated glomerular filtration rate")
            if h4 is not None and h4 >= 0.50:
                coloc_rows.append({
                    "entrez_id": eid, "trait_id": "OBA_0003747",
                    "trait_label": "Estimated glomerular filtration rate (eGFR)",
                    "evidence_source": "SUSZTAK_SCORECARD_2022",
                    "source_study": "LiuNG2022_PriorityScorecard",
                    "qtl_tissue": "Kidney_Cortex", "is_renal_native_qtl": 1,
                    "ot_l2g_score": None, "coloc_h4": h4, "coloc_h3": None,
                    "risk_dir_with_upreg": rdir,
                })
                if rdir != 0 and h4 >= 0.65:
                    gene_acc[eid]["dir_votes"].append((rdir, 1.8, "eGFR"))
    if wb is not None:
        wb.close()


def ingest_susztak_sheng2021(resolver, coloc_rows: list, gene_acc: dict, sources: dict):
    """Ingest Sheng et al., Nat Genet 2021 (microdissected Tubule & Glom cf-eQTL/ci-eQTL)."""
    raw_xlsx = RAW / "susztak" / "41588_2021_909_MOESM4_ESM.xlsx"
    compact_dir = RAW / "susztak_compact"
    wb = None
    if raw_xlsx.exists() and raw_xlsx.stat().st_size > 100_000:
        wb = openpyxl.load_workbook(raw_xlsx, read_only=True, data_only=True)
        sources["sheng_natgenet_2021"] = (
            "https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-021-00909-9/MediaObjects/41588_2021_909_MOESM4_ESM.xlsx",
            raw_xlsx,
        )

    # 1. Tubule & Glom eQTL(cf) summary stats (Table S6 & S7):
    # NOTE: eQTL_Beta is wrt Alt allele while GWAS Beta (Wuttke/Morris/Hellwege) is wrt Ref allele!
    for sh, cname, compartment in [
        ("Table S6", "sheng2021_tub_cf_s6", "tub"),
        ("Table S7", "sheng2021_glom_cf_s7", "glom"),
    ]:
        df = _load_susztak_table(wb, sh, "SNP", compact_dir, cname)
        if df is None:
            continue
        ev_src = "SUSZTAK_EQTL_TUB" if compartment == "tub" else "SUSZTAK_EQTL_GLOM"
        tissue = "Kidney_Tubule" if compartment == "tub" else "Kidney_Glomerulus"
        for _, r in df.iterrows():
            eid = _resolve_gene(resolver, symbol=r.get("Symbol"), ensg=r.get("Gene"), valid_eids=gene_acc)
            if not eid:
                continue
            eqtl_b = _to_float(r.get("eQTL_Beta"))
            eqtl_p = _to_float(r.get("eQTL_P"))
            g = gene_acc[eid]
            g["has_cf_eqtl"] = 1
            g["layers"].add("kidney_eqtl")
            if eqtl_b is not None:
                prev_p = g.get(f"_{compartment}_p")
                if prev_p is None or (eqtl_p is not None and eqtl_p < prev_p):
                    g[f"_{compartment}_p"] = eqtl_p
                    g[f"{compartment}_eqtl_beta"] = eqtl_b
            # Align Wuttke eGFR (reported wrt Ref allele) onto Alt allele (where eQTL_Beta is reported)
            egfr_b_ref = _to_float(r.get("eGFR_Beta (Wuttke et al.)"))
            egfr_f_ref = _to_float(r.get("eGFR_Frequency (Ref) (Wuttke et al.)"))
            alt_f = _to_float(r.get("Alt_Allele_Frequency"))
            aligned_egfr_alt = align_alleles(
                r.get("Alt"), r.get("Ref"), r.get("Ref"), r.get("Alt"),
                egfr_b_ref, eaf1=alt_f, eaf2=egfr_f_ref, assume_same_strand=True,
            )
            rdir = risk_direction_from_effects(aligned_egfr_alt, eqtl_b, "Estimated glomerular filtration rate")
            if rdir != 0:
                g["dir_votes"].append((rdir, 1.2, "eGFR"))

    # 2. Tubule/Glom cf-eQTL & ci-eQTL coloc tables (S18, S19, S22)
    trait_cols = {
        "eGFR (Wuttke et al.)": ("OBA_0003747", "Estimated glomerular filtration rate (Wuttke)"),
        "eGFR (Morris et al.)": ("OBA_0003747_MORRIS", "Estimated glomerular filtration rate (Morris)"),
        "eGFR (Hellwege et al.)": ("OBA_0003747_HELLWEGE", "Estimated glomerular filtration rate (Hellwege)"),
        "UACR": ("EFO_0004340", "Urinary albumin-to-creatinine ratio (UACR)"),
        "Urate": ("EFO_0004531", "Serum urate levels"),
        "SBP": ("EFO_0006335", "Systolic blood pressure"),
        "K": ("EFO_0004843", "Urine potassium"),
        "Na": ("EFO_0004844", "Urine sodium"),
    }
    for sh, hdr, cname, def_comp in [
        ("Table S18", "Gene", "sheng2021_tub_coloc_s18", "Tubule"),
        ("Table S19", "Gene", "sheng2021_glom_coloc_s19", "Glomerulus"),
        ("Table S22", "Compartment", "sheng2021_ci_coloc_s22", None),
    ]:
        df = _load_susztak_table(wb, sh, hdr, compact_dir, cname)
        if df is None:
            continue
        for _, r in df.iterrows():
            eid = _resolve_gene(resolver, symbol=r.get("Symbol"), ensg=r.get("Gene"), valid_eids=gene_acc)
            if not eid:
                continue
            comp = str(r.get("Compartment") or def_comp or "Kidney").strip()
            is_tub = "tub" in comp.lower()
            ev_src = "SUSZTAK_EQTL_TUB" if is_tub else "SUSZTAK_EQTL_GLOM"
            tis = f"Kidney_{comp}"
            gene_acc[eid]["has_cf_eqtl"] = 1
            for col, (tid, tlab) in trait_cols.items():
                h4 = _to_float(r.get(col))
                if h4 is not None and h4 >= 0.50:
                    if tid.startswith("OBA_0003747") or tid == "EFO_0004340":
                        if h4 >= 0.70:
                            gene_acc[eid]["layers"].add("renal_coloc")
                    coloc_rows.append({
                        "entrez_id": eid, "trait_id": tid, "trait_label": tlab,
                        "evidence_source": ev_src, "source_study": f"ShengNG2021_{sh.replace(' ', '')}_{comp}",
                        "qtl_tissue": tis, "is_renal_native_qtl": 1,
                        "ot_l2g_score": None, "coloc_h4": h4, "coloc_h3": None,
                        "risk_dir_with_upreg": 0,
                    })
    if wb is not None:
        wb.close()


def ingest_optional_figshare_scorecards(resolver, gene_acc: dict, sources: dict):
    """Gracefully ingest Science 2025 Figshare Scorecard / workbooks if locally staged."""
    sus_dir = RAW / "susztak"
    if not sus_dir.exists():
        return
    known = {
        "41591_2025_3872_MOESM3_ESM.xlsx",
        "41588_2021_909_MOESM4_ESM.xlsx",
        "41588_2022_1097_MOESM4_ESM.xlsx",
        "41588_2024_1802_MOESM3_ESM.xlsx",
    }
    for p in sorted(sus_dir.glob("*.xlsx")):
        if p.name in known or p.name.endswith(".part"):
            continue
        try:
            wb = openpyxl.load_workbook(p, read_only=True, data_only=True)
            for sh in wb.sheetnames:
                ws = wb[sh]
                rows = list(ws.iter_rows(values_only=True, max_row=10))
                hdr_idx = None
                for i, r in enumerate(rows):
                    vals = [str(c).strip().lower() for c in (r or []) if c is not None]
                    if any(k in vals for k in ("gene", "symbol", "gene_symbol", "genesymbol")):
                        hdr_idx = i
                        break
                if hdr_idx is None:
                    continue
                all_rows = list(ws.iter_rows(values_only=True))
                cols = [str(c).strip() if c is not None else f"_c{j}" for j, c in enumerate(all_rows[hdr_idx])]
                df = pd.DataFrame(all_rows[hdr_idx + 1:], columns=cols).dropna(how="all")
                sym_col = next((c for c in cols if c.lower() in {"gene", "symbol", "gene_symbol", "genesymbol"}), None)
                ensg_col = next((c for c in cols if c.lower() in {"ensg", "gene_id", "ensembl_id"}), None)
                score_col = next((c for c in cols if "score" in c.lower()), None)
                for _, r in df.iterrows():
                    eid = _resolve_gene(resolver, symbol=r.get(sym_col) if sym_col else None, ensg=r.get(ensg_col) if ensg_col else None, valid_eids=gene_acc)
                    if not eid:
                        continue
                    gene_acc[eid]["layers"].add("scorecard")
                    sc = _to_float(r.get(score_col)) if score_col else None
                    if sc is not None:
                        gene_acc[eid]["susztak_priority"] = max(gene_acc[eid]["susztak_priority"], sc)
            wb.close()
            sources[f"figshare_{p.stem}"] = (f"local://{p.name}", p)
        except Exception as exc:
            print(f"[warn] skipping extra Susztak workbook {p.name}: {exc}")


def ingest_opentargets(resolver, coloc_rows: list, gene_acc: dict, sources: dict):
    """Ingest pure-human Open Targets renal L2G, QTL coloc, gnomAD LOEUF/pLI & Mendelian renal diseases."""
    ot_dir = RAW / "opentargets_renal"
    if not ot_dir.exists():
        print(f"[warn] {ot_dir} missing — Open Targets human layers will be skipped")
        return

    # 1. Human gnomAD constraint (LOEUF / pLI)
    p_loeuf = ot_dir / "ot_human_targets_loeuf.parquet"
    if p_loeuf.exists():
        sources["ot_human_targets_loeuf"] = ("https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/latest/output/target/", p_loeuf)
        df = pd.read_parquet(p_loeuf)
        for ensg, sym, loeuf, pli in zip(df["ensg"], df["symbol"], df["gnomad_loeuf"], df["gnomad_pli"]):
            eid = _resolve_gene(resolver, symbol=sym, ensg=ensg, valid_eids=gene_acc)
            if not eid:
                continue
            g = gene_acc[eid]
            if loeuf is not None and pd.notna(loeuf):
                v = float(loeuf)
                g["gnomad_loeuf"] = v if g["gnomad_loeuf"] is None else min(g["gnomad_loeuf"], v)
            if pli is not None and pd.notna(pli):
                v = float(pli)
                g["gnomad_pli"] = v if g["gnomad_pli"] is None else max(g["gnomad_pli"], v)

    # 2. Human Mendelian renal disease evidence
    p_mend = ot_dir / "ot_mendelian_renal.parquet"
    if p_mend.exists():
        sources["ot_mendelian_renal"] = ("https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/latest/output/evidence_eva/", p_mend)
        df = pd.read_parquet(p_mend)
        for ensg, did, phen, src, conf in zip(df["ensg"], df["disease_id"], df["phenotype"], df["source"], df["confidence"]):
            eid = resolver.resolve_ensembl(str(ensg))
            if not eid or eid not in gene_acc:
                continue
            g = gene_acc[eid]
            g["has_mendelian_renal_disease"] = 1
            g["layers"].add("mendelian_human")
            g["mend_phenotypes"][(str(did), str(src))] = {
                "disease_id": str(did),
                "phenotype": str(phen),
                "source": str(src),
                "confidence": str(conf),
            }

    # 3. Renal GWAS credible sets lookup for alleles/beta
    p_cs = ot_dir / "renal_gwas_credible_sets.parquet"
    cs_info = {}
    if p_cs.exists():
        sources["ot_renal_credible_sets"] = ("https://api.platform.opentargets.org/api/v4/graphql", p_cs)
        df_cs = pd.read_parquet(p_cs)
        for _, r in df_cs.iterrows():
            cs_info[r["studyLocusId"]] = (
                r.get("variant_id"), r.get("ref_allele"), r.get("alt_allele"),
                _to_float(r.get("beta")), _to_float(r.get("z_score")),
            )

    # 4. Open Targets L2G predictions (renal GWAS)
    p_l2g = ot_dir / "renal_l2g.parquet"
    if p_l2g.exists():
        sources["ot_renal_l2g"] = ("https://api.platform.opentargets.org/api/v4/graphql", p_l2g)
        df_l2g = pd.read_parquet(p_l2g)
        df_l2g = df_l2g[df_l2g["l2g_score"].notna() & (df_l2g["l2g_score"] >= 0.25)].copy()
        df_l2g["entrez_id"] = df_l2g["ensg"].map(lambda x: resolver.resolve_ensembl(str(x)) if pd.notna(x) else None)
        miss = df_l2g["entrez_id"].isna() & df_l2g["symbol"].notna()
        if miss.any():
            df_l2g["entrez_id"] = df_l2g["entrez_id"].where(~miss, df_l2g["symbol"].map(lambda x: resolver.resolve_symbol(str(x))))
        df_l2g = df_l2g[df_l2g["entrez_id"].notna()]
        # Aggregate per (entrez_id, trait_id, studyId) taking highest L2G score
        df_l2g = df_l2g.sort_values("l2g_score", ascending=False).drop_duplicates(subset=["entrez_id", "trait_id", "studyId"])
        for _, r in df_l2g.iterrows():
            eid = r["entrez_id"]
            if eid not in gene_acc:
                continue
            l2g = float(r["l2g_score"])
            g = gene_acc[eid]
            g["max_ot_l2g_score"] = max(g["max_ot_l2g_score"], l2g)
            if l2g >= 0.50:
                g["layers"].add("ot_l2g")
            eh4 = _to_float(r.get("eqtl_coloc_h4_max")) or 0.0
            ph4 = _to_float(r.get("pqtl_coloc_h4_max")) or 0.0
            h4max = max(eh4, ph4) if max(eh4, ph4) > 0 else None
            coloc_rows.append({
                "entrez_id": eid,
                "trait_id": str(r["trait_id"]),
                "trait_label": str(r["trait_label"]),
                "evidence_source": "OT_L2G",
                "source_study": str(r["studyId"]),
                "qtl_tissue": "Multi_Tissue_L2G",
                "is_renal_native_qtl": 0,
                "ot_l2g_score": l2g,
                "coloc_h4": h4max,
                "coloc_h3": None,
                "risk_dir_with_upreg": 0,
            })

    # 5. Open Targets QTL Colocalisations (with renal tissue stratification & allele alignment)
    p_coloc = ot_dir / "renal_qtl_colocs.parquet"
    if p_coloc.exists():
        sources["ot_renal_qtl_colocs"] = ("https://api.platform.opentargets.org/api/v4/graphql", p_coloc)
        df_col = pd.read_parquet(p_coloc)
        df_col = df_col[df_col["h4"].notna() & (df_col["h4"] >= 0.50)].copy()
        df_col["entrez_id"] = df_col["ensg"].map(lambda x: resolver.resolve_ensembl(str(x)) if pd.notna(x) else None)
        miss = df_col["entrez_id"].isna() & df_col["symbol"].notna()
        if miss.any():
            df_col["entrez_id"] = df_col["entrez_id"].where(~miss, df_col["symbol"].map(lambda x: resolver.resolve_symbol(str(x))))
        df_col = df_col[df_col["entrez_id"].isin(gene_acc)].sort_values("h4", ascending=False)

        for (eid, tid, tlab, gsl_id, g_sid, q_sid, q_type_raw, q_proj, bio_id, bio_name,
             h4_v, h3_v, br_v, qb_v, qv_id, q_ref, q_alt) in zip(
            df_col["entrez_id"], df_col["trait_id"], df_col["trait_label"],
            df_col["gwas_study_locus_id"], df_col["gwas_study_id"],
            df_col["qtl_study_id"], df_col["qtl_study_type"], df_col["qtl_project_id"],
            df_col["biosample_id"], df_col["biosample_name"],
            df_col["h4"], df_col["h3"], df_col["beta_ratio_sign_avg"],
            df_col["qtl_beta"], df_col["qtl_variant_id"], df_col["qtl_ref"], df_col["qtl_alt"],
        ):
            h4 = float(h4_v)
            h3 = _to_float(h3_v)
            bio_id_s = str(bio_id or "")
            bio_name_s = str(bio_name or "")
            q_study = str(q_sid or "")
            q_proj_s = str(q_proj or "")
            q_type = str(q_type_raw or "eqtl").upper()
            tlab_s = str(tlab or "")

            is_native = 1 if (
                bio_id_s in RENAL_BIOSAMPLE_IDS
                or RENAL_TISSUE_RE.search(bio_name_s)
                or RENAL_TISSUE_RE.search(q_study)
                or RENAL_TISSUE_RE.search(q_proj_s)
            ) else 0
            tissue = bio_name_s or bio_id_s or q_proj_s or "Unknown_Human_Tissue"
            if is_native:
                ev_src = "OT_KIDNEY_PQTL" if "PQTL" in q_type else "GTEX_KIDNEY_QTL"
                if h4 >= 0.70:
                    gene_acc[eid]["layers"].add("renal_coloc")
            else:
                ev_src = f"OT_NONRENAL_{q_type}"

            # Allele-aligned direction: use OT betaRatioSignAverage across shared locus,
            # or direct allele alignment strictly when GWAS & QTL lead variant IDs match.
            rdir = 0
            ginfo = cs_info.get(gsl_id)
            q_beta = _to_float(qb_v)
            br_sign = _to_float(br_v)
            prot = is_protective_trait(tlab_s)
            if prot is not None:
                if br_sign is not None and abs(br_sign) >= 0.5:
                    s = 1 if br_sign > 0 else -1
                    rdir = -s if prot else s
                elif ginfo is not None and q_beta is not None:
                    g_var, g_ref, g_alt, g_beta, g_z = ginfo
                    g_eff = g_beta if g_beta is not None else g_z
                    if g_eff is not None and g_var and qv_id and str(g_var) == str(qv_id):
                        aligned_qb = align_alleles(g_alt, g_ref, q_alt, q_ref, q_beta, assume_same_strand=True)
                        rdir = risk_direction_from_effects(g_eff, aligned_qb, tlab_s)

            w = qtl_tissue_weight(is_native, tissue, tlab_s)
            gene_acc[eid]["weighted_h4_max"] = max(gene_acc[eid]["weighted_h4_max"], h4 * w)
            if rdir != 0 and h4 >= 0.65:
                gene_acc[eid]["dir_votes"].append((rdir, 1.5 * w, tlab_s))

            coloc_rows.append({
                "entrez_id": eid,
                "trait_id": str(tid),
                "trait_label": tlab_s,
                "evidence_source": ev_src,
                "source_study": f"{g_sid}|{q_study}"[:180],
                "qtl_tissue": tissue[:120],
                "is_renal_native_qtl": is_native,
                "ot_l2g_score": None,
                "coloc_h4": h4,
                "coloc_h3": h3,
                "risk_dir_with_upreg": rdir,
            })


def compute_consensus_dir(votes: list) -> int:
    """Compute weighted consensus risk direction (-1, 0, +1) suppressing ambiguous ties."""
    if not votes:
        return 0
    pos_w = sum(w for d, w, _ in votes if d > 0)
    neg_w = sum(w for d, w, _ in votes if d < 0)
    tot = pos_w + neg_w
    if tot <= 0:
        return 0
    net = (pos_w - neg_w) / tot
    if net >= 0.35:
        return 1
    if net <= -0.35:
        return -1
    return 0


def run():
    ensure_dirs()
    hg_path = OUT / "human_genes.parquet"
    if not hg_path.exists():
        raise FileNotFoundError(f"{hg_path} missing — run enrich_hgnc.py first")
    human_genes = pd.read_parquet(hg_path)
    human_genes["entrez_id"] = normalize_entrez_id(human_genes["entrez_id"])
    human_genes = human_genes[human_genes["entrez_id"].notna()].drop_duplicates("entrez_id")
    resolver = build_symbol_entrez_resolver()

    gene_acc = {
        eid: {
            "layers": set(),
            "susztak_priority": 0.0,
            "has_human_kidney_pqtl": 0,
            "kidney_pqtl_beta": None,
            "kidney_pqtl_p": None,
            "tub_eqtl_beta": None,
            "glom_eqtl_beta": None,
            "has_cf_eqtl": 0,
            "has_meqtl_support": 0,
            "max_ot_l2g_score": 0.0,
            "weighted_h4_max": 0.0,
            "dir_votes": [],
            "gnomad_loeuf": None,
            "gnomad_pli": None,
            "has_mendelian_renal_disease": 0,
            "mend_phenotypes": {},
        }
        for eid in human_genes["entrez_id"]
    }

    coloc_rows = []
    sources = {"human_genes": ("local://human_genes.parquet", hg_path)}

    print("[p0.2] Ingesting Susztak NatMed 2025...")
    ingest_susztak_natmed2025(resolver, coloc_rows, gene_acc, sources)
    print(f"  coloc_rows={len(coloc_rows)}")

    print("[p0.2] Ingesting Susztak Liu Nat Genet 2022...")
    ingest_susztak_liu2022(resolver, coloc_rows, gene_acc, sources)
    print(f"  coloc_rows={len(coloc_rows)}")

    print("[p0.2] Ingesting Susztak Sheng Nat Genet 2021...")
    ingest_susztak_sheng2021(resolver, coloc_rows, gene_acc, sources)
    print(f"  coloc_rows={len(coloc_rows)}")

    ingest_optional_figshare_scorecards(resolver, gene_acc, sources)

    print("[p0.2] Ingesting Open Targets pure-human renal bundle...")
    ingest_opentargets(resolver, coloc_rows, gene_acc, sources)
    print(f"  total coloc_rows before dedup={len(coloc_rows)}")

    # Build deduplicated target_trait_coloc matching composite PK (entrez_id, trait_id, evidence_source, source_study)
    df_coloc = pd.DataFrame(coloc_rows)
    if len(df_coloc):
        valid_eids = set(gene_acc.keys())
        df_coloc = df_coloc[df_coloc["entrez_id"].isin(valid_eids)].copy()
        for col in ("entrez_id", "trait_id", "trait_label", "evidence_source", "source_study", "qtl_tissue"):
            df_coloc[col] = df_coloc[col].fillna("UNKNOWN").astype(str)
        df_coloc["is_renal_native_qtl"] = df_coloc["is_renal_native_qtl"].fillna(0).astype(int)
        df_coloc["risk_dir_with_upreg"] = df_coloc["risk_dir_with_upreg"].fillna(0).astype(int)
        df_coloc["_sort_key"] = (
            df_coloc["is_renal_native_qtl"] * 2.0
            + df_coloc["coloc_h4"].fillna(0.0)
            + df_coloc["ot_l2g_score"].fillna(0.0)
        )
        df_coloc = (
            df_coloc.sort_values("_sort_key", ascending=False)
            .drop_duplicates(subset=["entrez_id", "trait_id", "evidence_source", "source_study"])
            .drop(columns=["_sort_key"])
            .reset_index(drop=True)
        )
    else:
        df_coloc = pd.DataFrame(columns=[
            "entrez_id", "trait_id", "trait_label", "evidence_source", "source_study",
            "qtl_tissue", "is_renal_native_qtl", "ot_l2g_score", "coloc_h4", "coloc_h3",
            "risk_dir_with_upreg",
        ])

    native_h4_max = {}
    if len(df_coloc):
        nat = df_coloc[(df_coloc["is_renal_native_qtl"] == 1) & df_coloc["coloc_h4"].notna()]
        native_h4_max = nat.groupby("entrez_id")["coloc_h4"].max().to_dict()

    sym_map = dict(zip(human_genes["entrez_id"], human_genes["hgnc_symbol"]))
    summary_rows = []
    for eid, g in gene_acc.items():
        max_renal_h4 = float(native_h4_max.get(eid, 0.0))
        max_l2g = float(g["max_ot_l2g_score"])
        wh4 = max(max_renal_h4, float(g["weighted_h4_max"]))
        c_dir = compute_consensus_dir(g["dir_votes"])
        n_layers = len(g["layers"])
        ps = float(g["susztak_priority"])

        # Composite human genetic causality score normalized to [0, 1]
        score = min(
            1.0,
            0.28 * min(1.0, ps / 8.0)
            + 0.24 * min(1.0, wh4)
            + 0.14 * min(1.0, max_l2g)
            + 0.14 * g["has_human_kidney_pqtl"]
            + 0.08 * (1 if (g["tub_eqtl_beta"] is not None or g["glom_eqtl_beta"] is not None or g["has_cf_eqtl"]) else 0)
            + 0.06 * g["has_meqtl_support"]
            + 0.14 * g["has_mendelian_renal_disease"]
            + (0.06 if c_dir != 0 else 0.0),
        )

        is_conv = int(
            n_layers >= 3
            or ps >= 5.0
            or (max_renal_h4 >= 0.80 and c_dir != 0)
            or (g["has_human_kidney_pqtl"] == 1 and max_renal_h4 >= 0.70)
        )
        if is_conv:
            tier = "Tier 1 - Convergent Causal"
        elif n_layers == 2 or max_renal_h4 >= 0.70 or max_l2g >= 0.50 or g["has_mendelian_renal_disease"] == 1:
            tier = "Tier 2 - High Confidence"
        elif n_layers >= 1 or max_l2g >= 0.25 or wh4 >= 0.35:
            tier = "Tier 3 - Moderate Genetic"
        else:
            tier = None

        phens = sorted(g["mend_phenotypes"].values(), key=lambda d: (d["source"], d["disease_id"]))
        summary_rows.append({
            "entrez_id": eid,
            "hgnc_symbol": sym_map.get(eid, ""),
            "scorecard_tier": tier,
            "scorecard_score": round(float(score), 5),
            "is_convergent_causal": is_conv,
            "n_human_evidence_layers": int(n_layers),
            "has_human_kidney_pqtl": int(g["has_human_kidney_pqtl"]),
            "kidney_pqtl_beta": g["kidney_pqtl_beta"],
            "kidney_pqtl_p": g["kidney_pqtl_p"],
            "tub_eqtl_beta": g["tub_eqtl_beta"],
            "glom_eqtl_beta": g["glom_eqtl_beta"],
            "has_cf_eqtl": int(g["has_cf_eqtl"]),
            "has_meqtl_support": int(g["has_meqtl_support"]),
            "max_renal_coloc_h4": round(max_renal_h4, 5) if max_renal_h4 > 0 else None,
            "max_ot_l2g_score": round(max_l2g, 5) if max_l2g > 0 else None,
            "consensus_risk_dir": int(c_dir),
            "gnomad_loeuf": round(float(g["gnomad_loeuf"]), 5) if g["gnomad_loeuf"] is not None else None,
            "gnomad_pli": round(float(g["gnomad_pli"]), 5) if g["gnomad_pli"] is not None else None,
            "has_mendelian_renal_disease": int(g["has_mendelian_renal_disease"]),
            "mendelian_renal_phenotypes_json": json.dumps(phens, ensure_ascii=False) if phens else None,
        })

    df_sum = pd.DataFrame(summary_rows)
    df_sum.to_parquet(OUT / "target_genetics_human.parquet", index=False)
    df_coloc.to_parquet(OUT / "target_trait_coloc.parquet", index=False)

    tier_counts = df_sum["scorecard_tier"].fillna("None").value_counts().to_dict()
    stats = {
        "n_genes": len(df_sum),
        "n_coloc_rows": len(df_coloc),
        "tiers": tier_counts,
        "convergent_causal": int(df_sum["is_convergent_causal"].sum()),
        "kidney_pqtl": int(df_sum["has_human_kidney_pqtl"].sum()),
        "cf_eqtl": int(df_sum["has_cf_eqtl"].sum()),
        "meqtl": int(df_sum["has_meqtl_support"].sum()),
        "mendelian_renal": int(df_sum["has_mendelian_renal_disease"].sum()),
        "with_loeuf": int(df_sum["gnomad_loeuf"].notna().sum()),
        "dir_pos": int((df_sum["consensus_risk_dir"] == 1).sum()),
        "dir_neg": int((df_sum["consensus_risk_dir"] == -1).sum()),
    }
    write_meta("enrich_human_renal_genetics", sources, notes=json.dumps(stats))
    print(f"[genetics] DONE -> {stats}")


if __name__ == "__main__":
    run()
