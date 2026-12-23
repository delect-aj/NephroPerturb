"""Tier-1 (P0.1): GTEx v10 (54+ tissues) + HPA v26 (IHC, 7-cell scRNA, subcellular, secretome)
with human_genes (all protein-coding + L1000) anchor and anti-dilution tissue_specificity_class.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (
    OUT,
    RAW,
    build_symbol_entrez_resolver,
    ensure_dirs,
    fetch,
    normalize_entrez_id,
    strip_ensembl_version,
    write_meta,
)

GTEX_V10_URL = (
    "https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/"
    "GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz"
)
GTEX_V8_URL = (
    "https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/"
    "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz"
)
HPA_TISSUE_URL = "https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip"
HPA_SC_URL = "https://www.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip"
HPA_IHC_URL = "https://www.proteinatlas.org/download/tsv/normal_ihc_data.tsv.zip"
HPA_SUBCELL_URL = "https://www.proteinatlas.org/download/tsv/subcellular_location.tsv.zip"
HPA_FULL_URL = "https://www.proteinatlas.org/download/proteinatlas.tsv.zip"

COMPARTMENTS = {
    "podocyte": {"podocytes"},
    "pt": {"proximal tubule cells"},
    "tal": {"loop of henle epithelial cells"},
    "dct": {"distal convoluted tubule cells", "renal connecting tubule cells"},
    "cd": {
        "renal collecting duct intercalated cells",
        "renal collecting duct principal cells",
    },
    "endo": {"vascular endothelial cells", "lymphatic endothelial cells"},
    "immune": {"macrophages", "t-cells", "b-cells"},
}

IHC_LEVEL_RANK = {"Not detected": 0, "Low": 1, "Medium": 2, "High": 3}
IHC_RANK_LEVEL = {v: k for k, v in IHC_LEVEL_RANK.items()}
RELIABILITY_RANK = {"Uncertain": 0, "Approved": 1, "Supported": 2, "Enhanced": 3}
RELIABILITY_RANK_INV = {v: k for k, v in RELIABILITY_RANK.items()}

CKM_ORGANS = {
    "heart_lv": ("Heart_Left_Ventricle", "Heart - Left Ventricle"),
    "liver": ("Liver",),
    "brain_cortex": ("Brain_Cortex", "Brain - Cortex"),
    "lung": ("Lung",),
    "blood": ("Whole_Blood", "Whole Blood"),
    "aorta": ("Artery_Aorta", "Artery - Aorta"),
    "adipose_visc": ("Adipose_Visceral_Omentum", "Adipose - Visceral (Omentum)"),
}


def _resolve_frame_entrez(df, resolver, ensembl_col=None, symbol_col=None):
    eid = pd.Series([None] * len(df), index=df.index, dtype=object)
    if ensembl_col and ensembl_col in df.columns:
        eid = resolver.resolve_series(df[ensembl_col], kind="ensembl")
    if symbol_col and symbol_col in df.columns:
        miss = eid.isna()
        if miss.any():
            eid = eid.where(~miss, resolver.resolve_series(df.loc[miss, symbol_col], kind="symbol"))
    return normalize_entrez_id(eid)


def _find_col(cols, candidates):
    col_set = {c.lower(): c for c in cols}
    for cand in candidates:
        if cand.lower() in col_set:
            return col_set[cand.lower()]
    return None


def _standardize_subcell(main_loc, add_loc, secretome_loc, protein_class):
    sec = str(secretome_loc or "").lower()
    main = str(main_loc or "").lower()
    add = str(add_loc or "").lower()
    pcls = str(protein_class or "").lower()
    combined = f"{main}; {add}"
    is_secreted = int(
        "secreted" in sec
        or "secreted" in combined
        or "extracellular" in combined
        or "predicted secreted" in pcls
    )
    is_membrane = int(
        "plasma membrane" in combined
        or "cell junctions" in combined
        or "predicted membrane" in pcls
    )

    if "plasma membrane" in main:
        cls = "Plasma_membrane"
    elif "secreted" in sec and not main:
        cls = "Secreted"
    elif "mitochondri" in main:
        cls = "Mitochondria"
    elif "endoplasmic reticulum" in main or "golgi" in main:
        cls = "ER_Golgi"
    elif "nucle" in main:
        cls = "Nucleus"
    elif "cytosol" in main or "cytoplasm" in main:
        cls = "Cytosol"
    elif is_membrane and not is_secreted:
        cls = "Plasma_membrane"
    elif is_secreted:
        cls = "Secreted"
    elif is_membrane:
        cls = "Plasma_membrane"
    elif main:
        cls = "Other"
    else:
        cls = "Unknown"
    return cls, is_secreted, is_membrane


def classify_tissue_specificity(row):
    """Anti-dilution 4-class classification preventing glomerular dilution & CKM false alarms."""
    cortex = float(row["gtex_cortex_tpm"]) if pd.notna(row.get("gtex_cortex_tpm")) else 0.0
    hpa_kid = float(row["hpa_kidney_ntpm"]) if pd.notna(row.get("hpa_kidney_ntpm")) else 0.0
    max_sc = float(row["max_renal_sc_ncpm"]) if pd.notna(row.get("max_renal_sc_ncpm")) else 0.0
    med_nonrenal = float(row["median_nonrenal_tpm"]) if pd.notna(row.get("median_nonrenal_tpm")) else 0.0
    max_off = float(row["max_offtissue_tpm"]) if pd.notna(row.get("max_offtissue_tpm")) else 0.0
    ihc_hc = int(row["hpa_ihc_high_conf"]) if pd.notna(row.get("hpa_ihc_high_conf")) else 0

    ckm_max = max(
        float(row[c]) if pd.notna(row.get(c)) else 0.0
        for c in ("gtex_heart_lv_tpm", "gtex_liver_tpm", "gtex_lung_tpm", "gtex_aorta_tpm", "gtex_adipose_visc_tpm")
        if c in row.index
    )

    renal_bulk = max(cortex, hpa_kid)
    has_clear_renal = (cortex >= 2.0) or (hpa_kid >= 2.0) or (max_sc >= 10.0) or (ihc_hc == 1)
    # Bulk kidney enrichment OR scRNA peak enrichment (over 5x median non-renal)
    bulk_enrich = renal_bulk / max(med_nonrenal, 0.5)
    # Require bulk kidney not to be dwarfed by an off-tissue organ unless it's a glomerular/tubular marker
    if has_clear_renal and (
        (bulk_enrich >= 3.0 and renal_bulk >= 0.4 * max(max_off, 1e-6))
        or (max_sc >= 50.0 and med_nonrenal < 3.0 and max_off < 15.0)
    ):
        return "renal_enriched"

    if (cortex < 1.0 and hpa_kid < 1.0 and max_sc < 2.0 and ihc_hc == 0) and max_off >= 5.0:
        return "low_renal_presence"

    ckm_ratio = ckm_max / max(med_nonrenal, 0.5)
    if has_clear_renal and (
        ckm_ratio >= 2.5
        or (ckm_max >= 10.0 and ckm_max >= 2.0 * max(cortex, 0.5) and med_nonrenal < 10.0)
    ):
        return "ckm_shared"

    if has_clear_renal or med_nonrenal >= 1.0:
        return "broadly_expressed"

    return "low_renal_presence"


def main():
    ensure_dirs()
    resolver = build_symbol_entrez_resolver(OUT.parent)
    hgenes_path = OUT / "human_genes.parquet"
    if not hgenes_path.exists():
        raise SystemExit(f"missing {hgenes_path}; run scripts/etl/enrich_hgnc.py first")
    human_genes = pd.read_parquet(hgenes_path)
    expr = human_genes[["entrez_id"]].drop_duplicates().copy()

    sources = {}

    # 1. GTEx v10 (fallback to v8 if v10 absent)
    v10_path = RAW / "gtex_v10_median_tpm.gct.gz"
    v8_path = RAW / "gtex_median_tpm.gct.gz"
    if v10_path.exists() and v10_path.stat().st_size > 1_000_000:
        gtex_path, gtex_url, gtex_ver = v10_path, GTEX_V10_URL, "v10"
    elif v8_path.exists() and v8_path.stat().st_size > 1_000_000:
        gtex_path, gtex_url, gtex_ver = v8_path, GTEX_V8_URL, "v8"
    else:
        gtex_path = fetch(GTEX_V10_URL, "gtex_v10_median_tpm.gct.gz", min_bytes=1_000_000)
        gtex_url, gtex_ver = GTEX_V10_URL, "v10"

    gtex = pd.read_csv(gtex_path, sep="\t", skiprows=2, low_memory=False)
    gtex.columns = [c.strip() for c in gtex.columns]
    gtex["entrez_id"] = _resolve_frame_entrez(gtex, resolver, ensembl_col="Name", symbol_col="Description")
    gtex = gtex[gtex["entrez_id"].notna()].drop_duplicates("entrez_id").copy()

    cortex_col = _find_col(gtex.columns, ["Kidney_Cortex", "Kidney - Cortex"])
    medulla_col = _find_col(gtex.columns, ["Kidney_Medulla", "Kidney - Medulla"])
    tissue_cols = [c for c in gtex.columns if c not in ("Name", "Description", "entrez_id")]
    nonrenal_cols = [c for c in tissue_cols if not c.lower().startswith("kidney")]

    gtex_out = pd.DataFrame({"entrez_id": gtex["entrez_id"]})
    if cortex_col:
        gtex_out["gtex_cortex_tpm"] = pd.to_numeric(gtex[cortex_col], errors="coerce")
    if medulla_col:
        gtex_out["gtex_medulla_tpm"] = pd.to_numeric(gtex[medulla_col], errors="coerce")

    nonrenal_mat = gtex[nonrenal_cols].apply(pd.to_numeric, errors="coerce")
    gtex_out["median_nonrenal_tpm"] = nonrenal_mat.median(axis=1)
    max_idx = nonrenal_mat.idxmax(axis=1)
    gtex_out["max_offtissue_organ"] = max_idx.astype(str)
    gtex_out["max_offtissue_tpm"] = nonrenal_mat.max(axis=1)
    for key, cands in CKM_ORGANS.items():
        col = _find_col(gtex.columns, cands)
        if col:
            gtex_out[f"gtex_{key}_tpm"] = pd.to_numeric(gtex[col], errors="coerce")

    expr = expr.merge(gtex_out, on="entrez_id", how="left")
    sources[f"gtex_{gtex_ver}"] = (gtex_url, gtex_path)

    # 2. HPA v26 tissue consensus + single-cell + normal IHC + subcellular + proteinatlas
    hpa_tis_path = fetch(HPA_TISSUE_URL, "hpa_v26/rna_tissue_consensus.tsv.zip", min_bytes=100_000)
    hpa = pd.read_csv(hpa_tis_path, sep="\t", low_memory=False)
    hpa = hpa[hpa["Tissue"].str.lower() == "kidney"].copy()
    hpa["entrez_id"] = _resolve_frame_entrez(hpa, resolver, ensembl_col="Gene", symbol_col="Gene name")
    hpa = hpa[hpa["entrez_id"].notna()].drop_duplicates("entrez_id")
    expr = expr.merge(
        hpa[["entrez_id", "nTPM"]].rename(columns={"nTPM": "hpa_kidney_ntpm"}),
        on="entrez_id",
        how="left",
    )
    sources["hpa_tissue"] = (HPA_TISSUE_URL, hpa_tis_path)

    hpa_sc_path = fetch(HPA_SC_URL, "hpa_v26/rna_single_cell_type.tsv.zip", min_bytes=100_000)
    sc = pd.read_csv(hpa_sc_path, sep="\t", usecols=["Gene", "Gene name", "Cell type", "nCPM"], low_memory=False)
    sc["entrez_id"] = _resolve_frame_entrez(sc, resolver, ensembl_col="Gene", symbol_col="Gene name")
    sc = sc[sc["entrez_id"].notna()].copy()
    sc["Cell type"] = sc["Cell type"].str.lower().str.strip()
    sc_cols = []
    for compartment, cell_types in COMPARTMENTS.items():
        sub = sc[sc["Cell type"].isin(cell_types)]
        if sub.empty:
            continue
        col_name = f"sc_{compartment}"
        agg = sub.groupby("entrez_id")["nCPM"].mean().rename(col_name).reset_index()
        expr = expr.merge(agg, on="entrez_id", how="left")
        sc_cols.append(col_name)
    expr["max_renal_sc_ncpm"] = expr[sc_cols].max(axis=1) if sc_cols else np.nan
    sources["hpa_single_cell"] = (HPA_SC_URL, hpa_sc_path)

    # Normal IHC (Kidney, high-reliability Enhanced/Supported gate)
    ihc_path = fetch(HPA_IHC_URL, "hpa_v26/normal_ihc_data.tsv.zip", min_bytes=100_000)
    ihc = pd.read_csv(ihc_path, sep="\t", low_memory=False)
    ihc = ihc[ihc["Tissue"].str.lower() == "kidney"].copy()
    ihc["entrez_id"] = _resolve_frame_entrez(ihc, resolver, ensembl_col="Gene", symbol_col="Gene name")
    ihc = ihc[ihc["entrez_id"].notna()].copy()
    ihc["lvl_rank"] = ihc["Level"].map(IHC_LEVEL_RANK).fillna(-1).astype(int)
    ihc["rel_rank"] = ihc["Reliability"].map(RELIABILITY_RANK).fillna(-1).astype(int)
    ihc["is_hc_det"] = ((ihc["rel_rank"] >= 2) & (ihc["lvl_rank"] >= 1)).astype(int)

    ct_low = ihc["Cell type"].fillna("").str.lower()
    glom_agg = ihc[ct_low.str.contains("glomerul")].groupby("entrez_id")["lvl_rank"].max().map(IHC_RANK_LEVEL).rename("hpa_ihc_glom_level")
    tub_agg = ihc[ct_low.str.contains("tubul")].groupby("entrez_id")["lvl_rank"].max().map(IHC_RANK_LEVEL).rename("hpa_ihc_tubule_level")
    rel_agg = ihc.groupby("entrez_id")["rel_rank"].max().map(RELIABILITY_RANK_INV).rename("hpa_ihc_reliability")
    hc_agg = ihc.groupby("entrez_id")["is_hc_det"].max().rename("hpa_ihc_high_conf")
    ihc_out = pd.concat([glom_agg, tub_agg, rel_agg, hc_agg], axis=1).reset_index()
    expr = expr.merge(ihc_out, on="entrez_id", how="left")
    expr["hpa_ihc_high_conf"] = expr["hpa_ihc_high_conf"].fillna(0).astype(int)
    sources["hpa_ihc"] = (HPA_IHC_URL, ihc_path)

    # Subcellular + Secretome
    subcell_path = fetch(HPA_SUBCELL_URL, "hpa_v26/subcellular_location.tsv.zip", min_bytes=50_000)
    sub_df = pd.read_csv(subcell_path, sep="\t", low_memory=False)
    sub_df["entrez_id"] = _resolve_frame_entrez(sub_df, resolver, ensembl_col="Gene", symbol_col="Gene name")
    sub_df = sub_df[sub_df["entrez_id"].notna()].drop_duplicates("entrez_id")
    sources["hpa_subcell"] = (HPA_SUBCELL_URL, subcell_path)

    pa_path = fetch(HPA_FULL_URL, "hpa_v26/proteinatlas.tsv.zip", min_bytes=500_000)
    pa_cols = ["Gene", "Ensembl", "Protein class", "Secretome location", "Subcellular main location", "Subcellular additional location"]
    pa_df = pd.read_csv(pa_path, sep="\t", usecols=lambda c: c in pa_cols, low_memory=False)
    pa_df["entrez_id"] = _resolve_frame_entrez(pa_df, resolver, ensembl_col="Ensembl", symbol_col="Gene")
    pa_df = pa_df[pa_df["entrez_id"].notna()].drop_duplicates("entrez_id")
    sources["hpa_proteinatlas"] = (HPA_FULL_URL, pa_path)

    loc_merged = sub_df[["entrez_id", "Main location", "Additional location"]].merge(
        pa_df[["entrez_id", "Protein class", "Secretome location", "Subcellular main location", "Subcellular additional location"]],
        on="entrez_id",
        how="outer",
    )
    loc_merged["main_loc"] = loc_merged["Main location"].fillna(loc_merged.get("Subcellular main location", ""))
    loc_merged["add_loc"] = loc_merged["Additional location"].fillna(loc_merged.get("Subcellular additional location", ""))
    parsed = [
        _standardize_subcell(m, a, s, p)
        for m, a, s, p in zip(
            loc_merged["main_loc"],
            loc_merged["add_loc"],
            loc_merged.get("Secretome location", ""),
            loc_merged.get("Protein class", ""),
        )
    ]
    loc_merged["subcellular_class"] = [p[0] for p in parsed]
    loc_merged["is_secreted"] = [p[1] for p in parsed]
    loc_merged["is_membrane"] = [p[2] for p in parsed]
    loc_merged["subcellular_main_location"] = loc_merged["main_loc"].fillna("").astype(str)
    expr = expr.merge(
        loc_merged[["entrez_id", "subcellular_class", "subcellular_main_location", "is_secreted", "is_membrane"]],
        on="entrez_id",
        how="left",
    )
    expr["subcellular_class"] = expr["subcellular_class"].fillna("Unknown")
    expr["is_secreted"] = expr["is_secreted"].fillna(0).astype(int)
    expr["is_membrane"] = expr["is_membrane"].fillna(0).astype(int)

    # 3. Anti-dilution 4-class tissue specificity
    expr["tissue_specificity_class"] = expr.apply(classify_tissue_specificity, axis=1)

    expr.to_parquet(OUT / "kidney_expression.parquet", index=False)
    cls_counts = expr["tissue_specificity_class"].value_counts().to_dict()
    cov = {
        "human_genes": len(expr),
        "gtex": int(expr["gtex_cortex_tpm"].notna().sum()) if "gtex_cortex_tpm" in expr else 0,
        "hpa_kidney": int(expr["hpa_kidney_ntpm"].notna().sum()),
        "sc_pt": int(expr["sc_pt"].notna().sum()) if "sc_pt" in expr else 0,
        "ihc_high_conf": int(expr["hpa_ihc_high_conf"].sum()),
        "classes": cls_counts,
    }
    print(f"[expr] {cov}")
    write_meta(
        "enrich_kidney_expr",
        sources,
        notes=f"GTEx {gtex_ver} + HPA v26; human_genes={len(expr)}; classes={cls_counts}",
    )


if __name__ == "__main__":
    main()
