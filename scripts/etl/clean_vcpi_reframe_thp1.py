#!/usr/bin/env python
"""Clean and standardize VCPI ReFRAME THP-1 (vcpi-0004 / tvc-wti-013) DRUG-seq data.

Outputs under /public/home/dongb/agent/data/cleaned_vcpi_reframe_thp1/:
  - vcpi_reframe_thp1_clean_zscore.npy        (n_compounds x 12328 float32)
  - vcpi_reframe_thp1_clean_compounds.parquet (1:1 row-aligned to zscore matrix)
  - vcpi_reframe_thp1_clean_wells.parquet     (retained QC-passed library wells)
  - genes.parquet                             (12328 gene_universe columns)
  - cleaning_summary.json
  - SHA256SUMS.txt
"""
from __future__ import annotations

import hashlib
import json
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

VCPI_DIR = Path("/public/home/dongb/agent/data/vcpi_reframe_thp1")
OUT_DIR = Path("/public/home/dongb/agent/data/cleaned_vcpi_reframe_thp1")
GENES_PATH = Path("/public/home/dongb/agent/data/cleaned_lincs2020/genes.parquet")
ANN_DIR = Path("/public/home/dongb/agent/renalkb/store/annotations")
LINCS_COMP_PATH = Path("/public/home/dongb/agent/data/cleaned_lincs2020/lincs2020_cp_24h_clean_compounds.parquet")
LINCS_BETA_COMP_PATH = Path("/public/home/dongb/agent/data/lincs2020/compoundinfo_beta.txt")

META_PATH = VCPI_DIR / "vcpi_tvc-wti-013_meta.csv"
COUNTS_PATH = VCPI_DIR / "vcpi_tvc-wti-013_counts.parquet"

MIN_UMI = 200_000.0
MIN_GENES = 5_000.0
MIN_MAPPED = 60.0
MAX_MITO = 20.0
MIN_DMSO_PER_PLATE = 4
SD_FLOOR = 0.25
Z_CLIP = 10.0

_NORM_RE = re.compile(r"[^a-z0-9]+")


def norm_name(s: str | None) -> str:
    if s is None or (isinstance(s, float) and pd.isna(s)):
        return ""
    return _NORM_RE.sub("", str(s).lower())


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def atomic_write_parquet(df: pd.DataFrame, path: Path) -> None:
    tmp = path.with_suffix(".parquet.tmp")
    df.to_parquet(tmp, index=False)
    tmp.replace(path)


def atomic_write_json(obj: dict, path: Path) -> None:
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(obj, indent=2, ensure_ascii=False) + "\n")
    tmp.replace(path)


def build_chem_dictionary() -> dict[str, dict]:
    """Build normalized compound name -> standardized RDKit chemical info from local dicts."""
    chooser = rdMolStandardize.LargestFragmentChooser()
    cache_mol: dict[str, tuple[str, str, str, str, str] | None] = {}

    def std_smiles(smi: str | None):
        if smi is None or (isinstance(smi, float) and pd.isna(smi)):
            return None
        s = str(smi).strip()
        if not s or s in ("-666", "restricted", "nan", "None"):
            return None
        if s in cache_mol:
            return cache_mol[s]
        mol = Chem.MolFromSmiles(s)
        if mol is None or mol.GetNumHeavyAtoms() <= 0:
            cache_mol[s] = None
            return None
        try:
            can = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
            ik = Chem.MolToInchiKey(mol)
            pmol = chooser.choose(mol)
            if pmol is None or pmol.GetNumHeavyAtoms() <= 0:
                pmol = mol
            psmi = Chem.MolToSmiles(pmol, canonical=True, isomericSmiles=False)
            pik = Chem.MolToInchiKey(pmol)
            if not ik or not pik:
                cache_mol[s] = None
                return None
            val = (can, ik, psmi, pik, pik[:14])
            cache_mol[s] = val
            return val
        except Exception:
            cache_mol[s] = None
            return None

    name_dict: dict[str, dict] = {}

    def reg(name_val: str | None, smi: str | None, src: str, **extra) -> None:
        k = norm_name(name_val)
        if len(k) < 3:
            return
        cur = name_dict.get(k)
        if cur is not None and cur.get("parent_inchi_key"):
            # Fill missing annotations only
            for ek, ev in extra.items():
                if ev and not cur.get(ek):
                    cur[ek] = ev
            return
        parsed = std_smiles(smi)
        if parsed is None:
            return
        can, ik, psmi, pik, ik14 = parsed
        rec = {
            "canonical_smiles": can,
            "inchi_key": ik,
            "parent_smiles": psmi,
            "parent_inchi_key": pik,
            "inchikey14": ik14,
            "smiles_source": src,
        }
        rec.update({ek: ev for ek, ev in extra.items() if ev is not None})
        name_dict[k] = rec

    # 1. Cleaned LINCS 2020 compounds
    if LINCS_COMP_PATH.exists():
        lc = pd.read_parquet(LINCS_COMP_PATH)
        for r in lc.itertuples(index=False):
            reg(r.pert_iname, r.canonical_smiles, "LINCS_2020", target=r.target, moa=r.moa)

    # 2. LINCS compoundinfo_beta aliases
    if LINCS_BETA_COMP_PATH.exists():
        cb = pd.read_csv(LINCS_BETA_COMP_PATH, sep="\t", dtype=str, low_memory=False)
        for r in cb.itertuples(index=False):
            reg(r.cmap_name, r.canonical_smiles, "LINCS_2020_beta", target=r.target, moa=r.moa)
            if pd.notna(r.compound_aliases):
                for al in str(r.compound_aliases).split("|"):
                    reg(al, r.canonical_smiles, "LINCS_2020_alias", target=r.target, moa=r.moa)

    # 3. Repurposing Hub samples & drugs
    rep_drugs_path = ANN_DIR / "raw" / "repurposing_drugs.txt"
    rep_meta = {}
    if rep_drugs_path.exists():
        rd = pd.read_csv(rep_drugs_path, sep="\t", comment="!", dtype=str, low_memory=False)
        for r in rd.itertuples(index=False):
            k = norm_name(r.pert_iname)
            if k:
                rep_meta[k] = {"clinical_phase": r.clinical_phase, "moa": r.moa, "target": r.target}

    rep_samp_path = ANN_DIR / "raw" / "repurposing_samples.txt"
    if rep_samp_path.exists():
        rs = pd.read_csv(rep_samp_path, sep="\t", comment="!", dtype=str, low_memory=False)
        for r in rs.itertuples(index=False):
            k = norm_name(r.pert_iname)
            ex = rep_meta.get(k, {})
            reg(r.pert_iname, r.smiles, "RepurposingHub", **ex)

    # 4. Clinical reference drugs & ChEMBL/OT
    for fn, src in (("clinical_reference_drugs.parquet", "ClinicalRefDrugs"), ("chembl_ot_drugs.parquet", "ChEMBL_OT")):
        p = ANN_DIR / fn
        if p.exists():
            df = pd.read_parquet(p)
            for r in df.itertuples(index=False):
                reg(getattr(r, "drug_name", None), getattr(r, "canonical_smiles", None), src)

    return name_dict


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    genes = pd.read_parquet(GENES_PATH)
    genes["entrez_id"] = genes["entrez_id"].astype(str)
    entrez_to_col = dict(zip(genes["entrez_id"], genes["matrix_col_idx"].astype(int)))
    n_genes = len(genes)

    hg = pd.read_parquet(ANN_DIR / "human_genes.parquet")
    hg["entrez_id"] = hg["entrez_id"].astype(str).str.replace(r"\.0+$", "", regex=True)
    ensg_to_entrez = dict(
        zip(
            hg["ensembl_id"].dropna().astype(str).str.replace(r"\.\d+$", "", regex=True),
            hg["entrez_id"],
        )
    )

    pf = pq.ParquetFile(COUNTS_PATH)
    parquet_cols = set(pf.schema_arrow.names)
    gcol = pq.read_table(COUNTS_PATH, columns=["gene_id"]).to_pandas()["gene_id"].astype(str)
    gcol_clean = gcol.str.replace(r"\.\d+$", "", regex=True)
    mapped_cols = np.array(
        [entrez_to_col.get(ensg_to_entrez.get(e, ""), -1) for e in gcol_clean],
        dtype=np.int64,
    )
    valid_gene_mask = mapped_cols >= 0
    valid_src_idx = np.flatnonzero(valid_gene_mask)
    valid_dst_col = mapped_cols[valid_src_idx]
    mapped_col_set = np.unique(valid_dst_col)
    unmapped_cols = np.array([c for c in range(n_genes) if c not in set(mapped_col_set.tolist())], dtype=np.int64)
    print(f"[genes] parquet_rows={len(gcol):,} | mapped_gene_universe={len(mapped_col_set)}/{n_genes} (unmapped={len(unmapped_cols)})", flush=True)

    meta = pd.read_csv(META_PATH, low_memory=False)
    meta["seq_id_str"] = meta["sequenced_id"].astype(str)
    meta = meta[meta["seq_id_str"].isin(parquet_cols)].copy()

    funnel = {"total_meta_in_parquet": int(len(meta))}
    is_neg = meta["is_neg_control"].astype(bool)
    is_pos = meta["is_pos_control"].astype(bool)
    lib = meta[(~is_neg) & (~is_pos)].copy()
    neg = meta[is_neg].copy()
    funnel["raw_library_wells"] = int(len(lib))
    funnel["raw_library_compounds"] = int(lib["compound_clean"].nunique())
    funnel["raw_dmso_wells"] = int(len(neg))

    def qc_mask(df: pd.DataFrame) -> pd.Series:
        return (
            (pd.to_numeric(df["timepoint"], errors="coerce") == 24)
            & (pd.to_numeric(df["total_umi_count"], errors="coerce") >= MIN_UMI)
            & (pd.to_numeric(df["ngenes3"], errors="coerce") >= MIN_GENES)
            & (pd.to_numeric(df["percent_mapped"], errors="coerce") >= MIN_MAPPED)
            & (pd.to_numeric(df["percent_mitochondrial"], errors="coerce") <= MAX_MITO)
        )

    neg_qc = neg[qc_mask(neg)].copy()
    dmso_counts_by_plate = neg_qc.groupby("container_id").size()
    good_plates = set(dmso_counts_by_plate[dmso_counts_by_plate >= MIN_DMSO_PER_PLATE].index.tolist())
    funnel["clean_dmso_wells"] = int(len(neg_qc))
    funnel["plates_with_ge4_clean_dmso"] = int(len(good_plates))

    conc_num = pd.to_numeric(lib["compound_concentration"], errors="coerce")
    lib_qc = lib[
        qc_mask(lib)
        & conc_num.notna()
        & (conc_num > 0)
        & (lib["compound_concentration_unit"].astype(str).str.strip() == "uM")
        & (~lib["compound_clean"].astype(str).str.strip().isin({"", "_no_name_", "nan", "None"}))
        & (lib["container_id"].isin(good_plates))
    ].copy().reset_index(drop=True)
    lib_qc["dose_uM"] = pd.to_numeric(lib_qc["compound_concentration"], errors="coerce").astype(np.float64)
    funnel["clean_library_wells"] = int(len(lib_qc))
    funnel["clean_library_compounds"] = int(lib_qc["compound_clean"].nunique())
    print(f"[qc] library {len(lib):,} -> {len(lib_qc):,} wells ({lib_qc['compound_clean'].nunique():,} compounds) across {len(good_plates)} plates", flush=True)

    # Plate-by-plate log2(CPM+1) and moderated DMSO Z-score
    n_wells = len(lib_qc)
    tmp_wells_mat = OUT_DIR / "vcpi_wells_zscore.tmp.npy"
    mm_wells = np.lib.format.open_memmap(tmp_wells_mat, mode="w+", dtype=np.float32, shape=(n_wells, n_genes))

    lib_qc["well_row_idx"] = np.arange(n_wells, dtype=np.int64)
    neg_by_plate = {pid: grp["seq_id_str"].tolist() for pid, grp in neg_qc.groupby("container_id")}

    for plate_idx, (plate_id, pgrp) in enumerate(lib_qc.groupby("container_id", sort=True), 1):
        dmso_cols = neg_by_plate[plate_id]
        lib_cols = pgrp["seq_id_str"].tolist()
        all_cols = dmso_cols + lib_cols
        tbl = pq.read_table(COUNTS_PATH, columns=all_cols)
        raw_mat = np.column_stack([tbl[c].to_numpy(zero_copy_only=False) for c in all_cols]).astype(np.float64)
        lib_sizes = np.maximum(raw_mat.sum(axis=0), 1.0)

        # Collapse Ensembl rows into 12,328 gene_universe columns
        aligned_counts = np.zeros((n_genes, len(all_cols)), dtype=np.float64)
        np.add.at(aligned_counts, valid_dst_col, raw_mat[valid_src_idx, :])
        log_cpm = np.log2((aligned_counts / lib_sizes[None, :]) * 1e6 + 1.0)  # (12328, n_all)

        n_dmso = len(dmso_cols)
        dmso_x = log_cpm[:, :n_dmso].T   # (n_dmso, 12328)
        lib_x = log_cpm[:, n_dmso:].T    # (n_lib, 12328)

        mu = dmso_x.mean(axis=0)
        sd = np.maximum(dmso_x.std(axis=0, ddof=1), SD_FLOOR)
        z = np.clip((lib_x - mu[None, :]) / sd[None, :], -Z_CLIP, Z_CLIP).astype(np.float32)
        if len(unmapped_cols):
            z[:, unmapped_cols] = 0.0

        mm_wells[pgrp["well_row_idx"].to_numpy()] = z
        if plate_idx % 20 == 0 or plate_idx == len(good_plates):
            print(f"  processed plate {plate_idx}/{len(good_plates)} ({time.time() - t0:.1f}s)", flush=True)

    mm_wells.flush()

    # Collapse replicates per compound_clean -> 1 record per compound
    comp_names_clean = sorted(lib_qc["compound_clean"].unique().tolist())
    n_comp = len(comp_names_clean)
    mat_path = OUT_DIR / "vcpi_reframe_thp1_clean_zscore.npy"
    tmp_comp_mat = OUT_DIR / "vcpi_reframe_thp1_clean_zscore.tmp.npy"
    comp_mat = np.lib.format.open_memmap(tmp_comp_mat, mode="w+", dtype=np.float32, shape=(n_comp, n_genes))

    chem_dict = build_chem_dictionary()
    comp_rows = []

    def resolve_chem(raw_name: str, clean_name: str) -> dict:
        toks = [t.strip() for t in str(raw_name).split(";") if t.strip()] + [str(clean_name)]
        for t in toks:
            hit = chem_dict.get(norm_name(t))
            if hit is not None:
                return hit
        return {}

    well_to_comp_idx = {}
    for ci, cname_clean in enumerate(comp_names_clean):
        grp = lib_qc[lib_qc["compound_clean"] == cname_clean]
        widx = grp["well_row_idx"].to_numpy()
        vecs = np.asarray(mm_wells[widx], dtype=np.float32)
        mean_vec = vecs.mean(axis=0, dtype=np.float32)
        assert np.isfinite(mean_vec).all(), f"Non-finite values in compound {cname_clean}"
        comp_mat[ci] = mean_vec

        rep_r = np.nan
        if len(vecs) >= 2:
            rs = []
            for a in range(len(vecs)):
                for b in range(a + 1, len(vecs)):
                    va = vecs[a] - vecs[a].mean()
                    vb = vecs[b] - vecs[b].mean()
                    den = float(np.linalg.norm(va) * np.linalg.norm(vb))
                    if den > 0:
                        rs.append(float(np.dot(va, vb) / den))
            if rs:
                rep_r = float(np.mean(rs))

        raw_name = str(grp["compound"].iloc[0]).strip()
        cinfo = resolve_chem(raw_name, cname_clean)
        well_to_comp_idx[cname_clean] = ci
        comp_rows.append({
            "matrix_row_idx": ci,
            "vcpi_compound_id": f"VCPI_{cname_clean}",
            "compound": raw_name,
            "compound_clean": cname_clean,
            "cell_line": "THP-1",
            "timepoint_h": 24,
            "n_wells": int(len(grp)),
            "n_plates": int(grp["container_id"].nunique()),
            "median_dose_uM": float(grp["dose_uM"].median()),
            "min_dose_uM": float(grp["dose_uM"].min()),
            "max_dose_uM": float(grp["dose_uM"].max()),
            "replicate_pearson_r": rep_r,
            "mean_umi": float(grp["total_umi_count"].mean()),
            "mean_ngenes3": float(grp["ngenes3"].mean()),
            "mean_pct_mito": float(grp["percent_mitochondrial"].mean()),
            "canonical_smiles": cinfo.get("canonical_smiles"),
            "inchi_key": cinfo.get("inchi_key"),
            "parent_smiles": cinfo.get("parent_smiles"),
            "parent_inchi_key": cinfo.get("parent_inchi_key"),
            "inchikey14": cinfo.get("inchikey14"),
            "smiles_source": cinfo.get("smiles_source"),
            "clinical_phase": cinfo.get("clinical_phase"),
            "moa": cinfo.get("moa"),
            "target": cinfo.get("target"),
            "sequenced_ids_json": json.dumps(grp["seq_id_str"].tolist()),
        })

    comp_mat.flush()
    del comp_mat, mm_wells
    tmp_wells_mat.unlink(missing_ok=True)
    tmp_comp_mat.replace(mat_path)

    comp_df = pd.DataFrame(comp_rows)
    lib_qc["compound_row_idx"] = lib_qc["compound_clean"].map(well_to_comp_idx).astype(np.int64)

    wells_cols = [
        "well_row_idx", "compound_row_idx", "sequenced_id", "container_id", "row_id", "column_id", "is_edge",
        "compound", "compound_clean", "dose_uM", "compound_concentration_unit", "cell_line", "timepoint",
        "total_sequenced_reads", "total_umi_count", "ngenes3", "percent_mapped", "percent_mitochondrial", "percent_duplicated",
    ]
    comps_path = OUT_DIR / "vcpi_reframe_thp1_clean_compounds.parquet"
    wells_path = OUT_DIR / "vcpi_reframe_thp1_clean_wells.parquet"
    genes_out = OUT_DIR / "genes.parquet"
    summary_path = OUT_DIR / "cleaning_summary.json"
    sha_path = OUT_DIR / "SHA256SUMS.txt"

    atomic_write_parquet(comp_df, comps_path)
    atomic_write_parquet(lib_qc[wells_cols], wells_path)
    atomic_write_parquet(genes, genes_out)

    summary = {
        "dataset": "VCPI_REFRAME_THP1 (vcpi-0004 / tvc-wti-013)",
        "qc_thresholds": {
            "timepoint_h": 24,
            "dose_unit": "uM (>0)",
            "min_umi": MIN_UMI,
            "min_ngenes3": MIN_GENES,
            "min_percent_mapped": MIN_MAPPED,
            "max_percent_mitochondrial": MAX_MITO,
            "min_clean_dmso_per_plate": MIN_DMSO_PER_PLATE,
            "normalization": f"log2(CPM+1), plate-wise DMSO moderated Z-score (sd_floor={SD_FLOOR}, clip=[-{Z_CLIP},{Z_CLIP}])",
        },
        "funnel": funnel,
        "final_counts": {
            "n_compounds": int(len(comp_df)),
            "n_genes": int(n_genes),
            "n_mapped_genes": int(len(mapped_col_set)),
            "n_clean_wells": int(len(lib_qc)),
            "n_compounds_with_smiles": int(comp_df["parent_inchi_key"].notna().sum()),
            "n_unique_parent_inchi_key": int(comp_df["parent_inchi_key"].dropna().nunique()),
            "median_replicate_pearson_r": round(float(comp_df["replicate_pearson_r"].median()), 4),
            "mean_replicate_pearson_r": round(float(comp_df["replicate_pearson_r"].mean()), 4),
        },
        "elapsed_sec": round(time.time() - t0, 2),
    }
    atomic_write_json(summary, summary_path)

    sha_lines = [f"{sha256_file(p)}  {p.name}" for p in (mat_path, comps_path, wells_path, genes_out, summary_path)]
    sha_tmp = sha_path.with_suffix(".txt.tmp")
    sha_tmp.write_text("\n".join(sha_lines) + "\n")
    sha_tmp.replace(sha_path)

    print(f"[done] {json.dumps(summary['final_counts'])}", flush=True)


if __name__ == "__main__":
    main()
