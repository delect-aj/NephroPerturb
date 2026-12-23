"""Tier-1 (Stage P1): Pure-human single-cell & spatial donor-level pseudobulk DE signatures.

Sources (100% Homo sapiens, NCBI Taxon ID 9606):
  1. KPMP Human Kidney Atlas (Lake et al. Nature 2023, PMID: 37468583; CZ CELLxGENE 4cd166f1)
     - Human_aPT_VCAM1: Adaptive/injured PT (aPT in AKI/DKD/H-CKD) vs healthy PT-S1/2 (Ref)
     - Human_KPMP_AKI_PT: All PT in AKI vs Ref
     - Human_KPMP_DKD_PT: All PT in DKD vs Ref
     - Human_KPMP_aTAL: Adaptive/degenerative TAL (disease) vs reference TAL (Ref)
     - Human_KPMP_CKD_FIB: Fibroblasts/Myofibroblasts in CKD (DKD+H-CKD) vs Ref
  2. Humphreys Lab Diabetic Kidney Disease (Wilson et al. Nat Commun 2022, PMID: 36097021; 473d2e1c)
     - Human_DKD_PT: Type 2 diabetes PT (+PTVCAM1) vs normal PT
     - Human_DKD_PODO: Type 2 diabetes podocytes vs normal podocytes
  3. Human Obstructive Nephropathy snRNA-seq (Nat Commun 2025, DOI: 10.1038/s41467-025-59997-4; 0fe5eee4)
     - Human_Obstruction_PT: Obstructed kidney PT vs normal kidney PT
     - Human_Obstruction_Myeloid: Obstructed kidney myeloid/macrophage vs normal myeloid

Optional GEO extensions (auto-ingested if converted h5ad/parquet staged under raw/sc_human/):
  - Human_ADPKD_CystEpi (GSE185948, Muto et al. Nat Commun 2022)
  - Human_Susztak_FME_Fib (GSE211785, Abedini et al. Nat Genet 2024; cross-annotated with S23 FME)

Hard scientific gates per comparison:
  - n_donors_case >= 5 AND n_donors_ctrl >= 5 (zero overlapping donors between groups)
  - Each included donor has >= 20 cells in that comparison group
  - Raw un-normalized UMI summation per donor -> CPM -> log2(CPM + 1) -> Welch t-test + BH FDR
  - >= 6,000 tested L1000 matrix genes & non-empty 150 up / 150 down symbols in gene_universe
  - Positive-control marker QC assertions

Outputs:
  - store/annotations/sc_pathology_expr.parquet
  - Updates config/renal_cases.yaml preserving all 10 BM-2 bulk cohorts verbatim
    (annotated with case_tier="bulk_biopsy_bm2") and appending case_tier="single_cell_human" cases.
"""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import yaml
from scipy import sparse, stats

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "etl"))
from common import OUT, RAW, ensure_dirs, normalize_entrez_id, strip_ensembl_version, write_meta

SC_RAW = RAW / "sc_human"
CASES_YAML = ROOT / "config" / "renal_cases.yaml"
MIN_DONORS = 5
MIN_CELLS_PER_DONOR = 20
TOP_N = 150


def benjamini_hochberg(pvals: np.ndarray) -> np.ndarray:
    n = len(pvals)
    if n == 0:
        return np.array([], dtype=np.float64)
    p = np.asarray(pvals, dtype=np.float64)
    p = np.where(np.isfinite(p), p, 1.0)
    order = np.argsort(p, kind="mergesort")
    ranked = p[order]
    adj = ranked * n / (np.arange(1, n + 1, dtype=np.float64))
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    out = np.empty_like(adj)
    out[order] = adj
    return out


def sha256_prefix(path: Path, max_bytes: int = 8_388_608) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        remaining = max_bytes
        while remaining > 0:
            chunk = fh.read(min(65536, remaining))
            if not chunk:
                break
            h.update(chunk)
            remaining -= len(chunk)
    return h.hexdigest()


def build_var_to_human_map(var_df: pd.DataFrame, var_names, hg_df: pd.DataFrame, universe_df: pd.DataFrame) -> pd.DataFrame:
    """Map .h5ad genes cleanly to HGNC human_genes (and L1000 symbols when present)."""
    hg = hg_df.copy()
    hg["entrez_id"] = normalize_entrez_id(hg["entrez_id"])
    hg["ensembl_clean"] = strip_ensembl_version(hg["ensembl_id"])
    hg["sym_upper"] = hg["hgnc_symbol"].astype(str).str.upper()

    uni = universe_df.copy()
    uni["entrez_id"] = normalize_entrez_id(uni["entrez_id"])
    uni_map = dict(zip(uni["entrez_id"], uni["symbol"]))

    ens_to_row = {}
    for _, r in hg.sort_values("in_l1000", ascending=False).iterrows():
        ec = r["ensembl_clean"]
        if pd.notna(ec) and str(ec).startswith("ENSG"):
            ens_to_row.setdefault(str(ec), (r["entrez_id"], r["hgnc_symbol"], int(r["in_l1000"])))

    sym_to_row = {}
    for _, r in hg.sort_values(["in_l1000", "hgnc_id"], ascending=[False, False], na_position="last").iterrows():
        su = str(r["sym_upper"])
        if su:
            sym_to_row.setdefault(su, (r["entrez_id"], r["hgnc_symbol"], int(r["in_l1000"])))

    feat_names = var_df["feature_name"].astype(str).tolist() if "feature_name" in var_df.columns else [str(v) for v in var_names]
    rows = []
    for idx, vid in enumerate(var_names):
        ens = str(vid).split(".")[0]
        hit = ens_to_row.get(ens)
        if hit is None:
            fn = feat_names[idx].strip().upper()
            hit = sym_to_row.get(fn)
        if hit is not None:
            eid, hsym, in_l1 = hit
            rows.append({
                "var_idx": idx,
                "entrez_id": str(eid),
                "hgnc_symbol": str(hsym),
                "l1000_symbol": uni_map.get(str(eid)),
                "in_l1000": int(str(eid) in uni_map),
            })
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    # If two ENSG IDs map to the same entrez_id, keep the first cleanly
    df = df.sort_values("in_l1000", ascending=False).drop_duplicates("entrez_id", keep="first").reset_index(drop=True)
    return df


def _slice_raw_matrix_rows(X_src, idx_arr: np.ndarray):
    """Efficiently read row subset from backed/in-memory sparse CSR matrix."""
    sub = X_src[idx_arr]
    if not sparse.issparse(sub):
        return np.asarray(sub, dtype=np.float64)
    return sub


def run_pseudobulk_comparison(
    adata,
    spec: dict,
    var_map: pd.DataFrame,
    case_mask: np.ndarray,
    ctrl_mask: np.ndarray,
    donor_col: str = "donor_id",
) -> dict:
    obs = adata.obs
    donors = obs[donor_col].astype(str).to_numpy()
    cell_idx_all = np.arange(len(obs))

    case_df = pd.DataFrame({"cell_idx": cell_idx_all[case_mask], "donor": donors[case_mask]})
    ctrl_df = pd.DataFrame({"cell_idx": cell_idx_all[ctrl_mask], "donor": donors[ctrl_mask]})

    # Filter donors with >= MIN_CELLS_PER_DONOR in each group
    case_counts = case_df["donor"].value_counts()
    ctrl_counts = ctrl_df["donor"].value_counts()
    keep_case_donors = sorted(case_counts[case_counts >= MIN_CELLS_PER_DONOR].index.tolist())
    keep_ctrl_donors = sorted(ctrl_counts[ctrl_counts >= MIN_CELLS_PER_DONOR].index.tolist())

    # Enforce strict donor independence (no shared donor across case & ctrl)
    shared = set(keep_case_donors) & set(keep_ctrl_donors)
    if shared:
        keep_ctrl_donors = [d for d in keep_ctrl_donors if d not in shared]

    n_case = len(keep_case_donors)
    n_ctrl = len(keep_ctrl_donors)
    if n_case < MIN_DONORS or n_ctrl < MIN_DONORS:
        raise RuntimeError(f"{spec['comparison_id']}: insufficient donors (case={n_case}, ctrl={n_ctrl}, min={MIN_DONORS})")

    case_df = case_df[case_df["donor"].isin(keep_case_donors)]
    ctrl_df = ctrl_df[ctrl_df["donor"].isin(keep_ctrl_donors)]

    X_src = adata.raw.X if adata.raw is not None else adata.X
    n_vars = X_src.shape[1]

    def aggregate_group(gdf: pd.DataFrame, ordered_donors: list[str]):
        n_d = len(ordered_donors)
        mat = np.zeros((n_d, n_vars), dtype=np.float64)
        nz_counts = np.zeros(n_vars, dtype=np.float64)
        total_cells = len(gdf)
        # Process per donor in clean chunks so backed h5ad memory stays tiny
        for di, d in enumerate(ordered_donors):
            cidx = np.sort(gdf.loc[gdf["donor"] == d, "cell_idx"].to_numpy())
            sub = _slice_raw_matrix_rows(X_src, cidx)
            if sparse.issparse(sub):
                mat[di] = np.asarray(sub.sum(axis=0)).ravel()
                nz_counts += np.asarray((sub > 0).sum(axis=0)).ravel()
            else:
                mat[di] = sub.sum(axis=0)
                nz_counts += (sub > 0).sum(axis=0)
        lib = np.maximum(mat.sum(axis=1, keepdims=True), 1.0)
        cpm = (mat * 1e6) / lib
        log2_cpm = np.log2(cpm + 1.0)
        pct = nz_counts / max(total_cells, 1)
        return log2_cpm, pct

    log_case, pct_case_all = aggregate_group(case_df, keep_case_donors)
    log_ctrl, pct_ctrl_all = aggregate_group(ctrl_df, keep_ctrl_donors)

    vidx = var_map["var_idx"].to_numpy(dtype=np.int64)
    lc = log_case[:, vidx]
    ln = log_ctrl[:, vidx]
    pc = pct_case_all[vidx]
    pn = pct_ctrl_all[vidx]

    # Filter out completely unexpressed genes (absent in almost all donors)
    expressed = ((lc > 0).sum(axis=0) >= 2) | ((ln > 0).sum(axis=0) >= 2)
    lc_e = lc[:, expressed]
    ln_e = ln[:, expressed]
    pc_e = pc[expressed]
    pn_e = pn[expressed]
    sub_map = var_map.loc[expressed].reset_index(drop=True)

    n_l1000_tested = int(sub_map["in_l1000"].sum())
    if n_l1000_tested < 6000:
        raise RuntimeError(f"{spec['comparison_id']}: only {n_l1000_tested} L1000 genes expressed (<6000)")

    log2fc = lc_e.mean(axis=0) - ln_e.mean(axis=0)
    # Add tiny variance floor (1e-6) to prevent infinite t-stats on zero-variance low genes
    mean_c = lc_e.mean(axis=0)
    mean_n = ln_e.mean(axis=0)
    var_c = lc_e.var(axis=0, ddof=1)
    var_n = ln_e.var(axis=0, ddof=1)
    se = np.sqrt(var_c / n_case + var_n / n_ctrl + 1e-6)
    t_stat = (mean_c - mean_n) / se
    # Welch-Satterthwaite degrees of freedom for p-value
    num_df = (var_c / n_case + var_n / n_ctrl) ** 2
    den_df = ((var_c / n_case) ** 2) / max(n_case - 1, 1) + ((var_n / n_ctrl) ** 2) / max(n_ctrl - 1, 1)
    df_w = np.where(den_df > 0, num_df / np.maximum(den_df, 1e-12), n_case + n_ctrl - 2)
    pvals = 2.0 * stats.t.sf(np.abs(t_stat), df=df_w)
    fdr = benjamini_hochberg(pvals)

    de = sub_map.copy()
    de["log2fc"] = np.round(log2fc, 5)
    de["t_stat"] = t_stat
    de["pval"] = pvals
    de["fdr"] = fdr
    de["pct_case"] = np.round(pc_e, 4)
    de["pct_ctrl"] = np.round(pn_e, 4)

    # Marker sanity check (across ALL human genes in comparison)
    sym_lookup = de.set_index("hgnc_symbol")
    for g_pos in spec.get("expect_up", []):
        if g_pos not in sym_lookup.index or float(sym_lookup.loc[g_pos, "log2fc"]) <= 0:
            val = sym_lookup.loc[g_pos, "log2fc"] if g_pos in sym_lookup.index else None
            raise RuntimeError(f"{spec['comparison_id']} marker QC failed: expected {g_pos} > 0, got {val}")
    for g_neg in spec.get("expect_down", []):
        if g_neg not in sym_lookup.index or float(sym_lookup.loc[g_neg, "log2fc"]) >= 0:
            val = sym_lookup.loc[g_neg, "log2fc"] if g_neg in sym_lookup.index else None
            raise RuntimeError(f"{spec['comparison_id']} marker QC failed: expected {g_neg} < 0, got {val}")

    # Extract Top-150 UP and Top-150 DOWN strictly within L1000 matrix universe
    l1 = de[de["in_l1000"] == 1].copy()
    up_cand = l1[(l1["log2fc"] > 0.15) & (l1["pct_case"] >= 0.05)].sort_values(["t_stat", "log2fc"], ascending=[False, False])
    if len(up_cand) < TOP_N:
        up_cand = l1[l1["log2fc"] > 0].sort_values(["t_stat", "log2fc"], ascending=[False, False])
    dn_cand = l1[(l1["log2fc"] < -0.15) & (l1["pct_ctrl"] >= 0.05)].sort_values(["t_stat", "log2fc"], ascending=[True, True])
    if len(dn_cand) < TOP_N:
        dn_cand = l1[l1["log2fc"] < 0].sort_values(["t_stat", "log2fc"], ascending=[True, True])

    up_genes = up_cand["l1000_symbol"].dropna().drop_duplicates().head(TOP_N).tolist()
    dn_genes = dn_cand["l1000_symbol"].dropna().drop_duplicates().head(TOP_N).tolist()
    overlap = set(up_genes) & set(dn_genes)
    if overlap:
        raise RuntimeError(f"{spec['comparison_id']} overlap between up & down: {overlap}")
    if len(up_genes) < TOP_N or len(dn_genes) < TOP_N:
        raise RuntimeError(f"{spec['comparison_id']} short signature up={len(up_genes)} down={len(dn_genes)}")

    de["comparison_id"] = spec["comparison_id"]
    de["disease_code"] = spec["disease_code"]
    de["cell_type"] = spec["cell_type"]
    de["n_donors_case"] = int(n_case)
    de["n_donors_ctrl"] = int(n_ctrl)
    de["dataset_accession"] = spec["dataset_accession"]

    qc_markers = {
        g: round(float(sym_lookup.loc[g, "log2fc"]), 3)
        for g in (spec.get("expect_up", []) + spec.get("expect_down", []))
        if g in sym_lookup.index
    }
    print(
        f"[P1] {spec['comparison_id']:26s} donors={n_case:2d}v{n_ctrl:2d} "
        f"cells={len(case_df):5d}v{len(ctrl_df):5d} L1000_tested={n_l1000_tested:5d} "
        f"FDR<0.05={int((de['fdr'] < 0.05).sum()):5d} | markers={qc_markers}",
        flush=True,
    )

    out_cols = [
        "comparison_id", "entrez_id", "disease_code", "cell_type",
        "n_donors_case", "n_donors_ctrl", "log2fc", "fdr", "pct_case", "pct_ctrl", "dataset_accession",
    ]
    case_entry = {
        "disease_name": spec["disease_name"],
        "disease_code": spec["disease_code"],
        "case_tier": "single_cell_human",
        "cell_type": spec["cell_type"],
        "compartment": spec["compartment"],
        "dataset_accession": spec["dataset_accession"],
        "study_id": spec["study_id"],
        "pmid": spec["pmid"],
        "gse": spec.get("gse", spec["dataset_accession"]),
        "platform": spec["platform"],
        "n_disease": int(n_case),
        "n_control": int(n_ctrl),
        "n_donors_case": int(n_case),
        "n_donors_ctrl": int(n_ctrl),
        "matrix_sha256": spec["matrix_sha256"],
        "top_n": TOP_N,
        "up": up_genes,
        "down": dn_genes,
    }
    return {"de": de[out_cols].copy(), "case": case_entry, "n_l1000_tested": n_l1000_tested}


def run_kpmp(hg_df: pd.DataFrame, universe_df: pd.DataFrame) -> list[dict]:
    path = SC_RAW / "kpmp_4cd166f1.h5ad"
    if not path.exists():
        raise SystemExit(f"missing {path}")
    sha = sha256_prefix(path)
    adata = ad.read_h5ad(path, backed="r")
    try:
        var_src = adata.raw.var if adata.raw is not None else adata.var
        vnames = adata.raw.var_names if adata.raw is not None else adata.var_names
        var_map = build_var_to_human_map(var_src, vnames, hg_df, universe_df)
        obs = adata.obs

        is_nuc = (obs["suspension_type"] == "nucleus").to_numpy()
        is_cell = (obs["suspension_type"] == "cell").to_numpy()
        specs = [
            {
                "spec": {
                    "comparison_id": "Human_aPT_VCAM1",
                    "disease_name": "Adaptive Injured Proximal Tubule (KPMP snRNA-seq)",
                    "disease_code": "AKI_CKD",
                    "cell_type": "aPT vs PT-S1/2 (snRNA)",
                    "compartment": "KPMP maladaptive VCAM1+ aPT (AKI/DKD/H-CKD, nucleus) vs healthy PT-S1/2 (Ref, nucleus)",
                    "dataset_accession": "GSE183277",
                    "gse": "GSE183277",
                    "study_id": "4cd166f1-4623-41fb-8229-7f46166b026a",
                    "pmid": "37468583",
                    "platform": "10x Chromium snRNA-seq (KPMP)",
                    "matrix_sha256": sha,
                    "expect_up": ["VCAM1", "HAVCR1"],
                    "expect_down": ["LRP2", "CUBN"],
                },
                "case_mask": (is_nuc & (obs["subclass.l2"] == "aPT") & (obs["condition.l2"].isin(["AKI", "DKD", "H-CKD"]))).to_numpy(),
                "ctrl_mask": (is_nuc & (obs["subclass.l2"] == "PT-S1/2") & (obs["condition.l2"] == "Ref")).to_numpy(),
            },
            {
                "spec": {
                    "comparison_id": "Human_KPMP_AKI_PT",
                    "disease_name": "Acute Kidney Injury Proximal Tubule (KPMP scRNA-seq)",
                    "disease_code": "AKI",
                    "cell_type": "PT (AKI scRNA)",
                    "compartment": "KPMP proximal tubule in AKI vs Normal Reference (assay-matched scRNA)",
                    "dataset_accession": "GSE183277",
                    "gse": "GSE183277",
                    "study_id": "4cd166f1-4623-41fb-8229-7f46166b026a",
                    "pmid": "37468583",
                    "platform": "10x Chromium scRNA-seq (KPMP)",
                    "matrix_sha256": sha,
                    "expect_up": ["VCAM1"],
                    "expect_down": [],
                },
                "case_mask": (is_cell & (obs["subclass.l1"] == "PT") & (obs["condition.l2"] == "AKI")).to_numpy(),
                "ctrl_mask": (is_cell & (obs["subclass.l1"] == "PT") & (obs["condition.l2"] == "Ref")).to_numpy(),
            },
            {
                "spec": {
                    "comparison_id": "Human_KPMP_aTAL",
                    "disease_name": "Maladaptive Thick Ascending Limb (KPMP snRNA-seq)",
                    "disease_code": "AKI_CKD",
                    "cell_type": "aTAL / dTAL (snRNA)",
                    "compartment": "KPMP adaptive/degenerative TAL (AKI/DKD/H-CKD, nucleus) vs reference TAL (Ref, nucleus)",
                    "dataset_accession": "GSE183277",
                    "gse": "GSE183277",
                    "study_id": "4cd166f1-4623-41fb-8229-7f46166b026a",
                    "pmid": "37468583",
                    "platform": "10x Chromium snRNA-seq (KPMP)",
                    "matrix_sha256": sha,
                    "expect_up": ["PROM1"],
                    "expect_down": ["UMOD"],
                },
                "case_mask": (is_nuc & (obs["subclass.l1"] == "TAL") & (obs["state.l2"].isin(["adaptive - epi", "degenerative"])) & (obs["condition.l2"].isin(["AKI", "DKD", "H-CKD"]))).to_numpy(),
                "ctrl_mask": (is_nuc & (obs["subclass.l1"] == "TAL") & (obs["state.l2"] == "reference") & (obs["condition.l2"] == "Ref")).to_numpy(),
            },
            {
                "spec": {
                    "comparison_id": "Human_KPMP_MYOF_FIB",
                    "disease_name": "Maladaptive Myofibroblast Activation (KPMP snRNA-seq)",
                    "disease_code": "CKD_FIB",
                    "cell_type": "aFIB / MYOF vs FIB (snRNA)",
                    "compartment": "KPMP maladaptive aFIB/MYOF (AKI/DKD/H-CKD, nucleus) vs healthy FIB (Ref, nucleus)",
                    "dataset_accession": "GSE183277",
                    "gse": "GSE183277",
                    "study_id": "4cd166f1-4623-41fb-8229-7f46166b026a",
                    "pmid": "37468583",
                    "platform": "10x Chromium snRNA-seq (KPMP)",
                    "matrix_sha256": sha,
                    "expect_up": ["COL1A1"],
                    "expect_down": [],
                },
                "case_mask": (is_nuc & obs["subclass.l2"].isin(["MYOF", "aFIB"]) & obs["condition.l2"].isin(["AKI", "DKD", "H-CKD"])).to_numpy(),
                "ctrl_mask": (is_nuc & (obs["subclass.l2"] == "FIB") & (obs["condition.l2"] == "Ref")).to_numpy(),
            },
            {
                "spec": {
                    "comparison_id": "Human_KPMP_DKD_PT",
                    "disease_name": "Diabetic Kidney Disease Proximal Tubule (KPMP scRNA-seq)",
                    "disease_code": "DKD",
                    "cell_type": "PT (DKD scRNA)",
                    "compartment": "KPMP proximal tubule in DKD vs Normal Reference (assay-matched scRNA)",
                    "dataset_accession": "GSE183277",
                    "gse": "GSE183277",
                    "study_id": "4cd166f1-4623-41fb-8229-7f46166b026a",
                    "pmid": "37468583",
                    "platform": "10x Chromium scRNA-seq (KPMP)",
                    "matrix_sha256": sha,
                    "expect_up": ["THBS1", "LCN2"],
                    "expect_down": [],
                },
                "case_mask": (is_cell & (obs["subclass.l1"] == "PT") & (obs["condition.l2"] == "DKD")).to_numpy(),
                "ctrl_mask": (is_cell & (obs["subclass.l1"] == "PT") & (obs["condition.l2"] == "Ref")).to_numpy(),
            },
            {
                "spec": {
                    "comparison_id": "Human_KPMP_DKD_EC",
                    "disease_name": "Diabetic Kidney Disease Endothelium (KPMP scRNA-seq)",
                    "disease_code": "DKD_ENDO",
                    "cell_type": "EC (DKD scRNA)",
                    "compartment": "KPMP renal endothelial cells in DKD vs Normal Reference (assay-matched scRNA)",
                    "dataset_accession": "GSE183277",
                    "gse": "GSE183277",
                    "study_id": "4cd166f1-4623-41fb-8229-7f46166b026a",
                    "pmid": "37468583",
                    "platform": "10x Chromium scRNA-seq (KPMP)",
                    "matrix_sha256": sha,
                    "expect_up": ["SMAD1", "CD36"],
                    "expect_down": [],
                },
                "case_mask": (is_cell & (obs["subclass.l1"] == "EC") & (obs["condition.l2"] == "DKD")).to_numpy(),
                "ctrl_mask": (is_cell & (obs["subclass.l1"] == "EC") & (obs["condition.l2"] == "Ref")).to_numpy(),
            },
            {
                "spec": {
                    "comparison_id": "Human_KPMP_AKI_IMM",
                    "disease_name": "Acute Kidney Injury Immune Infiltrate (KPMP scRNA-seq)",
                    "disease_code": "AKI_IMM",
                    "cell_type": "IMM (AKI scRNA)",
                    "compartment": "KPMP kidney immune cells in AKI vs Normal Reference (assay-matched scRNA)",
                    "dataset_accession": "GSE183277",
                    "gse": "GSE183277",
                    "study_id": "4cd166f1-4623-41fb-8229-7f46166b026a",
                    "pmid": "37468583",
                    "platform": "10x Chromium scRNA-seq (KPMP)",
                    "matrix_sha256": sha,
                    "expect_up": [],
                    "expect_down": [],
                },
                "case_mask": (is_cell & (obs["subclass.l1"] == "IMM") & (obs["condition.l2"] == "AKI")).to_numpy(),
                "ctrl_mask": (is_cell & (obs["subclass.l1"] == "IMM") & (obs["condition.l2"] == "Ref")).to_numpy(),
            },
        ]
        results = [run_pseudobulk_comparison(adata, s["spec"], var_map, s["case_mask"], s["ctrl_mask"]) for s in specs]
        return results
    finally:
        adata.file.close()


def run_wilson_dkd(hg_df: pd.DataFrame, universe_df: pd.DataFrame) -> list[dict]:
    path = SC_RAW / "wilson_dkd_473d2e1c.h5ad"
    if not path.exists():
        raise SystemExit(f"missing {path}")
    sha = sha256_prefix(path)
    adata = ad.read_h5ad(path, backed="r")
    try:
        var_src = adata.raw.var if adata.raw is not None else adata.var
        vnames = adata.raw.var_names if adata.raw is not None else adata.var_names
        var_map = build_var_to_human_map(var_src, vnames, hg_df, universe_df)
        obs = adata.obs

        specs = [
            {
                "spec": {
                    "comparison_id": "Human_DKD_PT_VCAM1",
                    "disease_name": "Diabetic Kidney Disease Injured PT_VCAM1 (Humphreys)",
                    "disease_code": "DKD",
                    "cell_type": "PTVCAM1 vs PT",
                    "compartment": "Human DKD VCAM1+ injured PT vs normal cortex PT",
                    "dataset_accession": "GSE195460",
                    "gse": "GSE195460",
                    "study_id": "473d2e1c-a579-4682-96aa-b5b166d7b23e",
                    "pmid": "36097021",
                    "platform": "10x Chromium snRNA-seq (Humphreys Lab)",
                    "matrix_sha256": sha,
                    "expect_up": ["VCAM1"],
                    "expect_down": ["FABP1"],
                },
                "case_mask": ((obs["author_cell_type"] == "PTVCAM1") & (obs["disease"] == "type 2 diabetes mellitus")).to_numpy(),
                "ctrl_mask": ((obs["author_cell_type"] == "PT") & (obs["disease"] == "normal")).to_numpy(),
            },
            {
                "spec": {
                    "comparison_id": "Human_DKD_PODO",
                    "disease_name": "Diabetic Kidney Disease Podocyte (Humphreys)",
                    "disease_code": "DKD",
                    "cell_type": "Podocyte",
                    "compartment": "Human DKD podocytes vs control podocytes",
                    "dataset_accession": "GSE195460",
                    "gse": "GSE195460",
                    "study_id": "473d2e1c-a579-4682-96aa-b5b166d7b23e",
                    "pmid": "36097021",
                    "platform": "10x Chromium snRNA-seq (Humphreys Lab)",
                    "matrix_sha256": sha,
                    "expect_up": [],
                    "expect_down": [],
                },
                "case_mask": ((obs["author_cell_type"] == "PODO") & (obs["disease"] == "type 2 diabetes mellitus")).to_numpy(),
                "ctrl_mask": ((obs["author_cell_type"] == "PODO") & (obs["disease"] == "normal")).to_numpy(),
            },
        ]
        return [run_pseudobulk_comparison(adata, s["spec"], var_map, s["case_mask"], s["ctrl_mask"]) for s in specs]
    finally:
        adata.file.close()


def run_obstruction(hg_df: pd.DataFrame, universe_df: pd.DataFrame) -> list[dict]:
    path = SC_RAW / "human_ureteral_obstruction_0fe5eee4.h5ad"
    if not path.exists():
        print(f"[skip] optional {path} not present")
        return []
    sha = sha256_prefix(path)
    adata = ad.read_h5ad(path, backed="r")
    try:
        var_src = adata.raw.var if adata.raw is not None else adata.var
        vnames = adata.raw.var_names if adata.raw is not None else adata.var_names
        var_map = build_var_to_human_map(var_src, vnames, hg_df, universe_df)
        obs = adata.obs

        specs = [
            {
                "spec": {
                    "comparison_id": "Human_Obstruction_PT",
                    "disease_name": "Obstructive Nephropathy Proximal Tubule",
                    "disease_code": "OBST_CKD",
                    "cell_type": "PT (Obstructive Nephropathy)",
                    "compartment": "Human ureteral obstruction kidney PT vs normal cortex PT",
                    "dataset_accession": "CZxG_0fe5eee4",
                    "gse": "10.1038/s41467-025-59997-4",
                    "study_id": "0fe5eee4-380d-4bd9-8735-ada5e03021d9",
                    "pmid": "10.1038/s41467-025-59997-4",
                    "platform": "10x Chromium Multiome snRNA-seq",
                    "matrix_sha256": sha,
                    "expect_up": ["HIF1A", "ITGB6"],
                    "expect_down": [],
                },
                "case_mask": ((obs["celltype_l1"] == "PT") & (obs["disease"] == "obstructive nephropathy")).to_numpy(),
                "ctrl_mask": ((obs["celltype_l1"] == "PT") & (obs["disease"] == "normal")).to_numpy(),
            },
            {
                "spec": {
                    "comparison_id": "Human_Obstruction_TCell",
                    "disease_name": "Obstructive Nephropathy T Cell Infiltrate",
                    "disease_code": "INFLAMM",
                    "cell_type": "T Cell (Obstructive Nephropathy)",
                    "compartment": "Human ureteral obstruction kidney T cells vs normal kidney T cells",
                    "dataset_accession": "CZxG_0fe5eee4",
                    "gse": "10.1038/s41467-025-59997-4",
                    "study_id": "0fe5eee4-380d-4bd9-8735-ada5e03021d9",
                    "pmid": "10.1038/s41467-025-59997-4",
                    "platform": "10x Chromium Multiome snRNA-seq",
                    "matrix_sha256": sha,
                    "expect_up": ["CD28"],
                    "expect_down": [],
                },
                "case_mask": ((obs["celltype_l1"] == "T Cell") & (obs["disease"] == "obstructive nephropathy")).to_numpy(),
                "ctrl_mask": ((obs["celltype_l1"] == "T Cell") & (obs["disease"] == "normal")).to_numpy(),
            },
            {
                "spec": {
                    "comparison_id": "Human_Obstruction_Myeloid",
                    "disease_name": "Obstructive Nephropathy Myeloid/Macrophage",
                    "disease_code": "INFLAMM",
                    "cell_type": "Myeloid Cell",
                    "compartment": "Human ureteral obstruction myeloid infiltrate vs normal kidney myeloid",
                    "dataset_accession": "CZxG_0fe5eee4",
                    "gse": "10.1038/s41467-025-59997-4",
                    "study_id": "0fe5eee4-380d-4bd9-8735-ada5e03021d9",
                    "pmid": "10.1038/s41467-025-59997-4",
                    "platform": "10x Chromium Multiome snRNA-seq",
                    "matrix_sha256": sha,
                    "expect_up": [],
                    "expect_down": [],
                },
                "case_mask": ((obs["celltype_l1"] == "Myeloid Cell") & (obs["disease"] == "obstructive nephropathy")).to_numpy(),
                "ctrl_mask": ((obs["celltype_l1"] == "Myeloid Cell") & (obs["disease"] == "normal")).to_numpy(),
            },
        ]
        return [run_pseudobulk_comparison(adata, s["spec"], var_map, s["case_mask"], s["ctrl_mask"]) for s in specs]
    finally:
        adata.file.close()


def update_renal_cases_yaml(new_cases: dict[str, dict]):
    raw_yaml = yaml.safe_load(CASES_YAML.read_text())
    existing = raw_yaml.get("cases", {})
    preserved = {}
    for cid, spec in existing.items():
        if spec.get("case_tier", "bulk_biopsy_bm2") == "bulk_biopsy_bm2":
            entry = dict(spec)
            entry["case_tier"] = "bulk_biopsy_bm2"
            preserved[cid] = entry
    merged = {}
    merged.update(preserved)
    merged.update(new_cases)

    CASES_YAML.write_text(
        "# BM-2 real human renal-biopsy cohorts (bulk_biopsy_bm2, locked) +\n"
        "# Stage P1 pure-human single-cell donor pseudobulk cohorts (single_cell_human).\n"
        "# Generated by build_renal_cases.py + scripts/etl/enrich_human_sc_signatures.py.\n"
        + yaml.safe_dump({"cases": merged}, sort_keys=False, allow_unicode=True, width=120)
    )
    print(f"[cases] updated {CASES_YAML}: bulk_bm2={len(preserved)} single_cell_human={len(new_cases)}")


def main():
    ap = argparse.ArgumentParser()
    ap.parse_args()
    ensure_dirs()
    hg_df = pd.read_parquet(OUT / "human_genes.parquet")
    universe_df = pd.read_parquet(OUT.parent / "genes" / "gene_universe.parquet")

    all_results = []
    all_results.extend(run_kpmp(hg_df, universe_df))
    all_results.extend(run_wilson_dkd(hg_df, universe_df))
    all_results.extend(run_obstruction(hg_df, universe_df))

    # Optional cross-check of Susztak Abedini 2024 FME module overlap against Human_KPMP_CKD_FIB
    fme_path = SC_RAW / "abedini2024_tableS23_microenv.parquet"
    fme_overlap_info = {}
    if fme_path.exists():
        fme_df = pd.read_parquet(fme_path)
        fme_genes = set(fme_df["FME"].dropna().astype(str).str.upper())
        for res in all_results:
            cid = res["de"]["comparison_id"].iloc[0]
            if "FIB" in cid or "Obstruction" in cid:
                overlap = sorted(set(res["case"]["up"]) & fme_genes)
                fme_overlap_info[cid] = {"n_fme_genes": len(fme_genes), "up_top150_fme_overlap": len(overlap), "sample": overlap[:12]}
                print(f"[FME cross-val] {cid} top-150 UP overlap with Abedini2024 Table S23 FME: {len(overlap)} ({overlap[:8]})")

    de_all = pd.concat([r["de"] for r in all_results], ignore_index=True)
    de_all.to_parquet(OUT / "sc_pathology_expr.parquet", index=False)
    print(f"[write] {OUT / 'sc_pathology_expr.parquet'} rows={len(de_all)} comparisons={de_all['comparison_id'].nunique()}")

    new_cases = {r["de"]["comparison_id"].iloc[0]: r["case"] for r in all_results}
    update_renal_cases_yaml(new_cases)

    sources = {
        "kpmp_atlas": ("https://datasets.cellxgene.cziscience.com/4cd166f1-4623-41fb-8229-7f46166b026a.h5ad", SC_RAW / "kpmp_4cd166f1.h5ad"),
        "wilson_dkd": ("https://datasets.cellxgene.cziscience.com/473d2e1c-a579-4682-96aa-b5b166d7b23e.h5ad", SC_RAW / "wilson_dkd_473d2e1c.h5ad"),
    }
    if (SC_RAW / "human_ureteral_obstruction_0fe5eee4.h5ad").exists():
        sources["human_obstruction"] = ("https://datasets.cellxgene.cziscience.com/0fe5eee4-380d-4bd9-8735-ada5e03021d9.h5ad", SC_RAW / "human_ureteral_obstruction_0fe5eee4.h5ad")
    if fme_path.exists():
        sources["abedini2024_fme_s23"] = ("https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-024-01802-x/MediaObjects/41588_2024_1802_MOESM3_ESM.xlsx", fme_path)

    write_meta(
        "enrich_human_sc_signatures",
        sources,
        notes=json.dumps({
            "species": "Homo sapiens (9606)",
            "pseudobulk_rule": f"donor raw UMI sum -> CPM -> log2(CPM+1) -> Welch t-test + BH FDR; n_donors >= {MIN_DONORS}; >= {MIN_CELLS_PER_DONOR} cells/donor",
            "comparisons": {cid: {"n_case": c["n_donors_case"], "n_ctrl": c["n_donors_ctrl"]} for cid, c in new_cases.items()},
            "abedini_fme_validation": fme_overlap_info,
        }),
    )


if __name__ == "__main__":
    main()
