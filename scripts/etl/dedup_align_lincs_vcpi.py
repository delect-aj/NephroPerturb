#!/usr/bin/env python
"""1-to-1 kidney-prioritized LINCS 2020 deduplication and cross-DB alignment with VCPI ReFRAME THP-1.

Outputs under /public/home/dongb/agent/data/aligned_perturbation_db/:
  - lincs2020_dedup_1to1_zscore.npy          (19011 x 12328 float32, original winning cell line MODZ)
  - lincs2020_dedup_1to1_index.parquet       (1:1 row-aligned metadata)
  - unified_compounds_master.parquet         (1-compound-1-record master catalog across LINCS + VCPI)
  - cross_platform_overlap_validation.parquet (real LINCS vs VCPI cross-platform concordance)
  - tau_null_lincs2020_dedup.npz             (independent 600-bg quantile table for LINCS dedup)
  - tau_null_vcpi_reframe_thp1.npz           (independent 600-bg quantile table for VCPI)
  - genes.parquet
  - alignment_summary.json
  - SHA256SUMS.txt
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

LINCS_DIR = Path("/public/home/dongb/agent/data/cleaned_lincs2020")
VCPI_DIR = Path("/public/home/dongb/agent/data/cleaned_vcpi_reframe_thp1")
OUT_DIR = Path("/public/home/dongb/agent/data/aligned_perturbation_db")
LINCS_COMP_BETA = Path("/public/home/dongb/agent/data/lincs2020/compoundinfo_beta.txt")
LINCS2020_STORE = Path("/public/home/dongb/agent/renalkb/store/matrices/releases/lincs2020_human")
SCRIPTS_DIR = Path("/public/home/dongb/agent/renalkb/scripts")

CELL_PRIORITY = [
    ("HA1E", "renal_epi"),
    ("HEK293", "renal_epi"),
    ("NKDBA", "renal_epi"),
    ("HEK293T", "renal_epi"),
    ("HUVEC", "renal_endo"),
    ("THP1", "renal_immune"),
    ("U937", "renal_immune"),
    ("JURKAT", "renal_immune"),
    ("HL60", "renal_immune"),
]
PRIORITY_RANK = {cell: (idx, tier) for idx, (cell, tier) in enumerate(CELL_PRIORITY)}
GAMMA = 0.5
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


def modz_collapse(vecs: np.ndarray, lm_idx: np.ndarray, gamma: float = GAMMA) -> np.ndarray:
    """Collapse m signatures of one (compound, cell) via Landmark MODZ weighting."""
    m = vecs.shape[0]
    if m == 1:
        return np.ascontiguousarray(vecs[0], dtype=np.float32)
    z_lm = vecs[:, lm_idx].astype(np.float64)
    s = np.clip(np.abs(z_lm).mean(axis=1), 0.1, 5.0)
    if m >= 3:
        S = z_lm.sum(axis=0, keepdims=True)
        centroids = (S - z_lm) / float(m - 1)
        a = z_lm - z_lm.mean(axis=1, keepdims=True)
        b = centroids - centroids.mean(axis=1, keepdims=True)
        num = (a * b).sum(axis=1)
        den = np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1)
        c = np.where(den > 0, num / np.maximum(den, 1e-12), 0.05)
        c_use = np.maximum(0.05, c)
    else:
        c_use = np.ones(m, dtype=np.float64)
    w = c_use * (s ** gamma)
    w_sum = float(w.sum())
    if w_sum <= 0:
        return vecs.mean(axis=0, dtype=np.float32)
    out = (vecs.astype(np.float64) * w[:, None]).sum(axis=0) / w_sum
    return np.ascontiguousarray(out, dtype=np.float32)


def compute_tau_null(mat: np.ndarray, bg: list[dict], out_path: Path) -> None:
    """Compute independent 600-background xsum and zhang 101-point quantile tables."""
    n_rows, n_genes = mat.shape
    ranks = np.empty((n_rows, n_genes), dtype=np.int16)
    absranks = np.empty((n_rows, n_genes), dtype=np.int16)
    positions = np.arange(n_genes, dtype=np.int16)[None, :]
    for start in range(0, n_rows, 1000):
        blk = np.asarray(mat[start:start + 1000], dtype=np.float32)
        ord_z = np.argsort(-blk, axis=1)
        np.put_along_axis(ranks[start:start + 1000], ord_z, positions, axis=1)
        ord_a = np.argsort(-np.abs(blk), axis=1)
        np.put_along_axis(absranks[start:start + 1000], ord_a, positions, axis=1)

    ext_mask = (ranks < 500) | (ranks >= n_genes - 500)
    mat_ext = np.where(ext_mask, mat, 0.0).astype(np.float32)
    z_signed_mag = np.sign(mat) * (n_genes - absranks.astype(np.float32)) / float(n_genes)

    xsum_scores = np.zeros((n_rows, len(bg)), dtype=np.float32)
    zhang_scores = np.zeros((n_rows, len(bg)), dtype=np.float32)
    for j, sig in enumerate(bg):
        up = np.asarray(sig["up"], dtype=np.int64)
        dn = np.asarray(sig["down"], dtype=np.int64)
        denom = float(len(up) + len(dn)) or 1.0
        # Reversal-positive convention matching backend scoring.py
        xsum_scores[:, j] = -(mat_ext[:, up].sum(axis=1) - mat_ext[:, dn].sum(axis=1)) / denom
        zhang_scores[:, j] = -(z_signed_mag[:, up].sum(axis=1) - z_signed_mag[:, dn].sum(axis=1)) / denom

    qs = np.linspace(0.0, 1.0, 101)
    tmp = out_path.with_suffix(".tmp.npz")
    np.savez_compressed(
        tmp,
        xsum_quantiles=np.quantile(xsum_scores, qs, axis=1).T.astype(np.float32),
        zhang_quantiles=np.quantile(zhang_scores, qs, axis=1).T.astype(np.float32),
        seed=np.array([20261119], dtype=np.int64),
        n_bg=np.array([len(bg)], dtype=np.int64),
    )
    tmp.replace(out_path)


def load_sample_background():
    sys.path.insert(0, str(SCRIPTS_DIR))
    try:
        spec = importlib.util.spec_from_file_location("precompute_tau", SCRIPTS_DIR / "06_precompute_tau_bg.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod.sample_background(LINCS2020_STORE, seed=20261119, m=600)
    finally:
        if sys.path and sys.path[0] == str(SCRIPTS_DIR):
            sys.path.pop(0)


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    genes = pd.read_parquet(LINCS_DIR / "genes.parquet")
    n_genes = len(genes)
    lm_idx = np.flatnonzero(genes["is_landmark"].to_numpy() == 1)

    lincs_sigs = pd.read_parquet(LINCS_DIR / "lincs2020_cp_24h_clean_sigs.parquet")
    lincs_comps = pd.read_parquet(LINCS_DIR / "lincs2020_cp_24h_clean_compounds.parquet")
    lincs_mat = np.load(LINCS_DIR / "lincs2020_cp_24h_clean_zscore.npy", mmap_mode="r")

    pid_meta = lincs_comps.set_index("pert_id")[["target", "moa"]].to_dict("index")

    # ---------------- 1. LINCS 2020 1-to-1 Kidney-Prioritized Dedup ----------------
    print("[1/3] Deduplicating LINCS 2020 by parent_inchi_key (kidney-prioritized single cell)...", flush=True)
    # Pre-aggregate (parent_inchi_key, cell_iname) stats quickly
    lincs_sigs["tas_fill"] = lincs_sigs["tas"].fillna(0.0)
    cell_groups = {}
    for (pik, cell), grp in lincs_sigs.groupby(["parent_inchi_key", "cell_iname"], sort=False):
        cell_groups.setdefault(pik, []).append((
            cell,
            len(grp),
            float(grp["tas_fill"].mean()),
            grp["matrix_row_idx"].to_numpy(dtype=np.int64),
            grp,
        ))

    piks_sorted = sorted(cell_groups.keys())
    n_lincs_dedup = len(piks_sorted)
    lincs_out_path = OUT_DIR / "lincs2020_dedup_1to1_zscore.npy"
    tmp_lincs_out = OUT_DIR / "lincs2020_dedup_1to1_zscore.tmp.npy"
    mm_lincs = np.lib.format.open_memmap(tmp_lincs_out, mode="w+", dtype=np.float32, shape=(n_lincs_dedup, n_genes))

    lincs_rows = []
    thp1_row_by_pik: dict[str, np.ndarray] = {}

    # Also build THP-1 clean profile map for exact same-cell cross-platform validation
    for pik, c_list in cell_groups.items():
        for cell, _, _, ridxs, _ in c_list:
            if cell == "THP1":
                thp1_row_by_pik[pik] = modz_collapse(np.asarray(lincs_mat[ridxs], dtype=np.float32), lm_idx)

    for out_i, pik in enumerate(piks_sorted):
        c_list = cell_groups[pik]

        def sort_key(item):
            cell, cnt, mean_tas, _, _ = item
            if cell in PRIORITY_RANK:
                pr, _ = PRIORITY_RANK[cell]
                return (0, pr, -cnt, -mean_tas, cell)
            return (1, 999, -cnt, -mean_tas, cell)

        c_list_sorted = sorted(c_list, key=sort_key)
        win_cell, win_cnt, win_tas, win_ridxs, win_grp = c_list_sorted[0]
        context_tier = PRIORITY_RANK[win_cell][1] if win_cell in PRIORITY_RANK else "other_cell"

        vecs = np.asarray(lincs_mat[win_ridxs], dtype=np.float32)
        consensus = modz_collapse(vecs, lm_idx)
        assert np.isfinite(consensus).all(), f"Non-finite in {pik}"
        mm_lincs[out_i] = consensus

        all_pids = sorted(set(p for _, _, _, _, g in c_list for p in g["pert_id"].tolist()))
        total_sigs = int(sum(cnt for _, cnt, _, _, _ in c_list))
        # Canonical pert_id: most frequent in winning cell (tie-break lexicographically)
        canon_pid = win_grp["pert_id"].value_counts().index[0]
        first_row = win_grp[win_grp["pert_id"] == canon_pid].iloc[0]
        p_ann = pid_meta.get(canon_pid, {})
        doses = sorted(set(float(d) for d in win_grp["dose_uM"].tolist()))

        lincs_rows.append({
            "matrix_row_idx": out_i,
            "parent_inchi_key": pik,
            "inchikey14": first_row["inchikey14"],
            "canonical_pert_id": canon_pid,
            "all_pert_ids_json": json.dumps(all_pids),
            "pert_iname": first_row["pert_iname"],
            "canonical_smiles": first_row["canonical_smiles"],
            "parent_smiles": first_row["parent_smiles"],
            "target": p_ann.get("target"),
            "moa": p_ann.get("moa"),
            "source_cell_iname": win_cell,
            "context_tier": context_tier,
            "n_cell_sigs": int(win_cnt),
            "total_lincs_sigs": total_sigs,
            "n_total_cells": len(c_list),
            "median_dose_uM": float(win_grp["dose_uM"].median()),
            "doses_uM_json": json.dumps(doses),
            "tas_mean": float(win_tas),
            "matched_ctl_sig_id": str(first_row["matched_ctl_sig_id"]),
        })
        if (out_i + 1) % 5000 == 0 or (out_i + 1) == n_lincs_dedup:
            print(f"  LINCS dedup {out_i + 1:,}/{n_lincs_dedup:,} ({time.time() - t0:.1f}s)", flush=True)

    mm_lincs.flush()
    del mm_lincs
    tmp_lincs_out.replace(lincs_out_path)
    lincs_idx_df = pd.DataFrame(lincs_rows)
    lincs_idx_path = OUT_DIR / "lincs2020_dedup_1to1_index.parquet"
    atomic_write_parquet(lincs_idx_df, lincs_idx_path)
    print(f"[LINCS dedup] {len(lincs_sigs):,} sigs -> {len(lincs_idx_df):,} unique compounds: {lincs_idx_df['context_tier'].value_counts().to_dict()}", flush=True)

    # ---------------- 2. Cross-DB Alignment (LINCS vs VCPI ReFRAME THP-1) ----------------
    print("[2/3] Aligning LINCS 2020 dedup with VCPI ReFRAME THP-1...", flush=True)
    vcpi_comps = pd.read_parquet(VCPI_DIR / "vcpi_reframe_thp1_clean_compounds.parquet")
    vcpi_mat = np.load(VCPI_DIR / "vcpi_reframe_thp1_clean_zscore.npy", mmap_mode="r")

    # Deduplicate VCPI internally by parent_inchi_key when resolved (keep highest n_wells, mean_umi)
    vcpi_sorted = vcpi_comps.sort_values(["n_wells", "mean_umi", "matrix_row_idx"], ascending=[False, False, True])
    seen_vcpi_pik = set()
    vcpi_kept_rows = []
    vcpi_internal_dups = 0
    for r in vcpi_sorted.itertuples(index=False):
        pik = r.parent_inchi_key
        if pd.notna(pik) and str(pik):
            if pik in seen_vcpi_pik:
                vcpi_internal_dups += 1
                continue
            seen_vcpi_pik.add(pik)
        vcpi_kept_rows.append(r)
    vcpi_dedup = pd.DataFrame(vcpi_kept_rows).sort_values("matrix_row_idx").reset_index(drop=True)

    pik_to_lincs_row = dict(zip(lincs_idx_df["parent_inchi_key"], lincs_idx_df["matrix_row_idx"]))
    # Normalized name/alias -> lincs matrix_row_idx
    name_to_lincs_row: dict[str, int] = {}
    for lr in lincs_idx_df.itertuples(index=False):
        k = norm_name(lr.pert_iname)
        if len(k) >= 3:
            name_to_lincs_row.setdefault(k, int(lr.matrix_row_idx))
    if LINCS_COMP_BETA.exists():
        cb = pd.read_csv(LINCS_COMP_BETA, sep="\t", dtype=str, usecols=["pert_id", "cmap_name", "compound_aliases"], low_memory=False)
        pid_to_pik = dict(zip(lincs_comps["pert_id"], lincs_comps["parent_inchi_key"]))
        for cr in cb.itertuples(index=False):
            pik = pid_to_pik.get(str(cr.pert_id))
            if not pik or pik not in pik_to_lincs_row:
                continue
            lrow = int(pik_to_lincs_row[pik])
            for fld in (cr.cmap_name,):
                k = norm_name(fld)
                if len(k) >= 3:
                    name_to_lincs_row.setdefault(k, lrow)
            if pd.notna(cr.compound_aliases):
                for al in str(cr.compound_aliases).split("|"):
                    k = norm_name(al)
                    if len(k) >= 3:
                        name_to_lincs_row.setdefault(k, lrow)

    lincs_matched_to_vcpi: dict[int, tuple[object, str]] = {}
    vcpi_only_list = []
    for vr in vcpi_dedup.itertuples(index=False):
        hit_lrow = None
        m_method = None
        if pd.notna(vr.parent_inchi_key) and vr.parent_inchi_key in pik_to_lincs_row:
            hit_lrow = int(pik_to_lincs_row[vr.parent_inchi_key])
            m_method = "parent_inchi_key"
        else:
            toks = [t.strip() for t in str(vr.compound).split(";") if t.strip()] + [str(vr.compound_clean)]
            for t in toks:
                k = norm_name(t)
                if len(k) >= 3 and k in name_to_lincs_row:
                    hit_lrow = int(name_to_lincs_row[k])
                    m_method = "normalized_name_alias"
                    break
        if hit_lrow is not None and hit_lrow not in lincs_matched_to_vcpi:
            lincs_matched_to_vcpi[hit_lrow] = (vr, m_method)
        elif hit_lrow is None:
            vcpi_only_list.append(vr)

    lincs_dedup_mat = np.load(lincs_out_path, mmap_mode="r")
    master_rows = []
    val_rows = []

    for lr in lincs_idx_df.itertuples(index=False):
        lrow = int(lr.matrix_row_idx)
        overlap = lincs_matched_to_vcpi.get(lrow)
        if overlap is None:
            master_rows.append({
                "unified_id": f"UNIF_L20_{lr.parent_inchi_key}",
                "primary_source": "LINCS_2020",
                "overlap_status": "lincs_only",
                "lincs_row_idx": lrow,
                "vcpi_row_idx": -1,
                "source_cell_iname": lr.source_cell_iname,
                "context_tier": lr.context_tier,
                "parent_inchi_key": lr.parent_inchi_key,
                "inchikey14": lr.inchikey14,
                "canonical_smiles": lr.canonical_smiles,
                "pert_iname": lr.pert_iname,
                "canonical_pert_id": lr.canonical_pert_id,
                "vcpi_compound_id": None,
                "match_method": None,
                "target": lr.target,
                "moa": lr.moa,
            })
        else:
            vr, m_method = overlap
            vrow = int(vr.matrix_row_idx)
            # Kidney epithelial/endothelial wins over THP-1; for immune/cancer cell lines, full-transcriptome THP-1 DRUG-seq wins
            if lr.context_tier in ("renal_epi", "renal_endo"):
                prim_src = "LINCS_2020"
                prim_cell = lr.source_cell_iname
                prim_tier = lr.context_tier
            else:
                prim_src = "VCPI_REFRAME_THP1"
                prim_cell = "THP-1"
                prim_tier = "renal_immune_vcpi"
            master_rows.append({
                "unified_id": f"UNIF_BOTH_{lr.parent_inchi_key}",
                "primary_source": prim_src,
                "overlap_status": "both",
                "lincs_row_idx": lrow,
                "vcpi_row_idx": vrow,
                "source_cell_iname": prim_cell,
                "context_tier": prim_tier,
                "parent_inchi_key": lr.parent_inchi_key,
                "inchikey14": lr.inchikey14,
                "canonical_smiles": lr.canonical_smiles,
                "pert_iname": lr.pert_iname,
                "canonical_pert_id": lr.canonical_pert_id,
                "vcpi_compound_id": vr.vcpi_compound_id,
                "match_method": m_method,
                "target": lr.target or vr.target,
                "moa": lr.moa or vr.moa,
            })

            lv = np.asarray(lincs_dedup_mat[lrow], dtype=np.float32)
            vv = np.asarray(vcpi_mat[vrow], dtype=np.float32)
            ord_l = np.argsort(-lv)
            ext_idx = np.concatenate([ord_l[:250], ord_l[-250:]])
            nz_v = vv[ext_idx] != 0
            dir_conc = float((np.sign(lv[ext_idx][nz_v]) == np.sign(vv[ext_idx][nz_v])).mean()) if nz_v.any() else np.nan
            sp_r = float(spearmanr(lv, vv).statistic)
            thp1_vec = thp1_row_by_pik.get(lr.parent_inchi_key)
            thp1_conc = np.nan
            thp1_sp = np.nan
            if thp1_vec is not None:
                o_t = np.argsort(-thp1_vec)
                e_t = np.concatenate([o_t[:250], o_t[-250:]])
                nz_t = vv[e_t] != 0
                if nz_t.any():
                    thp1_conc = float((np.sign(thp1_vec[e_t][nz_t]) == np.sign(vv[e_t][nz_t])).mean())
                thp1_sp = float(spearmanr(thp1_vec, vv).statistic)

            val_rows.append({
                "parent_inchi_key": lr.parent_inchi_key,
                "pert_id": lr.canonical_pert_id,
                "pert_iname": lr.pert_iname,
                "vcpi_compound_id": vr.vcpi_compound_id,
                "lincs_cell": lr.source_cell_iname,
                "lincs_tier": lr.context_tier,
                "match_method": m_method,
                "top250_dir_concordance": round(dir_conc, 4) if not np.isnan(dir_conc) else None,
                "all_gene_spearman_r": round(sp_r, 4) if not np.isnan(sp_r) else None,
                "is_both_thp1": bool(thp1_vec is not None),
                "thp1_matched_dir_concordance": round(thp1_conc, 4) if not np.isnan(thp1_conc) else None,
                "thp1_matched_spearman_r": round(thp1_sp, 4) if not np.isnan(thp1_sp) else None,
            })

    for vr in vcpi_only_list:
        uid = f"UNIF_VCPI_{vr.parent_inchi_key}" if pd.notna(vr.parent_inchi_key) else f"UNIF_{vr.vcpi_compound_id}"
        master_rows.append({
            "unified_id": uid,
            "primary_source": "VCPI_REFRAME_THP1",
            "overlap_status": "vcpi_only",
            "lincs_row_idx": -1,
            "vcpi_row_idx": int(vr.matrix_row_idx),
            "source_cell_iname": "THP-1",
            "context_tier": "renal_immune_vcpi",
            "parent_inchi_key": vr.parent_inchi_key,
            "inchikey14": vr.inchikey14,
            "canonical_smiles": vr.canonical_smiles,
            "pert_iname": vr.compound,
            "canonical_pert_id": None,
            "vcpi_compound_id": vr.vcpi_compound_id,
            "match_method": None,
            "target": vr.target,
            "moa": vr.moa,
        })

    master_df = pd.DataFrame(master_rows)
    val_df = pd.DataFrame(val_rows)
    master_path = OUT_DIR / "unified_compounds_master.parquet"
    val_path = OUT_DIR / "cross_platform_overlap_validation.parquet"
    genes_out = OUT_DIR / "genes.parquet"
    atomic_write_parquet(master_df, master_path)
    atomic_write_parquet(val_df, val_path)
    atomic_write_parquet(genes, genes_out)

    # ---------------- 3. Independent 600-bg Tau Null Tables ----------------
    print("[3/3] Computing independent 600-background tau null tables...", flush=True)
    bg = load_sample_background()
    tau_lincs_path = OUT_DIR / "tau_null_lincs2020_dedup.npz"
    tau_vcpi_path = OUT_DIR / "tau_null_vcpi_reframe_thp1.npz"
    compute_tau_null(np.asarray(lincs_dedup_mat, dtype=np.float32), bg, tau_lincs_path)
    compute_tau_null(np.asarray(vcpi_mat, dtype=np.float32), bg, tau_vcpi_path)

    thp1_val = val_df[val_df["is_both_thp1"]]
    summary = {
        "lincs2020_dedup": {
            "input_clean_sigs": int(len(lincs_sigs)),
            "unique_compounds_parent_inchikey": int(len(lincs_idx_df)),
            "context_tier_counts": {str(k): int(v) for k, v in lincs_idx_df["context_tier"].value_counts().items()},
            "cell_counts_top10": {str(k): int(v) for k, v in lincs_idx_df["source_cell_iname"].value_counts().head(10).items()},
        },
        "vcpi_reframe_thp1": {
            "input_clean_compounds": int(len(vcpi_comps)),
            "internal_parent_inchikey_dups_merged": int(vcpi_internal_dups),
            "dedup_compounds": int(len(vcpi_dedup)),
        },
        "unified_master": {
            "total_unique_compounds": int(len(master_df)),
            "overlap_status_counts": {str(k): int(v) for k, v in master_df["overlap_status"].value_counts().items()},
            "primary_source_counts": {str(k): int(v) for k, v in master_df["primary_source"].value_counts().items()},
            "context_tier_counts": {str(k): int(v) for k, v in master_df["context_tier"].value_counts().items()},
        },
        "cross_platform_validation": {
            "n_overlap_pairs": int(len(val_df)),
            "mean_top250_dir_concordance": round(float(val_df["top250_dir_concordance"].mean()), 4) if len(val_df) else None,
            "mean_all_gene_spearman_r": round(float(val_df["all_gene_spearman_r"].mean()), 4) if len(val_df) else None,
            "n_both_thp1_pairs": int(len(thp1_val)),
            "thp1_mean_dir_concordance": round(float(thp1_val["thp1_matched_dir_concordance"].mean()), 4) if len(thp1_val) else None,
            "thp1_mean_spearman_r": round(float(thp1_val["thp1_matched_spearman_r"].mean()), 4) if len(thp1_val) else None,
        },
        "elapsed_sec": round(time.time() - t0, 2),
    }
    summary_path = OUT_DIR / "alignment_summary.json"
    atomic_write_json(summary, summary_path)

    sha_path = OUT_DIR / "SHA256SUMS.txt"
    sha_lines = [
        f"{sha256_file(p)}  {p.name}"
        for p in (lincs_out_path, lincs_idx_path, master_path, val_path, tau_lincs_path, tau_vcpi_path, genes_out, summary_path)
    ]
    sha_tmp = sha_path.with_suffix(".txt.tmp")
    sha_tmp.write_text("\n".join(sha_lines) + "\n")
    sha_tmp.replace(sha_path)
    print(f"[done] {json.dumps(summary, ensure_ascii=False)}", flush=True)


if __name__ == "__main__":
    main()
