#!/usr/bin/env python
"""Clean and standardize LINCS 2020 Beta small-molecule (trt_cp) signatures.

Applies strict filtering rules without modifying raw data or production stores:
  1. qc_pass == 1
  2. 24-hour treatment duration (pert_itime in {'24 h', '24h'} and pert_time == 24.0)
  3. Valid positive uM dose (pert_dose > 0, pert_dose_unit == 'uM', valid pert_idose)
  4. Valid RDKit-parseable SMILES (> 0 heavy atoms) with parent fragment standardization
  5. Matched same-plate, same-cell, 24h qc_pass==1 DMSO vehicle control (ctl_vehicle)

Outputs (atomic writes under /public/home/dongb/agent/data/cleaned_lincs2020/):
  - lincs2020_cp_24h_clean_zscore.npy
  - lincs2020_cp_24h_clean_sigs.parquet
  - lincs2020_cp_24h_clean_compounds.parquet
  - genes.parquet
  - cleaning_summary.json
  - SHA256SUMS.txt
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import yaml
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

DATA_DIR = Path("/public/home/dongb/agent/data/lincs2020")
OUT_DIR = Path("/public/home/dongb/agent/data/cleaned_lincs2020")
RENALKB_DIR = Path("/public/home/dongb/agent/renalkb")
GENE_UNIVERSE_PATH = RENALKB_DIR / "store" / "genes" / "gene_universe.parquet"
SETTINGS_PATH = RENALKB_DIR / "config" / "settings.yaml"

SIG_PATH = DATA_DIR / "siginfo_beta.txt"
COMP_PATH = DATA_DIR / "compoundinfo_beta.txt"
GCTX_PATH = DATA_DIR / "level5_beta_trt_cp_n720216x12328.gctx"

QC_TRUE = {"1", "1.0", "True", "true"}
INVALID_STR = {"", "-666", "nan", "None", "none", "NULL", "null", "-666 -666", "restricted"}
BLOCK_SIZE = 4096


def decode_arr(arr) -> np.ndarray:
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in arr])


def read_gctx_block(ds, sig_cols: np.ndarray, gene_order: np.ndarray, sig_first: bool) -> np.ndarray:
    contiguous = len(sig_cols) > 1 and (np.diff(sig_cols) == 1).all()
    if sig_first:
        block = ds[sig_cols[0]:sig_cols[-1] + 1, :] if contiguous else ds[sig_cols, :]
        return np.ascontiguousarray(block[:, gene_order], dtype=np.float32)
    block = ds[:, sig_cols[0]:sig_cols[-1] + 1] if contiguous else ds[:, sig_cols]
    return np.ascontiguousarray(block[gene_order, :].T, dtype=np.float32)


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


def standardize_compounds(comp_df: pd.DataFrame) -> pd.DataFrame:
    """Aggregate compoundinfo_beta by pert_id and validate SMILES via RDKit."""
    chooser = rdMolStandardize.LargestFragmentChooser()

    def first_valid(series):
        for v in series:
            if pd.isna(v):
                continue
            s = str(v).strip()
            if s and s not in INVALID_STR:
                return s
        return None

    records = []
    for pid, grp in comp_df.groupby(comp_df["pert_id"].astype(str), sort=False):
        raw_smi = first_valid(grp["canonical_smiles"])
        if raw_smi is None:
            continue
        mol = Chem.MolFromSmiles(raw_smi)
        if mol is None or mol.GetNumHeavyAtoms() <= 0:
            continue
        try:
            can_smi = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
            ik = Chem.MolToInchiKey(mol)
            pmol = chooser.choose(mol)
            if pmol is None or pmol.GetNumHeavyAtoms() <= 0:
                pmol = mol
            p_smi = Chem.MolToSmiles(pmol, canonical=True, isomericSmiles=False)
            p_ik = Chem.MolToInchiKey(pmol)
        except Exception:
            continue
        if not ik or not p_ik:
            continue
        records.append({
            "pert_id": pid,
            "pert_iname": first_valid(grp["cmap_name"]) or pid,
            "target": first_valid(grp["target"]),
            "moa": first_valid(grp["moa"]),
            "raw_smiles": raw_smi,
            "canonical_smiles": can_smi,
            "inchi_key": ik,
            "parent_smiles": p_smi,
            "parent_inchi_key": p_ik,
            "inchikey14": p_ik[:14],
        })
    return pd.DataFrame(records)


def build_control_lookup(sig_df: pd.DataFrame) -> dict[tuple[str, str], list[tuple[str, float, float, str]]]:
    """Map (det_plate, cell_iname) -> sorted list of (ctl_sig_id, nsample, cc_q75, det_plate)."""
    is_ctl = sig_df["pert_type"].astype(str) == "ctl_vehicle"
    is_qc = sig_df["qc_pass"].astype(str).isin(QC_TRUE)
    is_24h = (
        sig_df["pert_itime"].astype(str).str.strip().isin(["24 h", "24h"])
        & (pd.to_numeric(sig_df["pert_time"], errors="coerce") == 24.0)
    )
    ctls = sig_df[is_ctl & is_qc & is_24h]

    lookup: dict[tuple[str, str], list[tuple[str, float, float, str]]] = defaultdict(list)
    ns_vals = pd.to_numeric(ctls["nsample"], errors="coerce").fillna(0.0).to_numpy(dtype=np.float64)
    cc_vals = pd.to_numeric(ctls["cc_q75"], errors="coerce").fillna(-1.0).to_numpy(dtype=np.float64)

    for sid, plates_str, cell, ns, cc in zip(
        ctls["sig_id"].astype(str),
        ctls["det_plates"].fillna("").astype(str),
        ctls["cell_iname"].fillna("").astype(str),
        ns_vals,
        cc_vals,
    ):
        for pl in plates_str.split("|"):
            pl = pl.strip()
            if pl:
                lookup[(pl, cell)].append((sid, float(ns), float(cc), pl))

    for key in lookup:
        lookup[key].sort(key=lambda x: (-x[1], -x[2], x[0]))
    return lookup


def match_controls(
    df: pd.DataFrame,
    ctl_lookup: dict[tuple[str, str], list[tuple[str, float, float, str]]],
) -> pd.DataFrame:
    primary_id = []
    primary_plate = []
    n_matched = []
    all_ids = []
    keep_mask = np.zeros(len(df), dtype=bool)

    for i, (plates_str, cell) in enumerate(zip(df["det_plates"].fillna("").astype(str), df["cell_iname"].fillna("").astype(str))):
        candidates = []
        for pl in plates_str.split("|"):
            pl = pl.strip()
            if pl and (pl, cell) in ctl_lookup:
                candidates.extend(ctl_lookup[(pl, cell)])
        if not candidates:
            continue
        candidates.sort(key=lambda x: (-x[1], -x[2], x[0]))
        seen = set()
        uniq = []
        for sid, ns, cc, pl in candidates:
            if sid not in seen:
                seen.add(sid)
                uniq.append((sid, pl))
        keep_mask[i] = True
        primary_id.append(uniq[0][0])
        primary_plate.append(uniq[0][1])
        n_matched.append(len(uniq))
        all_ids.append("|".join(sid for sid, _ in uniq))

    out = df[keep_mask].copy().reset_index(drop=True)
    out["matched_ctl_sig_id"] = primary_id
    out["matched_ctl_plate"] = primary_plate
    out["n_matched_ctl_sigs"] = np.asarray(n_matched, dtype=np.int32)
    out["matched_ctl_sig_ids"] = all_ids
    return out


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    with open(SETTINGS_PATH) as fh:
        cfg = yaml.safe_load(fh)
    ctx = dict(cfg["lincs2020"]["contexts"])
    excl = set(ctx.pop("renal_epi_exclude", []) or [])
    renal_epi_cells = {c for c in ctx["renal_epi"] if c not in excl}
    renal_endo_cells = set(ctx["endothelial"])
    renal_immune_cells = set(ctx["immune"])

    universe = pd.read_parquet(GENE_UNIVERSE_PATH)
    wanted_entrez = universe["entrez_id"].astype(str).to_numpy()
    n_genes = len(wanted_entrez)

    with h5py.File(GCTX_PATH, "r") as fh:
        gctx_cols = decode_arr(fh["/0/META/COL/id"][:])
        gctx_rows = decode_arr(fh["/0/META/ROW/id"][:])
        ds_shape = fh["/0/DATA/0/matrix"].shape
    col_map = {sid: i for i, sid in enumerate(gctx_cols)}
    row_lookup = {gid: i for i, gid in enumerate(gctx_rows)}
    missing_genes = [g for g in wanted_entrez if g not in row_lookup]
    if missing_genes:
        raise SystemExit(f"Missing {len(missing_genes)} gene_universe Entrez IDs in GCTX")
    gene_order = np.array([row_lookup[g] for g in wanted_entrez], dtype=np.int64)
    sig_first = ds_shape[1] == len(gctx_rows)

    sig_usecols = [
        "sig_id", "pert_id", "cmap_name", "pert_type", "cell_iname",
        "pert_dose", "pert_dose_unit", "pert_idose", "pert_time", "pert_itime",
        "qc_pass", "is_hiq", "nsample", "cc_q75", "ss_ngene", "tas",
        "det_plates", "bead_batch", "project_code",
    ]
    sig_all = pd.read_csv(SIG_PATH, sep="\t", dtype=str, usecols=lambda c: c in sig_usecols, low_memory=False)
    comp_raw = pd.read_csv(COMP_PATH, sep="\t", dtype=str, low_memory=False)

    funnel = {}

    def record(stage: str, frame: pd.DataFrame) -> None:
        funnel[stage] = {
            "n_sigs": int(len(frame)),
            "n_pert_ids": int(frame["pert_id"].nunique()),
            "n_cells": int(frame["cell_iname"].nunique()),
        }
        print(f"[{stage}] sigs={len(frame):,} | pert_ids={frame['pert_id'].nunique():,} | cells={frame['cell_iname'].nunique()}", flush=True)

    # Stage 0: trt_cp aligned to GCTX
    cp = sig_all[sig_all["pert_type"] == "trt_cp"].copy()
    cp["gctx_col_idx"] = cp["sig_id"].map(col_map)
    cp = cp[cp["gctx_col_idx"].notna()].copy()
    cp["gctx_col_idx"] = cp["gctx_col_idx"].astype(np.int64)
    record("stage0_raw_trt_cp_in_gctx", cp)

    # Stage 1: QC pass == 1
    cp = cp[cp["qc_pass"].astype(str).isin(QC_TRUE)].copy()
    record("stage1_qc_pass", cp)

    # Stage 2: 24h treatment
    is_24h = (
        cp["pert_itime"].astype(str).str.strip().isin(["24 h", "24h"])
        & (pd.to_numeric(cp["pert_time"], errors="coerce") == 24.0)
    )
    cp = cp[is_24h].copy()
    record("stage2_24h_only", cp)

    # Stage 3: Valid positive uM dose
    cp["dose_uM"] = pd.to_numeric(cp["pert_dose"], errors="coerce")
    unit_ok = cp["pert_dose_unit"].fillna("").astype(str).str.strip() == "uM"
    idose_ok = ~cp["pert_idose"].fillna("").astype(str).str.strip().isin(INVALID_STR)
    dose_ok = cp["dose_uM"].notna() & np.isfinite(cp["dose_uM"]) & (cp["dose_uM"] > 0) & unit_ok & idose_ok
    cp = cp[dose_ok].copy()
    record("stage3_valid_positive_uM_dose", cp)

    # Stage 4: RDKit valid SMILES
    comp_clean = standardize_compounds(comp_raw)
    valid_pids = set(comp_clean["pert_id"])
    cp = cp[cp["pert_id"].astype(str).isin(valid_pids)].copy()
    record("stage4_rdkit_valid_smiles", cp)

    # Stage 5: Match same-plate, same-cell, 24h qc_pass==1 DMSO vehicle controls
    ctl_lookup = build_control_lookup(sig_all)
    cp = match_controls(cp, ctl_lookup)
    record("stage5_matched_24h_ctl_vehicle", cp)

    # Merge compound standardization metadata
    cp = cp.merge(
        comp_clean[[
            "pert_id", "pert_iname", "target", "moa",
            "canonical_smiles", "inchi_key", "parent_smiles", "parent_inchi_key", "inchikey14",
        ]],
        on="pert_id",
        how="left",
    )
    cp["pert_iname"] = cp["pert_iname"].fillna(cp["cmap_name"]).fillna(cp["pert_id"])

    # Annotate renal context flags
    cells = cp["cell_iname"].fillna("").astype(str)
    cp["is_renal_epi"] = cells.isin(renal_epi_cells)
    cp["is_renal_endo"] = cells.isin(renal_endo_cells)
    cp["is_renal_immune"] = cells.isin(renal_immune_cells)
    cp["is_thp1"] = cells == "THP1"

    # Sort by gctx_col_idx for sequential HDF5 reads and 1:1 row alignment
    cp = cp.sort_values("gctx_col_idx", kind="mergesort").reset_index(drop=True)
    cp.insert(0, "matrix_row_idx", np.arange(len(cp), dtype=np.int64))

    for col in ("nsample", "cc_q75", "tas", "ss_ngene", "is_hiq"):
        cp[col] = pd.to_numeric(cp[col], errors="coerce")
    cp["dose_uM"] = cp["dose_uM"].astype(np.float64)

    # Extract Level 5 expression matrix atomically
    n_sigs = len(cp)
    mat_path = OUT_DIR / "lincs2020_cp_24h_clean_zscore.npy"
    tmp_mat_path = OUT_DIR / "lincs2020_cp_24h_clean_zscore.tmp.npy"
    cols_idx = cp["gctx_col_idx"].to_numpy(dtype=np.int64)

    mm = np.lib.format.open_memmap(tmp_mat_path, mode="w+", dtype=np.float32, shape=(n_sigs, n_genes))
    n_nonfinite = 0
    with h5py.File(GCTX_PATH, "r") as fh:
        ds = fh["/0/DATA/0/matrix"]
        for start in range(0, n_sigs, BLOCK_SIZE):
            end = min(start + BLOCK_SIZE, n_sigs)
            block = read_gctx_block(ds, cols_idx[start:end], gene_order, sig_first)
            if not np.isfinite(block).all():
                n_nonfinite += int((~np.isfinite(block)).sum())
            mm[start:end] = block
            if start and start % (BLOCK_SIZE * 15) == 0:
                print(f"  extracted {end:,}/{n_sigs:,} ({time.time() - t0:.1f}s)", flush=True)
    mm.flush()
    del mm

    if n_nonfinite > 0:
        tmp_mat_path.unlink(missing_ok=True)
        raise SystemExit(f"Aborted: found {n_nonfinite} non-finite values in extracted matrix")
    tmp_mat_path.replace(mat_path)
    print(f"[matrix] wrote {mat_path} shape=({n_sigs}, {n_genes}) in {time.time() - t0:.1f}s", flush=True)

    # Compound-level summary table
    cp_thp1_10 = cp[cp["is_thp1"] & np.isclose(cp["dose_uM"], 10.0, rtol=1e-3, atol=1e-3)]
    thp1_10_pids = set(cp_thp1_10["pert_id"])

    comp_rows = []
    for pid, grp in cp.groupby("pert_id", sort=False):
        first = grp.iloc[0]
        comp_rows.append({
            "pert_id": pid,
            "pert_iname": first["pert_iname"],
            "target": first["target"],
            "moa": first["moa"],
            "canonical_smiles": first["canonical_smiles"],
            "inchi_key": first["inchi_key"],
            "parent_smiles": first["parent_smiles"],
            "parent_inchi_key": first["parent_inchi_key"],
            "inchikey14": first["inchikey14"],
            "n_sigs": int(len(grp)),
            "n_cells": int(grp["cell_iname"].nunique()),
            "min_dose_uM": float(grp["dose_uM"].min()),
            "max_dose_uM": float(grp["dose_uM"].max()),
            "n_renal_epi_sigs": int(grp["is_renal_epi"].sum()),
            "n_renal_endo_sigs": int(grp["is_renal_endo"].sum()),
            "n_renal_immune_sigs": int(grp["is_renal_immune"].sum()),
            "n_thp1_sigs": int(grp["is_thp1"].sum()),
            "has_thp1_10uM": bool(pid in thp1_10_pids),
        })
    comp_out = pd.DataFrame(comp_rows).sort_values("pert_id").reset_index(drop=True)

    sigs_cols = [
        "matrix_row_idx", "sig_id", "gctx_col_idx", "pert_id", "pert_iname",
        "cell_iname", "dose_uM", "pert_dose_unit", "pert_idose", "pert_itime",
        "nsample", "cc_q75", "ss_ngene", "tas", "is_hiq",
        "det_plates", "bead_batch", "project_code",
        "matched_ctl_sig_id", "matched_ctl_plate", "n_matched_ctl_sigs", "matched_ctl_sig_ids",
        "canonical_smiles", "inchi_key", "parent_smiles", "parent_inchi_key", "inchikey14",
        "is_renal_epi", "is_renal_endo", "is_renal_immune", "is_thp1",
    ]
    sigs_path = OUT_DIR / "lincs2020_cp_24h_clean_sigs.parquet"
    comps_path = OUT_DIR / "lincs2020_cp_24h_clean_compounds.parquet"
    genes_path = OUT_DIR / "genes.parquet"
    summary_path = OUT_DIR / "cleaning_summary.json"
    sha_path = OUT_DIR / "SHA256SUMS.txt"

    atomic_write_parquet(cp[sigs_cols], sigs_path)
    atomic_write_parquet(comp_out, comps_path)
    atomic_write_parquet(universe, genes_path)

    summary = {
        "release": "L1000_2020_HUMAN",
        "rules": {
            "qc_pass": "1",
            "treatment_duration": "24 h",
            "dose": "pert_dose > 0 and pert_dose_unit == uM",
            "smiles": "RDKit MolFromSmiles valid (>0 heavy atoms), LargestFragmentChooser parent standardization",
            "control_matching": "same det_plate, same cell_iname, 24 h, qc_pass==1, pert_type==ctl_vehicle",
        },
        "funnel": funnel,
        "final_counts": {
            "n_sigs": int(len(cp)),
            "n_genes": int(n_genes),
            "n_unique_pert_id": int(comp_out["pert_id"].nunique()),
            "n_unique_inchi_key": int(comp_out["inchi_key"].nunique()),
            "n_unique_parent_inchi_key": int(comp_out["parent_inchi_key"].nunique()),
            "n_unique_inchikey14": int(comp_out["inchikey14"].nunique()),
            "n_unique_cells": int(cp["cell_iname"].nunique()),
            "n_renal_epi_sigs": int(cp["is_renal_epi"].sum()),
            "n_renal_epi_pert_ids": int(cp.loc[cp["is_renal_epi"], "pert_id"].nunique()),
            "n_renal_endo_sigs": int(cp["is_renal_endo"].sum()),
            "n_renal_endo_pert_ids": int(cp.loc[cp["is_renal_endo"], "pert_id"].nunique()),
            "n_renal_immune_sigs": int(cp["is_renal_immune"].sum()),
            "n_renal_immune_pert_ids": int(cp.loc[cp["is_renal_immune"], "pert_id"].nunique()),
            "n_thp1_sigs": int(cp["is_thp1"].sum()),
            "n_thp1_pert_ids": int(cp.loc[cp["is_thp1"], "pert_id"].nunique()),
            "n_thp1_10uM_sigs": int(len(cp_thp1_10)),
            "n_thp1_10uM_pert_ids": int(cp_thp1_10["pert_id"].nunique()),
        },
        "elapsed_sec": round(time.time() - t0, 2),
    }
    atomic_write_json(summary, summary_path)

    sha_lines = []
    for p in (mat_path, sigs_path, comps_path, genes_path, summary_path):
        sha_lines.append(f"{sha256_file(p)}  {p.name}")
    sha_tmp = sha_path.with_suffix(".txt.tmp")
    sha_tmp.write_text("\n".join(sha_lines) + "\n")
    sha_tmp.replace(sha_path)

    print(f"[done] summary={json.dumps(summary['final_counts'])}", flush=True)


if __name__ == "__main__":
    main()
