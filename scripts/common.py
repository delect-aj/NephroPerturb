"""Shared helpers for NephroPerturb build scripts."""
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]

CTL_PREFIX = "ctl_"
CP_TYPE = "trt_cp"


def load_settings():
    with open(ROOT / "config" / "settings.yaml") as fh:
        return yaml.safe_load(fh)


def paths():
    s = load_settings()["paths"]
    return {k: Path(v) for k, v in s.items()}


def phase_specs():
    return load_settings()["phases"]


def resolve_store(release=None, cfg=None):
    cfg = cfg or load_settings()
    rel = (release or "phase1_2").strip().lower()
    if rel in ("phase1_2", "default", "l1000_phase1_2"):
        return Path(cfg["paths"]["store"])
    if rel in ("lincs2020", "lincs2020_human", "l1000_2020_human"):
        return Path(cfg["lincs2020"]["release_store"])
    raise ValueError(f"unknown release: {release!r}")


def release_data_tag(release=None):
    rel = (release or "phase1_2").strip().lower()
    if rel in ("lincs2020", "lincs2020_human", "l1000_2020_human"):
        return "L1000_2020_HUMAN"
    return "L1000_Phase1_2"


def release_contexts(release=None, cfg=None):
    cfg = cfg or load_settings()
    rel = (release or "phase1_2").strip().lower()
    if rel in ("lincs2020", "lincs2020_human", "l1000_2020_human"):
        ctx = dict(cfg["lincs2020"]["contexts"])
    else:
        ctx = dict(cfg["contexts"])
    excl = set(ctx.pop("renal_epi_exclude", []) or [])
    ctx["renal_epi"] = [c for c in ctx["renal_epi"] if c not in excl]
    return ctx, excl


def release_phase_specs(cfg=None, release=None):
    cfg = cfg or load_settings()
    rel = (release or "phase1_2").strip().lower()
    if rel in ("lincs2020", "lincs2020_human", "l1000_2020_human"):
        l20 = cfg["lincs2020"]
        ddir = Path(l20["data_dir"])
        f = l20["files"]
        out = {
            "cp": {"matrix": f["cp_matrix"], "sig": f["sig"], "pert_filter": CP_TYPE},
            "xpr": {"matrix": f["xpr_matrix"], "sig": f["sig"], "pert_filter": "trt_xpr"},
        }
        if "sh_matrix" in f:
            out["sh"] = {"matrix": f["sh_matrix"], "sig": f["sig"], "pert_filter": "trt_sh"}
        if "oe_matrix" in f:
            out["oe"] = {"matrix": f["oe_matrix"], "sig": f["sig"], "pert_filter": "trt_oe"}
        if "misc_matrix" in f:
            out["misc"] = {"matrix": f["misc_matrix"], "sig": f["sig"], "pert_filter": "trt_lig"}
        return ddir, out
    return Path(cfg["paths"]["level5"]), cfg["phases"]


def read_tsv_gz(path):
    return pd.read_csv(path, sep="\t", dtype=str, compression="gzip")


def decode(arr):
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in arr])


def gctx_ids(path):
    with h5py.File(path, "r") as fh:
        col = decode(fh["/0/META/COL/id"][:])
        row = decode(fh["/0/META/ROW/id"][:])
    return col, row


def load_sig_table(cfg=None, release=None):
    """All non-control signatures joined across phases with matrix column index.

    Keeps pert_idose / pert_itime (empty string when the phase lacks them) so
    dose/time can inform consensus weighting and filtering.
    """
    cfg = cfg or load_settings()
    lv, specs = release_phase_specs(cfg, release=release)
    rel = (release or "phase1_2").strip().lower()
    frames = []
    keep = ["sig_id", "pert_id", "pert_iname", "pert_type", "cell_id",
            "phase", "col_idx", "pert_idose", "pert_itime"]
    if rel in ("lincs2020", "lincs2020_human", "l1000_2020_human"):
        sig_path = lv / cfg["lincs2020"]["files"]["sig"]
        usecols = ["sig_id", "pert_id", "cmap_name", "pert_type", "cell_iname", "pert_idose", "pert_itime", "qc_pass"]
        meta_all = pd.read_csv(sig_path, sep="\t", dtype=str, usecols=lambda c: c in usecols)
        if "qc_pass" in meta_all.columns:
            meta_all = meta_all[meta_all["qc_pass"].isin(["1", "1.0", "True", "true"])].copy()
        meta_all = meta_all.rename(columns={"cmap_name": "pert_iname", "cell_iname": "cell_id"})
        for phase, spec in specs.items():
            mat_path = lv / spec["matrix"]
            if not mat_path.exists():
                print(f"[warn] {phase}: missing {mat_path}")
                continue
            cols, _ = gctx_ids(mat_path)
            col_map = {sid: i for i, sid in enumerate(cols)}
            sub = meta_all[meta_all["sig_id"].isin(col_map)].copy()
            sub["phase"] = phase
            sub["col_idx"] = sub["sig_id"].map(col_map).astype(np.int64)
            for col in ("pert_idose", "pert_itime"):
                if col not in sub.columns:
                    sub[col] = ""
                sub[col] = sub[col].fillna("")
            frames.append(sub[keep])
    else:
        for phase, spec in specs.items():
            cols, _ = gctx_ids(lv / spec["matrix"])
            col_map = {sid: i for i, sid in enumerate(cols)}
            meta = read_tsv_gz(lv / spec["sig"])
            meta["phase"] = phase
            meta["col_idx"] = [col_map.get(s) for s in meta["sig_id"]]
            missing = meta["col_idx"].isna()
            if missing.any():
                print(f"[warn] {phase}: {int(missing.sum())} sig_info rows absent from gctx")
            meta = meta[~missing].copy()
            meta["col_idx"] = meta["col_idx"].astype(np.int64)
            for col in ("pert_idose", "pert_itime"):
                if col not in meta.columns:
                    meta[col] = ""
                meta[col] = meta[col].fillna("")
            frames.append(meta[keep])
    sigs = pd.concat(frames, ignore_index=True)
    sigs = sigs[~sigs["pert_type"].str.startswith(CTL_PREFIX)].reset_index(drop=True)
    return sigs


def load_gene_universe(cfg=None):
    cfg = cfg or load_settings()
    store = Path(cfg["paths"]["store"])
    path = store / "genes" / "gene_universe.parquet"
    if not path.exists():
        raise SystemExit(f"missing {path}; run scripts/01_build_gene_universe.py first")
    return pd.read_parquet(path)


def phase_row_alignment(cfg, universe, release=None):
    """Per-phase index that reorders gctx rows into universe order."""
    lv, specs = release_phase_specs(cfg, release=release)
    wanted = universe["entrez_id"].astype(str).to_numpy()
    align = {}
    for phase, spec in specs.items():
        mat_path = lv / spec["matrix"]
        if not mat_path.exists():
            continue
        _, row = gctx_ids(mat_path)
        lookup = {gid: i for i, gid in enumerate(row)}
        idx = np.array([lookup[g] for g in wanted], dtype=np.int64)
        align[phase] = idx
    return align


def describe(arr):
    return f"{arr.shape} {arr.dtype}"
