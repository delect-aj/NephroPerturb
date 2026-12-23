#!/usr/bin/env python
"""Fast parallel 3D conformer ensemble cache builder (pure RDKit, zero OpenMP/BLAS fork hazards).

Precomputes `store/chem/tdiki_v3_3d_cache.parquet` deduplicated by canonical SMILES
across Phase 1/2 and (if present) LINCS 2020 compounds.
"""
from __future__ import annotations

import argparse
import multiprocessing as mp
import os
import signal
import sys
import time
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from chem_3d_features import (  # noqa: E402
    compute_ion_trapping_features,
    extract_3d_physical_features,
    get_3d_feature_names,
    standardize_mol,
)
from common import load_settings, paths, resolve_store  # noqa: E402


class _MolTimeout(Exception):
    pass


def _alarm_handler(signum, frame):
    raise _MolTimeout()


def _worker(args: tuple[str, int]) -> tuple[str, dict[str, float]]:
    smi, num_confs = args
    if hasattr(signal, "SIGALRM"):
        signal.signal(signal.SIGALRM, _alarm_handler)
        signal.alarm(15)
    try:
        feats, _ = extract_3d_physical_features(smi, num_confs=num_confs, return_confs=False)
        return smi, feats
    except _MolTimeout:
        out = {k: 0.0 for k in get_3d_feature_names()}
        mol = standardize_mol(smi)
        if mol is not None:
            out.update(compute_ion_trapping_features(mol))
        return smi, out
    finally:
        if hasattr(signal, "SIGALRM"):
            signal.alarm(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--releases", nargs="+", default=["phase1_2", "lincs2020"])
    ap.add_argument("--include-clinical-drugs", action="store_true")
    ap.add_argument("--num-confs", type=int, default=4)
    ap.add_argument("--n-jobs", type=int, default=48)
    ap.add_argument("--checkpoint-every", type=int, default=2000)
    args = ap.parse_args()

    t0 = time.time()
    cfg = load_settings()
    base_store = paths()["store"]
    cache_path = base_store / "chem" / "tdiki_v3_3d_cache.parquet"

    smis_set: set[str] = set()
    for rel in args.releases:
        try:
            st = resolve_store(rel, cfg)
            cp_p = st / "chem" / "compounds.parquet"
            if not cp_p.exists():
                continue
            df = pd.read_parquet(cp_p)
            col = "canonical_smiles" if "canonical_smiles" in df.columns else "input_smiles"
            for s in df[col].dropna():
                if isinstance(s, str) and s.strip() and s.strip().lower() != "restricted":
                    smis_set.add(s.strip())
            print(f"[scan] {rel}: cumulative unique SMILES = {len(smis_set)}", flush=True)
        except Exception as exc:
            print(f"[warn] skip release {rel}: {exc}", flush=True)

    if args.include_clinical_drugs:
        clin_p = base_store / "annotations" / "clinical_reference_drugs.parquet"
        if clin_p.exists():
            cdf = pd.read_parquet(clin_p)
            col = "canonical_smiles" if "canonical_smiles" in cdf.columns else "smiles"
            if col in cdf.columns:
                for s in cdf[col].dropna():
                    if isinstance(s, str) and s.strip() and s.strip().lower() != "restricted":
                        smis_set.add(s.strip())
                print(f"[scan] clinical_reference_drugs: cumulative unique SMILES = {len(smis_set)}", flush=True)

    cached_df = pd.DataFrame()
    cached_set: set[str] = set()
    if cache_path.exists():
        cached_df = pd.read_parquet(cache_path).drop_duplicates("smiles_key")
        cached_set = set(cached_df["smiles_key"].astype(str))

    missing = sorted(s for s in smis_set if s not in cached_set)
    print(f"[cache] total_unique={len(smis_set)} cached={len(cached_set)} missing={len(missing)}", flush=True)
    if not missing:
        return

    tasks = [(s, args.num_confs) for s in missing]
    method = "fork" if "fork" in mp.get_all_start_methods() else "spawn"
    n_workers = min(args.n_jobs, os.cpu_count() or 8)
    buf: list[dict] = []
    done = 0

    def _fallback_row(smi: str) -> dict:
        out = {k: 0.0 for k in get_3d_feature_names()}
        mol = standardize_mol(smi)
        if mol is not None:
            out.update(compute_ion_trapping_features(mol))
        row = {"smiles_key": smi}
        row.update(out)
        return row

    pool = mp.get_context(method).Pool(processes=n_workers)
    try:
        if len(missing) <= 300:
            # Strict per-molecule wall-clock timeout (kills C++-hung macrocycles/cages)
            pending = [(smi, pool.apply_async(_worker, (t,))) for smi, t in zip(missing, tasks)]
            for smi, fut in pending:
                try:
                    _, feats = fut.get(timeout=10)
                    row = {"smiles_key": smi}
                    row.update(feats)
                except Exception:
                    row = _fallback_row(smi)
                    print(f"[timeout-fallback] {smi[:60]}", flush=True)
                buf.append(row)
                done += 1
        else:
            for smi, feats in pool.imap_unordered(_worker, tasks, chunksize=1):
                row = {"smiles_key": smi}
                row.update(feats)
                buf.append(row)
                done += 1
                if len(buf) >= args.checkpoint_every:
                    part = pd.DataFrame(buf)
                    cached_df = pd.concat([cached_df, part], ignore_index=True) if not cached_df.empty else part
                    cached_df = cached_df.drop_duplicates("smiles_key")
                    cache_path.parent.mkdir(parents=True, exist_ok=True)
                    cached_df.to_parquet(cache_path, index=False)
                    buf.clear()
                    print(f"[progress] {done}/{len(missing)} ({time.time() - t0:.1f}s)", flush=True)
    finally:
        pool.terminate()
        pool.join()

    if buf:
        part = pd.DataFrame(buf)
        cached_df = pd.concat([cached_df, part], ignore_index=True) if not cached_df.empty else part
        cached_df = cached_df.drop_duplicates("smiles_key")
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cached_df.to_parquet(cache_path, index=False)

    print(f"[done] wrote {len(cached_df)} unique SMILES to {cache_path} in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
