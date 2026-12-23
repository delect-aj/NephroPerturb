#!/usr/bin/env python
"""Extract frozen Uni-Mol SE(3) Boltzmann conformer ensemble embeddings to Parquet.

Designed to run inside the isolated `tdiki_unimol` environment on the remote
server so the production `nephroperturb` environment stays 100% untouched.
"""
from __future__ import annotations

import argparse
import multiprocessing as mp
import os
import sys
import time
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from chem_3d_features import (  # noqa: E402
    extract_unimol_ensemble_embeddings,
    generate_boltzmann_conformers,
    standardize_mol,
)


def _gen_conf_worker(args):
    smi, num_confs = args
    mol = standardize_mol(smi)
    if mol is None:
        return None
    mol_h, cids, weights = generate_boltzmann_conformers(mol, num_confs=num_confs)
    if mol_h is None or len(cids) == 0:
        return None
    atoms = [a.GetSymbol() for a in mol_h.GetAtoms()]
    coords_list = [mol_h.GetConformer(int(cid)).GetPositions().astype(np.float32) for cid in cids]
    return {"atoms": atoms, "coords_list": coords_list, "weights": weights.astype(np.float32)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input-xlsx", required=True, help="DIRIL xlsx or parquet with mol_key & smiles")
    ap.add_argument("--output", required=True, help="Output parquet path")
    ap.add_argument("--num-confs", type=int, default=10)
    ap.add_argument("--batch-size", type=int, default=64)
    ap.add_argument("--n-jobs", type=int, default=16)
    args = ap.parse_args()

    t0 = time.time()
    in_path = Path(args.input_xlsx)
    if in_path.suffix.lower() == ".xlsx":
        wb = openpyxl.load_workbook(in_path, read_only=True, data_only=True)
        ws = wb.worksheets[0]
        rows = []
        for i, row in enumerate(ws.iter_rows(values_only=True)):
            if i == 0 or row[3] in (None, ""):
                continue
            rows.append({"mol_key": f"DIRIL_{i:03d}", "name": str(row[3]).strip(), "smiles": str(row[8] or "").strip()})
            if len(rows) > 400:
                break
        df = pd.DataFrame(rows).drop_duplicates("name").reset_index(drop=True)
    else:
        df = pd.read_parquet(in_path)
        if "mol_key" not in df.columns:
            if "pert_id" in df.columns:
                df["mol_key"] = df["pert_id"].astype(str)
            elif "name" in df.columns:
                df["mol_key"] = df["name"].astype(str).str.strip()
            else:
                df["mol_key"] = [f"MOL_{i + 1:05d}" for i in range(len(df))]
        if "smiles" not in df.columns:
            df["smiles"] = df["canonical_smiles"]

    keys = df["mol_key"].astype(str).tolist()
    tasks = [(s, args.num_confs) for s in df["smiles"].tolist()]
    if args.n_jobs > 1:
        with mp.get_context("spawn").Pool(min(args.n_jobs, os.cpu_count() or 4)) as pool:
            payloads = pool.map(_gen_conf_worker, tasks, chunksize=4)
    else:
        payloads = [_gen_conf_worker(t) for t in tasks]
    print(f"[unimol-cache] generated conformers for {len(payloads)} mols in {time.time() - t0:.1f}s", flush=True)

    out_df = extract_unimol_ensemble_embeddings(keys, payloads, batch_size=args.batch_size)
    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_parquet(out_path, index=False)
    print(f"[unimol-cache] wrote {len(out_df)} rows x {out_df.shape[1]} cols to {out_path} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
