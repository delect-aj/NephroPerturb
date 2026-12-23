#!/usr/bin/env python
"""Compute PROGENy / CollecTRI / renal-module activities per scoring context,
plus full-library precomputed kidney-expression support and genetic-mimicry
columns used by the runtime RTPS (no Top-60 truncation at request time).

Outputs (per context ctx in kprl/pan/renal_epi/renal_endo/renal_immune):
  matrices/progeny_<ctx>.parquet, collectri_<ctx>.parquet,
  matrices/renal_modules_<ctx>.parquet
  matrices/<name>_cp.parquet        legacy aliases for kprl (old readers)
  matrices/<name>_cp_pvals.parquet  p-values (kprl only)
And:
  matrices/expr_kidney_cp.parquet        21,299 x 10 compartment support
  matrices/genetic_mimicry_cp.parquet    21,299 x (max, mean) KD cosine
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ROOT, load_settings, paths, resolve_store  # noqa: E402

CONTEXTS = {
    "pan": "pan_cp_zscore.npy",
    "renal_epi": "renal_epi_cp_zscore.npy",
    "renal_endo": "renal_endo_cp_zscore.npy",
    "renal_immune": "renal_immune_cp_zscore.npy",
}
KD_TYPES = {"trt_sh", "trt_sh.cgs", "trt_sh.css", "trt_xpr"}
COMPARTMENTS = {
    "podocyte": ["sc_podocyte"],
    "pt": ["sc_pt"],
    "tal": ["sc_tal"],
    "dct": ["sc_dct"],
    "cd": ["sc_cd"],
    "endo": ["sc_endo"],
    "immune": ["sc_immune"],
    "glomerulus": ["sc_podocyte", "sc_endo"],
    "tubule": ["sc_pt", "sc_tal", "sc_dct", "sc_cd"],
    "whole_kidney": ["hpa_kidney_ntpm"],
}


def load_networks(net_dir):
    import decoupler as dc
    net_dir.mkdir(parents=True, exist_ok=True)
    progeny_path = net_dir / "progeny.csv"
    collectri_path = net_dir / "collectri.csv"
    if progeny_path.exists():
        progeny = pd.read_csv(progeny_path)
    else:
        progeny = dc.get_progeny(organism="human", top=500)
        progeny.to_csv(progeny_path, index=False)
    if collectri_path.exists():
        collectri = pd.read_csv(collectri_path)
    else:
        collectri = dc.get_collectri(organism="human", split_complexes=False)
        collectri.to_csv(collectri_path, index=False)
    return progeny[["source", "target", "weight"]], collectri


def module_net(symbol_to_col, yaml_path):
    with open(yaml_path) as fh:
        modules = yaml.safe_load(fh)["modules"]
    rows = []
    for name, genes in modules.items():
        for gene in genes:
            if gene.upper() in symbol_to_col:
                rows.append({"source": name, "target": gene.upper(), "weight": 1.0})
    net = pd.DataFrame(rows)
    print(f"[modules] {net['source'].nunique()} modules / {len(net)} targets")
    return net


def run_ulm(dc, mat, net, chunk):
    """ULM per chunk; all-zero rows (no signatures in this context) score 0.

    decoupler drops constant columns, so a chunk made only of zero rows would
    raise "No sources with more than min_n"; inactive rows are filled with 0.
    """
    net = net.copy()
    net["target"] = net["target"].astype(str).str.upper()
    col_set = set(mat.columns)
    cols = sorted(src for src, sub in net.groupby("source")
                  if len(set(sub["target"]) & col_set) >= 5)
    acts, pvals = [], []
    for start in range(0, len(mat), chunk):
        block = mat.iloc[start:start + chunk]
        active = (block != 0).any(axis=1).to_numpy()
        arr_a = np.zeros((len(block), len(cols)), dtype=np.float64)
        arr_p = np.ones((len(block), len(cols)), dtype=np.float64)
        if active.any():
            res = dc.run_ulm(mat=block[active], net=net, source="source",
                             target="target", weight="weight", min_n=5,
                             verbose=False)
            arr_a[active] = np.asarray(res[0].reindex(columns=cols).fillna(0.0),
                                       dtype=np.float64)
            arr_p[active] = np.asarray(res[1].reindex(columns=cols).fillna(1.0),
                                       dtype=np.float64)
        acts.append(pd.DataFrame(arr_a, index=block.index, columns=cols))
        pvals.append(pd.DataFrame(arr_p, index=block.index, columns=cols))
        print(f"  ulm: {min(start + chunk, len(mat))}/{len(mat)} "
              f"(active {int(active.sum())})", flush=True)
    return pd.concat(acts), pd.concat(pvals)


def module_activities(matrix, net, pert_ids, genes_path=None):
    genes = pd.read_parquet(genes_path or (paths()["store"] / "genes" / "gene_universe.parquet"))
    symbol_to_col = {s.upper(): i for i, s in enumerate(genes["symbol"])}
    out = {}
    for source, sub in net.groupby("source"):
        cols = [symbol_to_col[t] for t in sub["target"] if t in symbol_to_col]
        if not cols:
            continue
        w = sub.set_index("target")["weight"]
        w = np.array([w[t] for t in sub["target"] if t in symbol_to_col], dtype=np.float32)
        vals = np.asarray(matrix[:, cols], dtype=np.float32) @ w / np.abs(w).sum()
        out[source] = vals
    return pd.DataFrame(out, index=pert_ids)


def write_wide(mat, path):
    out = mat.astype("float32").fillna(0.0).reset_index(names="pert_id")
    out.to_parquet(path, index=False)
    print(f"[write] {path} {mat.shape}")


def precompute_expr(store, ann=None):
    """N x 10 mean target-gene compartment support (0..1)."""
    ann = ann or (store / "annotations")
    expr = pd.read_parquet(ann / "kidney_expression.parquet")
    expr = expr.set_index(expr["entrez_id"].astype(str))
    cp_index = pd.read_parquet(store / "cp_index.parquet")
    merged_t = ann / "drug_targets_merged.parquet"
    if merged_t.exists():
        targets = pd.read_parquet(merged_t)
    else:
        targets = pd.read_parquet(ann / "drug_targets_hub.parquet")
    compounds = pd.read_parquet(store / "chem" / "compounds.parquet")
    compounds["name_lower"] = compounds["pert_iname"].fillna("").str.lower().str.strip()
    name2pids = compounds.groupby("name_lower")["pert_id"].apply(list).to_dict()

    frames = []
    for name, cols in COMPARTMENTS.items():
        available = [c for c in cols if c in expr.columns]
        if not available:
            continue
        vals = np.log1p(expr[available].fillna(0).clip(lower=0)).mean(axis=1)
        frames.append(pd.Series(np.clip(vals / np.log1p(1000), 0, 1), name=name,
                                index=expr.index.astype(str)))
    support = pd.concat(frames, axis=1)
    edges = []
    ik142pids = compounds.dropna(subset=["inchikey14"]).groupby("inchikey14")["pert_id"].apply(list).to_dict() if "inchikey14" in compounds.columns else {}
    has_pid_col = "pert_id" in targets.columns
    valid_pids = set(cp_index["pert_id"])
    for row in targets.itertuples(index=False):
        e = str(row.entrez_id)
        if e not in support.index:
            continue
        pid = getattr(row, "pert_id", None) if has_pid_col else None
        if pid is not None and pd.notna(pid) and str(pid) in valid_pids:
            edges.append((str(pid), e))
        ik14 = getattr(row, "inchikey14", None)
        if ik14 is not None and pd.notna(ik14) and str(ik14):
            for p in ik142pids.get(str(ik14), []):
                edges.append((p, e))
        lower = getattr(row, "pert_iname_lower", "")
        for p in name2pids.get(str(lower or "").strip().lower(), []):
            edges.append((p, e))
    edges = pd.DataFrame(edges, columns=["pert_id", "entrez_id"]).drop_duplicates()
    merged = edges.merge(support.reset_index(names="entrez_id"), on="entrez_id", how="inner")
    table = merged.groupby("pert_id")[list(support.columns)].mean()
    table = table.reindex(cp_index["pert_id"]).fillna(0.0)
    table.index.name = "pert_id"
    write_wide(table, store / "matrices" / "expr_kidney_cp.parquet")


def precompute_mimicry(store, ann=None):
    """N x (max, mean) cosine to target-gene KD consensus profiles."""
    ann = ann or (store / "annotations")
    merged_t = ann / "drug_targets_merged.parquet"
    targets = pd.read_parquet(merged_t if merged_t.exists() else (ann / "drug_targets_hub.parquet"))
    compounds = pd.read_parquet(store / "chem" / "compounds.parquet")
    compounds["name_lower"] = compounds["pert_iname"].fillna("").str.lower().str.strip()
    name2pids = compounds.groupby("name_lower")["pert_id"].apply(list).to_dict()
    genetic = pd.read_parquet(store / "genetic_index.parquet")
    kd = genetic[genetic["pert_type"].isin(KD_TYPES)]
    by_symbol = {}
    for sym, row in zip(kd["pert_iname"].fillna("").str.upper(), kd["matrix_row_idx"]):
        if sym:
            by_symbol.setdefault(sym, []).append(int(row))
    gen_mat = np.load(store / "matrices" / "genetic_consensus.npy", mmap_mode="r")
    kprl = np.load(store / "matrices" / "pan_cp_zscore.npy", mmap_mode="r")
    cp_index = pd.read_parquet(store / "cp_index.parquet")
    row_of = dict(zip(cp_index["pert_id"], cp_index["matrix_row_idx"]))

    sym_of_entrez = {}
    genes = pd.read_parquet(store / "genes" / "gene_universe.parquet")
    gmap = dict(zip(genes["entrez_id"].astype(str), genes["symbol"].str.upper()))
    ik142pids = compounds.dropna(subset=["inchikey14"]).groupby("inchikey14")["pert_id"].apply(list).to_dict() if "inchikey14" in compounds.columns else {}
    has_pid_col = "pert_id" in targets.columns
    valid_pids = set(cp_index["pert_id"])
    for row in targets.itertuples(index=False):
        sym = gmap.get(str(row.entrez_id))
        if not sym:
            continue
        pid = getattr(row, "pert_id", None) if has_pid_col else None
        if pid is not None and pd.notna(pid) and str(pid) in valid_pids:
            sym_of_entrez.setdefault(str(pid), set()).add(sym)
        ik14 = getattr(row, "inchikey14", None)
        if ik14 is not None and pd.notna(ik14) and str(ik14):
            for p in ik142pids.get(str(ik14), []):
                sym_of_entrez.setdefault(p, set()).add(sym)
        lower = getattr(row, "pert_iname_lower", "")
        for p in name2pids.get(str(lower or "").strip().lower(), []):
            sym_of_entrez.setdefault(p, set()).add(sym)

    maxv = np.zeros(len(cp_index), dtype=np.float32)
    meanv = np.zeros(len(cp_index), dtype=np.float32)
    for i, pid in enumerate(cp_index["pert_id"]):
        syms = sym_of_entrez.get(pid)
        if not syms:
            continue
        rows = [r for s in syms for r in by_symbol.get(s, [])][:8]
        if not rows:
            continue
        z = np.asarray(kprl[int(row_of[pid])], dtype=np.float32)
        zn = np.linalg.norm(z)
        if zn == 0:
            continue
        cors = []
        for r in rows:
            g = np.asarray(gen_mat[r], dtype=np.float32)
            gn = np.linalg.norm(g)
            if gn > 0:
                cors.append(float(z @ g / (zn * gn)))
        if cors:
            maxv[i] = max(cors)
            meanv[i] = float(np.mean(cors))
        if i % 4000 == 0:
            print(f"  mimicry {i}/{len(cp_index)}", flush=True)
    table = pd.DataFrame({"mimicry_max": maxv, "mimicry_mean": meanv},
                         index=cp_index["pert_id"].tolist())
    table.index.name = "pert_id"
    write_wide(table, store / "matrices" / "genetic_mimicry_cp.parquet")


def _moa_polarity(moa_text: str) -> int:
    """Deterministic MoA polarity: -1 inhibitor/blocker/degrader, +1 agonist/activator, 0 unknown."""
    if not moa_text or (isinstance(moa_text, float) and pd.isna(moa_text)):
        return 0
    low = str(moa_text).strip().lower()
    if not low or low in {"nan", "none", "modulator"}:
        return 0
    neg_terms = (
        "inhibitor", "antagonist", "blocker", "degrader", "inverse agonist",
        "antisense", "silencer", "negative modulator", "suppressor", "downregulator",
        "chelator",
    )
    pos_terms = (
        "agonist", "activator", "opener", "stimulant", "positive modulator",
        "inducer", "replacement", "stabilizer",
    )
    has_neg = any(t in low for t in neg_terms)
    has_pos = any(t in low for t in pos_terms)
    if has_neg and not has_pos:
        return -1
    if has_pos and not has_neg:
        return 1
    return 0


def precompute_genetic_causal(store, ann=None):
    """Build genetic_causal_cp.parquet integrating target_genetics_human & MoA polarity."""
    cp_index = pd.read_parquet(store / "cp_index.parquet")
    ann = ann or (store / "annotations")
    tgen_path = ann / "target_genetics_human.parquet"
    if not tgen_path.exists():
        empty = pd.DataFrame({
            "pert_id": cp_index["pert_id"],
            "genetic_causal_score": np.zeros(len(cp_index), dtype=np.float32),
            "dir_concordance": np.zeros(len(cp_index), dtype=np.int8),
            "genetic_conflict_flag": np.zeros(len(cp_index), dtype=np.int8),
            "gnomad_loeuf_min": np.full(len(cp_index), np.nan, dtype=np.float32),
            "tissue_specificity_class": [None] * len(cp_index),
        })
        empty.to_parquet(store / "matrices" / "genetic_causal_cp.parquet", index=False)
        print(f"[write] genetic_causal_cp.parquet empty fallback ({len(empty)} rows)")
        return

    tgen = pd.read_parquet(tgen_path)
    tgen["entrez_id"] = tgen["entrez_id"].astype(str)
    tgen_map = tgen.set_index("entrez_id").to_dict("index")

    ts_map = {}
    expr_path = ann / "kidney_expression.parquet"
    if expr_path.exists():
        expr = pd.read_parquet(expr_path, columns=["entrez_id", "tissue_specificity_class"])
        ts_map = dict(zip(expr["entrez_id"].astype(str), expr["tissue_specificity_class"]))

    compounds = pd.read_parquet(store / "chem" / "compounds.parquet")
    compounds["name_lower"] = compounds["pert_iname"].fillna("").str.lower().str.strip()
    name2pids = compounds.groupby("name_lower")["pert_id"].apply(list).to_dict()
    ik142pids = compounds.dropna(subset=["inchikey14"]).groupby("inchikey14")["pert_id"].apply(list).to_dict()

    # Collect (pert_id, entrez_id, moa) edges from Repurposing Hub & optional ChEMBL/OT merged targets
    edge_records = []
    hub_path = ann / "drug_targets_hub.parquet"
    if hub_path.exists():
        hub = pd.read_parquet(hub_path)
        for lower, eid, moa in zip(hub["pert_iname_lower"], hub["entrez_id"], hub.get("moa", pd.Series(dtype=str))):
            e_s = str(eid)
            for pid in name2pids.get(str(lower).strip().lower(), []):
                edge_records.append((pid, e_s, moa))

    valid_pids = set(cp_index["pert_id"])
    merged_t_path = ann / "drug_targets_merged.parquet"
    if merged_t_path.exists():
        mt = pd.read_parquet(merged_t_path)
        for pid, ik14, lower, eid, act in zip(
            mt.get("pert_id", pd.Series(dtype=object)),
            mt.get("inchikey14", pd.Series(dtype=object)),
            mt.get("pert_iname_lower", pd.Series(dtype=object)),
            mt["entrez_id"],
            mt.get("action_type", pd.Series(dtype=object)),
        ):
            e_s = str(eid)
            if pd.notna(pid) and str(pid) in valid_pids:
                edge_records.append((str(pid), e_s, act))
            for p in ik142pids.get(str(ik14), []):
                edge_records.append((p, e_s, act))
            for p in name2pids.get(str(lower).strip().lower(), []):
                edge_records.append((p, e_s, act))

    comp_moa_map = {}
    hub_meta_path = ann / "repurposing_hub.parquet"
    if hub_meta_path.exists():
        hm = pd.read_parquet(hub_meta_path, columns=["pert_iname_lower", "moa"])
        comp_moa_map = hm.dropna(subset=["moa"]).set_index("pert_iname_lower")["moa"].to_dict()
    pid2comp_moa = {
        pid: comp_moa_map.get(nl)
        for pid, nl in zip(compounds["pert_id"], compounds["name_lower"])
    }

    ts_rank = {"renal_enriched": 4, "ckm_shared": 3, "broadly_expressed": 2, "low_renal_presence": 1}
    by_pid = {}
    seen_edges = set()
    for pid, eid, moa in edge_records:
        key = (pid, eid)
        if key in seen_edges:
            continue
        seen_edges.add(key)
        tg = tgen_map.get(eid)
        ts = ts_map.get(eid)
        d_moa = _moa_polarity(moa if pd.notna(moa) and str(moa).strip() else pid2comp_moa.get(pid))
        loeuf = tg.get("gnomad_loeuf") if tg else None
        base = float(tg.get("scorecard_score") or 0.0) if tg else 0.0
        rdir = int(tg.get("consensus_risk_dir") or 0) if tg else 0
        if d_moa != 0 and rdir != 0:
            if d_moa == -rdir:
                conc, conflict, sc = 1, 0, base
            else:
                conc, conflict, sc = -1, 1, 0.0
        else:
            conc, conflict, sc = 0, 0, (0.6 * base if base > 0 else 0.0)
        by_pid.setdefault(pid, []).append((sc, conc, conflict, loeuf, ts))

    scores = np.zeros(len(cp_index), dtype=np.float32)
    concs = np.zeros(len(cp_index), dtype=np.int8)
    conflicts = np.zeros(len(cp_index), dtype=np.int8)
    loeufs = np.full(len(cp_index), np.nan, dtype=np.float32)
    ts_classes = [None] * len(cp_index)

    for i, pid in enumerate(cp_index["pert_id"]):
        items = by_pid.get(pid)
        if not items:
            continue
        has_conflict = any(x[2] == 1 for x in items)
        has_pos = any(x[1] == 1 for x in items)
        conflicts[i] = 1 if has_conflict else 0
        concs[i] = -1 if has_conflict else (1 if has_pos else 0)
        scores[i] = float(max(x[0] for x in items))
        lvals = [float(x[3]) for x in items if x[3] is not None and pd.notna(x[3])]
        if lvals:
            loeufs[i] = min(lvals)
        tvals = [x[4] for x in items if isinstance(x[4], str) and x[4]]
        if tvals:
            ts_classes[i] = max(tvals, key=lambda s: ts_rank.get(s, 0))

    out = pd.DataFrame({
        "pert_id": cp_index["pert_id"].tolist(),
        "genetic_causal_score": scores,
        "dir_concordance": concs,
        "genetic_conflict_flag": conflicts,
        "gnomad_loeuf_min": loeufs,
        "tissue_specificity_class": ts_classes,
    })
    out_path = store / "matrices" / "genetic_causal_cp.parquet"
    out.to_parquet(out_path, index=False)
    print(
        f"[write] {out_path} {out.shape} | pos={(scores > 0).sum()} "
        f"| concordant={(concs == 1).sum()} | conflict={(conflicts == 1).sum()}"
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chunk", type=int, default=2000)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--contexts", nargs="+", default=list(CONTEXTS))
    ap.add_argument("--skip-precompute", action="store_true")
    ap.add_argument("--precompute-only", action="store_true")
    ap.add_argument("--genetic-causal-only", action="store_true")
    ap.add_argument("--release", default="phase1_2", help="phase1_2 | lincs2020")
    args = ap.parse_args()

    t0 = time.time()
    cfg = load_settings()
    base_store = paths()["store"]
    ann = base_store / "annotations"
    store = resolve_store(args.release, cfg)
    if args.genetic_causal_only:
        precompute_genetic_causal(store, ann=ann)
        print(f"[done] genetic_causal_only {time.time() - t0:.1f}s")
        return

    import decoupler as dc
    net_dir = ann / "networks"

    genes_path = store / "genes" / "gene_universe.parquet"
    genes = pd.read_parquet(genes_path)
    cp = pd.read_parquet(store / "cp_index.parquet")
    symbols = genes["symbol"].tolist()
    symbol_to_col = {s.upper(): i for i, s in enumerate(symbols)}
    progeny, collectri = load_networks(net_dir)
    modules = module_net(symbol_to_col, ROOT / "config" / "renal_modules.yaml")
    pert_ids = cp["pert_id"].tolist()

    for ctx in ([] if args.precompute_only else args.contexts):
        targets = [store / "matrices" / f"{n}_{ctx}.parquet"
                   for n in ("progeny", "collectri", "renal_modules")]
        if all(t.exists() for t in targets) and not args.force:
            print(f"[skip] {ctx} functional matrices exist")
            continue
        print(f"[ctx:{args.release}] {ctx}: loading matrix")
        matrix = np.load(store / "matrices" / CONTEXTS[ctx], mmap_mode="r")
        mat = pd.DataFrame(np.asarray(matrix), index=pert_ids, columns=symbols)
        for name, net in (("progeny", progeny), ("collectri", collectri)):
            print(f"[run] {ctx}/{name}: {net['source'].nunique()} sources")
            acts, pvals = run_ulm(dc, mat, net, args.chunk)
            write_wide(acts, store / "matrices" / f"{name}_{ctx}.parquet")
            if ctx == "pan":
                write_wide(pvals, store / "matrices" / f"{name}_cp_pvals.parquet")
        mods = module_activities(matrix, modules, pert_ids, genes_path=genes_path)
        write_wide(mods, store / "matrices" / f"renal_modules_{ctx}.parquet")
        del mat, matrix
        print(f"[ctx] {ctx} done ({time.time() - t0:.0f}s)")

    # legacy aliases for kprl (old readers)
    if not args.precompute_only:
        for name in ("progeny", "collectri", "renal_modules"):
            src = store / "matrices" / f"{name}_pan.parquet"
            if src.exists():
                pd.read_parquet(src).to_parquet(store / "matrices" / f"{name}_cp.parquet",
                                                index=False)

    if not args.skip_precompute:
        print("[precompute] expr_kidney_cp")
        precompute_expr(store, ann=ann)
        print("[precompute] genetic_mimicry_cp")
        precompute_mimicry(store, ann=ann)
        print("[precompute] genetic_causal_cp")
        precompute_genetic_causal(store, ann=ann)
    print(f"[done] {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
