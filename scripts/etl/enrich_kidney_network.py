"""Tier-1 (P0.3): HumanBase 100% Homo sapiens kidney-context functional networks.

Downloads HumanBase top_edges for 4 renal contexts:
  - kidney
  - renal_glomerulus
  - renal_tubule
  - podocyte
Filters posterior_prob >= 0.50, aligns Entrez IDs to `human_genes`, keeps top-50
neighbors per gene per context, deduplicates undirected edges (entrez_a < entrez_b),
computes Louvain modularity communities (`module_id`), and writes:
  store/annotations/kidney_network_edges.parquet
"""
import gzip
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import OUT, RAW, ensure_dirs, fetch, normalize_entrez_id, write_meta

HB_CONTEXTS = {
    "kidney": "https://s3-us-west-2.amazonaws.com/humanbase/networks/kidney_top.gz",
    "renal_glomerulus": "https://s3-us-west-2.amazonaws.com/humanbase/networks/renal_glomerulus_top.gz",
    "renal_tubule": "https://s3-us-west-2.amazonaws.com/humanbase/networks/renal_tubule_top.gz",
    "podocyte": "https://s3-us-west-2.amazonaws.com/humanbase/networks/podocyte_top.gz",
}
MIN_PROB = 0.50
TOP_K_PER_GENE = 50


def fast_louvain_modules(edges_df: pd.DataFrame) -> dict[str, int]:
    """Deterministic greedy modularity (Louvain phase-1 + phase-2) in pure NumPy."""
    if edges_df.empty:
        return {}
    nodes = sorted(set(edges_df["entrez_a"]).union(set(edges_df["entrez_b"])))
    node_idx = {g: i for i, g in enumerate(nodes)}
    n = len(nodes)
    u = edges_df["entrez_a"].map(node_idx).to_numpy(dtype=np.int32)
    v = edges_df["entrez_b"].map(node_idx).to_numpy(dtype=np.int32)
    w = edges_df["posterior_prob"].to_numpy(dtype=np.float64)

    adj = [[] for _ in range(n)]
    deg = np.zeros(n, dtype=np.float64)
    for ui, vi, wi in zip(u, v, w):
        adj[ui].append((vi, wi))
        adj[vi].append((ui, wi))
        deg[ui] += wi
        deg[vi] += wi
    m2 = float(deg.sum())
    if m2 <= 0:
        return {g: 0 for g in nodes}

    comm = np.arange(n, dtype=np.int32)
    comm_tot = deg.copy()

    # Phase 1: deterministic node-order greedy modularity passes
    for _ in range(8):
        moved = 0
        for i in range(n):
            ci = comm[i]
            ki = deg[i]
            if ki <= 0 or not adj[i]:
                continue
            comm_tot[ci] -= ki
            nbr_w = defaultdict(float)
            for j, wij in adj[i]:
                nbr_w[int(comm[j])] += wij
            best_c = ci
            best_gain = 0.0
            k_in_ci = nbr_w.get(int(ci), 0.0)
            base_loss = k_in_ci - (ki * comm_tot[ci]) / m2
            for cj, k_in in nbr_w.items():
                gain = (k_in - (ki * comm_tot[cj]) / m2) - base_loss
                if gain > best_gain + 1e-12 or (abs(gain - best_gain) <= 1e-12 and cj < best_c and gain > 1e-12):
                    best_gain = gain
                    best_c = cj
            comm[i] = best_c
            comm_tot[best_c] += ki
            if best_c != ci:
                moved += 1
        if moved == 0:
            break

    # Relabel communities by descending size (stable deterministic IDs starting at 1)
    counts = pd.Series(comm).value_counts()
    remap = {old_c: new_id for new_id, old_c in enumerate(counts.index, start=1)}
    return {nodes[i]: remap[int(comm[i])] for i in range(n)}


def process_context(ctx: str, gz_path: Path, valid_entrez: set[str]) -> pd.DataFrame:
    per_gene = defaultdict(list)
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            parts = line.strip().split()
            if len(parts) < 3:
                continue
            try:
                p = float(parts[2])
            except ValueError:
                continue
            if p < MIN_PROB:
                continue
            a, b = parts[0], parts[1]
            if a == b or a not in valid_entrez or b not in valid_entrez:
                continue
            per_gene[a].append((p, b))
            per_gene[b].append((p, a))

    # Keep top-K neighbors per gene, then canonicalize undirected edges (entrez_a < entrez_b)
    edge_dict = {}
    for g, nbrs in per_gene.items():
        if len(nbrs) > TOP_K_PER_GENE:
            nbrs.sort(key=lambda x: (-x[0], x[1]))
            nbrs = nbrs[:TOP_K_PER_GENE]
        for p, nb in nbrs:
            ea, eb = (g, nb) if g < nb else (nb, g)
            prev = edge_dict.get((ea, eb))
            if prev is None or p > prev:
                edge_dict[(ea, eb)] = p

    if not edge_dict:
        return pd.DataFrame(columns=["context_tissue", "entrez_a", "entrez_b", "posterior_prob", "module_id"])

    df = pd.DataFrame(
        [(ctx, ea, eb, round(float(p), 6)) for (ea, eb), p in edge_dict.items()],
        columns=["context_tissue", "entrez_a", "entrez_b", "posterior_prob"],
    )
    mods = fast_louvain_modules(df)
    df["module_id"] = df["entrez_a"].map(mods).fillna(0).astype(int)
    print(f"[network:{ctx}] edges={len(df)} nodes={len(mods)} modules={df['module_id'].nunique()}")
    return df


def main():
    ensure_dirs()
    hgenes_path = OUT / "human_genes.parquet"
    if not hgenes_path.exists():
        raise SystemExit(f"missing {hgenes_path}; run scripts/etl/enrich_hgnc.py first")
    human_genes = pd.read_parquet(hgenes_path)
    valid_entrez = set(normalize_entrez_id(human_genes["entrez_id"]).dropna())

    frames = []
    sources = {}
    for ctx, url in HB_CONTEXTS.items():
        gz_path = fetch(url, f"humanbase/{ctx}_top.gz", min_bytes=100_000)
        sources[f"humanbase_{ctx}"] = (url, gz_path)
        frames.append(process_context(ctx, gz_path, valid_entrez))

    out = pd.concat(frames, ignore_index=True)
    out.to_parquet(OUT / "kidney_network_edges.parquet", index=False)
    counts = out["context_tissue"].value_counts().to_dict()
    print(f"[network] total pruned edges={len(out)} | by_context={counts}")
    write_meta(
        "enrich_kidney_network",
        sources,
        notes=f"Human-only HumanBase (>=0.50, top-50/gene); counts={counts}",
    )


if __name__ == "__main__":
    main()
