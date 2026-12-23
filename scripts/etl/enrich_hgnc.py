"""Tier-1: HGNC complete set -> symbol/Ensembl/alias normalization.

Primary source is the GCS TSV; when that host is unavailable the HGNC REST
`fetch/all` JSON endpoint is used as an equivalent mirror.
"""
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (
    OUT,
    RAW,
    ensure_dirs,
    fetch,
    normalize_entrez_id,
    strip_ensembl_version,
    write_meta,
)

TSV_URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
JSON_URL = "https://rest.genenames.org/fetch/all"


def load_tsv(path):
    df = pd.read_csv(path, sep="\t", dtype=str, low_memory=False)
    return pd.DataFrame({
        "entrez_id": df["entrez_id"],
        "hgnc_id": df["hgnc_id"],
        "hgnc_symbol": df["symbol"],
        "ensembl_id": df["ensembl_gene_id"],
        "aliases": df.get("alias_symbol", "").fillna(""),
        "prev_symbols": df.get("prev_symbol", "").fillna(""),
        "locus_group": df.get("locus_group", "").fillna(""),
        "status": df.get("status"),
    })


def load_json(path):
    docs = json.loads(Path(path).read_text())["response"]["docs"]
    rows = []
    for doc in docs:
        entrez = doc.get("entrez_id")
        if isinstance(entrez, list):
            entrez = entrez[0] if entrez else None
        rows.append({
            "entrez_id": str(entrez) if entrez else None,
            "hgnc_id": doc.get("hgnc_id"),
            "hgnc_symbol": doc.get("symbol"),
            "ensembl_id": doc.get("ensembl_gene_id"),
            "aliases": "|".join(doc.get("alias_symbol", []) or []),
            "prev_symbols": "|".join(doc.get("prev_symbol", []) or []),
            "locus_group": doc.get("locus_group") or "",
            "status": doc.get("status"),
        })
    return pd.DataFrame(rows)


def main():
    ensure_dirs()
    tsv = RAW / "hgnc_complete_set.txt"
    js = RAW / "hgnc_complete_set.json"
    if tsv.exists() and tsv.stat().st_size > 1_000_000:
        frame, source = load_tsv(tsv), (TSV_URL, tsv)
    else:
        if not js.exists() or js.stat().st_size < 1_000_000:
            js = fetch(JSON_URL, "hgnc_complete_set.json", min_bytes=1_000_000)
        frame, source = load_json(js), (JSON_URL, js)

    frame["entrez_id"] = normalize_entrez_id(frame["entrez_id"])
    frame = frame[frame["entrez_id"].notna()].copy()
    frame["ensembl_id"] = strip_ensembl_version(frame["ensembl_id"])
    # Prefer protein-coding entries if a single Entrez ID appears twice
    frame["_pc"] = (frame["locus_group"] == "protein-coding gene").astype(int)
    frame = frame.sort_values("_pc", ascending=False).drop_duplicates("entrez_id").drop(columns=["_pc"])
    frame.to_parquet(OUT / "hgnc.parquet", index=False)

    # Prioritise protein-coding symbols in alias lookup on collisions
    frame_sorted = frame.assign(_pc=(frame["locus_group"] == "protein-coding gene").astype(int)).sort_values("_pc", ascending=False)
    rows = []
    for _, row in frame_sorted.iterrows():
        for field, src in (("prev_symbols", "prev"), ("aliases", "alias")):
            for alias in str(row[field]).split("|"):
                alias = alias.strip()
                if alias:
                    rows.append({"alias_lower": alias.lower(),
                                 "entrez_id": row["entrez_id"], "source": src})
    aliases = pd.DataFrame(rows).drop_duplicates(subset=["alias_lower"], keep="first")
    aliases.to_parquet(OUT / "hgnc_aliases.parquet", index=False)

    universe = pd.read_parquet(OUT.parent / "genes" / "gene_universe.parquet").copy()
    universe["entrez_id"] = normalize_entrez_id(universe["entrez_id"])

    # Build human_genes master anchor table: all protein-coding HGNC genes U all 12,328 L1000 genes
    pc = frame[frame["locus_group"] == "protein-coding gene"].copy()
    l1000_map = universe[["entrez_id", "symbol", "matrix_col_idx"]].rename(columns={"symbol": "l1000_symbol"})
    hg_ids = set(pc["entrez_id"]) | set(universe["entrez_id"].dropna())
    human_genes = frame[frame["entrez_id"].isin(hg_ids)][
        ["entrez_id", "hgnc_id", "hgnc_symbol", "ensembl_id", "aliases", "prev_symbols"]
    ].copy()
    human_genes = human_genes.merge(l1000_map, on="entrez_id", how="outer")
    human_genes["hgnc_symbol"] = human_genes["hgnc_symbol"].fillna(human_genes["l1000_symbol"])
    human_genes["ensembl_id"] = strip_ensembl_version(human_genes["ensembl_id"])
    human_genes["aliases"] = human_genes["aliases"].fillna("")
    human_genes["prev_symbols"] = human_genes["prev_symbols"].fillna("")
    human_genes["in_l1000"] = human_genes["matrix_col_idx"].notna().astype(int)
    human_genes["l1000_col_idx"] = human_genes["matrix_col_idx"].astype("Int64")
    human_genes = human_genes[[
        "entrez_id", "hgnc_id", "hgnc_symbol", "ensembl_id",
        "aliases", "prev_symbols", "in_l1000", "l1000_col_idx"
    ]].drop_duplicates("entrez_id").sort_values(["in_l1000", "hgnc_symbol"], ascending=[False, True])
    human_genes.to_parquet(OUT / "human_genes.parquet", index=False)

    merged = universe.merge(frame, on="entrez_id", how="left")
    renamed = int((merged["hgnc_symbol"].notna() &
                   (merged["hgnc_symbol"] != merged["symbol"])).sum())
    print(f"[hgnc] {len(frame)} entrez ids | human_genes={len(human_genes)} "
          f"(in_l1000={int(human_genes['in_l1000'].sum())}) | universe matched "
          f"{int(merged['hgnc_id'].notna().sum())}/{len(universe)} | "
          f"symbol renamed {renamed} | aliases {len(aliases)}")
    write_meta("enrich_hgnc", {"hgnc": source},
               notes=f"renamed symbols in LINCS universe: {renamed}; human_genes={len(human_genes)}")


if __name__ == "__main__":
    main()
