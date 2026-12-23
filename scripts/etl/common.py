"""Shared helpers for Tier-1 enrichment ETL modules."""
import hashlib
import json
import re
import subprocess
import time
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "store" / "annotations" / "raw"
OUT = ROOT / "store" / "annotations"
META = OUT / "meta"

_INVALID_TOKENS = {"", "na", "n/a", "nan", "none", "null", "-666", "<na>"}
_ENTREZ_INT_RE = re.compile(r"^(\d+)(?:\.0+)?$")
_ENSEMBL_VER_RE = re.compile(r"\.\d+$")


def ensure_dirs():
    RAW.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    META.mkdir(parents=True, exist_ok=True)


def fetch(url, filename, min_bytes=1000, user_agent="Mozilla/5.0"):
    dest = RAW / filename
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    subprocess.run(
        ["curl", "-sL", "--fail", "--connect-timeout", "20",
         "--retry", "3", "--retry-delay", "5", "--max-time", "900",
         "-A", user_agent, "-o", str(tmp), url],
        check=True,
    )
    if tmp.stat().st_size < min_bytes:
        raise RuntimeError(f"{url}: downloaded only {tmp.stat().st_size} bytes")
    tmp.replace(dest)
    return dest


def normalize_entrez_scalar(val):
    """Normalize a scalar Entrez ID to a positive integer string without '.0'."""
    if val is None or (isinstance(val, float) and pd.isna(val)):
        return None
    s = str(val).strip()
    if s.lower() in _INVALID_TOKENS:
        return None
    m = _ENTREZ_INT_RE.match(s)
    if not m:
        return None
    num = int(m.group(1))
    return str(num) if num > 0 else None


def normalize_entrez_id(value):
    """Normalize a scalar or pandas Series/Index of Entrez IDs to clean digit strings."""
    if isinstance(value, (pd.Series, pd.Index)):
        cleaned = value.astype(str).str.strip()
        lower = cleaned.str.lower()
        invalid = value.isna() | lower.isin(_INVALID_TOKENS)
        cleaned = cleaned.str.replace(r"\.0+$", "", regex=True)
        valid_digits = cleaned.str.fullmatch(r"[1-9]\d*")
        out = cleaned.where(~invalid & valid_digits, None)
        return out
    if isinstance(value, (list, tuple)):
        return [normalize_entrez_scalar(v) for v in value]
    return normalize_entrez_scalar(value)


def strip_ensembl_version(value):
    """Strip GENCODE trailing '.version' from Ensembl gene IDs."""
    if isinstance(value, (pd.Series, pd.Index)):
        s = value.astype(str).str.strip()
        invalid = value.isna() | s.str.lower().isin(_INVALID_TOKENS)
        s = s.str.replace(_ENSEMBL_VER_RE, "", regex=True)
        return s.where(~invalid & s.str.startswith("ENSG"), None)
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return None
    s = str(value).strip()
    if s.lower() in _INVALID_TOKENS:
        return None
    s = _ENSEMBL_VER_RE.sub("", s)
    return s if s.startswith("ENSG") else None


class SymbolEntrezResolver:
    """Resolve HGNC symbols, aliases, previous symbols, and Ensembl IDs to Entrez IDs."""

    def __init__(self, sym_map, ensg_map, prev_map, alias_map, valid_entrez):
        self.sym_map = sym_map
        self.ensg_map = ensg_map
        self.prev_map = prev_map
        self.alias_map = alias_map
        self.valid_entrez = valid_entrez

    def resolve_symbol(self, sym):
        if sym is None or (isinstance(sym, float) and pd.isna(sym)):
            return None
        tok = str(sym).strip()
        if not tok or tok.lower() in _INVALID_TOKENS:
            return None
        up = tok.upper()
        if up in self.sym_map:
            return self.sym_map[up]
        low = tok.lower()
        if low in self.prev_map:
            return self.prev_map[low]
        if low in self.alias_map:
            return self.alias_map[low]
        return None

    def resolve_ensembl(self, ensg):
        clean = strip_ensembl_version(ensg)
        return self.ensg_map.get(clean) if clean else None

    def resolve_any(self, token):
        eid = normalize_entrez_scalar(token)
        if eid and (not self.valid_entrez or eid in self.valid_entrez):
            return eid
        eid = self.resolve_ensembl(token)
        if eid:
            return eid
        return self.resolve_symbol(token)

    def resolve_series(self, series, kind="symbol"):
        if kind == "ensembl":
            clean = strip_ensembl_version(series)
            return clean.map(self.ensg_map)
        if kind == "entrez":
            return normalize_entrez_id(series)
        s = series.astype(str).str.strip()
        res = s.str.upper().map(self.sym_map)
        miss = res.isna()
        if miss.any():
            res = res.where(~miss, s.str.lower().map(self.prev_map))
            miss = res.isna()
        if miss.any():
            res = res.where(~miss, s.str.lower().map(self.alias_map))
        return res


def build_symbol_entrez_resolver(store_dir=None):
    """Build resolver combining human_genes/hgnc, hgnc_aliases, and gene_universe."""
    store = Path(store_dir) if store_dir else OUT.parent
    ann = store / "annotations"

    sym_map = {}
    ensg_map = {}
    prev_map = {}
    alias_map = {}
    valid_entrez = set()

    # Load HGNC (prefer protein-coding first so official symbols win over pseudogene collisions)
    hgnc_path = ann / "hgnc.parquet"
    if hgnc_path.exists():
        hgnc = pd.read_parquet(hgnc_path)
        hgnc["entrez_id"] = normalize_entrez_id(hgnc["entrez_id"])
        hgnc = hgnc[hgnc["entrez_id"].notna()].copy()
        if "locus_group" in hgnc.columns:
            hgnc["_pc"] = (hgnc["locus_group"] == "protein-coding gene").astype(int)
            hgnc = hgnc.sort_values("_pc", ascending=False)
        for eid, sym, ensg in zip(hgnc["entrez_id"], hgnc["hgnc_symbol"], hgnc.get("ensembl_id", pd.Series(dtype=str))):
            valid_entrez.add(eid)
            if isinstance(sym, str) and sym.strip():
                sym_map.setdefault(sym.strip().upper(), eid)
            clean_ensg = strip_ensembl_version(ensg)
            if clean_ensg:
                ensg_map.setdefault(clean_ensg, eid)

    uni_path = store / "genes" / "gene_universe.parquet"
    if uni_path.exists():
        uni = pd.read_parquet(uni_path)
        uni["entrez_id"] = normalize_entrez_id(uni["entrez_id"])
        for eid, sym in zip(uni["entrez_id"], uni["symbol"]):
            if eid:
                valid_entrez.add(eid)
                if isinstance(sym, str) and sym.strip():
                    sym_map.setdefault(sym.strip().upper(), eid)

    alias_path = ann / "hgnc_aliases.parquet"
    if alias_path.exists():
        al = pd.read_parquet(alias_path)
        al["entrez_id"] = normalize_entrez_id(al["entrez_id"])
        al = al[al["entrez_id"].notna()]
        for a_low, eid, src in zip(al["alias_lower"], al["entrez_id"], al.get("source", pd.Series("alias", index=al.index))):
            if not isinstance(a_low, str) or not a_low:
                continue
            key = a_low.strip().lower()
            if src == "prev":
                prev_map.setdefault(key, eid)
            else:
                alias_map.setdefault(key, eid)

    return SymbolEntrezResolver(sym_map, ensg_map, prev_map, alias_map, valid_entrez)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_meta(module, sources, notes=""):
    ensure_dirs()
    payload = {
        "module": module,
        "completed_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "notes": notes,
        "sources": {},
    }
    for name, (url, path) in sources.items():
        path = Path(path)
        payload["sources"][name] = {
            "url": url,
            "file": path.name,
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
        }
    target = META / f"{module}.json"
    target.write_text(json.dumps(payload, indent=2))
    print(f"[meta] {target}")
