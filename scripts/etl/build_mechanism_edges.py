#!/usr/bin/env python
"""Incremental edge-level mechanism & bioactivity builder (Open Targets / ChEMBL / user activity tables).

Preserves full stereochemical InChIKey (27-char), per-target action_type,
normalized direction_class, assay/endpoint metadata, and source provenance
WITHOUT collapsing opposing actions across sources or targets, and WITHOUT
inferring inhibitor/activator direction from binding numbers (IC50/Ki/Kd) alone.

Can inject ONLY the additive `target_mechanism_edges` table into existing
`store/nephroperturb.db` and `store_lite/nephroperturb.db` without touching
any existing table or re-running full ETL.
"""
from __future__ import annotations

import argparse
import json
import sqlite3
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts" / "etl"))
from common import OUT, RAW, ensure_dirs, strip_ensembl_version  # noqa: E402

OT_DRUG_RAW = RAW / "opentargets_drugs"

# Strict mapping: only explicit functional pharmacology terms map to activator/inhibitor/modulator.
# Pure binding terms ("BINDING AGENT", "IC50", "KI", "KD") remain "unknown".
ACTIVATOR_ACTIONS = {
    "AGONIST", "PARTIAL AGONIST", "ACTIVATOR", "OPENER",
    "POSITIVE ALLOSTERIC MODULATOR", "POSITIVE MODULATOR",
    "STABILISER", "STABILIZER", "INDUCER",
}
INHIBITOR_ACTIONS = {
    "INHIBITOR", "ANTAGONIST", "BLOCKER", "INVERSE AGONIST",
    "NEGATIVE ALLOSTERIC MODULATOR", "NEGATIVE MODULATOR",
    "ANTISENSE INHIBITOR", "RNAI INHIBITOR", "DEGRADER",
    "SEQUESTERING AGENT", "DISRUPTING AGENT",
}
MODULATOR_ACTIONS = {
    "MODULATOR", "ALLOSTERIC MODULATOR", "AGONIST; ANTAGONIST",
    "ANTAGONIST; PARTIAL AGONIST", "CROSS-LINKING AGENT",
}


def normalize_action_direction(action_type: str | None) -> str:
    if not isinstance(action_type, str) or not action_type.strip():
        return "unknown"
    norm = action_type.strip().upper()
    if norm in ACTIVATOR_ACTIONS:
        return "activator"
    if norm in INHIBITOR_ACTIONS:
        return "inhibitor"
    if norm in MODULATOR_ACTIONS:
        return "modulator"
    # Multi-label semicolon strings: check if mixed activator+inhibitor -> conflicting/modulator
    parts = {p.strip() for p in norm.split(";") if p.strip()}
    if len(parts) > 1:
        dirs = {normalize_action_direction(p) for p in parts}
        dirs.discard("unknown")
        if len(dirs) == 1:
            return next(iter(dirs))
        if len(dirs) > 1:
            return "conflicting"
    return "unknown"


def _stereo_specified_from_smiles(smiles: str | None) -> int | None:
    if not isinstance(smiles, str) or not smiles.strip():
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    chiral = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
    if any(tag == "?" for _, tag in chiral):
        return 0
    for bond in mol.GetBonds():
        if bond.GetBondType() == Chem.BondType.DOUBLE and bond.GetStereo() == Chem.BondStereo.STEREOANY:
            return 0
    return 1


def _to_seq(v) -> list:
    if v is None:
        return []
    if hasattr(v, "tolist"):
        return list(v.tolist())
    if isinstance(v, (list, tuple, set)):
        return list(v)
    return [v]


def build_ot_mechanism_edges(ann_dir: Path = OUT) -> pd.DataFrame:
    hg = pd.read_parquet(ann_dir / "human_genes.parquet")
    ensg_to_gene = {}
    sym_to_gene = {}
    for row in hg.itertuples(index=False):
        eid = str(row.entrez_id)
        sym = str(row.hgnc_symbol)
        if getattr(row, "ensembl_id", None):
            ensg_to_gene[str(row.ensembl_id).split(".")[0]] = (eid, sym)
        sym_to_gene[sym.upper()] = (eid, sym)

    moa_path = OT_DRUG_RAW / "drug_mechanism_of_action.parquet"
    mol_path = OT_DRUG_RAW / "drug_molecule.parquet"
    if not moa_path.exists() or not mol_path.exists():
        raise FileNotFoundError(f"Missing Open Targets drug raw files under {OT_DRUG_RAW}")

    moa = pd.read_parquet(moa_path)
    mol = pd.read_parquet(mol_path)
    mol_map = mol.set_index("id").to_dict("index")

    rows = []
    for rec in moa.itertuples(index=False):
        cids = [str(x) for x in _to_seq(rec.chemblIds) if x]
        t_ensgs = [strip_ensembl_version(str(x)) for x in _to_seq(rec.targets) if x]
        action_raw = None if pd.isna(rec.actionType) else str(rec.actionType).strip()
        moa_desc = None if pd.isna(rec.mechanismOfAction) else str(rec.mechanismOfAction).strip()
        target_type = None if pd.isna(rec.targetType) else str(rec.targetType).strip()
        direction = normalize_action_direction(action_raw)

        for cid in cids:
            m = mol_map.get(cid, {})
            dname = m.get("name")
            smiles = m.get("canonicalSmiles")
            ik = m.get("inchiKey")
            ik = str(ik).strip().upper() if isinstance(ik, str) and ik.strip() else None
            ik14 = ik[:14] if ik and len(ik) >= 14 else None
            stereo_ok = _stereo_specified_from_smiles(smiles)
            phase = m.get("maximumClinicalStage")
            drug_type = m.get("drugType")
            for ensg in t_ensgs:
                ginfo = ensg_to_gene.get(ensg)
                if not ginfo:
                    continue
                eid, sym = ginfo
                rows.append({
                    "chembl_id": cid,
                    "compound_name": None if pd.isna(dname) else str(dname),
                    "inchikey": ik,
                    "inchikey14": ik14,
                    "canonical_smiles": None if pd.isna(smiles) else str(smiles),
                    "stereo_specified": stereo_ok,
                    "drug_type": None if pd.isna(drug_type) else str(drug_type),
                    "max_clinical_stage": None if pd.isna(phase) else str(phase),
                    "entrez_id": eid,
                    "hgnc_symbol": sym,
                    "ensembl_id": ensg,
                    "species": "Homo sapiens",
                    "target_type": target_type,
                    "action_type": action_raw,
                    "direction_class": direction,
                    "mechanism_of_action": moa_desc,
                    "assay_type": "curated_mechanism_of_action",
                    "endpoint_type": "MOA",
                    "relation": None,
                    "value": None,
                    "units": None,
                    "is_drug_level_moa": 0,
                    "source": "OpenTargets_ChEMBL_MoA",
                    "source_ref": f"chembl:{cid}|ensg:{ensg}",
                })

    df = pd.DataFrame(rows)
    if df.empty:
        return df
    # Preserve distinct (compound, target, action_type, source) edges without collapsing conflicts
    df = df.drop_duplicates(
        subset=["chembl_id", "inchikey", "entrez_id", "action_type", "mechanism_of_action", "endpoint_type", "source"]
    ).reset_index(drop=True)
    return df


def load_external_activity_table(path: Path, ann_dir: Path = OUT) -> pd.DataFrame:
    """Parse an optional user/ChEMBL bioactivity CSV/TSV/Parquet preserving raw endpoints & sources."""
    hg = pd.read_parquet(ann_dir / "human_genes.parquet")
    sym_to_gene = {str(r.hgnc_symbol).upper(): (str(r.entrez_id), str(r.hgnc_symbol), r.ensembl_id) for r in hg.itertuples(index=False)}
    if path.suffix.lower() == ".parquet":
        raw = pd.read_parquet(path)
    else:
        sep = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
        raw = pd.read_csv(path, sep=sep, dtype=str)

    rows = []
    for i, r in raw.iterrows():
        sym_raw = str(r.get("hgnc_symbol") or r.get("target_symbol") or r.get("target") or "").strip().upper()
        ginfo = sym_to_gene.get(sym_raw)
        if not ginfo:
            continue
        eid, sym, ensg = ginfo
        smi = r.get("canonical_smiles") or r.get("smiles")
        ik = r.get("inchikey")
        if (not isinstance(ik, str) or not ik.strip()) and isinstance(smi, str) and smi.strip():
            mol = Chem.MolFromSmiles(smi.strip())
            if mol is not None:
                ik = Chem.MolToInchiKey(mol)
                smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
        ik = str(ik).strip().upper() if isinstance(ik, str) and ik.strip() else None
        ik14 = ik[:14] if ik and len(ik) >= 14 else None
        action_raw = r.get("action_type")
        action_raw = str(action_raw).strip() if isinstance(action_raw, str) and action_raw.strip() else None
        val_raw = r.get("value") or r.get("standard_value")
        try:
            val_num = float(val_raw) if val_raw is not None and str(val_raw).strip() != "" else None
        except Exception:
            val_num = None
        rows.append({
            "chembl_id": r.get("chembl_id") or r.get("compound_id") or f"EXT_{i}",
            "compound_name": r.get("compound_name") or r.get("name"),
            "inchikey": ik,
            "inchikey14": ik14,
            "canonical_smiles": smi,
            "stereo_specified": _stereo_specified_from_smiles(smi),
            "drug_type": r.get("drug_type"),
            "max_clinical_stage": r.get("max_clinical_stage"),
            "entrez_id": eid,
            "hgnc_symbol": sym,
            "ensembl_id": ensg,
            "species": str(r.get("species") or "Homo sapiens"),
            "target_type": str(r.get("target_type") or "SINGLE PROTEIN"),
            "action_type": action_raw,
            "direction_class": normalize_action_direction(action_raw),
            "mechanism_of_action": r.get("mechanism_of_action"),
            "assay_type": str(r.get("assay_type") or "functional_or_binding"),
            "endpoint_type": str(r.get("endpoint_type") or r.get("standard_type") or "UNKNOWN").upper(),
            "relation": r.get("relation") or r.get("standard_relation") or "=",
            "value": val_num,
            "units": r.get("units") or r.get("standard_units"),
            "is_drug_level_moa": 0,
            "source": str(r.get("source") or path.name),
            "source_ref": str(r.get("source_ref") or r.get("assay_id") or f"row:{i}"),
        })
    return pd.DataFrame(rows)


def inject_table_sqlite(df: pd.DataFrame, db_path: Path) -> None:
    if not db_path.exists():
        raise FileNotFoundError(db_path)
    con = sqlite3.connect(str(db_path), timeout=30.0)
    try:
        con.execute("DROP TABLE IF EXISTS target_mechanism_edges")
        df.to_sql("target_mechanism_edges", con, if_exists="replace", index=False, method="multi", chunksize=2000)
        con.execute("CREATE INDEX IF NOT EXISTS idx_tme_entrez ON target_mechanism_edges(entrez_id)")
        con.execute("CREATE INDEX IF NOT EXISTS idx_tme_symbol ON target_mechanism_edges(hgnc_symbol)")
        con.execute("CREATE INDEX IF NOT EXISTS idx_tme_ik ON target_mechanism_edges(inchikey)")
        con.execute("CREATE INDEX IF NOT EXISTS idx_tme_ik14 ON target_mechanism_edges(inchikey14)")
        con.commit()
    finally:
        con.close()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chembl-activity-file", type=Path, default=None)
    ap.add_argument("--inject-db", action="store_true", help="Incrementally add target_mechanism_edges to store/ and store_lite/ SQLite")
    args = ap.parse_args()

    ensure_dirs()
    df = build_ot_mechanism_edges(OUT)
    if args.chembl_activity_file and args.chembl_activity_file.exists():
        ext = load_external_activity_table(args.chembl_activity_file, OUT)
        if not ext.empty:
            df = pd.concat([df, ext], ignore_index=True)

    out_pq = OUT / "target_mechanism_edges.parquet"
    dir_counts = df["direction_class"].value_counts().to_dict() if not df.empty else {}
    df.to_parquet(out_pq, index=False)
    print(f"[mechanism_edges] wrote {len(df)} edges to {out_pq} "
          f"(directions={dir_counts})")

    if args.inject_db:
        for db in (ROOT / "store" / "nephroperturb.db", ROOT / "store_lite" / "nephroperturb.db"):
            if db.exists():
                inject_table_sqlite(df, db)
                print(f"[mechanism_edges] injected table into {db}")


if __name__ == "__main__":
    main()
