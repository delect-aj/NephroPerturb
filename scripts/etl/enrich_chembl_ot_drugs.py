"""Tier-1 (Stage P2.1): Open Targets / ChEMBL pure-human clinical drug & renal reference curation.

Joins Open Targets `drug_molecule`, `drug_mechanism_of_action`, `clinical_indication`, and
`disease_names` with `human_genes.parquet` (ENSG -> Entrez ID), L1000/LINCS `compounds.parquet`
(exact InChIKey + salt-stripped InChIKey-14 collision), and our trained structural toxicity model
`tdiki_v2_struct.joblib`.

Outputs:
  - store/annotations/chembl_ot_drugs.parquet         (drug-target structural mapping)
  - store/annotations/clinical_reference_drugs.parquet (SQLite table source, 19k+ / 14k+ small mols)
  - store/annotations/drug_targets_merged.parquet      (Repurposing Hub + ChEMBL/OT merged targets)
"""
import argparse
import json
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "etl"))
from common import OUT, RAW, ensure_dirs, normalize_entrez_id, strip_ensembl_version, write_meta

OT_DRUG_RAW = RAW / "opentargets_drugs"

STAGE_MAP = {
    "APPROVAL": 4,
    "PREAPPROVAL": 4,
    "PHASE_3": 3,
    "PHASE_2_3": 3,
    "PHASE_2": 2,
    "PHASE_1_2": 2,
    "PHASE_1": 1,
    "EARLY_PHASE_1": 1,
    "IND": 0,
    "PRECLINICAL": 0,
    "UNKNOWN": 0,
}

RENAL_IND_KEYWORDS = (
    "kidney", "renal", "nephr", "glomerul", "proteinuria", "albuminuria",
    "polycystic", "alport", "iga", "lupus", "diabetic", "podocyt",
    "anemia", "hyperkalemia", "hypertension", "heart failure", "fabry", "cystin",
)

RENAL_REFERENCE_NAMES = (
    "FINERENONE", "SPARSENTAN", "IPTACOPAN", "ATRASENTAN", "INAXAPLIN",
    "BAXDROSTAT", "ROXADUSTAT", "DAPRODUSTAT", "VADADUSTAT",
    "EMPAGLIFLOZIN", "DAPAGLIFLOZIN", "TOLVAPTAN", "VOCLOSPORIN",
    "PIRFENIDONE", "BARDOXOLONE", "BARDOXOLONE METHYL",
)

STRUCT_DESCRIPTORS = [
    "mw", "logp", "tpsa", "hbd", "hba", "rotb", "qed",
    "lipinski_violations", "fraction_csp3", "ring_count",
    "num_aromatic_rings", "heavy_atom_count", "formal_charge",
    "mol_mr", "pains_count",
]


def _normalize_parent_structure(smiles: str):
    """Strip salts via LargestFragmentChooser -> (canonical_smiles, inchikey, inchikey14, parent_mol)."""
    if not isinstance(smiles, str) or not smiles.strip():
        return None, None, None, None
    from rdkit import Chem
    from rdkit.Chem.MolStandardize import rdMolStandardize

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, None, None, None
    chooser = rdMolStandardize.LargestFragmentChooser()
    pmol = chooser.choose(mol)
    if pmol is None:
        pmol = mol
    try:
        can = Chem.MolToSmiles(pmol, canonical=True)
        ik = Chem.MolToInchiKey(pmol)
        ik14 = ik[:14] if isinstance(ik, str) and len(ik) >= 14 else None
        return can, ik, ik14, pmol
    except Exception:
        return None, None, None, None


def _score_tdiki_struct(mols: list, model_path: Path, feature_names: list[str]) -> np.ndarray:
    """Compute T-DIKI v3 (read-only shared inference) or v2 structural probability."""
    n = len(mols)
    probs = np.full(n, np.nan, dtype=np.float32)
    if not model_path.exists() or n == 0:
        return probs

    v3_bundle_path = model_path.parent / "tdiki_v3_bundle.joblib"
    if v3_bundle_path.exists():
        backend_dir = str(Path(__file__).resolve().parents[2] / "backend")
        if backend_dir not in sys.path:
            sys.path.insert(0, backend_dir)
        from app.engine.tdiki import score_external_compounds  # noqa: E402
        from rdkit import Chem  # noqa: E402

        recs = []
        valid_idx = []
        for i, mol in enumerate(mols):
            if mol is None:
                continue
            try:
                smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
                ik14 = Chem.MolToInchiKey(mol)[:14]
            except Exception:
                continue
            recs.append({"compound_id": f"etl_{i}", "smiles": smi, "inchikey14": ik14})
            valid_idx.append(i)
        if not recs:
            return probs
        scored = score_external_compounds(recs, store_dir=model_path.parent.parent, num_confs=6)
        for orig_i, res in zip(valid_idx, scored):
            val = (res.get("renal_injury_prediction") or {}).get("tdiki_struct")
            if val is not None:
                probs[orig_i] = np.float32(round(float(val), 5))
        return probs

    from rdkit import Chem
    from rdkit.Chem import Crippen, Descriptors, Lipinski, MACCSkeys, QED, rdFingerprintGenerator, rdMolDescriptors
    from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

    params = FilterCatalogParams()
    params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
    pains = FilterCatalog(params)
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

    desc = {c: np.zeros(n, dtype=np.float32) for c in STRUCT_DESCRIPTORS}
    maccs = np.zeros((n, 167), dtype=np.uint8)
    ecfp = np.zeros((n, 2048), dtype=np.uint8)
    valid_idx = []

    for i, mol in enumerate(mols):
        if mol is None:
            continue
        try:
            mw = float(Descriptors.MolWt(mol))
            logp = float(Crippen.MolLogP(mol))
            hbd = int(Lipinski.NumHDonors(mol))
            hba = int(Lipinski.NumHAcceptors(mol))
            desc["mw"][i] = mw
            desc["logp"][i] = logp
            desc["tpsa"][i] = float(rdMolDescriptors.CalcTPSA(mol))
            desc["hbd"][i] = hbd
            desc["hba"][i] = hba
            desc["rotb"][i] = int(Lipinski.NumRotatableBonds(mol))
            desc["qed"][i] = float(QED.qed(mol))
            desc["lipinski_violations"][i] = int(mw > 500) + int(logp > 5) + int(hbd > 5) + int(hba > 10)
            desc["fraction_csp3"][i] = float(rdMolDescriptors.CalcFractionCSP3(mol))
            desc["ring_count"][i] = float(rdMolDescriptors.CalcNumRings(mol))
            desc["num_aromatic_rings"][i] = float(rdMolDescriptors.CalcNumAromaticRings(mol))
            desc["heavy_atom_count"][i] = float(mol.GetNumHeavyAtoms())
            desc["formal_charge"][i] = float(Chem.GetFormalCharge(mol))
            desc["mol_mr"][i] = float(Descriptors.MolMR(mol))
            desc["pains_count"][i] = float(len(pains.GetMatches(mol)))
            maccs[i] = np.frombuffer(MACCSkeys.GenMACCSKeys(mol).ToBitString().encode(), dtype=np.uint8) - ord("0")
            ecfp[i] = np.frombuffer(gen.GetFingerprint(mol).ToBitString().encode(), dtype=np.uint8) - ord("0")
            valid_idx.append(i)
        except Exception:
            continue

    if not valid_idx:
        return probs

    cal = joblib.load(model_path)
    X_full = np.hstack([
        np.column_stack([desc[c] for c in STRUCT_DESCRIPTORS]),
        maccs.astype(np.float32),
        ecfp.astype(np.float32),
    ])
    v_arr = np.array(valid_idx, dtype=np.int64)
    if feature_names and len(feature_names) == X_full.shape[1]:
        X_df = pd.DataFrame(X_full[v_arr], columns=feature_names)
        preds = cal.predict_proba(X_df)[:, 1]
    else:
        preds = cal.predict_proba(X_full[v_arr])[:, 1]
    probs[v_arr] = np.round(preds.astype(np.float32), 5)
    return probs


def _iter_seq(val):
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return []
    if hasattr(val, "tolist"):
        return list(val.tolist())
    if isinstance(val, (list, tuple, set)):
        return list(val)
    return []


def main():
    ap = argparse.ArgumentParser()
    ap.parse_args()
    ensure_dirs()

    store = OUT.parent
    for fn in ("drug_molecule.parquet", "drug_mechanism_of_action.parquet", "clinical_indication.parquet", "disease_names.parquet"):
        if not (OT_DRUG_RAW / fn).exists():
            raise SystemExit(f"missing {OT_DRUG_RAW / fn}")

    mol_df = pd.read_parquet(OT_DRUG_RAW / "drug_molecule.parquet")
    moa_df = pd.read_parquet(OT_DRUG_RAW / "drug_mechanism_of_action.parquet")
    ind_df = pd.read_parquet(OT_DRUG_RAW / "clinical_indication.parquet")
    dis_df = pd.read_parquet(OT_DRUG_RAW / "disease_names.parquet")
    hg_df = pd.read_parquet(OUT / "human_genes.parquet")
    compounds = pd.read_parquet(store / "chem" / "compounds.parquet")

    # ENSG -> (entrez_id, hgnc_symbol)
    hg_df["entrez_id"] = normalize_entrez_id(hg_df["entrez_id"])
    hg_df["ensembl_clean"] = strip_ensembl_version(hg_df["ensembl_id"])
    ens_map = {}
    for _, r in hg_df.sort_values("in_l1000", ascending=False).iterrows():
        ec = r["ensembl_clean"]
        if pd.notna(ec) and str(ec).startswith("ENSG"):
            ens_map.setdefault(str(ec), (str(r["entrez_id"]), str(r["hgnc_symbol"])))

    # Keep small molecules (plus any molecule carrying valid SMILES for clinical coverage)
    mol_df["id"] = mol_df["id"].astype(str)
    mol_df["name"] = mol_df["name"].fillna(mol_df["id"]).astype(str)
    keep_mask = (mol_df["drugType"] == "Small molecule") | mol_df["name"].str.upper().isin(RENAL_REFERENCE_NAMES)
    sm_df = mol_df[keep_mask].drop_duplicates("id").reset_index(drop=True)

    # Expand Open Targets mechanisms of action -> ChEMBL x pure-human ENSG/Entrez
    moa_edges = []
    drug_moa_summary = {}
    for _, r in moa_df.iterrows():
        act = str(r.get("actionType") or "").strip() or None
        moa_txt = str(r.get("mechanismOfAction") or "").strip() or None
        cids = [str(x) for x in _iter_seq(r.get("chemblIds"))]
        t_ensgs = [str(x).split(".")[0] for x in _iter_seq(r.get("targets"))]
        resolved = [ens_map[e] for e in t_ensgs if e in ens_map]
        for cid in cids:
            if cid not in drug_moa_summary:
                drug_moa_summary[cid] = {"action_types": set(), "moas": set(), "entrez": set()}
            if act:
                drug_moa_summary[cid]["action_types"].add(act)
            if moa_txt:
                drug_moa_summary[cid]["moas"].add(moa_txt)
            for eid, sym in resolved:
                drug_moa_summary[cid]["entrez"].add(eid)
                moa_edges.append({
                    "chembl_id": cid,
                    "entrez_id": eid,
                    "hgnc_symbol": sym,
                    "action_type": act,
                    "mechanism_of_action": moa_txt,
                })

    # Map disease indications & retain renal/cardiorenal/metabolic focus + max stage summary
    dis_map = dict(zip(dis_df["id"].astype(str), dis_df["name"].astype(str)))
    ind_df["drugId"] = ind_df["drugId"].astype(str)
    ind_df["disease_name"] = ind_df["diseaseId"].astype(str).map(dis_map).fillna(ind_df["diseaseId"].astype(str))
    ind_df["phase_num"] = ind_df["maxClinicalStage"].astype(str).map(STAGE_MAP).fillna(0).astype(int)
    low_d = ind_df["disease_name"].str.lower()
    ind_df["is_renal_ind"] = low_d.str.contains("|".join(RENAL_IND_KEYWORDS), regex=True, na=False)

    renal_inds = {}
    renal_ind_subset = ind_df[ind_df["is_renal_ind"]].sort_values(["phase_num", "disease_name"], ascending=[False, True])
    for did, grp in renal_ind_subset.groupby("drugId"):
        items = []
        seen = set()
        for _, r in grp.iterrows():
            key = str(r["diseaseId"])
            if key in seen:
                continue
            seen.add(key)
            items.append({"disease_id": key, "disease_name": r["disease_name"], "stage": r["maxClinicalStage"], "phase": int(r["phase_num"])})
            if len(items) >= 15:
                break
        renal_inds[str(did)] = items

    # Build L1000 / compounds lookup indices (exact IK, raw IK14, lowercase name)
    compounds = compounds.copy()
    compounds["pert_id"] = compounds["pert_id"].astype(str)
    compounds["name_lower"] = compounds["pert_iname"].fillna("").astype(str).str.lower().str.strip()
    ik_to_pids = {}
    ik14_to_pids = {}
    name_to_pids = {}
    for _, r in compounds.iterrows():
        pid = r["pert_id"]
        ik = str(r.get("inchikey") or "").strip()
        ik14 = str(r.get("inchikey14") or "").strip()
        nl = str(r.get("name_lower") or "").strip()
        if ik and ik != "None":
            ik_to_pids.setdefault(ik, []).append(pid)
        if ik14 and ik14 != "None":
            ik14_to_pids.setdefault(ik14, []).append(pid)
        if nl and nl != "none":
            name_to_pids.setdefault(nl, []).append(pid)

    # Normalize chemical structures & score T-DIKI v2 structure expert
    can_smiles_list, ik_norm_list, ik14_norm_list, pmols = [], [], [], []
    for _, r in sm_df.iterrows():
        raw_smi = r.get("canonicalSmiles")
        can, ik, ik14, pmol = _normalize_parent_structure(raw_smi)
        if not ik and isinstance(r.get("inchiKey"), str) and len(r["inchiKey"]) >= 14:
            ik = r["inchiKey"]
            ik14 = ik[:14]
        can_smiles_list.append(can or (raw_smi if isinstance(raw_smi, str) else None))
        ik_norm_list.append(ik)
        ik14_norm_list.append(ik14)
        pmols.append(pmol)

    struct_parquet = store / "chem" / "tdiki_v2_struct.parquet"
    feat_names = []
    if struct_parquet.exists():
        import pyarrow.parquet as pq
        feat_names = [c for c in pq.read_schema(struct_parquet).names if c != "pert_id"]
    tdiki_probs = _score_tdiki_struct(pmols, store / "models" / "tdiki_v2_struct.joblib", feat_names)

    # Collide each ChEMBL drug against L1000 compounds
    clin_rows = []
    matched_count = 0
    for idx, r in sm_df.iterrows():
        cid = r["id"]
        dname = r["name"]
        raw_ik = str(r.get("inchiKey") or "").strip() or None
        raw_ik14 = raw_ik[:14] if raw_ik and len(raw_ik) >= 14 else None
        norm_ik = ik_norm_list[idx]
        norm_ik14 = ik14_norm_list[idx]

        pids = []
        if raw_ik and raw_ik in ik_to_pids:
            pids.extend(ik_to_pids[raw_ik])
        if norm_ik and norm_ik in ik_to_pids:
            pids.extend(ik_to_pids[norm_ik])
        if norm_ik14 and norm_ik14 in ik14_to_pids:
            pids.extend(ik14_to_pids[norm_ik14])
        if raw_ik14 and raw_ik14 in ik14_to_pids:
            pids.extend(ik14_to_pids[raw_ik14])
        if not pids:
            nm_l = dname.lower().strip()
            if nm_l in name_to_pids:
                pids.extend(name_to_pids[nm_l])
        pids = list(dict.fromkeys(pids))
        if pids:
            matched_count += 1

        stage_str = str(r.get("maximumClinicalStage") or "UNKNOWN")
        phase_int = int(STAGE_MAP.get(stage_str, 0))
        is_app = int(stage_str in {"APPROVAL", "PREAPPROVAL"})
        msum = drug_moa_summary.get(cid, {})
        act_str = "; ".join(sorted(msum.get("action_types", []))) or None
        targets_sorted = sorted(msum.get("entrez", []))
        r_inds = renal_inds.get(cid, [])
        tp = float(tdiki_probs[idx]) if np.isfinite(tdiki_probs[idx]) else None

        clin_rows.append({
            "chembl_id": cid,
            "drug_name": dname,
            "inchikey": norm_ik or raw_ik,
            "inchikey14": norm_ik14 or raw_ik14,
            "canonical_smiles": can_smiles_list[idx],
            "max_clinical_phase": phase_int,
            "is_approved": is_app,
            "action_type": act_str,
            "targets_entrez_json": json.dumps(targets_sorted),
            "renal_indications_json": json.dumps(r_inds),
            "tdiki_struct_prob": tp,
            "has_perturbation_profile": int(len(pids) > 0),
            "matched_pert_ids_json": json.dumps(pids),
        })

    clin_df = pd.DataFrame(clin_rows)
    clin_df.to_parquet(OUT / "clinical_reference_drugs.parquet", index=False)

    # Also build chembl_ot_drugs.parquet (long target-drug structural join table)
    clin_meta = clin_df[[
        "chembl_id", "drug_name", "inchikey", "inchikey14", "canonical_smiles",
        "max_clinical_phase", "is_approved", "tdiki_struct_prob", "has_perturbation_profile", "matched_pert_ids_json",
    ]]
    edges_df = pd.DataFrame(moa_edges).drop_duplicates(["chembl_id", "entrez_id", "action_type"])
    chembl_ot = edges_df.merge(clin_meta, on="chembl_id", how="inner")
    chembl_ot.to_parquet(OUT / "chembl_ot_drugs.parquet", index=False)

    # Build drug_targets_merged.parquet (LINCS Repurposing Hub + Open Targets / ChEMBL InChIKey-14/name collisions)
    merged_rows = []
    hub_path = OUT / "drug_targets_hub.parquet"
    if hub_path.exists():
        hub = pd.read_parquet(hub_path)
        for _, r in hub.iterrows():
            merged_rows.append({
                "pert_id": None,
                "inchikey14": None,
                "pert_iname_lower": str(r["pert_iname_lower"]).strip().lower(),
                "entrez_id": str(r["entrez_id"]),
                "target_symbol": str(r.get("target_symbol") or ""),
                "action_type": r.get("moa"),
                "source": "repurposing_hub",
            })

    clin_lk = clin_df.set_index("chembl_id")[["drug_name", "inchikey14", "matched_pert_ids_json"]].to_dict("index")
    for _, r in chembl_ot.iterrows():
        cid = r["chembl_id"]
        cm = clin_lk.get(cid, {})
        pids = json.loads(cm.get("matched_pert_ids_json") or "[]")
        act = r.get("action_type") or r.get("mechanism_of_action")
        nm_l = str(cm.get("drug_name") or "").lower().strip()
        ik14 = cm.get("inchikey14")
        if pids:
            for pid in pids:
                merged_rows.append({
                    "pert_id": pid,
                    "inchikey14": ik14,
                    "pert_iname_lower": nm_l,
                    "entrez_id": str(r["entrez_id"]),
                    "target_symbol": str(r["hgnc_symbol"]),
                    "action_type": act,
                    "source": "open_targets",
                })
        elif ik14:
            merged_rows.append({
                "pert_id": None,
                "inchikey14": ik14,
                "pert_iname_lower": nm_l,
                "entrez_id": str(r["entrez_id"]),
                "target_symbol": str(r["hgnc_symbol"]),
                "action_type": act,
                "source": "open_targets",
            })

    merged_df = pd.DataFrame(merged_rows).drop_duplicates(subset=["pert_id", "inchikey14", "pert_iname_lower", "entrez_id"])
    merged_df.to_parquet(OUT / "drug_targets_merged.parquet", index=False)

    # Positive control spot check for modern clinical renal drugs
    ref_hits = clin_df[clin_df["drug_name"].str.upper().isin(RENAL_REFERENCE_NAMES)]
    print(f"[OT drugs] clinical_reference_drugs={len(clin_df)} | approved={int(clin_df['is_approved'].sum())} "
          f"| with_L1000_collision={matched_count} | chembl_ot_edges={len(chembl_ot)} | merged_targets={len(merged_df)}")
    print("[OT drugs] renal ref drugs:", len(ref_hits), ref_hits[["chembl_id", "drug_name", "max_clinical_phase", "tdiki_struct_prob", "has_perturbation_profile"]].to_string(index=False))

    write_meta(
        "enrich_chembl_ot_drugs",
        {
            "ot_drug_molecule": ("ftp.ebi.ac.uk/pub/databases/opentargets/platform/latest/output/drug_molecule", OT_DRUG_RAW / "drug_molecule.parquet"),
            "ot_drug_moa": ("ftp.ebi.ac.uk/pub/databases/opentargets/platform/latest/output/drug_mechanism_of_action", OT_DRUG_RAW / "drug_mechanism_of_action.parquet"),
            "ot_clinical_indication": ("ftp.ebi.ac.uk/pub/databases/opentargets/platform/latest/output/clinical_indication", OT_DRUG_RAW / "clinical_indication.parquet"),
        },
        notes=f"clinical_reference_drugs={len(clin_df)}; L1000_collisions={matched_count}; chembl_ot_edges={len(chembl_ot)}; tdiki_struct scored via tdiki_v2_struct.joblib",
    )


if __name__ == "__main__":
    main()
