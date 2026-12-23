#!/usr/bin/env python
"""Pure-human (Homo sapiens, Taxon 9606) renal tubular transporter QSAR sub-models
for T-DIKI v3.

Fetches curated human bioactivity records via PubChem BioAssay PUG-REST (which
aggregates ChEMBL + PubChem confirmatory assays) strictly locked to verified
Homo sapiens UniProt accessions and NCBI Entrez GeneIDs:
  Basolateral uptake : OAT1 (SLC22A6, 9356), OAT3 (SLC22A8, 9376), OCT2 (SLC22A2, 6582)
  Apical efflux      : MATE1 (SLC47A1, 55244), MDR1/P-gp (ABCB1, 5243), BCRP (ABCG2, 9429)

Anti-leakage guarantee:
  When scoring DIRIL (or any evaluation compound) whose InChIKey-14 overlaps with
  a transporter's training set, predictions are strictly generated from the
  5-fold GroupKFold(InChIKey-14) holdout estimator that never saw that scaffold.
"""
from __future__ import annotations

import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Sequence

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdFingerprintGenerator, rdMolDescriptors
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

RDLogger.DisableLog("rdApp.*")

try:
    from .common import OUT, RAW, ensure_dirs, write_meta  # noqa: E402
except ImportError:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from common import OUT, RAW, ensure_dirs, write_meta  # noqa: E402

PUBCHEM_REST = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"

# Strictly locked to Homo sapiens (NCBI Taxon 9606) UniProt + Entrez GeneID
RENAL_TRANSPORTERS: dict[str, dict[str, str]] = {
    "OAT1": {"gene": "SLC22A6", "gene_id": "9356", "uniprot": "Q4U2R8", "role": "uptake"},
    "OAT3": {"gene": "SLC22A8", "gene_id": "9376", "uniprot": "Q8TCC7", "role": "uptake"},
    "OCT2": {"gene": "SLC22A2", "gene_id": "6582", "uniprot": "O15244", "role": "uptake"},
    "MATE1": {"gene": "SLC47A1", "gene_id": "55244", "uniprot": "Q96FL8", "role": "efflux"},
    "PGP": {"gene": "ABCB1", "gene_id": "5243", "uniprot": "P08183", "role": "efflux"},
    "BCRP": {"gene": "ABCG2", "gene_id": "9429", "uniprot": "Q9UNQ0", "role": "efflux"},
}

TRANSPORTER_CACHE = RAW / "pubchem_renal_transporters_9606.parquet"
TRANSPORTER_BUNDLE = OUT.parent / "models" / "tdiki_v3_transporters.joblib"


def _http_json(url: str, data: bytes | None = None, retries: int = 4) -> dict:
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                url,
                data=data,
                headers={"Accept": "application/json", "User-Agent": "NephroPerturb/3.0"},
            )
            with urllib.request.urlopen(req, timeout=60) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception as exc:
            last_err = exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"PubChem request failed for {url}: {last_err}")


def _parse_outcome_and_value(outcome: str, val_str: str, act_name: str) -> int | None:
    out = outcome.strip().lower()
    act = act_name.strip().upper()
    val = None
    if val_str:
        try:
            val = float(val_str)
        except ValueError:
            val = None

    if out == "active":
        return 1
    if out == "inactive":
        return 0
    # Some ChEMBL-derived literature rows report Outcome="Unspecified" with explicit IC50/Ki/Km [uM]
    if val is not None and any(k in act for k in ("IC50", "KI", "EC50", "KD", "KM")):
        if val <= 25.0:
            return 1
        if val >= 100.0:
            return 0
    return None


def _batch_fetch_smiles(cids: list[str], batch_size: int = 400) -> dict[str, str]:
    cid2smi: dict[str, str] = {}
    for start in range(0, len(cids), batch_size):
        chunk = cids[start:start + batch_size]
        body = urllib.parse.urlencode({"cid": ",".join(chunk)}).encode("utf-8")
        try:
            res = _http_json(f"{PUBCHEM_REST}/compound/cid/property/IsomericSMILES/JSON", data=body)
            for p in res.get("PropertyTable", {}).get("Properties", []):
                smi = p.get("IsomericSMILES") or p.get("SMILES") or p.get("ConnectivitySMILES")
                if smi and p.get("CID") is not None:
                    cid2smi[str(p["CID"])] = str(smi)
        except Exception as exc:
            print(f"  [warn] PubChem SMILES batch {start}..{start + len(chunk)} failed: {exc}", flush=True)
        time.sleep(0.25)
    return cid2smi


def fetch_transporter_activities(max_per_class_hts: int = 2000) -> pd.DataFrame:
    """Fetch & curate 100% human renal transporter bioactivities via PubChem PUG-REST."""
    rng = np.random.default_rng(20261119)
    raw_rows = []

    for tname, meta in RENAL_TRANSPORTERS.items():
        url = f"{PUBCHEM_REST}/assay/target/accession/{meta['uniprot']}/concise/JSON"
        payload = _http_json(url)
        cols = payload.get("Table", {}).get("Columns", {}).get("Column", [])
        col_idx = {c: i for i, c in enumerate(cols)}
        rows = payload.get("Table", {}).get("Row", [])

        t_recs = []
        for r in rows:
            cell = r.get("Cell", [])
            if len(cell) <= col_idx.get("Target GeneID", 5):
                continue
            gid = str(cell[col_idx["Target GeneID"]]).strip()
            if gid and gid != meta["gene_id"]:
                continue
            cid = str(cell[col_idx["CID"]]).strip()
            if not cid:
                continue
            outcome = str(cell[col_idx["Activity Outcome"]]).strip()
            val_str = str(cell[col_idx.get("Activity Value [uM]", 6)]).strip()
            act_name = str(cell[col_idx.get("Activity Name", 7)]).strip()
            lbl = _parse_outcome_and_value(outcome, val_str, act_name)
            if lbl is None:
                continue
            t_recs.append({
                "transporter": tname,
                "gene": meta["gene"],
                "gene_id": meta["gene_id"],
                "role": meta["role"],
                "uniprot": meta["uniprot"],
                "cid": cid,
                "has_quant": int(bool(val_str)),
                "label": int(lbl),
            })

        t_df = pd.DataFrame(t_recs)
        if t_df.empty:
            print(f"[pubchem] {tname}: 0 valid records", flush=True)
            continue

        # Deduplicate per CID first before capping large HTS targets (ABCB1/ABCG2)
        t_agg = (
            t_df.groupby(["transporter", "gene", "gene_id", "role", "uniprot", "cid"], as_index=False)
            .agg(pos_frac=("label", "mean"), has_quant=("has_quant", "max"), n_records=("label", "count"))
        )
        t_agg = t_agg[(t_agg["pos_frac"] >= 0.6) | (t_agg["pos_frac"] <= 0.4)].copy()
        t_agg["label"] = (t_agg["pos_frac"] >= 0.6).astype(int)

        if len(t_agg) > 2 * max_per_class_hts:
            # Prioritize quantitative confirmatory compounds, then deterministic balanced sample
            kept_parts = []
            for lbl_val in (1, 0):
                sub = t_agg[t_agg["label"] == lbl_val]
                quant = sub[sub["has_quant"] == 1]
                nonq = sub[sub["has_quant"] == 0]
                if len(quant) >= max_per_class_hts:
                    sel = quant.iloc[rng.choice(len(quant), size=max_per_class_hts, replace=False)]
                else:
                    need = min(len(nonq), max_per_class_hts - len(quant))
                    extra = nonq.iloc[rng.choice(len(nonq), size=need, replace=False)] if need > 0 else nonq.iloc[:0]
                    sel = pd.concat([quant, extra], ignore_index=True)
                kept_parts.append(sel)
            t_agg = pd.concat(kept_parts, ignore_index=True)

        print(f"[pubchem] {tname} ({meta['gene']}): curated_cids={len(t_agg)} "
              f"(pos={int(t_agg['label'].sum())})", flush=True)
        raw_rows.append(t_agg)

    df = pd.concat(raw_rows, ignore_index=True)
    unique_cids = sorted(df["cid"].unique().tolist())
    print(f"[pubchem] resolving SMILES for {len(unique_cids)} unique CIDs...", flush=True)
    cid2smi = _batch_fetch_smiles(unique_cids)
    df["canonical_smiles"] = df["cid"].map(cid2smi)
    df = df.dropna(subset=["canonical_smiles"]).copy()

    # Standardize SMILES -> parent fragment InChIKey-14 and deduplicate per (transporter, inchikey14)
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from chem_3d_features import standardize_mol  # noqa: E402

    iks, clean_smis = [], []
    for smi in df["canonical_smiles"]:
        mol = standardize_mol(smi)
        if mol is None:
            iks.append(None)
            clean_smis.append(None)
        else:
            iks.append(Chem.MolToInchiKey(mol)[:14])
            clean_smis.append(Chem.MolToSmiles(mol))
    df["inchikey14"] = iks
    df["std_smiles"] = clean_smis
    df = df.dropna(subset=["inchikey14", "std_smiles"]).copy()

    agg = (
        df.groupby(["transporter", "gene", "role", "inchikey14"], as_index=False)
        .agg(
            std_smiles=("std_smiles", "first"),
            pos_frac=("label", "mean"),
            n_records=("n_records", "sum"),
        )
    )
    agg = agg[(agg["pos_frac"] >= 0.6) | (agg["pos_frac"] <= 0.4)].copy()
    agg["label"] = (agg["pos_frac"] >= 0.6).astype(int)
    agg["ncbi_taxon_id"] = 9606
    return agg.reset_index(drop=True)


def load_or_fetch_transporters(force: bool = False) -> pd.DataFrame:
    ensure_dirs()
    if TRANSPORTER_CACHE.exists() and not force:
        return pd.read_parquet(TRANSPORTER_CACHE)
    df = fetch_transporter_activities()
    df.to_parquet(TRANSPORTER_CACHE, index=False)
    write_meta(
        "enrich_renal_transporters",
        {"pubchem_9606_transporters": ("https://pubchem.ncbi.nlm.nih.gov/rest/pug", TRANSPORTER_CACHE)},
        notes="100% Homo sapiens (9606) renal transporter bioactivities (OAT1/OAT3/OCT2/MATE1/P-gp/BCRP)",
    )
    return df


def _featurize_smiles_for_transporter(smiles_list: Sequence[str | None]) -> np.ndarray:
    """Fast 1024-bit ECFP4 + 8 core physicochemical features for transporter QSAR."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from chem_3d_features import compute_ion_trapping_features, standardize_mol  # noqa: E402

    fpgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
    n = len(smiles_list)
    X = np.zeros((n, 1024 + 8), dtype=np.float32)
    for i, smi in enumerate(smiles_list):
        mol = standardize_mol(smi)
        if mol is None:
            continue
        bits = np.frombuffer(fpgen.GetFingerprint(mol).ToBitString().encode(), dtype=np.uint8) - ord("0")
        ion = compute_ion_trapping_features(mol)
        phys = np.array([
            Descriptors.MolWt(mol) / 500.0,
            Crippen.MolLogP(mol),
            rdMolDescriptors.CalcTPSA(mol) / 100.0,
            rdMolDescriptors.CalcNumHBD(mol),
            rdMolDescriptors.CalcNumHBA(mol),
            ion["ph74_net_charge"],
            ion["ph60_net_charge"],
            rdMolDescriptors.CalcFractionCSP3(mol),
        ], dtype=np.float32)
        X[i, :1024] = bits
        X[i, 1024:] = np.nan_to_num(phys, nan=0.0)
    return X


class RenalTransporterEnsemble:
    """6-transporter pure-human QSAR predictor with strict InChIKey-14 holdout lookup."""

    def __init__(self, models_by_t: dict, fold_map_by_t: dict, cv_auroc: dict):
        self.models_by_t = models_by_t
        self.fold_map_by_t = fold_map_by_t
        self.cv_auroc = cv_auroc

    @classmethod
    def fit(cls, df: pd.DataFrame) -> "RenalTransporterEnsemble":
        models_by_t = {}
        fold_map_by_t = {}
        cv_auroc = {}
        for tname in RENAL_TRANSPORTERS:
            sub = df[df["transporter"] == tname].reset_index(drop=True)
            if len(sub) < 40 or sub["label"].nunique() < 2:
                continue
            X = _featurize_smiles_for_transporter(sub["std_smiles"].tolist())
            y = sub["label"].to_numpy()
            groups = sub["inchikey14"].to_numpy()
            n_splits = min(5, sub["inchikey14"].nunique())
            gkf = GroupKFold(n_splits=n_splits)

            fold_clfs = []
            ik_to_fold = {}
            oof = np.zeros(len(y), dtype=np.float64)
            for f_idx, (tr, te) in enumerate(gkf.split(X, y, groups)):
                clf = Pipeline([
                    ("scale", StandardScaler()),
                    ("clf", LogisticRegression(
                        penalty="l2", C=0.05, class_weight="balanced",
                        max_iter=2000, random_state=20261119,
                    )),
                ])
                clf.fit(X[tr], y[tr])
                fold_clfs.append(clf)
                oof[te] = clf.predict_proba(X[te])[:, 1]
                for ik in groups[te]:
                    ik_to_fold[str(ik)] = f_idx

            auc = float(roc_auc_score(y, oof))
            models_by_t[tname] = fold_clfs
            fold_map_by_t[tname] = ik_to_fold
            cv_auroc[tname] = {"n": int(len(sub)), "pos": int(y.sum()), "oof_auroc": round(auc, 4)}
            print(f"[transporter-qsar] {tname}: n={len(sub)} pos={int(y.sum())} "
                  f"5-fold GroupKFold AUROC={auc:.4f}", flush=True)
        return cls(models_by_t, fold_map_by_t, cv_auroc)

    def predict_features(
        self,
        smiles_list: Sequence[str | None],
        inchikey14_list: Sequence[str | None] | None = None,
        anti_leakage_holdout: bool = True,
    ) -> pd.DataFrame:
        X = _featurize_smiles_for_transporter(smiles_list)
        n = len(smiles_list)
        iks = [str(k)[:14].upper() if k else "" for k in (inchikey14_list or [""] * n)]

        probs = {}
        for tname in RENAL_TRANSPORTERS:
            clfs = self.models_by_t.get(tname)
            if not clfs:
                probs[f"tr_{tname.lower()}"] = np.full(n, 0.5, dtype=np.float32)
                continue
            fold_preds = np.column_stack([c.predict_proba(X)[:, 1] for c in clfs])
            out_p = np.mean(fold_preds, axis=1)
            if anti_leakage_holdout:
                fmap = self.fold_map_by_t.get(tname, {})
                for i, ik in enumerate(iks):
                    if ik and ik in fmap:
                        out_p[i] = fold_preds[i, fmap[ik]]
            probs[f"tr_{tname.lower()}"] = out_p.astype(np.float32)

        df = pd.DataFrame(probs)
        uptake_max = np.maximum.reduce([df["tr_oat1"], df["tr_oat3"], df["tr_oct2"]])
        uptake_mean = (df["tr_oat1"] + df["tr_oat3"] + df["tr_oct2"]) / 3.0
        efflux_max = np.maximum.reduce([df["tr_mate1"], df["tr_pgp"], df["tr_bcrp"]])
        efflux_mean = (df["tr_mate1"] + df["tr_pgp"] + df["tr_bcrp"]) / 3.0

        df["tr_uptake_max"] = uptake_max.astype(np.float32)
        df["tr_uptake_mean"] = uptake_mean.astype(np.float32)
        df["tr_efflux_max"] = efflux_max.astype(np.float32)
        df["tr_efflux_mean"] = efflux_mean.astype(np.float32)
        df["tr_pt_accum_risk"] = (uptake_max * (0.5 + 0.5 * efflux_max)).astype(np.float32)
        df["tr_oat_vs_oct_bias"] = (np.maximum(df["tr_oat1"], df["tr_oat3"]) - df["tr_oct2"]).astype(np.float32)
        return df


def get_or_train_transporter_ensemble(
    force_refetch: bool = False,
    force_retrain: bool = False,
) -> RenalTransporterEnsemble:
    if TRANSPORTER_BUNDLE.exists() and not force_refetch and not force_retrain:
        try:
            obj = joblib.load(TRANSPORTER_BUNDLE)
            if isinstance(obj, dict) and "models_by_t" in obj:
                return RenalTransporterEnsemble(**obj)
            if hasattr(obj, "models_by_t"):
                return obj
        except AttributeError:
            pass
    df = load_or_fetch_transporters(force=force_refetch)
    ens = RenalTransporterEnsemble.fit(df)
    TRANSPORTER_BUNDLE.parent.mkdir(parents=True, exist_ok=True)
    joblib.dump(
        {
            "models_by_t": ens.models_by_t,
            "fold_map_by_t": ens.fold_map_by_t,
            "cv_auroc": ens.cv_auroc,
        },
        TRANSPORTER_BUNDLE,
    )
    return ens


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--force-fetch", action="store_true")
    ap.add_argument("--force-train", action="store_true")
    args = ap.parse_args()
    ens = get_or_train_transporter_ensemble(force_refetch=args.force_fetch, force_retrain=args.force_train)
    print(json.dumps(ens.cv_auroc, indent=2))


if __name__ == "__main__":
    main()
