"""T-DIKI v2/v3 explanation and frozen read-only batch inference.

1. `explain(pert_id)` provides instant SQLite lookup (lite/precomputed) or
   fallback to saved `tdiki_v2_struct.joblib`.
2. `score_external_compounds(records, ...)` provides frozen, strictly read-only
   batch inference for external user libraries and clinical reference drugs
   under the exact same protocol:
   - NEVER trains models or downloads external data
   - NEVER writes to shared 3D conformer caches
   - NEVER silently zero-fills missing required features or conformer failures
   - Separates renal injury prediction, 6 transporter activity clues,
     applicability domain (AD), and empirical conformal uncertainty (UQ).
"""
from __future__ import annotations

import json
from pathlib import Path
import sys
from typing import Any

import numpy as np
import pandas as pd

from ..core.store import STORE, get_store

_MODEL: dict[str, Any] = {}
_FROZEN_V3_CACHE: dict[str, dict[str, Any]] = {}


def _ensure_scripts_on_path() -> Path:
    root = Path(__file__).resolve().parents[3]
    for sub in (root / "scripts", root / "scripts" / "etl"):
        s = str(sub)
        if s not in sys.path:
            sys.path.insert(0, s)
    return root


def _load():
    if "cal" not in _MODEL:
        import joblib

        _ensure_scripts_on_path()
        store = get_store()
        _MODEL["cal"] = joblib.load(store.store / "models" / "tdiki_v2_struct.joblib")
        _MODEL["struct"] = pd.read_parquet(
            store.store / "chem" / "tdiki_v2_struct.parquet").set_index("pert_id")
        _MODEL["tdiki"] = pd.read_parquet(
            store.store / "matrices" / "tdiki_cp.parquet").set_index("pert_id")
    return _MODEL


def _base_estimator(cal):
    if hasattr(cal, "calibrated_classifiers_") and cal.calibrated_classifiers_:
        return cal.calibrated_classifiers_[0].estimator
    return cal


def _extract_v3_row_details(row: pd.Series) -> dict[str, Any]:
    transporter_clues = {}
    for k_out, col in (
        ("OAT1", "tr_oat1"), ("OAT3", "tr_oat3"), ("OCT2", "tr_oct2"),
        ("MATE1", "tr_mate1"), ("PGP", "tr_pgp"), ("BCRP", "tr_bcrp"),
        ("pt_accum_risk_clue", "tr_pt_accum_risk"),
    ):
        if col in row.index and not pd.isna(row.get(col)):
            transporter_clues[k_out] = round(float(row[col]), 4)

    ionization_3d = {}
    for col in (
        "ph74_net_charge", "ph60_net_charge", "dq_74_to_60",
        "is_anionic_ph74", "span_3d_max_mean", "intra_hb_pairs_mean", "polar_folding_ratio",
    ):
        if col in row.index and not pd.isna(row.get(col)):
            ionization_3d[col] = round(float(row[col]), 3)

    alerts = [
        str(col).replace("alert_", "")
        for col in row.index
        if str(col).startswith("alert_") and float(row.get(col) or 0.0) > 0.0
    ]
    return {
        "transporter_activity_clues": transporter_clues,
        "ionization_3d_profile": ionization_3d,
        "nephro_smarts_alerts": alerts,
    }


def explain(pert_id, top_n=12):
    store = get_store()
    con = store.db()
    try:
        cur = con.execute(
            "SELECT name FROM sqlite_master WHERE type='table' AND name='tdiki_explain'"
        )
        if cur.fetchone() is not None:
            cols_info = {r[1] for r in con.execute("PRAGMA table_info(tdiki_explain)").fetchall()}
            opt_cols = [c for c in ("tdiki_3d", "tdiki_transporter", "tdiki_uncert", "tdiki_ad_sim", "tdiki_in_domain") if c in cols_info]
            sel_cols = ["tdiki_struct", "tdiki_prob", "tdiki_tier", "tdiki_tx", "contributions_json"] + opt_cols
            row = con.execute(
                f"SELECT {', '.join(sel_cols)} FROM tdiki_explain WHERE pert_id = ?",
                (pert_id,),
            ).fetchone()
            if row is not None:
                contribs = json.loads(row[4] or "[]")[:top_n]
                out = {
                    "pert_id": pert_id,
                    "model_version": "T-DIKI v3",
                    "tdiki_struct": row[0],
                    "tdiki_prob": row[1],
                    "tdiki_tier": row[2],
                    "tdiki_tx_legacy_excluded": row[3],
                    "contributions": contribs,
                }
                for idx_c, cname in enumerate(opt_cols, start=5):
                    out[cname] = row[idx_c]
                out["applicability_domain"] = {
                    "ad_sim": out.get("tdiki_ad_sim"),
                    "ad_cutoff": 0.493,
                    "in_domain": bool(out["tdiki_in_domain"]) if out.get("tdiki_in_domain") is not None else None,
                }
                if not store.is_lite and (store.store / "chem" / "tdiki_v2_struct.parquet").exists():
                    try:
                        M = _load()
                        if pert_id in M["struct"].index:
                            srow = M["struct"].loc[pert_id]
                            if isinstance(srow, pd.DataFrame):
                                srow = srow.iloc[0]
                            out.update(_extract_v3_row_details(srow))
                    except Exception:
                        pass
                return out
    finally:
        con.close()

    if store.is_lite:
        raise KeyError(f"{pert_id} has no precomputed structural explanation")

    M = _load()
    if pert_id not in M["struct"].index:
        raise KeyError(f"{pert_id} has no structural features")
    row = M["struct"].loc[pert_id]
    if isinstance(row, pd.DataFrame):
        row = row.iloc[0]
    feat_cols = list(M["struct"].columns)
    x = row[feat_cols].astype(float).fillna(0.0).to_numpy().reshape(1, -1)
    x_df = pd.DataFrame(x, columns=feat_cols)
    try:
        prob_struct = float(M["cal"].predict_proba(x_df)[0, 1])
    except Exception:  # noqa: BLE001
        prob_struct = float(M["cal"].predict_proba(x)[0, 1])

    contributions = []
    est = _base_estimator(M["cal"])
    names = np.array(feat_cols)
    try:
        if hasattr(est, "named_steps") and "clf" in est.named_steps:
            clf = est.named_steps["clf"]
            xs = x
            if "scale" in est.named_steps:
                try:
                    xs = est.named_steps["scale"].transform(x_df)
                except Exception:  # noqa: BLE001
                    xs = est.named_steps["scale"].transform(x)
            if hasattr(clf, "coef_"):
                if "select" in est.named_steps and hasattr(
                        est.named_steps["select"], "get_support"):
                    sel = est.named_steps["select"].get_support()
                    xsel = est.named_steps["select"].transform(xs)[0]
                    values = clf.coef_[0] * xsel
                    names = names[sel]
                else:
                    values = clf.coef_[0] * xs[0]
                order = np.argsort(-np.abs(values))[:top_n]
                contributions = [{"feature": str(names[i]),
                                  "contribution": float(values[i]),
                                  "value": float(xs[0][i])} for i in order]
        elif hasattr(est, "feature_importances_"):
            values = est.feature_importances_
            order = np.argsort(-values)[:top_n]
            contributions = [{"feature": str(names[i]),
                              "contribution": float(values[i]),
                              "value": float(x[0][i])} for i in order]
    except Exception:  # noqa: BLE001
        contributions = []

    out = {
        "pert_id": pert_id,
        "model_version": "T-DIKI v3",
        "tdiki_struct": prob_struct,
        "contributions": contributions,
        **_extract_v3_row_details(row),
    }
    if pert_id in M["tdiki"].index:
        trow = M["tdiki"].loc[pert_id]
        if isinstance(trow, pd.DataFrame):
            trow = trow.iloc[0]
        out["tdiki_prob"] = float(trow["tdiki_prob"])
        out["tdiki_tier"] = str(trow.get("tdiki_tier", "NA"))
        tx = trow.get("tdiki_tx")
        out["tdiki_tx_legacy_excluded"] = None if pd.isna(tx) else float(tx)
        for oc in ("tdiki_3d", "tdiki_transporter", "tdiki_uncert", "tdiki_ad_sim"):
            if oc in trow.index and not pd.isna(trow.get(oc)):
                out[oc] = float(trow[oc])
        if "tdiki_in_domain" in trow.index and not pd.isna(trow.get("tdiki_in_domain")):
            out["tdiki_in_domain"] = int(trow["tdiki_in_domain"])
        out["applicability_domain"] = {
            "ad_sim": out.get("tdiki_ad_sim"),
            "ad_cutoff": 0.493,
            "in_domain": bool(out["tdiki_in_domain"]) if out.get("tdiki_in_domain") is not None else None,
        }
    return json.loads(json.dumps(out, default=str))


def _resolve_models_dir(store_dir: Path | str | None) -> Path:
    if store_dir is not None:
        return Path(store_dir) / "models"
    s = get_store().store
    if (s / "models" / "tdiki_v3_bundle.joblib").exists():
        return s / "models"
    return STORE / "models"


def load_frozen_tdiki_v3(store_dir: Path | str | None = None) -> dict[str, Any]:
    """Strictly read-only loader for saved T-DIKI v3 models (never trains or fetches)."""
    models_dir = _resolve_models_dir(store_dir)
    key = str(models_dir.resolve())
    if key in _FROZEN_V3_CACHE:
        return _FROZEN_V3_CACHE[key]

    _ensure_scripts_on_path()
    import joblib

    struct_path = models_dir / "tdiki_v2_struct.joblib"
    bundle_path = models_dir / "tdiki_v3_bundle.joblib"
    trans_path = models_dir / "tdiki_v3_transporters.joblib"

    for p in (struct_path, bundle_path, trans_path):
        if not p.exists():
            raise FileNotFoundError(f"Required frozen T-DIKI artifact missing: {p}")

    bundle = joblib.load(bundle_path)
    required_keys = {
        "arch", "feature_cols", "compact_3d_cols", "tr_cols",
        "train_ecfp", "train_usrcat", "ad_cutoff",
        "nonconf_0", "nonconf_1", "model_3d", "model_tr",
    }
    missing_keys = sorted(required_keys - set(bundle.keys()))
    if missing_keys:
        raise ValueError(f"Frozen T-DIKI v3 bundle missing required keys: {missing_keys}")
    if bundle.get("arch") != "v3":
        raise ValueError(f"Unexpected T-DIKI bundle arch={bundle.get('arch')!r}; expected 'v3'")

    cal = joblib.load(struct_path)
    tr_raw = joblib.load(trans_path)
    from enrich_renal_transporters import RenalTransporterEnsemble  # noqa: E402
    if isinstance(tr_raw, dict) and "models_by_t" in tr_raw:
        tr_ens = RenalTransporterEnsemble(**tr_raw)
    elif hasattr(tr_raw, "predict_features"):
        tr_ens = tr_raw
    else:
        raise ValueError("Invalid tdiki_v3_transporters.joblib payload")

    loaded = {
        "models_dir": models_dir,
        "cal": cal,
        "bundle": bundle,
        "tr_ens": tr_ens,
    }
    _FROZEN_V3_CACHE[key] = loaded
    return loaded


def _tdiki_tier_from_prob(prob: float | None) -> str:
    if prob is None or np.isnan(prob):
        return "Unknown"
    if prob <= 0.33:
        return "Low"
    if prob <= 0.66:
        return "Moderate"
    return "High"


def score_external_compounds(
    records: list[dict[str, Any]],
    store_dir: Path | str | None = None,
    num_confs: int = 6,
) -> list[dict[str, Any]]:
    """Score external or reference compounds using frozen T-DIKI v3 in pure read-only mode.

    Parameters
    ----------
    records:
        List of dicts containing at least `smiles` (canonical or raw SMILES) and optional
        `compound_id`, `inchikey14`.
    store_dir:
        Optional store root containing `models/`. If provided and models are absent,
        raises FileNotFoundError rather than falling back or training.
    num_confs:
        Number of deterministic ETKDGv3 conformers per molecule (default 6, matching training).
    """
    if not records:
        return []

    M = load_frozen_tdiki_v3(store_dir=store_dir)
    bundle = M["bundle"]
    cal = M["cal"]
    tr_ens = M["tr_ens"]

    from chem_3d_features import (  # noqa: E402
        NEPHRO_SMARTS,
        STRUCT_2D_DESCRIPTORS,
        extract_2d_and_alerts,
        extract_3d_physical_features,
        standardize_mol,
    )
    from rdkit import Chem  # noqa: E402

    v3_cols: list[str] = list(bundle["feature_cols"])
    compact_3d_cols: list[str] = list(bundle["compact_3d_cols"])
    tr_cols: list[str] = list(bundle["tr_cols"])
    alert_cols = list(NEPHRO_SMARTS.keys()) + ["nephro_alert_total"]

    # Validate feature contract before processing
    expected_2d = set(STRUCT_2D_DESCRIPTORS) | set(alert_cols) | {f"maccs_{k}" for k in range(167)} | {f"fp_{k}" for k in range(2048)}
    available_schema = expected_2d | set(compact_3d_cols) | set(tr_cols)
    missing_schema = [c for c in v3_cols if c not in available_schema]
    if missing_schema:
        raise ValueError(f"Frozen T-DIKI v3 feature schema mismatch; unsupported cols: {missing_schema[:10]}")

    n = len(records)
    parsed_smis: list[str | None] = [None] * n
    parsed_iks: list[str] = [""] * n
    d2_rows: list[dict[str, float]] = [{} for _ in range(n)]
    d3_rows: list[dict[str, float]] = [{} for _ in range(n)]
    maccs_mat = np.zeros((n, 167), dtype=np.float32)
    ecfp_mat = np.zeros((n, 2048), dtype=np.float32)
    usrcat_mat = np.zeros((n, 60), dtype=np.float32)
    valid_2d_idx: list[int] = []
    valid_3d_idx: list[int] = []
    conf_failed_idx: set[int] = set()
    invalid_idx: set[int] = set()

    for i, rec in enumerate(records):
        raw_smi = rec.get("smiles") or rec.get("canonical_smiles")
        mol = standardize_mol(raw_smi if isinstance(raw_smi, str) else None)
        if mol is None:
            invalid_idx.add(i)
            continue
        try:
            can_smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
            ik = rec.get("inchikey14") or (Chem.MolToInchiKey(mol)[:14])
        except Exception:
            invalid_idx.add(i)
            continue

        parsed_smis[i] = can_smi
        parsed_iks[i] = str(ik)[:14].upper()
        d2, mb, eb = extract_2d_and_alerts(can_smi, compute_fp=True)
        d2_rows[i] = d2
        maccs_mat[i] = mb.astype(np.float32)
        ecfp_mat[i] = eb.astype(np.float32)
        valid_2d_idx.append(i)

        # In-memory 3D physical conformers (never touches shared cache!)
        d3, _ = extract_3d_physical_features(can_smi, num_confs=num_confs, return_confs=False)
        d3_rows[i] = d3
        if float(d3.get("conf_embed_ok", 0.0)) >= 1.0:
            valid_3d_idx.append(i)
            for u_i in range(60):
                usrcat_mat[i, u_i] = float(d3.get(f"usrcat_{u_i}", 0.0))
        else:
            conf_failed_idx.add(i)

    # Transporter features for all valid 2D molecules (2D-only QSAR)
    tr_df_all = pd.DataFrame(0.0, index=np.arange(n), columns=tr_cols, dtype=np.float32)
    if valid_2d_idx:
        tr_sub = tr_ens.predict_features(
            [parsed_smis[i] for i in valid_2d_idx],
            [parsed_iks[i] for i in valid_2d_idx],
            anti_leakage_holdout=False,
        )
        missing_tr = [c for c in tr_cols if c not in tr_sub.columns]
        if missing_tr:
            raise ValueError(f"Transporter predictor missing required cols: {missing_tr}")
        for col in tr_cols:
            tr_df_all.loc[valid_2d_idx, col] = tr_sub[col].to_numpy(dtype=np.float32)

    # Run joint v3, 3D sub-expert, transporter sub-expert, AD, and conformal UQ on 3D-valid molecules
    probs_joint: dict[int, float] = {}
    probs_3d: dict[int, float] = {}
    probs_tr: dict[int, float] = {}
    ad_2d_map: dict[int, float] = {}
    ad_3d_map: dict[int, float] = {}
    ad_sim_map: dict[int, float] = {}
    in_dom_map: dict[int, bool] = {}
    uncert_map: dict[int, float] = {}

    if valid_3d_idx:
        desc_df = pd.DataFrame([d2_rows[i] for i in valid_3d_idx], columns=STRUCT_2D_DESCRIPTORS + alert_cols, dtype=np.float32)
        maccs_df = pd.DataFrame(maccs_mat[valid_3d_idx], columns=[f"maccs_{k}" for k in range(167)], dtype=np.float32)
        fp_df = pd.DataFrame(ecfp_mat[valid_3d_idx], columns=[f"fp_{k}" for k in range(2048)], dtype=np.float32)
        c3d_df = pd.DataFrame(
            [{c: float(d3_rows[i][c]) for c in compact_3d_cols} for i in valid_3d_idx],
            columns=compact_3d_cols,
            dtype=np.float32,
        )
        tr_sub_v3 = tr_df_all.loc[valid_3d_idx, tr_cols].reset_index(drop=True)
        X_v3 = pd.concat([desc_df, maccs_df, fp_df, c3d_df, tr_sub_v3], axis=1)

        missing_cols = [c for c in v3_cols if c not in X_v3.columns]
        if missing_cols:
            raise ValueError(f"Assembled feature matrix missing required T-DIKI v3 columns: {missing_cols[:10]}")
        X_ordered = X_v3[v3_cols]
        if X_ordered.isna().any().any():
            raise ValueError("NaN detected in required T-DIKI v3 feature matrix; refusing silent zero-fill")

        p_joint = cal.predict_proba(X_ordered)[:, 1]
        p_3d = bundle["model_3d"].predict_proba(X_ordered[compact_3d_cols])[:, 1]
        p_tr = bundle["model_tr"].predict_proba(X_ordered[tr_cols])[:, 1]

        # Dual-space AD (matches scripts/05_train_tdiki_model.py:_compute_ad_and_conformal)
        tr_f = np.asarray(bundle["train_ecfp"], dtype=np.float32)
        tr_sum = tr_f.sum(axis=1)
        tr_u = np.asarray(bundle["train_usrcat"], dtype=np.float32)
        tr_u = tr_u / (np.linalg.norm(tr_u, axis=1, keepdims=True) + 1e-9)

        q_e = ecfp_mat[valid_3d_idx].astype(np.float32)
        inter = q_e @ tr_f.T
        union = q_e.sum(axis=1)[:, None] + tr_sum[None, :] - inter + 1e-9
        ad_2d = np.max(inter / union, axis=1)

        q_u = usrcat_mat[valid_3d_idx].astype(np.float32)
        q_u = q_u / (np.linalg.norm(q_u, axis=1, keepdims=True) + 1e-9)
        ad_3d = np.max(q_u @ tr_u.T, axis=1)
        ad_sim = 0.65 * ad_2d + 0.35 * ad_3d
        ad_cutoff = float(bundle["ad_cutoff"])

        nonconf_0 = np.asarray(bundle["nonconf_0"], dtype=np.float64)
        nonconf_1 = np.asarray(bundle["nonconf_1"], dtype=np.float64)
        n0, n1 = len(nonconf_0), len(nonconf_1)
        idx0 = np.searchsorted(nonconf_0, p_joint, side="left")
        pval_0 = (n0 - idx0 + 1.0) / (n0 + 1.0)
        idx1 = np.searchsorted(nonconf_1, 1.0 - p_joint, side="left")
        pval_1 = (n1 - idx1 + 1.0) / (n1 + 1.0)
        uncert = np.clip(np.minimum(pval_0, pval_1), 0.0, 1.0)

        for pos, orig_i in enumerate(valid_3d_idx):
            probs_joint[orig_i] = round(float(p_joint[pos]), 5)
            probs_3d[orig_i] = round(float(p_3d[pos]), 5)
            probs_tr[orig_i] = round(float(p_tr[pos]), 5)
            ad_2d_map[orig_i] = round(float(ad_2d[pos]), 4)
            ad_3d_map[orig_i] = round(float(ad_3d[pos]), 4)
            ad_sim_map[orig_i] = round(float(ad_sim[pos]), 4)
            in_dom_map[orig_i] = bool(float(ad_sim[pos]) >= ad_cutoff)
            uncert_map[orig_i] = round(float(uncert[pos]), 4)

    ad_cutoff_val = round(float(bundle["ad_cutoff"]), 4)
    results: list[dict[str, Any]] = []
    for i, rec in enumerate(records):
        cid = rec.get("compound_id") or rec.get("pert_id") or f"row_{i}"
        if i in invalid_idx:
            results.append({
                "compound_id": cid,
                "status": "invalid_smiles",
                "conformer_failed": True,
                "renal_injury_prediction": {
                    "tdiki_struct": None,
                    "tdiki_tier": "Unknown",
                    "tdiki_3d": None,
                    "tdiki_transporter": None,
                    "model_version": "tdiki_v3_struct_frozen",
                },
                "transporter_activity_clues": None,
                "applicability_domain": {
                    "ad_sim": None, "ad_2d": None, "ad_3d": None,
                    "ad_cutoff": ad_cutoff_val, "in_domain": False,
                },
                "uncertainty": {
                    "empirical_uncertainty": None,
                    "method": "mondrian_inductive_conformal_oof",
                    "note": "Invalid SMILES; cannot evaluate applicability domain or uncertainty",
                },
                "alerts": {},
            })
            continue

        tr_row = tr_df_all.iloc[i]
        transporter_clues = {
            "OAT1": round(float(tr_row["tr_oat1"]), 4),
            "OAT3": round(float(tr_row["tr_oat3"]), 4),
            "OCT2": round(float(tr_row["tr_oct2"]), 4),
            "MATE1": round(float(tr_row["tr_mate1"]), 4),
            "PGP": round(float(tr_row["tr_pgp"]), 4),
            "BCRP": round(float(tr_row["tr_bcrp"]), 4),
            "pt_accum_risk_clue": round(float(tr_row["tr_pt_accum_risk"]), 4),
            "note": "QSAR transporter interaction probability clue only; does not equal renal clearance or nephrotoxicity",
        }
        active_alerts = [a for a in NEPHRO_SMARTS if float(d2_rows[i].get(a, 0.0)) > 0.0]
        alerts_block = {
            "nephro_smarts_alerts": active_alerts,
            "nephro_alert_total": int(round(float(d2_rows[i].get("nephro_alert_total", 0.0)))),
            "ph74_net_charge": round(float(d3_rows[i].get("ph74_net_charge", 0.0)), 3),
            "ph60_net_charge": round(float(d3_rows[i].get("ph60_net_charge", 0.0)), 3),
            "dq_74_to_60": round(float(d3_rows[i].get("dq_74_to_60", 0.0)), 3),
        }

        if i in conf_failed_idx:
            results.append({
                "compound_id": cid,
                "status": "conformer_failed",
                "conformer_failed": True,
                "renal_injury_prediction": {
                    "tdiki_struct": None,
                    "tdiki_tier": "Unknown",
                    "tdiki_3d": None,
                    "tdiki_transporter": None,
                    "model_version": "tdiki_v3_struct_frozen",
                },
                "transporter_activity_clues": transporter_clues,
                "applicability_domain": {
                    "ad_sim": None, "ad_2d": None, "ad_3d": None,
                    "ad_cutoff": ad_cutoff_val, "in_domain": False,
                },
                "uncertainty": {
                    "empirical_uncertainty": None,
                    "method": "mondrian_inductive_conformal_oof",
                    "note": "3D conformer embedding failed; T-DIKI v3 score withheld (never defaulted to low risk)",
                },
                "alerts": alerts_block,
            })
            continue

        p_j = probs_joint[i]
        results.append({
            "compound_id": cid,
            "status": "ok",
            "conformer_failed": False,
            "renal_injury_prediction": {
                "tdiki_struct": p_j,
                "tdiki_tier": _tdiki_tier_from_prob(p_j),
                "tdiki_3d": probs_3d[i],
                "tdiki_transporter": probs_tr[i],
                "model_version": "tdiki_v3_struct_frozen",
            },
            "transporter_activity_clues": transporter_clues,
            "applicability_domain": {
                "ad_sim": ad_sim_map[i],
                "ad_2d": ad_2d_map[i],
                "ad_3d": ad_3d_map[i],
                "ad_cutoff": ad_cutoff_val,
                "in_domain": in_dom_map[i],
            },
            "uncertainty": {
                "empirical_uncertainty": uncert_map[i],
                "method": "mondrian_inductive_conformal_oof",
                "note": "Empirical nonconformity uncertainty calibrated on DIRIL training set; not a clinical confidence interval",
            },
            "alerts": alerts_block,
        })
    return results


def score_smiles_tdiki(
    smiles_list: list[str],
    compound_ids: list[str] | None = None,
) -> dict[str, Any]:
    """Score external or arbitrary SMILES using frozen T-DIKI v3 (with 1-core Lite graceful fallback)."""
    store = get_store()
    if not smiles_list:
        return {"model_version": "T-DIKI v3", "results": []}
    if len(smiles_list) > 20:
        raise ValueError("Batch SMILES limit is 20 per synchronous call.")

    from rdkit import Chem

    cids = compound_ids or [f"SMILES_{i + 1}" for i in range(len(smiles_list))]
    out_by_idx: dict[int, dict[str, Any]] = {}
    novel_records: list[tuple[int, dict[str, Any]]] = []

    for i, smi in enumerate(smiles_list):
        s_clean = str(smi or "").strip()
        cid = str(cids[i]) if i < len(cids) else f"SMILES_{i + 1}"
        mol = Chem.MolFromSmiles(s_clean) if s_clean else None
        if mol is None:
            out_by_idx[i] = {
                "compound_id": cid,
                "smiles": s_clean,
                "status": "invalid_smiles",
                "renal_injury_prediction": {"tdiki_struct": None, "tdiki_tier": "Unknown", "model_version": "T-DIKI v3"},
            }
            continue
        ik = Chem.MolToInchiKey(mol).strip().upper()
        matched = store.find_compound(ik)
        if matched is not None:
            try:
                ex = explain(matched["pert_id"], top_n=8)
                out_by_idx[i] = {
                    "compound_id": cid,
                    "smiles": s_clean,
                    "matched_library_pert_id": matched["pert_id"],
                    "matched_library_name": matched.get("pert_iname"),
                    "status": "ok_library_matched",
                    "renal_injury_prediction": {
                        "tdiki_struct": ex.get("tdiki_struct") or ex.get("tdiki_prob"),
                        "tdiki_tier": ex.get("tdiki_tier", "Unknown"),
                        "tdiki_3d": ex.get("tdiki_3d"),
                        "tdiki_transporter": ex.get("tdiki_transporter"),
                        "model_version": "T-DIKI v3",
                    },
                    "transporter_activity_clues": ex.get("transporter_activity_clues"),
                    "applicability_domain": ex.get("applicability_domain"),
                    "alerts": {
                        "nephro_smarts_alerts": ex.get("nephro_smarts_alerts") or [],
                        **(ex.get("ionization_3d_profile") or {}),
                    },
                    "contributions": ex.get("contributions") or [],
                }
                continue
            except Exception:
                pass
        novel_records.append((i, {"compound_id": cid, "smiles": s_clean}))

    if novel_records:
        try:
            scored = score_external_compounds([r for _, r in novel_records])
            for (orig_i, rec), sres in zip(novel_records, scored):
                sres["smiles"] = rec["smiles"]
                out_by_idx[orig_i] = sres
        except Exception as exc:
            # 1-core Lite fallback when joblib/sklearn v3 bundle is not installed:
            # return nearest structural analog T-DIKI v3 proxy + RDKit physchem without fabricating scores.
            from .admet import compute_physchem_and_alerts
            from .lookup import structure_similarity_search

            for orig_i, rec in novel_records:
                ps = compute_physchem_and_alerts(rec["smiles"])
                proxy_hits = []
                try:
                    proxy_hits = structure_similarity_search(smiles=rec["smiles"], top_k=3)
                except Exception:
                    proxy_hits = []
                out_by_idx[orig_i] = {
                    "compound_id": rec["compound_id"],
                    "smiles": rec["smiles"],
                    "status": "lite_proxy_only",
                    "note": f"Full 3D conformer T-DIKI v3 model unavailable in this runtime ({str(exc)[:100]}); showing RDKit physchem/alerts and nearest ECFP4 library analog T-DIKI proxies.",
                    "renal_injury_prediction": {
                        "tdiki_struct": None,
                        "tdiki_tier": "Unknown",
                        "model_version": "lite_fallback",
                    },
                    "physchem_alerts": ps,
                    "nearest_analog_proxies": proxy_hits,
                }

    return {
        "model_version": "T-DIKI v3",
        "n_scored": len(smiles_list),
        "results": [out_by_idx[i] for i in range(len(smiles_list))],
    }
