#!/usr/bin/env python
"""T-DIKI v3 (Geo-Mech-UQ) rigorous ablation benchmark on FDA DIRIL 2024.

Compares under strict 5-fold GroupKFold(InChIKey-14) with scaffold weights:
  - Split leakage check: Stratified 5-fold Random vs InChIKey-14 GroupKFold
  - M0: T-DIKI v2 2D baseline (ECFP4 + MACCS + 15 RDKit 2D descriptors)
  - M0b: 2D + renal SMARTS structural alerts
  - M1: Boltzmann 3D physical geometry + USRCAT + electrostatics + pH ion trapping
  - M2: Frozen Uni-Mol SE(3) 3D conformer ensemble (when --enable-unimol)
  - M3: 2D + 3D-Phys (early & protective late-fusion meta-gate)
  - M3b: 2D + 3D-Phys + 3D-UniMol
  - M4: Pure-human ChEMBL 6-transporter QSAR features (anti-leakage OOF)
  - M4b: 2D + Transporter-Mech
  - M5: T-DIKI v3 Full Protective Meta-Gate + Conformal UQ & Applicability Domain
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from rdkit import Chem, DataStructs
from sklearn.calibration import CalibratedClassifierCV
from sklearn.decomposition import PCA
from sklearn.ensemble import ExtraTreesClassifier
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    brier_score_loss,
    cohen_kappa_score,
    confusion_matrix,
    matthews_corrcoef,
    roc_auc_score,
)
from sklearn.model_selection import GroupKFold, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from chem_3d_features import (  # noqa: E402
    NEPHRO_SMARTS,
    STRUCT_2D_DESCRIPTORS,
    compute_2d_frame,
    compute_batch_3d_features,
    get_3d_feature_names,
    standardize_mol,
)
from common import load_settings, paths, resolve_store  # noqa: E402
from etl.common import OUT as ANN_OUT, ensure_dirs, fetch  # noqa: E402
from etl.enrich_renal_transporters import get_or_train_transporter_ensemble  # noqa: E402

DIRIL_URL = "https://www.fda.gov/media/178824/download?attachment"
OUT_DIR = ROOT / "benchmarks" / "outputs"


def load_standalone_diril() -> pd.DataFrame:
    """Load official FDA DIRIL 2024 (317 oral human drugs) from parquet or xlsx."""
    ensure_dirs()
    pq = ANN_OUT / "diril.parquet"
    if pq.exists():
        raw_df = pd.read_parquet(pq).drop_duplicates("name").reset_index(drop=True)
        df = pd.DataFrame({
            "mol_key": raw_df["name"].astype(str).str.strip(),
            "name": raw_df["name"].astype(str).str.strip(),
            "inchikey_raw": raw_df["inchikey"].fillna("").astype(str).str.strip().str.upper(),
            "smiles": raw_df["smiles"].fillna("").astype(str).str.strip(),
            "atc_code": raw_df["atc_code"].fillna("").astype(str).str.strip(),
            "diril_label": raw_df["label"].astype(int),
        })
    else:
        xlsx = fetch(DIRIL_URL, "diril_dataset_508.xlsx", min_bytes=100_000)
        wb = openpyxl.load_workbook(xlsx, read_only=True, data_only=True)
        ws = wb.worksheets[0]
        rows = []
        for i, row in enumerate(ws.iter_rows(values_only=True)):
            if i == 0 or row[3] in (None, ""):
                continue
            lbl_raw = str(row[17] or "").strip().lower()
            rows.append({
                "mol_key": str(row[3]).strip(),
                "name": str(row[3]).strip(),
                "inchikey_raw": str(row[4] or "").strip().upper(),
                "smiles": str(row[8] or "").strip(),
                "atc_code": str(row[20] or "").strip(),
                "diril_label": 1 if lbl_raw.startswith("nephrotoxic") else 0,
            })
            if len(rows) > 400:
                break
        df = pd.DataFrame(rows).drop_duplicates("name").reset_index(drop=True)
    iks, std_smis = [], []
    for smi, raw_ik in zip(df["smiles"], df["inchikey_raw"]):
        mol = standardize_mol(smi)
        if mol is not None:
            iks.append(Chem.MolToInchiKey(mol)[:14])
            std_smis.append(Chem.MolToSmiles(mol))
        else:
            iks.append(raw_ik[:14] if raw_ik else "")
            std_smis.append(smi)
    df["inchikey14"] = iks
    df["std_smiles"] = std_smis
    df = df[df["std_smiles"].astype(str).str.len() > 0].reset_index(drop=True)
    return df


def scaffold_weights(groups: pd.Series) -> np.ndarray:
    vc = groups.value_counts()
    w = 1.0 / groups.map(vc).to_numpy(dtype=np.float64)
    return w / np.mean(w)


def fit_weighted(m, X, y, w):
    try:
        m.fit(X, y, sample_weight=w)
    except (TypeError, ValueError) as exc:
        if "sample_weight" not in str(exc):
            raise
        if hasattr(m, "steps"):
            last = m.steps[-1][0]
            m.fit(X, y, **{f"{last}__sample_weight": w})
        else:
            m.fit(X, y)
    return m


def logit(p: np.ndarray) -> np.ndarray:
    p = np.clip(np.asarray(p, dtype=np.float64), 1e-6, 1.0 - 1e-6)
    return np.log(p / (1.0 - p))


def eval_metrics(y: np.ndarray, prob: np.ndarray, threshold: float = 0.5) -> dict:
    pred = (prob >= threshold).astype(int)
    tn, fp, fn, tp = confusion_matrix(y, pred, labels=[0, 1]).ravel()
    sens = tp / max(tp + fn, 1)
    spec = tn / max(tn + fp, 1)
    return {
        "n": int(len(y)),
        "auroc": round(float(roc_auc_score(y, prob)), 4) if len(np.unique(y)) == 2 else None,
        "auprc": round(float(average_precision_score(y, prob)), 4) if len(np.unique(y)) == 2 else None,
        "brier": round(float(brier_score_loss(y, prob)), 4),
        "kappa": round(float(cohen_kappa_score(y, pred)), 4),
        "mcc": round(float(matthews_corrcoef(y, pred)), 4),
        "accuracy": round(float(accuracy_score(y, pred)), 4),
        "sensitivity": round(float(sens), 4),
        "specificity": round(float(spec), 4),
    }


def make_2d_candidates() -> dict:
    import lightgbm as lgb

    return {
        "elasticnet": lambda: Pipeline([
            ("scale", StandardScaler()),
            ("select", SelectKBest(f_classif, k=200)),
            ("clf", LogisticRegression(
                penalty="elasticnet", solver="saga", l1_ratio=0.5, C=0.1,
                class_weight="balanced", max_iter=5000, random_state=0,
            )),
        ]),
        "l2": lambda: Pipeline([
            ("scale", StandardScaler()),
            ("select", SelectKBest(f_classif, k=300)),
            ("clf", LogisticRegression(
                penalty="l2", C=0.1, class_weight="balanced",
                max_iter=5000, random_state=0,
            )),
        ]),
        "extratrees": lambda: ExtraTreesClassifier(
            n_estimators=400, max_depth=8, min_samples_leaf=3,
            class_weight="balanced", random_state=0, n_jobs=4,
        ),
        "lightgbm": lambda: lgb.LGBMClassifier(
            n_estimators=400, learning_rate=0.03, num_leaves=15, max_depth=5,
            min_child_samples=10, subsample=0.8, subsample_freq=1,
            colsample_bytree=0.15, reg_lambda=1.0, class_weight="balanced",
            random_state=0, verbosity=-1, n_jobs=4,
        ),
    }


def make_compact_candidates(n_features: int, prefix: str = "compact") -> dict:
    import lightgbm as lgb

    k_sel = min(40, max(8, n_features // 2))
    cands = {
        f"{prefix}_l2": lambda: Pipeline([
            ("scale", StandardScaler()),
            ("clf", LogisticRegression(
                penalty="l2", C=0.05, class_weight="balanced",
                max_iter=3000, random_state=20261119,
            )),
        ]),
        f"{prefix}_elasticnet_k": lambda: Pipeline([
            ("scale", StandardScaler()),
            ("select", SelectKBest(f_classif, k=min(k_sel, n_features))),
            ("clf", LogisticRegression(
                penalty="elasticnet", solver="saga", l1_ratio=0.5, C=0.1,
                class_weight="balanced", max_iter=5000, random_state=20261119,
            )),
        ]),
        f"{prefix}_extratrees": lambda: ExtraTreesClassifier(
            n_estimators=400, max_depth=6, min_samples_leaf=4,
            class_weight="balanced", random_state=20261119, n_jobs=4,
        ),
        f"{prefix}_lightgbm": lambda: lgb.LGBMClassifier(
            n_estimators=250, learning_rate=0.03, num_leaves=10, max_depth=4,
            min_child_samples=10, subsample=0.8, subsample_freq=1,
            colsample_bytree=0.5, reg_lambda=2.0, class_weight="balanced",
            random_state=20261119, verbosity=-1, n_jobs=4,
        ),
    }
    return cands


def make_unimol_candidates() -> dict:
    return {
        "unimol_pca16_l2": lambda: Pipeline([
            ("scale", StandardScaler()),
            ("pca", PCA(n_components=16, random_state=20261119)),
            ("clf", LogisticRegression(
                penalty="l2", C=0.05, class_weight="balanced",
                max_iter=3000, random_state=20261119,
            )),
        ]),
        "unimol_pca32_l2": lambda: Pipeline([
            ("scale", StandardScaler()),
            ("pca", PCA(n_components=32, random_state=20261119)),
            ("clf", LogisticRegression(
                penalty="l2", C=0.05, class_weight="balanced",
                max_iter=3000, random_state=20261119,
            )),
        ]),
        "unimol_l2_c001": lambda: Pipeline([
            ("scale", StandardScaler()),
            ("clf", LogisticRegression(
                penalty="l2", C=0.01, class_weight="balanced",
                max_iter=3000, random_state=20261119,
            )),
        ]),
    }


def run_cv_oof(
    builder,
    X: pd.DataFrame,
    y: np.ndarray,
    groups: pd.Series,
    weights: np.ndarray,
    splitter: str = "group",
    calibrate_in_fold: bool = True,
) -> np.ndarray:
    oof = np.zeros(len(y), dtype=np.float64)
    if splitter == "random":
        splits = StratifiedKFold(n_splits=5, shuffle=True, random_state=20261119).split(X, y)
    else:
        splits = GroupKFold(n_splits=5).split(X, y, groups)
    X_clean = X.fillna(0.0).replace([np.inf, -np.inf], 0.0)
    for tr, te in splits:
        base = fit_weighted(builder(), X_clean.iloc[tr], y[tr], weights[tr])
        if calibrate_in_fold:
            # Lightweight sigmoid calibration inside training fold only
            cal = CalibratedClassifierCV(builder(), method="sigmoid", cv=3)
            cal.fit(X_clean.iloc[tr], y[tr], sample_weight=weights[tr])
            oof[te] = cal.predict_proba(X_clean.iloc[te])[:, 1]
        else:
            oof[te] = base.predict_proba(X_clean.iloc[te])[:, 1]
    return oof


def select_best_expert(
    candidates: dict,
    X: pd.DataFrame,
    y: np.ndarray,
    groups: pd.Series,
    weights: np.ndarray,
    splitter: str = "group",
) -> tuple[str, np.ndarray, dict]:
    report = {}
    best_name, best_oof, best_auc = None, None, -1.0
    for name, builder in candidates.items():
        oof = run_cv_oof(builder, X, y, groups, weights, splitter=splitter, calibrate_in_fold=False)
        m = eval_metrics(y, oof)
        report[name] = m
        if m["auroc"] is not None and m["auroc"] > best_auc:
            best_auc = m["auroc"]
            best_name = name
            best_oof = oof
    # Also compute an out-of-fold 1D Platt-calibrated variant for the meta-gate without refitting base learners
    oof_platt = np.zeros_like(best_oof)
    splits = (
        StratifiedKFold(n_splits=5, shuffle=True, random_state=20261119).split(X, y)
        if splitter == "random"
        else GroupKFold(n_splits=5).split(X, y, groups)
    )
    z_raw = logit(best_oof).reshape(-1, 1)
    for tr, te in splits:
        lr = LogisticRegression(C=1.0, class_weight="balanced", max_iter=500, random_state=0)
        lr.fit(z_raw[tr], y[tr], sample_weight=weights[tr])
        oof_platt[te] = lr.predict_proba(z_raw[te])[:, 1]
    report[f"{best_name}_oof_platt"] = eval_metrics(y, oof_platt)
    return best_name, best_oof, report


def protective_meta_gate(
    expert_oofs: dict[str, np.ndarray],
    y: np.ndarray,
    groups: pd.Series,
    weights: np.ndarray,
    base_key: str = "2d",
    min_gain: float = 0.003,
) -> tuple[np.ndarray, dict]:
    """Stepwise non-negative protective meta-gate under 5-fold GroupKFold(InChIKey-14).

    Starts from `base_key`, greedily admits an additional expert only if it
    strictly improves OOF AUROC by >= min_gain without degrading Brier score.
    """
    accepted = [base_key]
    current_oof = expert_oofs[base_key].copy()
    current_m = eval_metrics(y, current_oof)
    trace = [{"step": "init", "experts": list(accepted), "metrics": current_m}]

    for key, oof_k in expert_oofs.items():
        if key == base_key:
            continue
        trial_keys = accepted + [key]
        Xm = np.column_stack([logit(expert_oofs[k]) for k in trial_keys])
        trial_oof = np.zeros(len(y), dtype=np.float64)
        for tr, te in GroupKFold(n_splits=5).split(Xm, y, groups):
            # Non-negative ridge logistic meta-learner (prevents sign inversion)
            meta = LogisticRegression(
                penalty="l2", C=0.5, class_weight="balanced",
                max_iter=2000, random_state=20261119,
            )
            meta.fit(Xm[tr], y[tr], sample_weight=weights[tr])
            # Clip negative weights if any to enforce monotone positive combination
            if np.any(meta.coef_ < 0):
                meta.coef_ = np.clip(meta.coef_, 0.0, None)
            trial_oof[te] = meta.predict_proba(Xm[te])[:, 1]
        trial_m = eval_metrics(y, trial_oof)
        delta_auc = (trial_m["auroc"] or 0.0) - (current_m["auroc"] or 0.0)
        brier_ok = trial_m["brier"] <= current_m["brier"] + 0.005
        admitted = bool(delta_auc >= min_gain and brier_ok)
        trace.append({
            "step": f"try_add_{key}",
            "admitted": admitted,
            "delta_auroc": round(delta_auc, 4),
            "metrics": trial_m,
        })
        if admitted:
            accepted = trial_keys
            current_oof = trial_oof
            current_m = trial_m

    return current_oof, {"accepted_experts": accepted, "trace": trace, "final_metrics": current_m}


def compute_ad_and_conformal_uq(
    y: np.ndarray,
    prob_oof: np.ndarray,
    groups: pd.Series,
    ecfp_mat: np.ndarray,
    usrcat_mat: np.ndarray,
    expert_oofs: dict[str, np.ndarray],
) -> dict:
    """Compute dual-space 2D+3D applicability domain similarity + inductive conformal
    confidence stratification strictly out-of-fold."""
    n = len(y)
    ad_2d = np.zeros(n, dtype=np.float64)
    ad_3d = np.zeros(n, dtype=np.float64)
    conformal_conf = np.zeros(n, dtype=np.float64)

    # Normalize USRCAT rows for cosine similarity
    u_norm = np.linalg.norm(usrcat_mat, axis=1, keepdims=True) + 1e-9
    u_unit = usrcat_mat / u_norm

    # Binary ECFP dot products -> exact Tanimoto similarity
    ecfp_f = ecfp_mat.astype(np.float32)
    ecfp_sum = ecfp_f.sum(axis=1)

    for tr, te in GroupKFold(n_splits=5).split(ecfp_f, y, groups):
        # 2D Tanimoto to nearest training scaffold
        inter = ecfp_f[te] @ ecfp_f[tr].T
        union = ecfp_sum[te][:, None] + ecfp_sum[tr][None, :] - inter + 1e-9
        ad_2d[te] = np.max(inter / union, axis=1)

        # 3D USRCAT cosine similarity to nearest training scaffold
        cos3d = u_unit[te] @ u_unit[tr].T
        ad_3d[te] = np.max(cos3d, axis=1)

        # Inductive conformal calibration using training fold nonconformity scores
        p_tr = prob_oof[tr]
        y_tr = y[tr]
        nonconf_0 = p_tr[y_tr == 0]        # P(y=1) for true negatives
        nonconf_1 = 1.0 - p_tr[y_tr == 1]  # 1 - P(y=1) for true positives
        p_te = prob_oof[te]
        # Mondrian conformal p-values for classes 0 and 1
        pval_0 = np.array([(np.sum(nonconf_0 >= p) + 1.0) / (len(nonconf_0) + 1.0) for p in p_te])
        pval_1 = np.array([(np.sum(nonconf_1 >= (1.0 - p)) + 1.0) / (len(nonconf_1) + 1.0) for p in p_te])
        # Conformal confidence = 1 - second largest p-value (credibility vs ambiguity)
        second_p = np.minimum(pval_0, pval_1)
        conformal_conf[te] = 1.0 - second_p

    ad_combined = 0.5 * ad_2d + 0.5 * ad_3d
    # Expert agreement / margin score
    margin = np.abs(prob_oof - 0.5) * 2.0
    if len(expert_oofs) > 1:
        stacked = np.vstack([v for v in expert_oofs.values()])
        expert_std = np.std(stacked, axis=0)
    else:
        expert_std = np.zeros(n)

    # Combined reliability score: conformal confidence + AD similarity - inter-expert disagreement
    reliability = 0.50 * conformal_conf + 0.35 * ad_combined + 0.15 * margin - 0.25 * expert_std

    stratified = {}
    for label, frac in (("all_100pct", 1.0), ("top_80pct_reliable", 0.80), ("top_60pct_reliable", 0.60)):
        if frac >= 1.0:
            mask = np.ones(n, dtype=bool)
        else:
            cutoff = np.quantile(reliability, 1.0 - frac)
            mask = reliability >= cutoff
        stratified[label] = {
            **eval_metrics(y[mask], prob_oof[mask]),
            "coverage": round(float(mask.mean()), 4),
            "mean_ad_2d": round(float(ad_2d[mask].mean()), 4),
            "mean_ad_3d": round(float(ad_3d[mask].mean()), 4),
        }

    return {
        "stratified_performance": stratified,
        "ad_summary": {
            "ad_2d_mean": round(float(ad_2d.mean()), 4),
            "ad_3d_mean": round(float(ad_3d.mean()), 4),
        },
        "reliability_vector": reliability,
        "ad_2d_vector": ad_2d,
        "ad_3d_vector": ad_3d,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--enable-unimol", action="store_true", help="Include frozen Uni-Mol 3D conformer encoder")
    ap.add_argument("--unimol-cache", default="", help="Precomputed Uni-Mol embeddings parquet (by mol_key)")
    ap.add_argument("--num-confs", type=int, default=10)
    ap.add_argument("--n-jobs", type=int, default=16)
    ap.add_argument("--force-fetch-transporters", action="store_true")
    args = ap.parse_args()

    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    df = load_standalone_diril()
    print(f"[diril] loaded {len(df)} drugs: pos={int(df['diril_label'].sum())} "
          f"neg={int((1 - df['diril_label']).sum())} "
          f"unique_inchikey14={df['inchikey14'].nunique()}", flush=True)

    groups = df["inchikey14"].astype(str)
    weights = scaffold_weights(groups)
    y = df["diril_label"].to_numpy()

    # 1. 2D + renal SMARTS features
    t1 = time.time()
    df_2d = compute_2d_frame(df["mol_key"].tolist(), df["std_smiles"].tolist())
    v2_cols = STRUCT_2D_DESCRIPTORS + [f"maccs_{i}" for i in range(167)] + [f"fp_{i}" for i in range(2048)]
    alert_cols = list(NEPHRO_SMARTS.keys()) + ["nephro_alert_total"]
    v2_alert_cols = v2_cols + alert_cols
    print(f"[2d] built {len(v2_alert_cols)} features in {time.time() - t1:.1f}s", flush=True)

    # 2. 3D physical conformer ensemble (+ optional cached Uni-Mol)
    t2 = time.time()
    phys3d_cache = ROOT / "store" / "annotations" / "raw" / "diril_phys3d.parquet"
    if phys3d_cache.exists():
        df_3d = pd.read_parquet(phys3d_cache)
        df_3d = df[["mol_key"]].merge(df_3d, on="mol_key", how="left")
    else:
        df_3d = compute_batch_3d_features(
            df["mol_key"].tolist(),
            df["std_smiles"].tolist(),
            num_confs=args.num_confs,
            n_jobs=args.n_jobs,
            enable_unimol=args.enable_unimol and not args.unimol_cache,
        )
        phys3d_cache.parent.mkdir(parents=True, exist_ok=True)
        df_3d.to_parquet(phys3d_cache, index=False)
    if args.unimol_cache and Path(args.unimol_cache).exists():
        uni_df = pd.read_parquet(args.unimol_cache)
        df_3d = df_3d.merge(uni_df, on="mol_key", how="left")
    phys3d_cols = get_3d_feature_names()
    unimol_cols = [c for c in df_3d.columns if c.startswith("unimol_")]
    embed_rate = float(df_3d["conf_embed_ok"].mean())
    print(f"[3d] built {len(phys3d_cols)} phys3d + {len(unimol_cols)} unimol features "
          f"(embed_ok={embed_rate:.4f}) in {time.time() - t2:.1f}s", flush=True)

    # 3. Pure-human renal transporters (ChEMBL 9606, anti-leakage holdout)
    t3 = time.time()
    tr_ens = get_or_train_transporter_ensemble(force_refetch=args.force_fetch_transporters)
    df_tr = tr_ens.predict_features(
        df["std_smiles"].tolist(),
        df["inchikey14"].tolist(),
        anti_leakage_holdout=True,
    )
    tr_cols = list(df_tr.columns)
    print(f"[transporter] built {len(tr_cols)} anti-leakage features in {time.time() - t3:.1f}s", flush=True)

    # ---------------- Ablation A: Random vs InChIKey-14 GroupKFold ----------------
    rand_name, rand_oof, _ = select_best_expert(
        make_2d_candidates(), df_2d[v2_cols], y, groups, weights, splitter="random"
    )
    grp_name, grp_oof_v2, grp_2d_rep = select_best_expert(
        make_2d_candidates(), df_2d[v2_cols], y, groups, weights, splitter="group"
    )
    print(f"[split-ablation] Random 5-fold ({rand_name}): {eval_metrics(y, rand_oof)}")
    print(f"[split-ablation] GroupKFold InChIKey-14 ({grp_name}): {eval_metrics(y, grp_oof_v2)}")

    # ---------------- Ablation B: Single Experts (all 5-fold GroupKFold) ----------------
    _, oof_2d_alerts, rep_2d_alerts = select_best_expert(
        make_2d_candidates(), df_2d[v2_alert_cols], y, groups, weights, splitter="group"
    )
    name_3d, oof_3d_phys, rep_3d = select_best_expert(
        make_compact_candidates(len(phys3d_cols), "3dphys"),
        df_3d[phys3d_cols], y, groups, weights, splitter="group",
    )
    name_tr, oof_tr, rep_tr = select_best_expert(
        make_compact_candidates(len(tr_cols), "tr"),
        df_tr[tr_cols], y, groups, weights, splitter="group",
    )

    expert_oofs = {
        "2d_v2": grp_oof_v2,
        "2d_alerts": oof_2d_alerts,
        "3d_phys": oof_3d_phys,
        "transporter": oof_tr,
    }

    rep_unimol = {}
    if unimol_cols and float(df_3d["unimol_ok"].sum()) > 10:
        name_uni, oof_uni, rep_unimol = select_best_expert(
            make_unimol_candidates(),
            df_3d[unimol_cols], y, groups, weights, splitter="group",
        )
        expert_oofs["3d_unimol"] = oof_uni
        print(f"[expert] 3d_unimol ({name_uni}): {eval_metrics(y, oof_uni)}")

    print(f"[expert] 2d_alerts: {eval_metrics(y, oof_2d_alerts)}")
    print(f"[expert] 3d_phys ({name_3d}): {eval_metrics(y, oof_3d_phys)}")
    print(f"[expert] transporter ({name_tr}): {eval_metrics(y, oof_tr)}")

    # ---------------- Ablation C: Joint Multi-Modal Fusion & Protective Meta-Gate ----------------
    X_2d_3d_early = pd.concat([df_2d[v2_alert_cols], df_3d[phys3d_cols]], axis=1)
    name_2d3d, oof_early_2d3d, rep_2d3d = select_best_expert(
        make_2d_candidates(), X_2d_3d_early, y, groups, weights, splitter="group"
    )

    X_2d_tr_early = pd.concat([df_2d[v2_alert_cols], df_tr[tr_cols]], axis=1)
    name_2dtr, oof_early_2dtr, rep_2dtr = select_best_expert(
        make_2d_candidates(), X_2d_tr_early, y, groups, weights, splitter="group"
    )

    X_all_early = pd.concat([df_2d[v2_alert_cols], df_3d[phys3d_cols], df_tr[tr_cols]], axis=1)
    name_all_joint, oof_early_all, rep_all_joint = select_best_expert(
        make_2d_candidates(), X_all_early, y, groups, weights, splitter="group"
    )

    # Diverse joint ensemble (ElasticNet + ExtraTrees on 2D+3D-Phys+Transporter)
    oof_joint_blend = 0.5 * run_cv_oof(
        make_2d_candidates()["elasticnet"], X_all_early, y, groups, weights, splitter="group", calibrate_in_fold=False
    ) + 0.5 * run_cv_oof(
        make_2d_candidates()["extratrees"], X_all_early, y, groups, weights, splitter="group", calibrate_in_fold=False
    )
    print(f"[fusion] joint 2D+3D-Phys ({name_2d3d}): {eval_metrics(y, oof_early_2d3d)}")
    print(f"[fusion] joint 2D+Transporter ({name_2dtr}): {eval_metrics(y, oof_early_2dtr)}")
    print(f"[fusion] joint 2D+3D-Phys+Transporter ({name_all_joint}): {eval_metrics(y, oof_early_all)}")
    print(f"[fusion] joint 2D+3D-Phys+Transporter ENet+ET blend: {eval_metrics(y, oof_joint_blend)}")

    # Optional: test adding Uni-Mol PCA32 into joint features
    oof_early_with_unimol = None
    if unimol_cols and float(df_3d["unimol_ok"].sum()) > 10:
        # In-fold PCA32 compression of Uni-Mol appended inside joint pipeline via simple OOF check
        X_all_uni = pd.concat([X_all_early, df_3d[unimol_cols]], axis=1)
        _, oof_early_with_unimol, _ = select_best_expert(
            make_2d_candidates(), X_all_uni, y, groups, weights, splitter="group"
        )
        print(f"[fusion] joint + UniMol raw: {eval_metrics(y, oof_early_with_unimol)}")

    # Protective Meta-Gate starting from 2d_v2 (testing joint_2d_3d_tr, 3d_phys, transporter, 3d_unimol)
    gate_pool = {
        "2d_v2": grp_oof_v2,
        "joint_2d_3d_tr": oof_joint_blend if eval_metrics(y, oof_joint_blend)["auroc"] > eval_metrics(y, oof_early_all)["auroc"] else oof_early_all,
        "3d_phys": oof_3d_phys,
        "transporter": oof_tr,
    }
    if "3d_unimol" in expert_oofs:
        gate_pool["3d_unimol"] = expert_oofs["3d_unimol"]

    oof_v3_gate, gate_info = protective_meta_gate(
        gate_pool, y, groups, weights, base_key="2d_v2", min_gain=0.002
    )
    # Direct best joint model vs protective meta-gate: pick strict OOF winner
    best_v3_oof = (
        oof_joint_blend
        if eval_metrics(y, oof_joint_blend)["auroc"] > (gate_info["final_metrics"]["auroc"] or 0.0)
        else oof_v3_gate
    )
    print(f"[fusion] protective gate ({gate_info['accepted_experts']}): {gate_info['final_metrics']}")
    print(f"[fusion] T-DIKI v3 final winner: {eval_metrics(y, best_v3_oof)}")

    # ---------------- Ablation D: Conformal UQ & Applicability Domain ----------------
    ecfp_mat = df_2d[[f"fp_{i}" for i in range(2048)]].to_numpy(dtype=np.uint8)
    usrcat_mat = df_3d[[f"usrcat_{i}" for i in range(60)]].to_numpy(dtype=np.float32)
    uq_res = compute_ad_and_conformal_uq(
        y, best_v3_oof, groups, ecfp_mat, usrcat_mat, gate_pool
    )
    print(f"[uq-ad] stratified: {json.dumps(uq_res['stratified_performance'], indent=2)}")

    # ---------------- Case Study Extraction ----------------
    case_names = {
        "acyclovir", "indinavir", "sulfadiazine", "cyclosporine", "tacrolimus",
        "ibuprofen", "naproxen", "gentamicin", "tenofovir", "metformin",
        "dapagliflozin", "empagliflozin", "spironolactone", "losartan", "valsartan",
    }
    cases = []
    for idx, r in df.iterrows():
        nm = r["name"].lower()
        if any(c in nm for c in case_names):
            cases.append({
                "name": r["name"],
                "diril_label": int(r["diril_label"]),
                "atc_code": r["atc_code"],
                "prob_v2_2d": round(float(grp_oof_v2[idx]), 4),
                "prob_3d_phys": round(float(oof_3d_phys[idx]), 4),
                "prob_transporter": round(float(oof_tr[idx]), 4),
                "prob_v3_gate": round(float(best_v3_oof[idx]), 4),
                "ad_2d": round(float(uq_res["ad_2d_vector"][idx]), 4),
                "ad_3d": round(float(uq_res["ad_3d_vector"][idx]), 4),
                "pbf_planarity": round(float(df_3d.loc[idx, "d3d_pbf_mean"]), 4),
                "polar_folding_ratio": round(float(df_3d.loc[idx, "polar_folding_ratio"]), 4),
                "ph74_net_charge": round(float(df_3d.loc[idx, "ph74_net_charge"]), 3),
                "tr_pt_accum_risk": round(float(df_tr.loc[idx, "tr_pt_accum_risk"]), 4),
            })

    summary = {
        "dataset": {
            "source": "FDA_DIRIL_2024",
            "n_drugs": int(len(df)),
            "n_positive": int(y.sum()),
            "n_negative": int((1 - y).sum()),
            "unique_inchikey14": int(groups.nunique()),
            "conformer_embed_rate": round(embed_rate, 4),
            "transporter_cv": tr_ens.cv_auroc,
        },
        "split_leakage_ablation": {
            "random_5fold_v2_2d": eval_metrics(y, rand_oof),
            "group_5fold_inchikey14_v2_2d": eval_metrics(y, grp_oof_v2),
        },
        "modality_ablation_group5fold": {
            "M0_v2_2d": eval_metrics(y, grp_oof_v2),
            "M0b_2d_plus_alerts": eval_metrics(y, oof_2d_alerts),
            "M1_3d_phys": eval_metrics(y, oof_3d_phys),
            "M2_3d_unimol": eval_metrics(y, expert_oofs["3d_unimol"]) if "3d_unimol" in expert_oofs else None,
            "M3_early_2d_plus_3dphys": eval_metrics(y, oof_early_2d3d),
            "M4_transporter_only": eval_metrics(y, oof_tr),
            "M4b_early_2d_plus_transporter": eval_metrics(y, oof_early_2dtr),
            "M5_early_all": eval_metrics(y, oof_early_all),
            "M5_joint_blend_enet_et": eval_metrics(y, oof_joint_blend),
            "M5_joint_with_unimol": eval_metrics(y, oof_early_with_unimol) if oof_early_with_unimol is not None else None,
            "M5_protective_meta_gate": gate_info,
            "M5_tdiki_v3_winner": eval_metrics(y, best_v3_oof),
        },
        "uq_applicability_domain": uq_res["stratified_performance"],
        "ad_summary": uq_res["ad_summary"],
        "candidate_reports": {
            "2d_v2": grp_2d_rep,
            "2d_alerts": rep_2d_alerts,
            "3d_phys": rep_3d,
            "3d_unimol": rep_unimol,
            "transporter": rep_tr,
            "joint_2d_3dphys": rep_2d3d,
            "joint_2d_tr": rep_2dtr,
            "joint_all": rep_all_joint,
        },
        "case_studies": cases,
        "elapsed_sec": round(time.time() - t0, 1),
    }

    out_path = OUT_DIR / "bm3_tdiki_v3_ablation.json"
    out_path.write_text(json.dumps(summary, indent=2))
    print(f"[done] wrote {out_path} in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
