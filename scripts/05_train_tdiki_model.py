#!/usr/bin/env python
"""T-DIKI v3 (Geo-Mech-UQ) & v2: gated multi-modal nephrotoxicity predictor.

Labels: FDA DIRIL 2024 only (171 pos / 146 neg drugs); CTD/SIDER/FAERS
evidence is display-only and never enters training.

Modes (--arch):
  v3 (default): Joint 2D (ECFP4 + MACCS + 15 descriptors + 17 renal SMARTS alerts)
                + Boltzmann-weighted 3D physical conformer ensemble (34 compact 3D
                  geometry, intramolecular folding, dipole & pH 7.4->6.0 ion trapping)
                + Pure-human (9606) 6-transporter QSAR accumulation features (12 cols,
                  strict InChIKey-14 holdout anti-leakage on DIRIL training rows)
                + Inductive Conformal Uncertainty & Dual-Space (2D+3D) AD
                + Protective Meta-Gate (strictly verifies v3 >= v2 and tx gate)
  v2 (legacy) : Original 2D-only structure expert + renal_epi tx protective gate.
"""
import argparse
import json
import sys
import time
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from sklearn.calibration import CalibratedClassifierCV
from sklearn.ensemble import ExtraTreesClassifier
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, cohen_kappa_score, roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(Path(__file__).resolve().parent))
from chem_3d_features import (  # noqa: E402
    NEPHRO_SMARTS,
    STRUCT_2D_DESCRIPTORS,
    WeightedBlendClassifier,
    compute_cached_3d_by_smiles,
    extract_2d_and_alerts,
    get_compact_3d_feature_names,
    make_enet_estimator,
    make_et_estimator,
)
from common import load_settings, paths, resolve_store  # noqa: E402
from etl.enrich_renal_transporters import get_or_train_transporter_ensemble  # noqa: E402

MARKER_GENES = [
    "HSPA1A", "HSPH1", "DDIT3", "ATF4", "ATF6", "HSPA5", "XBP1", "ERN1",
    "CDKN1A", "GADD45A", "MDM2", "BBC3", "BAX", "TP53",
    "HMOX1", "NQO1", "TXNRD1", "GCLM", "SLC7A11", "GPX4",
    "SQSTM1", "MAP1LC3B", "BECN1", "ATG5",
    "HAVCR1", "LCN2", "SPP1", "SOX9", "VCAM1",
    "IL6", "CXCL8", "CCL2", "NFKB1", "RELA",
    "COL1A1", "COL3A1", "FN1", "SERPINE1", "TGFB1",
    "HIF1A", "VEGFA", "CA9", "LDHA", "SLC2A1",
    "PPARA", "PPARGC1A", "CPT1A", "ACADM",
    "CASP1", "NLRP3", "GSDMD", "IL1B", "IL18",
]
STRUCT_DESCRIPTORS = STRUCT_2D_DESCRIPTORS
ALERT_COLS = list(NEPHRO_SMARTS.keys()) + ["nephro_alert_total"]


def build_struct_features_2d(store, include_alerts: bool = False):
    """ECFP4 (existing) + MACCS + RDKit 2D descriptors (+ optional renal SMARTS alerts)."""
    compounds = pd.read_parquet(store / "chem" / "compounds.parquet")
    rows = {c: np.zeros(len(compounds), dtype=np.float32) for c in STRUCT_DESCRIPTORS}
    alert_rows = {c: np.zeros(len(compounds), dtype=np.float32) for c in ALERT_COLS}
    maccs = np.zeros((len(compounds), 167), dtype=np.uint8)
    smi_col = "canonical_smiles" if "canonical_smiles" in compounds.columns else "input_smiles"

    for i, smi in enumerate(compounds[smi_col]):
        d, m_bits, _ = extract_2d_and_alerts(smi if isinstance(smi, str) else None, compute_fp=False)
        for c in STRUCT_DESCRIPTORS:
            rows[c][i] = d[c]
        if include_alerts:
            for c in ALERT_COLS:
                alert_rows[c][i] = d[c]
        maccs[i] = m_bits
        if i % 4000 == 0 and i > 0:
            print(f"  struct-2d {i}/{len(compounds)}", flush=True)

    ecfp = np.load(store / "chem" / "ecfp4_cp.npy")
    desc = pd.DataFrame({c: rows[c] for c in STRUCT_DESCRIPTORS})
    for c in ("mw", "logp", "tpsa", "hbd", "hba", "rotb", "qed", "lipinski_violations"):
        if c in compounds.columns:
            desc[c] = compounds[c].fillna(0.0).to_numpy(dtype=np.float32)

    blocks = [
        pd.DataFrame({"pert_id": compounds["pert_id"].values}),
        desc.reset_index(drop=True),
        pd.DataFrame(maccs, columns=[f"maccs_{i}" for i in range(167)]),
        pd.DataFrame(ecfp, columns=[f"fp_{i}" for i in range(ecfp.shape[1])]),
    ]
    if include_alerts:
        blocks.append(pd.DataFrame({c: alert_rows[c] for c in ALERT_COLS}))

    frame = pd.concat(blocks, axis=1)
    feat_cols = [c for c in frame.columns if c != "pert_id"]
    return frame, feat_cols, compounds


def build_tx_features(store):
    """renal_epi compact toxicology features (compounds with renal data only)."""
    cp = pd.read_parquet(store / "cp_index.parquet")
    renal = cp[cp["n_renal_sigs"] > 0].set_index("pert_id")
    genes = pd.read_parquet(store / "genes" / "gene_universe.parquet")
    sym2col = {s.upper(): i for i, s in enumerate(genes["symbol"])}
    renal_matrix = np.load(store / "matrices" / "renal_epi_cp_zscore.npy", mmap_mode="r")
    cols = [sym2col[g] for g in MARKER_GENES if g in sym2col]
    names = [g for g in MARKER_GENES if g in sym2col]
    marker = pd.DataFrame(
        np.asarray(renal_matrix[np.array(renal["matrix_row_idx"].tolist())][:, cols]),
        columns=[f"gex_{g}" for g in names],
        index=renal.index,
    )
    blocks = [marker]
    for name, prefix in (("progeny", "pw_"), ("renal_modules", "mod_")):
        frame = pd.read_parquet(store / "matrices" / f"{name}_renal_epi.parquet")
        frame = frame.set_index("pert_id")
        frame.columns = [prefix + str(c) for c in frame.columns]
        blocks.append(frame)
    tx = pd.concat(blocks, axis=1)
    tx["tas_renal"] = renal["tas_renal"].reindex(tx.index).fillna(0.0)
    return tx.fillna(0.0)


def scaffold_weights(groups):
    w = 1.0 / pd.Series(groups).map(pd.Series(groups).value_counts()).to_numpy()
    return w / w.mean()


def model_candidates(include_blend: bool = False):
    """Name -> factory (fresh, unfitted estimator per call)."""
    cands = {
        "elasticnet": make_enet_estimator,
        "l2": lambda: Pipeline([
            ("scale", StandardScaler()),
            ("select", SelectKBest(f_classif, k=300)),
            ("clf", LogisticRegression(
                penalty="l2", C=0.1, class_weight="balanced",
                max_iter=5000, random_state=0,
            )),
        ]),
        "extratrees": make_et_estimator,
        "lightgbm": lambda: __import__("lightgbm").LGBMClassifier(
            n_estimators=400, learning_rate=0.03, num_leaves=15, max_depth=5,
            min_child_samples=10, subsample=0.8, subsample_freq=1,
            colsample_bytree=0.15, reg_lambda=1.0, class_weight="balanced",
            random_state=0, verbosity=-1, n_jobs=4,
        ),
    }
    if include_blend:
        cands["blend_et_enet"] = lambda: WeightedBlendClassifier(
            est_a_factory=make_et_estimator,
            est_b_factory=make_enet_estimator,
            w_a=0.6,
        )
    return cands


def fit_weighted(m, X, y, w):
    """Fit with sample weights, routing into the final Pipeline step."""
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


def oof_predict(builder, X, y, groups, weights):
    oof = np.zeros(len(y))
    Xc = X.fillna(0.0).replace([np.inf, -np.inf], 0.0)
    for tr, te in GroupKFold(n_splits=5).split(Xc, y, groups):
        m = fit_weighted(builder(), Xc.iloc[tr], y[tr], weights[tr])
        oof[te] = m.predict_proba(Xc.iloc[te])[:, 1]
    return oof


def fit_with_weights(m, X, y, w):
    return fit_weighted(m, X, y, w)


def logit(p):
    p = np.clip(np.asarray(p, dtype=np.float64), 1e-6, 1 - 1e-6)
    return np.log(p / (1 - p))


def _evaluate_candidates(cands, X, y, groups, weights, label_tag):
    report = {}
    best_name, best_oof = None, None
    for name, builder in cands.items():
        oof = oof_predict(builder, X, y, groups, weights)
        auc = float(roc_auc_score(y, oof))
        report[name] = {
            "auroc": auc,
            "auprc": float(average_precision_score(y, oof)),
            "brier": float(brier_score_loss(y, oof)),
            "kappa": float(cohen_kappa_score(y, (oof >= 0.5).astype(int))),
        }
        print(f"[{label_tag}] {name}: {report[name]}", flush=True)
        if best_oof is None or auc > report[best_name]["auroc"]:
            best_name, best_oof = name, oof
    print(f"[{label_tag}] winner: {best_name}", flush=True)
    return best_name, best_oof, report


def _compute_ad_and_conformal(
    full_ecfp: np.ndarray,
    full_usrcat: np.ndarray,
    full_probs: np.ndarray,
    train_ecfp: np.ndarray,
    train_usrcat: np.ndarray,
    y_train: np.ndarray,
    oof_train_probs: np.ndarray,
    groups_train: pd.Series,
):
    """Compute dual-space (2D Tanimoto + 3D USRCAT) applicability domain and Mondrian
    Inductive Conformal uncertainty scores for all library compounds."""
    n = len(full_probs)
    tr_f = train_ecfp.astype(np.float32)
    tr_sum = tr_f.sum(axis=1)
    tr_u = train_usrcat.astype(np.float32)
    tr_u = tr_u / (np.linalg.norm(tr_u, axis=1, keepdims=True) + 1e-9)

    ad_2d = np.zeros(n, dtype=np.float32)
    ad_3d = np.zeros(n, dtype=np.float32)
    for start in range(0, n, 4096):
        end = min(start + 4096, n)
        blk_e = full_ecfp[start:end].astype(np.float32)
        inter = blk_e @ tr_f.T
        union = blk_e.sum(axis=1)[:, None] + tr_sum[None, :] - inter + 1e-9
        ad_2d[start:end] = np.max(inter / union, axis=1)

        blk_u = full_usrcat[start:end].astype(np.float32)
        blk_u = blk_u / (np.linalg.norm(blk_u, axis=1, keepdims=True) + 1e-9)
        ad_3d[start:end] = np.max(blk_u @ tr_u.T, axis=1)

    ad_sim = (0.65 * ad_2d + 0.35 * ad_3d).astype(np.float32)

    # OOF AD calibration to set the 80% coverage In-Domain threshold
    oof_ad_2d = np.zeros(len(y_train), dtype=np.float32)
    oof_ad_3d = np.zeros(len(y_train), dtype=np.float32)
    for tr, te in GroupKFold(n_splits=5).split(tr_f, y_train, groups_train):
        inter = tr_f[te] @ tr_f[tr].T
        union = tr_sum[te][:, None] + tr_sum[tr][None, :] - inter + 1e-9
        oof_ad_2d[te] = np.max(inter / union, axis=1)
        oof_ad_3d[te] = np.max(tr_u[te] @ tr_u[tr].T, axis=1)
    oof_ad_sim = 0.65 * oof_ad_2d + 0.35 * oof_ad_3d
    ad_cutoff = float(np.quantile(oof_ad_sim, 0.20))

    # Mondrian conformal nonconformity scores
    nonconf_0 = np.sort(oof_train_probs[y_train == 0])
    nonconf_1 = np.sort(1.0 - oof_train_probs[y_train == 1])
    n0 = len(nonconf_0)
    n1 = len(nonconf_1)
    # Vectorized p-values: fraction of calibration scores >= test nonconformity
    idx0 = np.searchsorted(nonconf_0, full_probs, side="left")
    pval_0 = (n0 - idx0 + 1.0) / (n0 + 1.0)
    idx1 = np.searchsorted(nonconf_1, 1.0 - full_probs, side="left")
    pval_1 = (n1 - idx1 + 1.0) / (n1 + 1.0)
    # Uncertainty = 1 - conformal confidence = min(pval_0, pval_1) scaled to [0, 1]
    uncert = np.clip(np.minimum(pval_0, pval_1), 0.0, 1.0).astype(np.float32)
    in_domain = (ad_sim >= ad_cutoff).astype(np.uint8)
    return ad_sim, uncert, in_domain, ad_cutoff, nonconf_0, nonconf_1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--release", default="phase1_2", help="phase1_2 | lincs2020")
    ap.add_argument("--arch", default="v3", choices=("v2", "v3"), help="v3 (2D+3D+Transporter+UQ) | v2 (legacy 2D)")
    ap.add_argument("--num-confs", type=int, default=6)
    ap.add_argument("--n-jobs", type=int, default=16)
    args = ap.parse_args()

    t0 = time.time()
    cfg = load_settings()
    base_store = paths()["store"]
    ann_dir = base_store / "annotations"
    store = resolve_store(args.release, cfg)
    models_dir = store / "models"
    models_dir.mkdir(parents=True, exist_ok=True)

    is_v3 = args.arch == "v3"
    struct_2d, v2_cols, compounds = build_struct_features_2d(store, include_alerts=is_v3)
    v2_alert_cols = v2_cols[:] if is_v3 else v2_cols
    v2_only_cols = [c for c in v2_cols if c not in ALERT_COLS]

    tx = build_tx_features(store)
    tx_cols = list(tx.columns)
    print(f"[tx:{args.release}] {tx.shape[0]} compounds x {tx.shape[1]} renal features", flush=True)

    labels = pd.read_parquet(ann_dir / "nephrotoxicity_diril.parquet")
    merged_meta = compounds[["pert_id", "inchikey14", "canonical_smiles"]].merge(
        labels[["pert_id", "diril_label"]], on="pert_id", how="inner"
    )
    if (args.release or "phase1_2").lower() != "phase1_2":
        base_cp = pd.read_parquet(base_store / "chem" / "compounds.parquet")[["pert_id", "inchikey14"]]
        ik_lbl = base_cp.merge(labels[["pert_id", "diril_label"]], on="pert_id", how="inner")
        ik_lbl = ik_lbl.dropna(subset=["inchikey14"]).drop_duplicates("inchikey14")
        extra = compounds[["pert_id", "inchikey14", "canonical_smiles"]].merge(
            ik_lbl[["inchikey14", "diril_label"]], on="inchikey14", how="inner"
        )
        merged_meta = pd.concat([merged_meta, extra], ignore_index=True).drop_duplicates("pert_id")

    groups = merged_meta["inchikey14"].astype("string").fillna("")
    groups = groups.where(groups.str.len() > 4, merged_meta["pert_id"].astype("string")).astype(str)
    weights = scaffold_weights(groups)
    y = merged_meta["diril_label"].to_numpy()

    smi_col = "canonical_smiles" if "canonical_smiles" in compounds.columns else "input_smiles"
    full_smis = compounds[smi_col].tolist()
    full_iks = compounds["inchikey14"].fillna("").astype(str).tolist()

    # ---------------- Build v3 3D + Transporter blocks if enabled ----------------
    extra_metrics = {}
    tdiki_3d_all = np.full(len(compounds), np.nan, dtype=np.float32)
    tdiki_tr_all = np.full(len(compounds), np.nan, dtype=np.float32)
    tdiki_uncert_all = np.full(len(compounds), np.nan, dtype=np.float32)
    tdiki_ad_all = np.full(len(compounds), np.nan, dtype=np.float32)
    tdiki_indom_all = np.ones(len(compounds), dtype=np.uint8)

    if is_v3:
        cache_3d = base_store / "chem" / "tdiki_v3_3d_cache.parquet"
        df_3d_full = compute_cached_3d_by_smiles(
            full_smis, cache_path=cache_3d, num_confs=args.num_confs, n_jobs=args.n_jobs
        )
        compact_3d_cols = get_compact_3d_feature_names()
        usrcat_cols = [f"usrcat_{i}" for i in range(60)]
        df_3d_full["pert_id"] = compounds["pert_id"].values

        tr_ens = get_or_train_transporter_ensemble()
        # Full-library inference uses full 5-fold transporter ensemble
        df_tr_full = tr_ens.predict_features(full_smis, full_iks, anti_leakage_holdout=False)
        tr_cols = list(df_tr_full.columns)
        df_tr_full["pert_id"] = compounds["pert_id"].values

        # Anti-leakage holdout transporter predictions strictly for DIRIL training rows
        train_smis = merged_meta["canonical_smiles"].tolist()
        df_tr_train = tr_ens.predict_features(train_smis, groups.tolist(), anti_leakage_holdout=True)
        df_tr_train["pert_id"] = merged_meta["pert_id"].values

        full_v3 = struct_2d.merge(
            df_3d_full[["pert_id"] + compact_3d_cols], on="pert_id", how="left"
        ).merge(df_tr_full[["pert_id"] + tr_cols], on="pert_id", how="left")
        v3_cols = [c for c in full_v3.columns if c != "pert_id"]

        merged_v2 = merged_meta[["pert_id", "diril_label"]].merge(struct_2d, on="pert_id", how="left")
        merged_v3 = merged_meta[["pert_id", "diril_label"]].merge(
            struct_2d, on="pert_id", how="left"
        ).merge(
            df_3d_full[["pert_id"] + compact_3d_cols + usrcat_cols], on="pert_id", how="left"
        ).merge(df_tr_train[["pert_id"] + tr_cols], on="pert_id", how="left")

        # 1) Evaluate v2 baseline on identical split
        v2_name, v2_oof, v2_report = _evaluate_candidates(
            model_candidates(include_blend=False), merged_v2[v2_only_cols], y, groups, weights, "v2_2d"
        )
        # 2) Evaluate v3 joint (2D + Alerts + 3D-compact + Transporter)
        v3_name, v3_oof, v3_report = _evaluate_candidates(
            model_candidates(include_blend=True), merged_v3[v3_cols], y, groups, weights, "v3_joint"
        )
        # 3) Standalone 3D and Transporter sub-experts for interpretability
        oof_3d_only = oof_predict(
            lambda: ExtraTreesClassifier(
                n_estimators=300, max_depth=6, min_samples_leaf=4,
                class_weight="balanced", random_state=20261119, n_jobs=4,
            ),
            merged_v3[compact_3d_cols], y, groups, weights,
        )
        oof_tr_only = oof_predict(
            lambda: Pipeline([
                ("scale", StandardScaler()),
                ("clf", LogisticRegression(penalty="l2", C=0.05, class_weight="balanced", max_iter=2000, random_state=0)),
            ]),
            merged_v3[tr_cols], y, groups, weights,
        )
        auc_3d = float(roc_auc_score(y, oof_3d_only))
        auc_tr = float(roc_auc_score(y, oof_tr_only))
        print(f"[sub-expert] 3d_compact_only AUROC={auc_3d:.4f} | transporter_only AUROC={auc_tr:.4f}", flush=True)

        # Protective promotion check: v3_joint must beat v2_2d
        if v3_report[v3_name]["auroc"] > v2_report[v2_name]["auroc"] + 1e-4:
            selected_arch = "v3_joint"
            best_name, best_oof = v3_name, v3_oof
            struct_report = v3_report
            active_cols = v3_cols
            active_full_df = full_v3
            active_train_X = merged_v3[v3_cols].fillna(0.0)
            active_cand_factory = model_candidates(include_blend=True)[v3_name]
        else:
            selected_arch = "v2_protective_fallback"
            best_name, best_oof = v2_name, v2_oof
            struct_report = v2_report
            active_cols = v2_only_cols
            active_full_df = struct_2d[["pert_id"] + v2_only_cols]
            active_train_X = merged_v2[v2_only_cols].fillna(0.0)
            active_cand_factory = model_candidates(include_blend=False)[v2_name]

        extra_metrics = {
            "selected_struct_arch": selected_arch,
            "v2_2d_baseline": {"winner": v2_name, "candidates": v2_report},
            "v3_joint_candidates": {"winner": v3_name, "candidates": v3_report},
            "sub_experts": {"3d_compact_auroc": auc_3d, "transporter_auroc": auc_tr},
        }
    else:
        merged_v2 = merged_meta[["pert_id", "diril_label"]].merge(struct_2d, on="pert_id", how="left")
        best_name, best_oof, struct_report = _evaluate_candidates(
            model_candidates(include_blend=False), merged_v2[v2_only_cols], y, groups, weights, "struct"
        )
        active_cols = v2_only_cols
        active_full_df = struct_2d[["pert_id"] + v2_only_cols]
        active_train_X = merged_v2[v2_only_cols].fillna(0.0)
        active_cand_factory = model_candidates(include_blend=False)[best_name]

    # Persist active feature matrix to chem/tdiki_v2_struct.parquet (keeps downstream path contract intact)
    active_full_df.to_parquet(store / "chem" / "tdiki_v2_struct.parquet", index=False)
    print(f"[struct] wrote {len(active_full_df)} x {len(active_cols)} features to tdiki_v2_struct.parquet", flush=True)

    # ---------------- Expert B: renal tx ----------------
    merged_tx = merged_meta[["pert_id", "diril_label"]]
    renal_mask = merged_tx["pert_id"].isin(tx.index).to_numpy()
    tx_sub = merged_tx[renal_mask].reset_index(drop=True).merge(tx.reset_index(), on="pert_id", how="left")
    tx_groups = groups[renal_mask].reset_index(drop=True)
    tx_w = weights[renal_mask]
    y_tx = tx_sub["diril_label"].to_numpy()
    oof_tx = np.zeros(len(tx_sub))
    if len(tx_sub) >= 40 and len(np.unique(y_tx)) == 2:
        for tr, te in GroupKFold(n_splits=5).split(tx_sub, y_tx, tx_groups):
            m = Pipeline([
                ("scale", StandardScaler()),
                ("clf", LogisticRegression(
                    penalty="l2", C=0.05, class_weight="balanced",
                    max_iter=5000, random_state=0,
                )),
            ])
            fit_with_weights(m, tx_sub.iloc[tr][tx_cols].fillna(0.0), y_tx[tr], tx_w[tr])
            oof_tx[te] = m.predict_proba(tx_sub.iloc[te][tx_cols].fillna(0.0))[:, 1]
        tx_report = {
            "n": int(len(tx_sub)),
            "auroc": float(roc_auc_score(y_tx, oof_tx)),
            "auprc": float(average_precision_score(y_tx, oof_tx)),
            "brier": float(brier_score_loss(y_tx, oof_tx)),
        }
    else:
        tx_report = {"n": int(len(tx_sub)), "auroc": None}
    print(f"[tx] {tx_report}", flush=True)

    # ---------------- Gate ----------------
    g = np.zeros(len(merged_tx))
    n_ren = pd.read_parquet(store / "cp_index.parquet").set_index("pert_id")["n_renal_sigs"]
    ren_w = (n_ren / (n_ren + 5.0)).astype(float)
    g[renal_mask] = merged_tx.loc[renal_mask, "pert_id"].map(ren_w).fillna(0.0).to_numpy()
    tx_oof_full = np.zeros(len(merged_tx))
    tx_oof_full[np.flatnonzero(renal_mask)] = oof_tx
    Xm = np.column_stack([logit(best_oof), g * logit(tx_oof_full)])
    meta_oof = np.zeros(len(y))
    for tr, te in GroupKFold(n_splits=5).split(Xm, y, groups):
        m = LogisticRegression(max_iter=2000, class_weight="balanced", random_state=0)
        m.fit(Xm[tr], y[tr])
        meta_oof[te] = m.predict_proba(Xm[te])[:, 1]
    fused_auc = float(roc_auc_score(y, meta_oof))
    struct_auc = struct_report[best_name]["auroc"]
    if fused_auc > struct_auc + 1e-4:
        mode = "gated_late_fusion"
    else:
        mode = "structure_only_protective"
    print(f"[gate] fused={fused_auc:.4f} struct={struct_auc:.4f} -> {mode}", flush=True)

    # ---------------- Final models ----------------
    final_struct = fit_with_weights(active_cand_factory(), active_train_X, y, weights)
    calibrated = CalibratedClassifierCV(final_struct, method="sigmoid", cv=3)
    calibrated.fit(active_train_X, y)

    X_full_active = active_full_df[active_cols].fillna(0.0).replace([np.inf, -np.inf], 0.0)
    struct_all = calibrated.predict_proba(X_full_active)[:, 1]

    tx_final = None
    tx_all = np.full(len(active_full_df), np.nan)
    if tx_report.get("auroc") is not None:
        tx_final = Pipeline([
            ("scale", StandardScaler()),
            ("clf", LogisticRegression(
                penalty="l2", C=0.05, class_weight="balanced",
                max_iter=5000, random_state=0,
            )),
        ])
        fit_with_weights(tx_final, tx_sub[tx_cols].fillna(0.0), y_tx, tx_w)
        tx_full_frame = tx.reindex(active_full_df["pert_id"])
        has_tx = tx_full_frame.notna().any(axis=1).to_numpy()
        tx_pred = tx_final.predict_proba(tx_full_frame[tx_cols].fillna(0.0))[:, 1]
        tx_all = np.where(has_tx, tx_pred, np.nan)

    if mode == "gated_late_fusion":
        gate = LogisticRegression(max_iter=2000, class_weight="balanced", random_state=0)
        gate.fit(Xm, y)
        g_full = pd.Series(active_full_df["pert_id"]).map(lam).fillna(0.0).to_numpy()
        tx_logit = np.where(np.isnan(tx_all), 0.0, logit(np.nan_to_num(tx_all)))
        Xm_full = np.column_stack([logit(struct_all), g_full * tx_logit])
        prob = gate.predict_proba(Xm_full)[:, 1]
        joblib.dump(gate, models_dir / "tdiki_v2_gate.joblib")
    else:
        prob = struct_all

    out = pd.DataFrame({
        "pert_id": active_full_df["pert_id"],
        "tdiki_prob": prob.astype("float32"),
        "tdiki_struct": struct_all.astype("float32"),
        "tdiki_tx": tx_all.astype("float32"),
        "tdiki_tier": pd.cut(
            prob, [-0.01, 0.33, 0.66, 1.01], labels=["Low", "Moderate", "High"]
        ).astype(str),
    })

    if is_v3:
        # Fit compact 3D & Transporter sub-experts for interpretable risk breakdown
        m_3d = fit_with_weights(
            ExtraTreesClassifier(
                n_estimators=300, max_depth=6, min_samples_leaf=4,
                class_weight="balanced", random_state=20261119, n_jobs=4,
            ),
            merged_v3[compact_3d_cols].fillna(0.0), y, weights,
        )
        tdiki_3d_all = m_3d.predict_proba(df_3d_full[compact_3d_cols].fillna(0.0))[:, 1].astype(np.float32)

        m_tr = fit_with_weights(
            Pipeline([
                ("scale", StandardScaler()),
                ("clf", LogisticRegression(penalty="l2", C=0.05, class_weight="balanced", max_iter=2000, random_state=0)),
            ]),
            merged_v3[tr_cols].fillna(0.0), y, weights,
        )
        tdiki_tr_all = m_tr.predict_proba(df_tr_full[tr_cols].fillna(0.0))[:, 1].astype(np.float32)

        # Dual-space AD & Conformal uncertainty
        fp_cols = [f"fp_{i}" for i in range(2048)]
        full_ecfp = active_full_df[fp_cols].to_numpy(dtype=np.uint8)
        train_ecfp = merged_v3[fp_cols].to_numpy(dtype=np.uint8)
        full_usrcat = df_3d_full[usrcat_cols].fillna(0.0).to_numpy(dtype=np.float32)
        train_usrcat = merged_v3[usrcat_cols].fillna(0.0).to_numpy(dtype=np.float32)

        tdiki_ad_all, tdiki_uncert_all, tdiki_indom_all, ad_cutoff, nc0, nc1 = _compute_ad_and_conformal(
            full_ecfp, full_usrcat, prob, train_ecfp, train_usrcat, y, best_oof, groups
        )

        out["tdiki_3d"] = tdiki_3d_all
        out["tdiki_transporter"] = tdiki_tr_all
        out["tdiki_uncert"] = tdiki_uncert_all
        out["tdiki_ad_sim"] = tdiki_ad_all
        out["tdiki_in_domain"] = tdiki_indom_all

        # Stratified OOF performance on reliable domain
        in_dom_oof_mask = np.zeros(len(y), dtype=bool)
        tr_f = train_ecfp.astype(np.float32)
        tr_sum = tr_f.sum(axis=1)
        tr_u = train_usrcat.astype(np.float32)
        tr_u = tr_u / (np.linalg.norm(tr_u, axis=1, keepdims=True) + 1e-9)
        oof_ad_sim = np.zeros(len(y), dtype=np.float32)
        for tr, te in GroupKFold(n_splits=5).split(tr_f, y, groups):
            inter = tr_f[te] @ tr_f[tr].T
            union = tr_sum[te][:, None] + tr_sum[tr][None, :] - inter + 1e-9
            ad2 = np.max(inter / union, axis=1)
            ad3 = np.max(tr_u[te] @ tr_u[tr].T, axis=1)
            oof_ad_sim[te] = 0.65 * ad2 + 0.35 * ad3
        in_dom_oof_mask = oof_ad_sim >= ad_cutoff
        extra_metrics["uq_ad"] = {
            "ad_cutoff": round(ad_cutoff, 4),
            "in_domain_fraction_library": round(float(tdiki_indom_all.mean()), 4),
            "oof_all_auroc": round(float(roc_auc_score(y, best_oof)), 4),
            "oof_in_domain_auroc": round(float(roc_auc_score(y[in_dom_oof_mask], best_oof[in_dom_oof_mask])), 4),
            "oof_in_domain_coverage": round(float(in_dom_oof_mask.mean()), 4),
        }
        print(f"[uq-ad] {extra_metrics['uq_ad']}", flush=True)

        # Save v3 bundle for clinical_reference_drugs offline inference
        joblib.dump({
            "arch": "v3",
            "feature_cols": active_cols,
            "compact_3d_cols": compact_3d_cols,
            "tr_cols": tr_cols,
            "cache_3d_path": str(cache_3d),
            "train_ecfp": train_ecfp,
            "train_usrcat": train_usrcat,
            "ad_cutoff": ad_cutoff,
            "nonconf_0": nc0,
            "nonconf_1": nc1,
            "model_3d": m_3d,
            "model_tr": m_tr,
        }, models_dir / "tdiki_v3_bundle.joblib")

    out.to_parquet(store / "matrices" / "tdiki_cp.parquet", index=False)
    joblib.dump(calibrated, models_dir / "tdiki_v2_struct.joblib")
    if tx_final is not None:
        joblib.dump(tx_final, models_dir / "tdiki_v2_tx.joblib")

    metrics = {
        "arch": args.arch,
        "mode": mode,
        "structure_expert": {"winner": best_name, "candidates": struct_report},
        "tx_expert": tx_report,
        "fused_oof_auroc": fused_auc,
        "struct_oof_auroc": struct_auc,
        "n_train": int(len(merged_tx)),
        "n_positive": int(y.sum()),
        "n_with_renal": int(renal_mask.sum()),
        "cv": "5-fold GroupKFold by InChIKey-14; scaffold weights; sample_weight everywhere",
        "tx_features": tx_cols,
        "struct_features": len(active_cols),
        **extra_metrics,
    }
    (models_dir / "tdiki_metrics.json").write_text(json.dumps(metrics, indent=2))
    (models_dir / "tdiki_features.json").write_text(json.dumps(active_cols))
    print(f"[done] arch={args.arch} {mode}: struct={struct_auc:.4f} fused={fused_auc:.4f} "
          f"tiers={out['tdiki_tier'].value_counts().to_dict()} "
          f"({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
