#!/usr/bin/env python
"""Deterministic data export for T-DIKI (Geo-Mech-UQ) SCI Main & Supplementary Figures."""
from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

import joblib
import lightgbm as lgb
import numpy as np
import pandas as pd
from rdkit import Chem
from scipy.stats import kruskal, mannwhitneyu, spearmanr
from sklearn.decomposition import PCA
from sklearn.ensemble import ExtraTreesClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    average_precision_score,
    brier_score_loss,
    cohen_kappa_score,
    roc_auc_score,
    roc_curve,
)
from sklearn.model_selection import GroupKFold
from sklearn.naive_bayes import BernoulliNB
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

warnings.filterwarnings("ignore")

ROOT = Path("/public/home/dongb/agent/renalkb")
for p in (ROOT / "backend", ROOT / "scripts", ROOT / "scripts" / "etl", ROOT / "benchmarks"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

from chem_3d_features import (  # noqa: E402
    NEPHRO_SMARTS,
    STRUCT_2D_DESCRIPTORS,
    WeightedBlendClassifier,
    compute_2d_frame,
    get_3d_feature_names,
    get_compact_3d_feature_names,
    make_enet_estimator,
    make_et_estimator,
    standardize_mol,
)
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

ALERT_COLS = list(NEPHRO_SMARTS.keys()) + ["nephro_alert_total"]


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
            try:
                m.fit(X, y, **{f"{last}__sample_weight": w})
            except (TypeError, ValueError):
                m.fit(X, y)
        else:
            m.fit(X, y)
    return m


def oof_predict(builder, X: pd.DataFrame, y: np.ndarray, groups: pd.Series, weights: np.ndarray | None) -> np.ndarray:
    oof = np.zeros(len(y), dtype=np.float64)
    Xc = X.fillna(0.0).replace([np.inf, -np.inf], 0.0)
    for tr, te in GroupKFold(n_splits=5).split(Xc, y, groups):
        m = builder()
        if weights is not None:
            fit_weighted(m, Xc.iloc[tr], y[tr], weights[tr])
        else:
            m.fit(Xc.iloc[tr], y[tr])
        oof[te] = m.predict_proba(Xc.iloc[te])[:, 1]
    return oof


def wilson_ci(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n <= 0:
        return 0.0, 0.0
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = z * np.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / denom
    return max(0.0, float(center - half)), min(1.0, float(center + half))


def bootstrap_auroc_se(y: np.ndarray, prob: np.ndarray, n_boot: int = 500, seed: int = 20261119) -> float:
    rng = np.random.default_rng(seed)
    n = len(y)
    aucs = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        yt = y[idx]
        if len(np.unique(yt)) < 2:
            continue
        aucs.append(roc_auc_score(yt, prob[idx]))
    return float(np.std(aucs, ddof=1)) if aucs else 0.0


def build_tx_features(store_dir: Path) -> pd.DataFrame:
    cp = pd.read_parquet(store_dir / "cp_index.parquet")
    renal = cp[cp["n_renal_sigs"] > 0].set_index("pert_id")
    genes = pd.read_parquet(store_dir / "genes" / "gene_universe.parquet")
    sym2col = {s.upper(): i for i, s in enumerate(genes["symbol"])}
    renal_matrix = np.load(store_dir / "matrices" / "renal_epi_cp_zscore.npy", mmap_mode="r")
    cols = [sym2col[g] for g in MARKER_GENES if g in sym2col]
    names = [g for g in MARKER_GENES if g in sym2col]
    marker = pd.DataFrame(
        np.asarray(renal_matrix[np.array(renal["matrix_row_idx"].tolist())][:, cols]),
        columns=[f"gex_{g}" for g in names],
        index=renal.index,
    )
    blocks = [marker]
    for name, prefix in (("progeny", "pw_"), ("renal_modules", "mod_")):
        frame = pd.read_parquet(store_dir / "matrices" / f"{name}_renal_epi.parquet").set_index("pert_id")
        frame.columns = [prefix + str(c) for c in frame.columns]
        blocks.append(frame)
    tx = pd.concat(blocks, axis=1)
    tx["tas_renal"] = renal["tas_renal"].reindex(tx.index).fillna(0.0)
    return tx.fillna(0.0)


def lookup_3d_cache(smiles_list: list[str], cache_df: pd.DataFrame) -> pd.DataFrame:
    norm_smis = []
    for smi in smiles_list:
        m = standardize_mol(smi)
        norm_smis.append(Chem.MolToSmiles(m) if m is not None else "")
    feat_cols = get_3d_feature_names()
    lookup = cache_df.drop_duplicates("smiles_key").set_index("smiles_key")[feat_cols]
    out = lookup.reindex(norm_smis).fillna(0.0).reset_index(drop=True)
    return out.astype(np.float32)


def main() -> None:
    store_dir = ROOT / "store"
    out_dir = ROOT / "results" / "t_diki" / "data"
    cache_dir = ROOT / "results" / "t_diki" / "cache"
    out_dir.mkdir(parents=True, exist_ok=True)

    # Load frozen artifacts & annotations
    compounds = pd.read_parquet(store_dir / "chem" / "compounds.parquet")
    struct_full = pd.read_parquet(store_dir / "chem" / "tdiki_v2_struct.parquet")
    cache_3d_df = pd.read_parquet(store_dir / "chem" / "tdiki_v3_3d_cache.parquet")
    tdiki_cp = pd.read_parquet(store_dir / "matrices" / "tdiki_cp.parquet")
    diril = pd.read_parquet(store_dir / "annotations" / "diril.parquet")
    ndiril = pd.read_parquet(store_dir / "annotations" / "nephrotoxicity_diril.parquet")
    cref = pd.read_parquet(store_dir / "annotations" / "clinical_reference_drugs.parquet")
    tr_raw = pd.read_parquet(store_dir / "annotations" / "raw" / "pubchem_renal_transporters_9606.parquet")
    phys3d_diril = pd.read_parquet(store_dir / "annotations" / "raw" / "diril_phys3d.parquet")

    metrics_p12 = json.loads((store_dir / "models" / "tdiki_metrics.json").read_text())
    bm3_v3 = json.loads((ROOT / "benchmarks" / "outputs" / "bm3_tdiki_v3_ablation.json").read_text())
    bm3_cv = json.loads((ROOT / "benchmarks" / "outputs" / "bm3_diril_tdiki_cv.json").read_text())
    v3_bundle = joblib.load(store_dir / "models" / "tdiki_v3_bundle.joblib")
    cal_model = joblib.load(store_dir / "models" / "tdiki_v2_struct.joblib")
    active_feats = json.loads((store_dir / "models" / "tdiki_features.json").read_text())

    # =========================================================================
    # 1. Unified FDA DIRIL Benchmark Cohort (N = 395, 5-fold GroupKFold)
    # =========================================================================
    merged_meta = compounds[["pert_id", "inchikey14", "canonical_smiles"]].merge(
        ndiril[["pert_id", "diril_label"]], on="pert_id", how="inner"
    )
    groups = merged_meta["inchikey14"].astype("string").fillna("")
    groups = groups.where(groups.str.len() > 4, merged_meta["pert_id"].astype("string")).astype(str)
    weights = scaffold_weights(groups)
    y = merged_meta["diril_label"].to_numpy()

    compact_3d_cols = get_compact_3d_feature_names()
    usrcat_cols = [f"usrcat_{i}" for i in range(60)]
    tr_cols = list(v3_bundle["tr_cols"])
    v2_only_cols = [c for c in active_feats if c not in ALERT_COLS and c not in compact_3d_cols and c not in tr_cols]
    fp_cols = [f"fp_{i}" for i in range(2048)]
    maccs_cols = [f"maccs_{i}" for i in range(167)]

    tr_ens = get_or_train_transporter_ensemble()
    train_smis = merged_meta["canonical_smiles"].tolist()
    df_tr_train = tr_ens.predict_features(train_smis, groups.tolist(), anti_leakage_holdout=True)
    df_tr_train["pert_id"] = merged_meta["pert_id"].values

    df_3d_train = lookup_3d_cache(train_smis, cache_3d_df)
    df_3d_train["pert_id"] = merged_meta["pert_id"].values

    non_tr_active = [c for c in active_feats if c not in tr_cols]
    merged_v3 = (
        merged_meta[["pert_id", "diril_label"]]
        .merge(struct_full[["pert_id"] + non_tr_active], on="pert_id", how="left")
        .merge(df_tr_train[["pert_id"] + tr_cols], on="pert_id", how="left")
        .merge(df_3d_train[["pert_id"] + usrcat_cols], on="pert_id", how="left")
    )

    # Core T-DIKI & ablation steps
    oof_enet_2d = oof_predict(make_enet_estimator, merged_v3[v2_only_cols], y, groups, weights)
    oof_blend_2d = oof_predict(lambda: WeightedBlendClassifier(make_et_estimator, make_enet_estimator, 0.6), merged_v3[v2_only_cols], y, groups, weights)
    oof_plus_smarts = oof_predict(lambda: WeightedBlendClassifier(make_et_estimator, make_enet_estimator, 0.6), merged_v3[v2_only_cols + ALERT_COLS], y, groups, weights)
    oof_plus_3d = oof_predict(lambda: WeightedBlendClassifier(make_et_estimator, make_enet_estimator, 0.6), merged_v3[v2_only_cols + compact_3d_cols], y, groups, weights)
    oof_plus_smarts_3d = oof_predict(lambda: WeightedBlendClassifier(make_et_estimator, make_enet_estimator, 0.6), merged_v3[v2_only_cols + ALERT_COLS + compact_3d_cols], y, groups, weights)
    oof_tdiki = oof_predict(lambda: WeightedBlendClassifier(make_et_estimator, make_enet_estimator, 0.6), merged_v3[active_feats], y, groups, weights)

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

    tx = build_tx_features(store_dir)
    tx_cols = list(tx.columns)
    tx_sub = merged_meta[["pert_id", "diril_label"]].merge(tx.reset_index(), on="pert_id", how="inner")
    oof_tx = oof_predict(
        lambda: Pipeline([
            ("scale", StandardScaler()),
            ("clf", LogisticRegression(penalty="l2", C=0.05, class_weight="balanced", max_iter=5000, random_state=0)),
        ]),
        tx_sub[tx_cols], y, groups, weights,
    )

    # Widely Used Benchmark Models (Zero-Parentheses Clean Names)
    oof_rf = oof_predict(
        lambda: RandomForestClassifier(n_estimators=400, max_depth=10, class_weight="balanced", random_state=0, n_jobs=4),
        merged_v3[v2_only_cols], y, groups, weights,
    )
    oof_nb = oof_predict(lambda: BernoulliNB(alpha=1.0), merged_v3[fp_cols], y, groups, weights)
    oof_svm = oof_predict(
        lambda: Pipeline([("sc", StandardScaler()), ("clf", SVC(C=1.0, kernel="rbf", probability=True, class_weight="balanced", random_state=0))]),
        merged_v3[fp_cols + maccs_cols], y, groups, weights,
    )
    oof_mlp = oof_predict(
        lambda: Pipeline([("sc", StandardScaler()), ("clf", MLPClassifier(hidden_layer_sizes=(128, 64), alpha=1.0, max_iter=300, random_state=0))]),
        merged_v3[v2_only_cols], y, groups, None,
    )
    oof_lgb = oof_predict(
        lambda: lgb.LGBMClassifier(
            n_estimators=400, learning_rate=0.03, num_leaves=15, max_depth=5,
            colsample_bytree=0.15, class_weight="balanced", random_state=0, verbosity=-1, n_jobs=4,
        ),
        merged_v3[v2_only_cols], y, groups, weights,
    )

    ext_df = pd.read_csv(cache_dir / "external_oof_preds.csv")
    uni_df = pd.read_parquet(cache_dir / "lincs_diril_395_unimol.parquet")
    u_cols = [c for c in uni_df.columns if c.startswith("unimol_")]
    oof_unimol = oof_predict(
        lambda: Pipeline([("sc", StandardScaler()), ("pca", PCA(n_components=32, random_state=20261119)), ("clf", LogisticRegression(C=0.05, class_weight="balanced", max_iter=2000, random_state=0))]),
        uni_df[u_cols], y, groups, weights,
    )

    # =========================================================================
    # 2. Export Panel A & Supp S1-A: Clean Benchmark Table & ROC Curves
    # =========================================================================
    bench_models = [
        ("T-DIKI", "Multimodal Fusion", oof_tdiki, True),
        ("Random Forest", "Classical 2D ML", oof_rf, True),
        ("ElasticNet", "Classical 2D ML", oof_enet_2d, False),
        ("Naive Bayes", "Classical 2D ML", oof_nb, False),
        ("ADMET-AI", "Transfer Learning", ext_df["admet_ai_52all_oof"].to_numpy(), True),
        ("SVM-RBF", "Classical 2D ML", oof_svm, True),
        ("MLP", "Neural Network", oof_mlp, True),
        ("LightGBM", "Classical 2D ML", oof_lgb, False),
        ("Chemprop D-MPNN", "Graph Neural Net", ext_df["chemprop_dmpnn_oof"].to_numpy(), True),
        ("Uni-Mol", "3D Pretrained", oof_unimol, True),
    ]

    bench_sum_rows = []
    roc_rows = []
    print("=== VERIFY PANEL A BENCHMARKS (N=395, Clean Names) ===")
    for mname, mfam, probs, show_roc in bench_models:
        auc_v = float(roc_auc_score(y, probs))
        auprc_v = float(average_precision_score(y, probs))
        brier_v = float(brier_score_loss(y, probs))
        kappa_v = float(cohen_kappa_score(y, (probs >= 0.5).astype(int)))
        se_v = bootstrap_auroc_se(y, probs, n_boot=400)
        print(f"  {mname:18s}: AUROC={auc_v:.4f} | AUPRC={auprc_v:.4f} | Brier={brier_v:.4f}")
        bench_sum_rows.append({
            "model": mname,
            "family": mfam,
            "auroc": round(auc_v, 4),
            "auroc_se": round(se_v, 4),
            "auprc": round(auprc_v, 4),
            "brier": round(brier_v, 4),
            "kappa": round(kappa_v, 4),
            "is_ours": mname == "T-DIKI",
            "show_roc": show_roc,
        })
        if show_roc:
            fpr, tpr, _ = roc_curve(y, probs)
            for fv, tv in zip(fpr, tpr):
                roc_rows.append({
                    "model": mname,
                    "family": mfam,
                    "fpr": round(float(fv), 5),
                    "tpr": round(float(tv), 5),
                    "auroc": round(auc_v, 4),
                    "auprc": round(auprc_v, 4),
                    "is_ours": mname == "T-DIKI",
                })

    pd.DataFrame(bench_sum_rows).to_csv(out_dir / "panel_a_benchmark_summary.csv", index=False)
    pd.DataFrame(roc_rows).to_csv(out_dir / "supp_s1_roc_curves.csv", index=False)

    # =========================================================================
    # 3. Export Panel B: Unified Modality Ablation (Single Cohort, N=395)
    # =========================================================================
    def abl_row(order_idx: int, step_lbl: str, grp: str, pt: np.ndarray | None, auc_ov: float | None = None, is_rej: bool = False) -> dict:
        if pt is not None:
            auc_v = float(roc_auc_score(y, pt))
            auprc_v = float(average_precision_score(y, pt))
            brier_v = float(brier_score_loss(y, pt))
            se_v = bootstrap_auroc_se(y, pt, n_boot=400)
        else:
            auc_v = float(auc_ov)
            auprc_v = np.nan
            brier_v = np.nan
            se_v = np.nan
        return {
            "order_idx": order_idx,
            "step": step_lbl,
            "group": grp,
            "auroc": round(auc_v, 4),
            "auroc_se": round(se_v, 4) if not np.isnan(se_v) else np.nan,
            "auprc": round(auprc_v, 4) if not np.isnan(auprc_v) else np.nan,
            "brier": round(brier_v, 4) if not np.isnan(brier_v) else np.nan,
            "is_gate_rejected": is_rej,
        }

    abl_rows = [
        abl_row(1, "Transcriptomics only", "Single Modality", oof_tx),
        abl_row(2, "Transporters only", "Single Modality", oof_tr_only),
        abl_row(3, "3D Descriptors only", "Single Modality", oof_3d_only),
        abl_row(4, "2D Baseline", "Incremental Fusion", oof_enet_2d),
        abl_row(5, "2D Ensemble", "Incremental Fusion", oof_blend_2d),
        abl_row(6, "+ 3D Descriptors", "Incremental Fusion", oof_plus_3d),
        abl_row(7, "+ Structural alerts", "Incremental Fusion", oof_plus_smarts),
        abl_row(8, "+ Alerts & 3D", "Incremental Fusion", oof_plus_smarts_3d),
        abl_row(9, "T-DIKI", "Final Model", oof_tdiki),
        abl_row(10, "+ Transcriptomics", "Excluded", None, auc_ov=metrics_p12["fused_oof_auroc"], is_rej=True),
    ]
    pd.DataFrame(abl_rows).to_csv(out_dir / "panel_b_ablation_unified.csv", index=False)

    # =========================================================================
    # 4. Export Supp S1-C & S1-D: Dual-Space AD & Conformal UQ (Unified Cohort)
    # =========================================================================
    tr_f = merged_v3[fp_cols].to_numpy(dtype=np.float32)
    tr_sum = tr_f.sum(axis=1)
    tr_u = merged_v3[usrcat_cols].fillna(0.0).to_numpy(dtype=np.float32)
    tr_u = tr_u / (np.linalg.norm(tr_u, axis=1, keepdims=True) + 1e-9)

    oof_ad_2d = np.zeros(len(y), dtype=np.float64)
    oof_ad_3d = np.zeros(len(y), dtype=np.float64)
    oof_conf = np.zeros(len(y), dtype=np.float64)
    for tr_i, te_i in GroupKFold(n_splits=5).split(tr_f, y, groups):
        inter = tr_f[te_i] @ tr_f[tr_i].T
        union = tr_sum[te_i][:, None] + tr_sum[tr_i][None, :] - inter + 1e-9
        oof_ad_2d[te_i] = np.max(inter / union, axis=1)
        oof_ad_3d[te_i] = np.max(tr_u[te_i] @ tr_u[tr_i].T, axis=1)

        nc0 = oof_tdiki[tr_i][y[tr_i] == 0]
        nc1 = 1.0 - oof_tdiki[tr_i][y[tr_i] == 1]
        p_te = oof_tdiki[te_i]
        pv0 = np.array([(np.sum(nc0 >= p) + 1.0) / (len(nc0) + 1.0) for p in p_te])
        pv1 = np.array([(np.sum(nc1 >= (1.0 - p)) + 1.0) / (len(nc1) + 1.0) for p in p_te])
        oof_conf[te_i] = 1.0 - np.minimum(pv0, pv1)

    oof_ad_sim = 0.65 * oof_ad_2d + 0.35 * oof_ad_3d
    ad_cutoff = float(np.quantile(oof_ad_sim, 0.20))
    in_dom_mask = oof_ad_sim >= ad_cutoff
    margin = np.abs(oof_tdiki - 0.5) * 2.0
    reliability = 0.50 * oof_conf + 0.35 * oof_ad_sim + 0.15 * margin

    uq_rows = []
    for cov in (100, 90, 80, 70, 60):
        mk = np.ones(len(y), dtype=bool) if cov == 100 else (reliability >= np.quantile(reliability, 1.0 - cov / 100.0))
        yt, pt = y[mk], oof_tdiki[mk]
        uq_rows.append({
            "coverage_pct": cov,
            "n": int(mk.sum()),
            "auroc": round(float(roc_auc_score(yt, pt)), 4),
            "auroc_se": round(bootstrap_auroc_se(yt, pt, n_boot=500), 4),
            "auprc": round(float(average_precision_score(yt, pt)), 4),
            "brier": round(float(brier_score_loss(yt, pt)), 4),
            "kappa": round(float(cohen_kappa_score(yt, (pt >= 0.5).astype(int))), 4),
            "is_ad80_op": False,
        })
    uq_rows.append({
        "coverage_pct": 80,
        "n": int(in_dom_mask.sum()),
        "auroc": round(float(roc_auc_score(y[in_dom_mask], oof_tdiki[in_dom_mask])), 4),
        "auroc_se": round(bootstrap_auroc_se(y[in_dom_mask], oof_tdiki[in_dom_mask], n_boot=500), 4),
        "auprc": round(float(average_precision_score(y[in_dom_mask], oof_tdiki[in_dom_mask])), 4),
        "brier": round(float(brier_score_loss(y[in_dom_mask], oof_tdiki[in_dom_mask])), 4),
        "kappa": round(float(cohen_kappa_score(y[in_dom_mask], (oof_tdiki[in_dom_mask] >= 0.5).astype(int))), 4),
        "is_ad80_op": True,
    })
    pd.DataFrame(uq_rows).to_csv(out_dir / "supp_s1_uq_ad_curve.csv", index=False)

    cal_rows = []
    tier_bins = [("Low\n<0.33", oof_tdiki < 0.33), ("Moderate\n0.33-0.66", (oof_tdiki >= 0.33) & (oof_tdiki < 0.66)), ("High\n>=0.66", oof_tdiki >= 0.66)]
    for tname, tmask in tier_bins:
        nt = int(tmask.sum())
        kt = int(y[tmask].sum())
        lo, hi = wilson_ci(kt, nt)
        cal_rows.append({
            "group_label": tname,
            "n": nt,
            "mean_pred_prob": round(float(oof_tdiki[tmask].mean()), 4),
            "empirical_pos_rate": round(float(kt / max(nt, 1)), 4),
            "ci_low": round(lo, 4),
            "ci_high": round(hi, 4),
            "brier": round(float(brier_score_loss(y[tmask], oof_tdiki[tmask])), 4),
        })
    pd.DataFrame(cal_rows).to_csv(out_dir / "supp_s1_tier_calibration.csv", index=False)

    # =========================================================================
    # 5. Export Panel C & Supp S1-B: Mechanistic Importance & Modality Density
    # =========================================================================
    est = cal_model.calibrated_classifiers_[0].estimator
    imp_s = pd.Series(est.feature_importances_, index=active_feats).sort_values(ascending=False)

    def classify_modality(c: str) -> str:
        if c.startswith("fp_"):
            return "2D ECFP4"
        if c.startswith("maccs_"):
            return "2D MACCS"
        if c.startswith("alert_") or c == "nephro_alert_total":
            return "Structural Alerts"
        if c.startswith("tr_"):
            return "Renal Transporters"
        if c in STRUCT_2D_DESCRIPTORS:
            return "2D Physicochemical"
        return "3D Physicochemical"

    display_map = {
        "is_anionic_ph74": "Anionic at pH 7.4",
        "alert_carboxylic_acid": "Carboxylic acid motif",
        "logp": "LogP lipophilicity",
        "mw": "Molecular weight",
        "ph60_neutral_frac": "Neutral fraction pH 6.0",
        "ph74_neutral_frac": "Neutral fraction pH 7.4",
        "d3d_inertial_shape_factor_mean": "3D shape factor",
        "alert_phenol": "Phenol motif",
        "formal_charge": "Formal charge",
        "lipinski_violations": "Lipinski violations",
        "mol_mr": "Molar refractivity",
        "tr_bcrp": "BCRP efflux score",
        "tr_oat3": "OAT3 uptake score",
        "qed": "Drug-likeness QED",
        "q_gast_neg_sum": "Negative partial charge",
        "ph74_net_charge": "Net charge pH 7.4",
        "nephro_alert_total": "Total structural alerts",
        "tr_oct2": "OCT2 uptake score",
        "intra_hb_pairs_mean": "Intramolecular H-bonds",
        "q_gast_pos_sum": "Positive partial charge",
    }

    non_fp_imp = imp_s[~imp_s.index.str.startswith(("fp_", "maccs_"))].head(16)
    feat_rows = []
    for feat, imp_val in non_fp_imp.items():
        vals = merged_v3[feat].astype(float).to_numpy()
        v1 = vals[y == 1]
        v0 = vals[y == 0]
        _, p_mw = mannwhitneyu(v1, v0, alternative="two-sided")
        feat_rows.append({
            "feature": feat,
            "display_name": display_map.get(feat, feat),
            "modality": classify_modality(feat),
            "importance": float(imp_val),
            "importance_pct": float(imp_val * 100.0),
            "mw_pvalue": float(p_mw),
        })
    pd.DataFrame(feat_rows).to_csv(out_dir / "panel_c_feature_importance.csv", index=False)

    mod_df = imp_s.groupby(imp_s.index.map(classify_modality)).agg(["count", "sum", "mean"]).reset_index()
    mod_df.columns = ["modality", "n_features", "total_importance", "mean_importance_per_feature"]
    ecfp_mean = float(mod_df.loc[mod_df["modality"] == "2D ECFP4", "mean_importance_per_feature"].iloc[0])
    mod_df["fold_vs_ecfp4"] = mod_df["mean_importance_per_feature"] / ecfp_mean
    mod_df.sort_values("mean_importance_per_feature", ascending=False).to_csv(out_dir / "panel_c_modality_density.csv", index=False)

    # =========================================================================
    # 6. Export Panel D: 14 Clinical Drug Archetypes
    # =========================================================================
    from bm3_tdiki_v3_ablation import load_standalone_diril, make_2d_candidates, make_compact_candidates, run_cv_oof, select_best_expert  # noqa: E402

    s_diril = load_standalone_diril()
    s_groups = s_diril["inchikey14"].astype(str)
    s_weights = scaffold_weights(s_groups)
    s_y = s_diril["diril_label"].to_numpy()
    s_2d = compute_2d_frame(s_diril["mol_key"].tolist(), s_diril["std_smiles"].tolist())
    v2_cols_s = STRUCT_2D_DESCRIPTORS + [f"maccs_{i}" for i in range(167)] + [f"fp_{i}" for i in range(2048)]
    v2_alert_s = v2_cols_s + ALERT_COLS
    s_3d = s_diril[["mol_key"]].merge(phys3d_diril, on="mol_key", how="left")
    phys3d_cols_s = get_3d_feature_names()
    s_tr = tr_ens.predict_features(s_diril["std_smiles"].tolist(), s_diril["inchikey14"].tolist(), anti_leakage_holdout=True)
    tr_cols_s = list(s_tr.columns)

    _, s_oof_2d, _ = select_best_expert(make_2d_candidates(), s_2d[v2_cols_s], s_y, s_groups, s_weights, splitter="group")
    _, s_oof_3d, _ = select_best_expert(make_compact_candidates(len(phys3d_cols_s), "3dphys"), s_3d[phys3d_cols_s], s_y, s_groups, s_weights, splitter="group")
    _, s_oof_tr, _ = select_best_expert(make_compact_candidates(len(tr_cols_s), "tr"), s_tr[tr_cols_s], s_y, s_groups, s_weights, splitter="group")
    s_all_X = pd.concat([s_2d[v2_alert_s], s_3d[phys3d_cols_s], s_tr[tr_cols_s]], axis=1)
    s_oof_tdiki = 0.5 * run_cv_oof(make_2d_candidates()["elasticnet"], s_all_X, s_y, s_groups, s_weights, splitter="group", calibrate_in_fold=False) + \
                  0.5 * run_cv_oof(make_2d_candidates()["extratrees"], s_all_X, s_y, s_groups, s_weights, splitter="group", calibrate_in_fold=False)

    archetypes_spec = [
        ("Tacrolimus", "Calcineurin Inhibitors"),
        ("Cyclosporine", "Calcineurin Inhibitors"),
        ("Indinavir", "Antivirals"),
        ("Tenofovir disoproxil", "Antivirals"),
        ("Valsartan", "Cardiometabolic"),
        ("Losartan", "Cardiometabolic"),
        ("Dapagliflozin", "Cardiometabolic"),
        ("Empagliflozin", "Cardiometabolic"),
        ("Naproxen", "NSAIDs & Sulfonamides"),
        ("Ibuprofen", "NSAIDs & Sulfonamides"),
        ("Sulfadiazine", "NSAIDs & Sulfonamides"),
        ("Metformin", "Safe Controls"),
        ("Acetaminophen", "Safe Controls"),
        ("Cetirizine", "Safe Controls"),
    ]
    name_to_idx = {str(n).lower(): i for i, n in enumerate(s_diril["name"])}
    arch_rows = []
    for nm, mgrp in archetypes_spec:
        idx = name_to_idx[nm.lower()]
        arch_rows.append({
            "name": s_diril.loc[idx, "name"],
            "mechanism_group": mgrp,
            "atc_code": s_diril.loc[idx, "atc_code"],
            "diril_label": int(s_y[idx]),
            "prob_2d_base": round(float(s_oof_2d[idx]), 4),
            "prob_3d_phys": round(float(s_oof_3d[idx]), 4),
            "prob_transporter": round(float(s_oof_tr[idx]), 4),
            "prob_tdiki_final": round(float(s_oof_tdiki[idx]), 4),
            "tr_pt_accum_risk": round(float(s_tr.loc[idx, "tr_pt_accum_risk"]), 4),
        })
    pd.DataFrame(arch_rows).to_csv(out_dir / "panel_d_drug_archetypes.csv", index=False)

    # =========================================================================
    # 7. Export Panel E: 7,606 External Non-DIRIL ChEMBL Clinical Attrition
    # =========================================================================
    diril_iks = set(diril["inchikey14"].dropna()) | set(merged_meta["inchikey14"].dropna())
    cref_ext = cref[(~cref["inchikey14"].isin(diril_iks)) & cref["max_clinical_phase"].isin([1, 2, 3, 4]) & cref["tdiki_struct_prob"].notna()].copy()
    phase_names = {1: "Phase I", 2: "Phase II", 3: "Phase III", 4: "Approved"}
    cref_ext["phase_label"] = cref_ext["max_clinical_phase"].map(phase_names)
    cref_ext[["chembl_id", "drug_name", "max_clinical_phase", "phase_label", "tdiki_struct_prob"]].to_csv(
        out_dir / "panel_e_chembl_attrition.csv", index=False
    )

    p4_vals = cref_ext.loc[cref_ext["max_clinical_phase"] == 4, "tdiki_struct_prob"].to_numpy()
    kw_p = float(kruskal(*[cref_ext.loc[cref_ext["max_clinical_phase"] == ph, "tdiki_struct_prob"].to_numpy() for ph in (1, 2, 3, 4)]).pvalue)
    ph_rows = []
    for ph in (1, 2, 3, 4):
        vals = cref_ext.loc[cref_ext["max_clinical_phase"] == ph, "tdiki_struct_prob"].to_numpy()
        p_vs_4 = float(mannwhitneyu(vals, p4_vals, alternative="greater").pvalue) if ph < 4 else 1.0
        ph_rows.append({
            "max_clinical_phase": ph,
            "phase_label": phase_names[ph],
            "n": int(len(vals)),
            "median": round(float(np.median(vals)), 4),
            "pct_high": round(float((vals >= 0.66).mean() * 100.0), 1),
            "pct_low": round(float((vals <= 0.33).mean() * 100.0), 1),
            "p_vs_phase4": p_vs_4,
            "kruskal_p": kw_p,
        })
    pd.DataFrame(ph_rows).to_csv(out_dir / "panel_e_phase_summary.csv", index=False)

    # =========================================================================
    # 8. Export Supplementary S1 & S2 CSVs
    # =========================================================================
    tr_meta = {
        "OAT1": ("SLC22A6", "Basolateral Uptake"),
        "OAT3": ("SLC22A8", "Basolateral Uptake"),
        "OCT2": ("SLC22A2", "Basolateral Uptake"),
        "MATE1": ("SLC47A1", "Apical Efflux"),
        "PGP": ("ABCB1", "Apical Efflux"),
        "BCRP": ("ABCG2", "Apical Efflux"),
    }
    tr_counts = tr_raw.groupby(["transporter", "label"]).size().unstack(fill_value=0)
    tr_rows = []
    for tkey, tstats in bm3_v3["dataset"]["transporter_cv"].items():
        gsym, trole = tr_meta[tkey]
        disp = "P-gp / ABCB1" if tkey == "PGP" else f"{tkey} / {gsym}"
        tr_rows.append({
            "transporter": tkey,
            "label_name": disp,
            "role": trole,
            "n_total": int(tstats["n"]),
            "n_pos": int(tr_counts.loc[tkey, 1]) if tkey in tr_counts.index else int(tstats["pos"]),
            "oof_auroc": float(tstats["oof_auroc"]),
        })
    pd.DataFrame(tr_rows).to_csv(out_dir / "supp_s1_transporters_cv.csv", index=False)

    auc_enet_2d = float(roc_auc_score(y, oof_enet_2d))
    auc_blend_2d = float(roc_auc_score(y, oof_blend_2d))
    auc_plus_3d = float(roc_auc_score(y, oof_plus_3d))
    auc_plus_smarts_3d = float(roc_auc_score(y, oof_plus_smarts_3d))
    auc_tdiki_full = float(roc_auc_score(y, oof_tdiki))
    auc_fused_tx = float(metrics_p12["fused_oof_auroc"])

    gtrace = [
        {"step_idx": 0, "step_label": "2D Ensemble", "admitted": True, "auroc": round(auc_blend_2d, 4), "delta_auroc": round(auc_blend_2d - auc_enet_2d, 4)},
        {"step_idx": 1, "step_label": "+ 3D Descriptors", "admitted": True, "auroc": round(auc_plus_3d, 4), "delta_auroc": round(auc_plus_3d - auc_blend_2d, 4)},
        {"step_idx": 2, "step_label": "+ Structural alerts", "admitted": True, "auroc": round(auc_plus_smarts_3d, 4), "delta_auroc": round(auc_plus_smarts_3d - auc_plus_3d, 4)},
        {"step_idx": 3, "step_label": "+ Renal transporters", "admitted": True, "auroc": round(auc_tdiki_full, 4), "delta_auroc": round(auc_tdiki_full - auc_plus_smarts_3d, 4)},
        {"step_idx": 4, "step_label": "+ Transcriptomics", "admitted": False, "auroc": round(auc_fused_tx, 4), "delta_auroc": round(auc_fused_tx - auc_tdiki_full, 4)},
    ]
    pd.DataFrame(gtrace).to_csv(out_dir / "supp_s1_gate_trace.csv", index=False)

    d3_m = diril.merge(phys3d_diril, left_on="name", right_on="mol_key", how="inner")
    phys_specs = [
        ("intra_hb_pairs_mean", "Intramolecular H-bonds"),
        ("polar_folding_ratio", "Polar folding ratio"),
        ("dq_74_to_60", "Charge shift pH 7.4 -> 6.0"),
        ("span_3d_max_mean", "3D molecular span"),
    ]
    p3d_rows = []
    for col, plbl in phys_specs:
        v1 = d3_m.loc[d3_m["label"] == 1, col].dropna().to_numpy()
        v0 = d3_m.loc[d3_m["label"] == 0, col].dropna().to_numpy()
        _, pv = mannwhitneyu(v1, v0, alternative="two-sided")
        for _, r in d3_m.iterrows():
            p3d_rows.append({
                "feature": col,
                "feature_label": plbl,
                "class_label": "Non-toxic" if r["label"] == 0 else "Nephrotoxic",
                "value": float(r[col]),
                "p_value": float(pv),
            })
    pd.DataFrame(p3d_rows).to_csv(out_dir / "supp_s2_phys3d_diril.csv", index=False)

    fp_all = struct_full[fp_cols].to_numpy(dtype=np.float32)
    tr_f_b = v3_bundle["train_ecfp"].astype(np.float32)
    tr_sum_b = tr_f_b.sum(axis=1)
    smi_col = "canonical_smiles" if "canonical_smiles" in compounds.columns else "input_smiles"
    df_3d_all = lookup_3d_cache(compounds[smi_col].tolist(), cache_3d_df)
    u_all = df_3d_all[usrcat_cols].fillna(0.0).to_numpy(dtype=np.float32)
    u_all = u_all / (np.linalg.norm(u_all, axis=1, keepdims=True) + 1e-9)
    tr_u_b = v3_bundle["train_usrcat"].astype(np.float32)
    tr_u_b = tr_u_b / (np.linalg.norm(tr_u_b, axis=1, keepdims=True) + 1e-9)

    lib_ad2 = np.zeros(len(struct_full), dtype=np.float32)
    lib_ad3 = np.zeros(len(struct_full), dtype=np.float32)
    for st in range(0, len(struct_full), 4096):
        en = min(st + 4096, len(struct_full))
        blk = fp_all[st:en]
        inter = blk @ tr_f_b.T
        union = blk.sum(axis=1)[:, None] + tr_sum_b[None, :] - inter + 1e-9
        lib_ad2[st:en] = np.max(inter / union, axis=1)
        lib_ad3[st:en] = np.max(u_all[st:en] @ tr_u_b.T, axis=1)

    lib_df = tdiki_cp[["pert_id", "tdiki_prob", "tdiki_tier", "tdiki_uncert", "tdiki_ad_sim", "tdiki_in_domain"]].copy()
    lib_df["ad_2d"] = np.round(lib_ad2, 4)
    lib_df["ad_3d"] = np.round(lib_ad3, 4)
    lib_df.to_csv(out_dir / "supp_s2_library_ad_uq.csv", index=False)

    atc_names = {
        "L": "Antineoplastic",
        "M": "Musculoskeletal",
        "J": "Antiinfectives",
        "N": "Nervous System",
        "C": "Cardiovascular",
        "B": "Blood & Organs",
        "A": "Alimentary",
        "G": "Genitourinary",
        "H": "Hormones",
        "R": "Respiratory",
    }
    s_diril["atc1"] = s_diril["atc_code"].fillna("").str[:1]
    s_diril["oof_tdiki"] = s_oof_tdiki
    atc_rows = []
    for code, cname in atc_names.items():
        sub = s_diril[s_diril["atc1"] == code]
        if len(sub) < 6:
            continue
        atc_rows.append({
            "atc1": code,
            "class_name": cname,
            "n_drugs": int(len(sub)),
            "empirical_pos_pct": round(float(sub["diril_label"].mean() * 100.0), 1),
            "mean_pred_pct": round(float(sub["oof_tdiki"].mean() * 100.0), 1),
            "se_pred_pct": round(float(sub["oof_tdiki"].std(ddof=1) / np.sqrt(len(sub)) * 100.0), 1),
        })
    atc_df = pd.DataFrame(atc_rows)
    rho_atc, p_atc = spearmanr(atc_df["empirical_pos_pct"], atc_df["mean_pred_pct"])
    atc_df["spearman_rho"] = round(float(rho_atc), 3)
    atc_df["spearman_p"] = float(p_atc)
    atc_df.to_csv(out_dir / "supp_s2_atc_classes.csv", index=False)

    bm3_rows = []
    for r in bm3_cv["safety"]:
        bm3_rows.append({
            "cohort": r["cohort"],
            "disease": r["disease"],
            "high_tdiki_before": int(r["high_tdiki_before"]),
            "high_tdiki_after": int(r["high_tdiki_after"]),
        })
    pd.DataFrame(bm3_rows).to_csv(out_dir / "supp_s2_bm3_guardrail.csv", index=False)

    print("=== EXPORT COMPLETE ===")
    print("Files written to:", out_dir)


if __name__ == "__main__":
    main()
