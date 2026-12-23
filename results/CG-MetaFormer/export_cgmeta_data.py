#!/usr/bin/env python
"""Deterministic data export for CG-MetaFormer SCI Main & Supplementary Figures."""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import yaml
from scipy.stats import mannwhitneyu, pearsonr, spearmanr

ROOT_KB = Path("/public/home/dongb/agent/renalkb")
ROOT_GL = Path("/public/home/dongb/agent/glycolipid_shield")
OUT_DIR = ROOT_KB / "results" / "CG-MetaFormer" / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, "/public/home/dongb/agent")
sys.path.insert(0, str(ROOT_KB / "backend"))

from glycolipid_shield.model.architecture import CGMetaFormer, CGMetaFormerConfig  # noqa: E402
from glycolipid_shield.model.predictor import GlycoLipidPredictor, MODULE_KEYS  # noqa: E402
from app.core.store import get_store  # noqa: E402
from app.engine import scoring  # noqa: E402


def sigmoid(x: np.ndarray) -> np.ndarray:
    return 1.0 / (1.0 + np.exp(-np.clip(x, -30.0, 30.0)))


def short_moa(moa: str) -> str:
    if not moa or pd.isna(moa):
        return "Other"
    s = str(moa).split("|")[0].strip()
    rep = {
        "HDAC inhibitor": "HDAC inh.",
        "glucocorticoid receptor agonist": "Glucocorticoid R ag.",
        "acetylcholine receptor antagonist": "ACh R antag.",
        "fatty acid synthase inhibitor": "FASN inh.",
        "protein synthesis inhibitor": "Protein synth. inh.",
        "estrogen receptor antagonist": "Estrogen R antag.",
        "progesterone receptor agonist": "Progesterone R ag.",
        "nuclear factor erythroid derived 2 activator": "Nrf2 act.",
        "nuclear factor erythroid": "Nrf2 act.",
        "PPAR receptor agonist": "PPAR agonist",
        "PPAR gamma agonist": "PPARg agonist",
        "mTOR inhibitor": "mTOR inh.",
        "calcineurin inhibitor": "Calcineurin inh.",
        "NFkB pathway inhibitor": "NFkB inh.",
        "topoisomerase inhibitor": "Topoisomerase inh.",
        "retinoid receptor ligand": "Retinoid R lig.",
        "AKT inhibitor": "AKT inh.",
        "prostanoid receptor agonist": "Prostanoid R ag.",
        "guanylyl cyclase inhibitor": "sGC inh.",
        "aromatase inhibitor": "Aromatase inh.",
        "phospholipase activator": "PLA2 act.",
        "insulin sensitizer": "Insulin sens.",
        "AMPK activator": "AMPK act.",
        "HMGCR inhibitor": "Statin (HMGCR)",
        "RNA polymerase inhibitor": "RNA Pol inh.",
        "local anesthetic": "Local anesth.",
        "HSP inhibitor": "HSP90 inh.",
        "MEK inhibitor": "MEK inh.",
        "PI3K inhibitor": "PI3K inh.",
        "BRD4 inhibitor": "BET/BRD4 inh.",
        "bromodomain inhibitor": "BET inh.",
        "proteasome inhibitor": "Proteasome inh.",
        "CDK inhibitor": "CDK inh.",
        "aurora kinase inhibitor": "Aurora K inh.",
        "BCL inhibitor": "BCL2 inh.",
        "JAK inhibitor": "JAK inh.",
        "acetylcholinesterase inhibitor": "AChE inh.",
        "heat shock protein 90 inhibitor": "HSP90 inh.",
    }
    if "nuclear factor erythroid" in s.lower():
        return "Nrf2 act."
    if s in rep:
        return rep[s]
    s = s.replace("inhibitor", "inh.").replace("antagonist", "antag.").replace("agonist", "ag.").replace("receptor", "R")
    return s[:22] if len(s) > 22 else s


def get_cohort_centroid(npz_path: Path):
    d = np.load(npz_path)
    X = d["x_self"].astype(np.float32)
    M = d["obs_mask"].astype(np.float32)
    y = d["y"].astype(int)
    m_vec = M if M.ndim == 1 else M.mean(axis=0)
    x_pos = X[y == 1].mean(axis=0)
    x_neg = X[y == 0].mean(axis=0)
    return x_pos, x_neg, m_vec, X, M, y


def eval_counterfactual(
    pred: GlycoLipidPredictor,
    x_base: np.ndarray,
    m_vec: np.ndarray,
    tissue: str,
    mat: np.ndarray,
    drug_idxs: np.ndarray,
    valid_idx: np.ndarray,
    valid_cols: np.ndarray,
    alpha: float = 0.35,
    bs: int = 512,
):
    out0 = pred.predict_batch_track_t(x_base[None, :], m_vec[None, :], tissue)
    l0 = float(out0["logit_pure"].item())
    mod0 = out0["mod_z"][0]
    met0 = out0["metab_shift"][0]
    n = len(drug_idxs)
    d_logit = np.zeros(n, dtype=np.float32)
    d_mod = np.zeros((n, 5), dtype=np.float32)
    d_met = np.zeros((n, 96), dtype=np.float32)
    for s in range(0, n, bs):
        e = min(n, s + bs)
        sub = drug_idxs[s:e]
        X = np.broadcast_to(x_base, (e - s, pred.n_genes)).copy()
        z = np.clip(mat[sub][:, valid_cols], -4.0, 4.0)
        X[:, valid_idx] = X[:, valid_idx] + alpha * z
        M = np.broadcast_to(m_vec, (e - s, pred.n_genes)).copy()
        out = pred.predict_batch_track_t(X, M, tissue)
        d_logit[s:e] = out["logit_pure"].ravel() - l0
        d_mod[s:e] = out["mod_z"] - mod0
        d_met[s:e] = out["metab_shift"] - met0
    return d_logit, d_mod, d_met


def build_cg_guided_genes(
    pred: GlycoLipidPredictor,
    anc: pd.DataFrame,
    x_pos: np.ndarray,
    x_neg: np.ndarray,
    m_vec: np.ndarray,
    mode: str = "gene_contrib",
    top_k: int = 100,
):
    syms = anc["hgnc_symbol"].fillna("").astype(str).to_numpy()
    dx = x_pos - x_neg
    obs = m_vec > 0.5
    if mode == "raw":
        sc = dx.copy()
    elif mode == "gene_contrib":
        out_p = pred.predict_batch_track_t(x_pos[None, :], m_vec[None, :], "kidney_biopsy")
        out_n = pred.predict_batch_track_t(x_neg[None, :], m_vec[None, :], "kidney_biopsy")
        sc = np.abs(out_p["gene_contrib"][0] - out_n["gene_contrib"][0]) * np.sign(dx)
    else:
        w_causal = anc["causal_score_final"].fillna(0.1).to_numpy(np.float32)
        sc = dx * (1.0 + 3.0 * w_causal)
    sc[~obs] = 0.0
    order = np.argsort(sc)
    dn_genes = [syms[i] for i in order[:top_k] if syms[i]]
    up_genes = [syms[i] for i in order[-top_k:][::-1] if syms[i]]
    return up_genes, dn_genes


def main() -> None:
    art_dir = ROOT_GL / "artifacts"
    priors_dir = art_dir / "priors"
    coh_dir = ROOT_GL / "data_cache" / "cohorts_processed"
    bm_dir = ROOT_GL / "benchmarks"

    pred = GlycoLipidPredictor.from_pretrained(str(art_dir / "cg_metaformer_v1.pt"), backend="torch", device="auto")
    anc = pd.read_parquet(priors_dir / "anchor_genes_1600.parquet")
    met = pd.read_parquet(priors_dir / "metabolites_96.parquet")
    manifest = json.loads((coh_dir / "cohorts_manifest.json").read_text())
    ext_df = pd.read_csv(bm_dir / "bm_gl1_gl2_external_blind_results.csv")
    track_t_rep = json.loads((bm_dir / "bm_gl_track_t_report.json").read_text())
    track_g_rep = json.loads((bm_dir / "bm_gl3_track_g_report.json").read_text())
    e2e_rep = json.loads((bm_dir / "e2e_verification_summary.json").read_text())
    # =========================================================================
    # PANEL A: External Blind Benchmark Comparison (All 6 External Cohorts)
    # =========================================================================
    models_map = [
        ("CG_MetaFormer_AUROC", "CG-MetaFormer"),
        ("VanillaMLP_AUROC", "MLP"),
        ("ElasticNet_AUROC", "ElasticNet"),
        ("RandomForest_AUROC", "Random Forest"),
        ("LightGBM_AUROC", "LightGBM"),
    ]
    sub_coh = ext_df[ext_df["view"] == "x_self"].copy()
    bench_rows = []
    target_cohs = [
        ("EXT_EarlyDN_GSE111154", "Early DN (GSE111154, n=8)"),
        ("EXT_DKD_Glom_GSE96804", "Overt DKD (GSE96804, n=61)"),
        ("EXT_Liver_MASLD_GSE135251", "MASLD-CKM (GSE135251, n=216)"),
        ("EXT_PBMC_T2D_Lipid_GSE156993", "PBMC T2D-lipid (GSE156993, n=24)"),
        ("EXT_Blood_MetS_T2D_GSE23561", "Blood MetS-T2D (GSE23561, n=23)"),
        ("EXT_PBMC_NewT2D_GSE9006", "PBMC new T2D (GSE9006, n=36)"),
    ]
    for cid, clbl in target_cohs:
        row = sub_coh[sub_coh["cohort"] == cid].iloc[0]
        for col, mlbl in models_map:
            bench_rows.append({"cohort": clbl, "model": mlbl, "auroc": float(row[col]), "is_summary": False})
    for col, mlbl in models_map:
        bench_rows.append({"cohort": "Mean (6 external cohorts)", "model": mlbl, "auroc": float(sub_coh[col].mean()), "is_summary": True})
    pd.DataFrame(bench_rows).to_csv(OUT_DIR / "panel_a_cohort_benchmark.csv", index=False)

    # Sample-level warning probabilities on x_coh across metabolic cases vs non-metabolic IgAN & LN negative controls
    spec_rows = []
    cohort_group_map = {
        "EXT_DKD_Glom_GSE96804": ("Overt DKD\n(GSE96804+)", "Ext Healthy Ctrl\n(Non-Case)"),
        "EXT_EarlyDN_GSE111154": ("Early DN\n(GSE111154+)", "Ext Healthy Ctrl\n(Non-Case)"),
        "EXT_Liver_MASLD_GSE135251": ("Liver MASLD-CKM\n(GSE135251+)", "Ext Healthy Ctrl\n(Non-Case)"),
        "INT_IgAN_NegCtrl_GSE175759": (None, "IgAN NegCtrl\n(Non-Met, n=68)"),
        "INT_LN_NegCtrl_GSE32591": (None, "LN NegCtrl\n(Non-Met, n=93)"),
    }
    for m in manifest:
        nm = m["name"]
        if nm not in cohort_group_map:
            continue
        d = np.load(m["npz_file"])
        X = d["x_coh"].astype(np.float32)
        M = d["obs_mask"].astype(np.float32)
        if M.ndim == 1:
            M = np.broadcast_to(M, X.shape).copy()
        y = d["y"].astype(int)
        out = pred.predict_batch_track_t(X, M, m["tissue"])
        probs = out["prob_final"].ravel()
        logits = out["logit_pure"].ravel()
        pos_lbl, neg_lbl = cohort_group_map[nm]
        for i in range(len(y)):
            grp = pos_lbl if (y[i] == 1 and pos_lbl is not None) else neg_lbl
            spec_rows.append({
                "cohort": nm,
                "group": grp,
                "is_metabolic_pos": int(y[i] == 1),
                "prob_final": float(probs[i]),
                "logit_pure": float(logits[i]),
            })
    df_spec = pd.DataFrame(spec_rows)
    dkd_p = df_spec[df_spec["group"] == "Overt DKD\n(GSE96804+)"]["prob_final"].to_numpy()
    igan_p = df_spec[df_spec["group"] == "IgAN NegCtrl\n(Non-Met, n=68)"]["prob_final"].to_numpy()
    ln_p = df_spec[df_spec["group"] == "LN NegCtrl\n(Non-Met, n=93)"]["prob_final"].to_numpy()
    masld_p = df_spec[df_spec["group"] == "Liver MASLD-CKM\n(GSE135251+)"]["prob_final"].to_numpy()
    _, p_dkd_igan = mannwhitneyu(dkd_p, igan_p, alternative="greater")
    _, p_dkd_ln = mannwhitneyu(dkd_p, ln_p, alternative="greater")
    _, p_masld_igan = mannwhitneyu(masld_p, igan_p, alternative="greater")
    _, p_masld_ln = mannwhitneyu(masld_p, ln_p, alternative="greater")
    df_spec["p_vs_dkd_igan"] = float(p_dkd_igan)
    df_spec["p_vs_dkd_ln"] = float(p_dkd_ln)
    df_spec["p_vs_masld_igan"] = float(p_masld_igan)
    df_spec["p_vs_masld_ln"] = float(p_masld_ln)
    df_spec.to_csv(OUT_DIR / "panel_a_specificity_negctrl.csv", index=False)

    # =========================================================================
    # PANEL B: 5-Module Progression & Causal Gene / Bottleneck Metabolite Shifts
    # =========================================================================
    stage_specs = [
        ("IgAN NegCtrl\n(Non-Met)", "INT_IgAN_NegCtrl_GSE175759", "kidney_biopsy", "mean"),
        ("LN NegCtrl\n(Non-Met)", "INT_LN_NegCtrl_GSE32591", "kidney_biopsy", "mean"),
        ("Early DN\n(GSE111154)", "EXT_EarlyDN_GSE111154", "kidney_biopsy", "delta"),
        ("Liver MASLD\n(GSE135251)", "EXT_Liver_MASLD_GSE135251", "kidney_biopsy", "delta"),
        ("DKD Glom\n(GSE96804)", "EXT_DKD_Glom_GSE96804", "kidney_biopsy", "delta"),
        ("DKD Tub\n(GSE30529)", "INT_DKD_tub_GSE30529", "kidney_biopsy", "delta"),
    ]
    mod_short = {
        "M1_HepatoRenal_Lipid_IR": "M1: Hepato-Renal\nLipid & IR",
        "M2_Tubular_FAO_OrgAcid": "M2: Tubular FAO\n& Org. Acid",
        "M3_Urate_Purine_Endo": "M3: Urate/Purine\n& Endothelial",
        "M4_AA_Detox_Redox": "M4: AA Detox\n& Redox",
        "M5_Lipotoxicity_Fibrosis": "M5: Lipotoxicity\n& Fibrosis",
    }
    mod_prog_rows = []
    for st_lbl, cname, tissue, mode in stage_specs:
        d = np.load(coh_dir / f"{cname}.npz")
        X = d["x_self"].astype(np.float32)
        M = d["obs_mask"].astype(np.float32)
        if M.ndim == 1:
            M = np.broadcast_to(M, X.shape).copy()
        y = d["y"].astype(int)
        out = pred.predict_batch_track_t(X, M, tissue)
        mz = out["mod_z"]
        vals = (mz[y == 1].mean(axis=0) - mz[y == 0].mean(axis=0)) if mode == "delta" else mz.mean(axis=0)
        for k, mk in enumerate(MODULE_KEYS):
            mod_prog_rows.append({
                "stage": st_lbl,
                "cohort": cname,
                "module": mk,
                "module_short": mod_short[mk],
                "mod_score": float(vals[k]),
                "mode": mode,
            })
    pd.DataFrame(mod_prog_rows).to_csv(OUT_DIR / "panel_b_module_progression.csv", index=False)

    # Top causal genes & shifted metabolites across M1-M5 on EXT_DKD_Glom
    x_dkd, x_dkd_ctl, m_dkd, _, _, _ = get_cohort_centroid(coh_dir / "EXT_DKD_Glom_GSE96804.npz")
    out_dkd_p = pred.predict_batch_track_t(x_dkd[None, :], m_dkd[None, :], "kidney_biopsy")
    out_dkd_n = pred.predict_batch_track_t(x_dkd_ctl[None, :], m_dkd[None, :], "kidney_biopsy")
    d_gc = out_dkd_p["gene_contrib"][0] - out_dkd_n["gene_contrib"][0]
    d_met_dkd = out_dkd_p["metab_shift"][0] - out_dkd_n["metab_shift"][0]
    mod_assign = np.load(priors_dir / "cg_priors.npz")["module_assign"]  # [5, 1600]
    primary_mod = ["M" + str(int(i) + 1) for i in np.argmax(mod_assign, axis=0)]

    obs_dkd = m_dkd > 0.5
    abs_dgc = np.abs(d_gc) * obs_dkd.astype(np.float32)
    top_g_idx = np.argsort(abs_dgc)[-15:][::-1]
    driver_rows = []
    seen_sym = set()
    for i in top_g_idx:
        sym = str(anc.iloc[i]["hgnc_symbol"])
        if not sym or sym in seen_sym:
            continue
        seen_sym.add(sym)
        driver_rows.append({
            "kind": "Causal Anchor Gene",
            "label": f"{sym} ({primary_mod[i]})",
            "raw_id": sym,
            "module": primary_mod[i],
            "tier": str(anc.iloc[i].get("scorecard_tier", "Tier 1")),
            "shift": float(d_gc[i]),
            "abs_shift": float(abs(d_gc[i])),
        })
        if len(driver_rows) >= 10:
            break

    met_short_names = {
        "MET_MUFA_PCT": "MUFA / Total FA %",
        "MET_LACTATE": "Lactate (Glycolytic)",
        "MET_HBA1C": "HbA1c (Glycation)",
        "MET_INDOXYL_SULF": "Indoxyl Sulfate (OAT)",
        "MET_FREE_FA": "Free Fatty Acids (NEFA)",
        "MET_P_CRESOL_SULF": "p-Cresol Sulfate",
        "MET_PSEUDOURIDINE": "Pseudouridine (eGFR)",
        "MET_ALLANTOIN": "Allantoin (Urate Ox.)",
        "MET_TRIMETHYLAMINE_N_OX": "TMAO (Endothelial)",
        "MET_N_ACETYL_LYS": "N-Acetyllysine",
        "MET_N_ACETYL_ORN": "N-Acetylornithine (NAT8)",
        "MET_N_ACETYL_LEU": "N-Acetylleucine",
        "MET_PROLINE_HYDROXY": "Hydroxyproline (ECM)",
        "MET_PAI1_FIBROSIS": "PAI-1 / TGF-b ECM",
        "MET_KYNURENINE": "Kynurenine / Trp",
        "MET_HEXOSE_AGE": "Methylglyoxal / AGE",
        "MET_INFLAMMASOME_IL1B": "NLRP3/IL-1b Inflam.",
        "MET_GLYCA": "GlycA Inflam.",
        "MET_URINE_KIM1_PROXY": "KIM-1/NGAL Shedding",
        "MET_C18_DAG": "C18-DAG (PKC-IR)",
    }
    # Top 2 shifted metabolites per module M1..M5 (10 total) for multi-module clarity
    met_tmp = met.copy()
    met_tmp["d_dkd"] = d_met_dkd
    met_tmp["abs_d"] = np.abs(d_met_dkd)
    for mod in ["M1", "M2", "M3", "M4", "M5"]:
        sub_m = met_tmp[met_tmp["module"] == mod].sort_values("abs_d", ascending=False).head(2)
        for _, rm in sub_m.iterrows():
            mid = str(rm["met_id"])
            mname = met_short_names.get(mid, str(rm["name"])[:22])
            driver_rows.append({
                "kind": "Bottleneck Metabolite",
                "label": f"{mname} ({mod})",
                "raw_id": mid,
                "module": mod,
                "tier": "Metabolite",
                "shift": float(rm["d_dkd"]),
                "abs_shift": float(rm["abs_d"]),
            })
    pd.DataFrame(driver_rows).to_csv(OUT_DIR / "panel_b_causal_drivers_metab.csv", index=False)

    # =========================================================================
    # PANEL C, D, E: Closed-Loop CG-MetaFormer <-> RTPS Small-Molecule Analysis
    # =========================================================================
    store = get_store()
    cp = store.cp_index.copy()
    comp = store.compounds.copy()
    pids_all = cp["pert_id"].to_numpy()
    active_epi = cp["n_renal_sigs"].to_numpy() > 0
    epi_idxs = np.where(active_epi)[0]

    gene_ids = np.load(ROOT_KB / "store" / "matrices" / "gene_ids.npy", allow_pickle=True).astype(str)
    gid_to_col = {g: i for i, g in enumerate(gene_ids)}
    anc_eids = anc["entrez_id"].astype(str).tolist()
    anc_cols = [gid_to_col.get(e, -1) for e in anc_eids]
    valid_idx = np.array([i for i, c in enumerate(anc_cols) if c >= 0])
    valid_cols = np.array([c for c in anc_cols if c >= 0])

    epi_mat = np.load(ROOT_KB / "store" / "matrices" / "renal_epi_cp_zscore.npy", mmap_mode="r")

    pids_e = pids_all[epi_idxs]
    meta_e = comp.reindex(pids_e)
    pert_iname_e = cp["pert_iname"].fillna(cp["pert_id"]).to_numpy()[epi_idxs]
    moa_e = meta_e["moa"].fillna("").astype(str).to_numpy()
    clin_phase_e = meta_e["clinical_phase"].fillna("").astype(str).to_numpy()
    disease_area_e = meta_e["disease_area"].fillna("").astype(str).str.lower().to_numpy()
    indication_e = meta_e["indication"].fillna("").astype(str).str.lower().to_numpy()
    tdiki_prob_e = meta_e["tdiki_prob"].fillna(0.5).to_numpy(np.float32)
    tdiki_tier_e = meta_e["tdiki_tier"].fillna("Moderate").to_numpy()
    diril_lbl_e = meta_e["diril_label"].fillna(-1).to_numpy()
    n_renal_sigs_e = cp["n_renal_sigs"].to_numpy()[epi_idxs]

    is_topical_e = (
        pd.Series(disease_area_e).str.contains("dermatol|dental|ophthalm", regex=True).to_numpy()
        | pd.Series(indication_e).str.contains("disinfectant|antiseptic|topical|scabi|bacteriostat", regex=True).to_numpy()
        | pd.Series(pert_iname_e).str.contains("chlorophene|triclosan|chlorhexidine|benzethonium|cetylpyridinium", case=False, regex=True).to_numpy()
    )
    is_clin_e = np.array([any(k in s.lower() for k in ("launched", "approved", "phase")) for s in clin_phase_e])

    stage_configs = [
        ("Overt DKD Glom\n(GSE96804)", "EXT_DKD_Glom_GSE96804.npz"),
        ("Early DN\n(GSE111154)", "EXT_EarlyDN_GSE111154.npz"),
        ("Liver MASLD-CKM\n(GSE135251)", "EXT_Liver_MASLD_GSE135251.npz"),
    ]

    pos_cfg = yaml.safe_load((ROOT_KB / "config" / "bm2_clinical_positives.yaml").read_text())["tier_a"]
    comp_reset = comp.reset_index(drop=True)
    comp_reset["name_lower"] = comp_reset["pert_iname"].fillna("").str.lower().str.strip()
    name_to_pids = comp_reset.groupby("name_lower")["pert_id"].apply(list).to_dict()
    in_lib = set(pids_all)
    dkd_pos_pids = set()
    for d_entry in pos_cfg.get("DKD", []):
        dkd_pos_pids |= (set(name_to_pids.get(d_entry["name"].lower(), [])) & in_lib)
    pos_mask_all = np.isin(pids_all, list(dkd_pos_pids))
    pos_mask_epi = pos_mask_all[epi_idxs]
    tdiki_prob_all = comp["tdiki_prob"].reindex(pids_all).fillna(0.5).to_numpy(np.float32)

    stage_dfs = {}
    recovery_rows = []
    for st_name, npz_name in stage_configs:
        x_p, x_n, m_v, _, _, _ = get_cohort_centroid(coh_dir / npz_name)
        up_raw, dn_raw = build_cg_guided_genes(pred, anc, x_p, x_n, m_v, mode="raw", top_k=100)
        up_cg, dn_cg = build_cg_guided_genes(pred, anc, x_p, x_n, m_v, mode="gene_contrib", top_k=100)
        # Also build causal_weighted for RTPS scoring where needed
        df_r_raw = scoring.rank_all(up_raw, dn_raw, context="renal_epi")
        df_r_cg = scoring.rank_all(up_cg, dn_cg, context="renal_epi")

        for qmode, dfr in [("Raw Anchor DEG -> RTPS", df_r_raw), ("CG-MetaFormer Guided -> RTPS", df_r_cg)]:
            rtps_all = dfr["renalconn"].to_numpy() - 50.0 * tdiki_prob_all
            ranks_all = pd.Series(rtps_all).rank(ascending=False, pct=True).to_numpy()
            med_pct_all = float(np.median(ranks_all[pos_mask_all]))
            ranks_epi = pd.Series(rtps_all[epi_idxs]).rank(ascending=False, pct=True).to_numpy()
            med_pct_epi = float(np.median(ranks_epi[pos_mask_epi]))
            recovery_rows.append({
                "cohort": st_name,
                "query_mode": qmode,
                "recovery_all_lib_pct": round((1.0 - med_pct_all) * 100.0, 2),
                "recovery_renal_epi_pct": round((1.0 - med_pct_epi) * 100.0, 2),
                "n_positives_lib": int(pos_mask_all.sum()),
            })

        dl_epi, dmod_epi, dmet_epi = eval_counterfactual(
            pred, x_p, m_v, "kidney_biopsy", epi_mat, epi_idxs, valid_idx, valid_cols, alpha=0.35
        )
        rc_e = df_r_cg.iloc[epi_idxs]["renalconn"].to_numpy()
        rtps_e = rc_e - 50.0 * tdiki_prob_e

        df_st = pd.DataFrame({
            "pert_id": pids_e,
            "pert_iname": pert_iname_e,
            "name_lower": pd.Series(pert_iname_e).str.lower().str.strip(),
            "moa": moa_e,
            "moa_short": [short_moa(m) for m in moa_e],
            "clinical_phase": clin_phase_e,
            "is_clin": is_clin_e,
            "is_topical": is_topical_e,
            "n_renal_sigs": n_renal_sigs_e,
            "tdiki_prob": tdiki_prob_e,
            "tdiki_tier": tdiki_tier_e,
            "diril_label": diril_lbl_e,
            "renalconn": rc_e,
            "rtps": rtps_e,
            "d_logit": dl_epi,
            "risk_reduction": -dl_epi,
            "d_M1": dmod_epi[:, 0],
            "d_M2": dmod_epi[:, 1],
            "d_M3": dmod_epi[:, 2],
            "d_M4": dmod_epi[:, 3],
            "d_M5": dmod_epi[:, 4],
        })
        stage_dfs[st_name] = (df_st, dmet_epi)

    pd.DataFrame(recovery_rows).to_csv(OUT_DIR / "panel_c_query_recovery.csv", index=False)

    # Primary Panel C landscape = Overt DKD Glom (GSE96804)
    df_dkd_land, dmet_dkd_epi = stage_dfs["Overt DKD Glom\n(GSE96804)"]
    df_dkd_land = df_dkd_land.copy()
    df_dkd_land["quadrant"] = np.select(
        [
            (df_dkd_land["rtps"] >= 20) & (df_dkd_land["risk_reduction"] > 0.10) & (df_dkd_land["tdiki_tier"] != "High"),
            (df_dkd_land["rtps"] >= 20) & (df_dkd_land["risk_reduction"] <= 0.0),
            (df_dkd_land["rtps"] < 20) & (df_dkd_land["risk_reduction"] <= 0.0) & (df_dkd_land["tdiki_tier"] == "High"),
        ],
        ["Dual-Rescue", "RTPS+ / Metabo-Caution", "Dual-Liability"],
        default="Background",
    )
    df_dkd_land.to_csv(OUT_DIR / "panel_c_rtps_cf_landscape.csv", index=False)

    r_rc, p_rc = spearmanr(df_dkd_land["renalconn"], df_dkd_land["risk_reduction"])
    r_rtps, p_rtps = spearmanr(df_dkd_land["rtps"], df_dkd_land["risk_reduction"])
    r_m2, p_m2 = spearmanr(df_dkd_land["renalconn"], -df_dkd_land["d_M2"])
    r_m5, p_m5 = spearmanr(df_dkd_land["renalconn"], -df_dkd_land["d_M5"])
    pd.DataFrame([{
        "r_renalconn_neg_dlogit": float(r_rc),
        "p_renalconn_neg_dlogit": float(p_rc),
        "r_rtps_neg_dlogit": float(r_rtps),
        "p_rtps_neg_dlogit": float(p_rtps),
        "r_renalconn_neg_dM2": float(r_m2),
        "p_renalconn_neg_dM2": float(p_m2),
        "r_renalconn_neg_dM5": float(r_m5),
        "p_renalconn_neg_dM5": float(p_m5),
        "n_compounds": int(len(df_dkd_land)),
    }]).to_csv(OUT_DIR / "panel_c_stats.csv", index=False)

    df_dedup = df_dkd_land.sort_values("n_renal_sigs", ascending=False).drop_duplicates("name_lower").copy()
    callout_names = [
        ("bardoxolone-methyl", "Dual-Rescue"),
        ("vorinostat", "Dual-Rescue"),
        ("romidepsin", "Dual-Rescue"),
        ("trichostatin-a", "Dual-Rescue"),
        ("cerulenin", "Dual-Rescue"),
        ("belinostat", "Dual-Rescue"),
        ("tamoxifen", "Metabo-Caution"),
        ("progesterone", "Metabo-Caution"),
        ("dexamethasone", "Metabo-Caution"),
        ("metformin", "Metabo-Caution"),
        ("fenofibrate", "Metabo-Caution"),
        ("tacrolimus", "Dual-Liability"),
        ("cyclosporin-a", "Dual-Liability"),
        ("sirolimus", "Dual-Liability"),
        ("atorvastatin", "Dual-Liability"),
    ]
    call_rows = []
    for nm, role in callout_names:
        sub = df_dedup[df_dedup["name_lower"] == nm]
        if len(sub) > 0:
            r = sub.iloc[0].to_dict()
            r["callout_role"] = role
            call_rows.append(r)
    pd.DataFrame(call_rows).to_csv(OUT_DIR / "panel_c_rtps_cf_callouts.csv", index=False)

    # =========================================================================
    # PANEL D: Drug Archetypes Module & Metabolite-Axis Mechanistic Dissection
    # =========================================================================
    arch_specs = [
        ("bardoxolone-methyl", "Dual-Rescue (RTPS+ & CG-Safe)"),
        ("vorinostat", "Dual-Rescue (RTPS+ & CG-Safe)"),
        ("romidepsin", "Dual-Rescue (RTPS+ & CG-Safe)"),
        ("trichostatin-a", "Dual-Rescue (RTPS+ & CG-Safe)"),
        ("belinostat", "Dual-Rescue (RTPS+ & CG-Safe)"),
        ("cerulenin", "Dual-Rescue (RTPS+ & CG-Safe)"),
        ("budesonide", "Dual-Rescue (RTPS+ & CG-Safe)"),
        ("ipratropium", "Moderate / Context-Mixed"),
        ("pioglitazone", "Moderate / Context-Mixed"),
        ("rosiglitazone", "Moderate / Context-Mixed"),
        ("tamoxifen", "RTPS-High / Metabo-Caution"),
        ("progesterone", "RTPS-High / Metabo-Caution"),
        ("dexamethasone", "RTPS-High / Metabo-Caution"),
        ("metformin", "RTPS-High / Metabo-Caution"),
        ("fenofibrate", "RTPS-High / Metabo-Caution"),
        ("sirolimus", "Dual-Liability (T-DIKI+ & Metabo+)"),
        ("cyclosporin-a", "Dual-Liability (T-DIKI+ & Metabo+)"),
        ("tacrolimus", "Dual-Liability (T-DIKI+ & Metabo+)"),
        ("atorvastatin", "Dual-Liability (T-DIKI+ & Metabo+)"),
    ]
    met_m1 = (met["module"] == "M1").to_numpy()
    met_m2 = (met["module"] == "M2").to_numpy()
    met_m5 = (met["module"] == "M5").to_numpy()
    pid_to_epipos = {pid: i for i, pid in enumerate(pids_e)}

    arch_rows = []
    for nm, grp in arch_specs:
        sub = df_dedup[df_dedup["name_lower"] == nm]
        if len(sub) == 0:
            continue
        r = sub.iloc[0].to_dict()
        epos = pid_to_epipos[r["pert_id"]]
        dm = dmet_dkd_epi[epos]
        r["archetype"] = grp
        r["dMet_M1"] = float(dm[met_m1].mean())
        r["dMet_M2"] = float(dm[met_m2].mean())
        r["dMet_M5"] = float(dm[met_m5].mean())
        arch_rows.append(r)
    pd.DataFrame(arch_rows).to_csv(OUT_DIR / "panel_d_drug_archetypes.csv", index=False)

    # =========================================================================
    # PANEL E: Track-G Multi-Ancestry & GEUVADIS + Stage-Matched Dual-Rescue Leads
    # =========================================================================
    tau_npz = np.load(art_dir / "tau_null_glycolipid_600.npz")
    anc_rows = []
    for pop in ["EAS", "EUR", "AFR", "SAS", "AMR"]:
        logits = tau_npz[f"track_g_{pop}"].astype(np.float32)
        probs = sigmoid(logits)
        for i in range(len(logits)):
            anc_rows.append({"ancestry": pop, "prob_dna": float(probs[i]), "logit_dna": float(logits[i])})
    pd.DataFrame(anc_rows).to_csv(OUT_DIR / "panel_e_trackg_ancestry.csv", index=False)

    tg_npz = np.load(ROOT_GL / "data_cache" / "track_g" / "track_g_prepared_tensors.npz")
    tg_meta = json.loads((ROOT_GL / "data_cache" / "track_g" / "track_g_prepared_meta.json").read_text())
    priors_npz = np.load(priors_dir / "cg_priors.npz")
    ckpt = torch.load(art_dir / "cg_metaformer_v1.pt", map_location="cpu", weights_only=False)
    cfg = CGMetaFormerConfig(**ckpt["config"])
    model = CGMetaFormer(
        cfg=cfg,
        gene_priors=torch.as_tensor(priors_npz["gene_priors"]),
        risk_polarity=torch.as_tensor(priors_npz["risk_polarity"]),
        causal_score=torch.as_tensor(priors_npz["causal_score"]),
        hub_gene_prior=torch.as_tensor(priors_npz["hub_gene_prior"]),
        gene_metab_prior=torch.as_tensor(priors_npz["gene_metab_prior"]),
        module_assign=torch.as_tensor(priors_npz["module_assign"]),
    )
    model.load_state_dict(ckpt["state_dict"])
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model = model.to(device).eval()

    n_tr_geuv = len(tg_meta["tr_samps"])
    te_vcols = tg_npz["te_vcols"]
    expr_te = tg_npz["expr_z"][n_tr_geuv:]
    obs_te = np.broadcast_to(tg_npz["obs_mask"][None, :], expr_te.shape).astype(np.float32)
    xg_te = tg_npz["X_g_all"][te_vcols]
    B_te = len(te_vcols)
    with torch.inference_mode():
        _, _, _, _, _, lp_rna_te, _ = model(
            torch.zeros(B_te, dtype=torch.long, device=device),
            torch.from_numpy(expr_te).float().to(device),
            torch.from_numpy(obs_te).float().to(device),
            torch.full((B_te,), 2, dtype=torch.long, device=device),
            torch.zeros(B_te, cfg.n_genes, 6, device=device),
            torch.zeros(B_te, 3, device=device),
            torch.zeros(B_te, 1, device=device),
        )
        _, _, _, _, _, lp_dna_te, _ = model(
            torch.ones(B_te, dtype=torch.long, device=device),
            torch.zeros(B_te, cfg.n_genes, device=device),
            torch.zeros(B_te, cfg.n_genes, device=device),
            torch.full((B_te,), 4, dtype=torch.long, device=device),
            torch.from_numpy(xg_te).float().to(device),
            torch.zeros(B_te, 3, device=device),
            torch.zeros(B_te, 1, device=device),
        )
    dna_l = lp_dna_te.cpu().numpy().ravel()
    rna_l = lp_rna_te.cpu().numpy().ravel()
    r_geuv, p_geuv = pearsonr(dna_l, rna_l)
    rho_geuv, _ = spearmanr(dna_l, rna_l)
    pd.DataFrame({
        "sample_idx": np.arange(B_te),
        "dna_logit": dna_l,
        "rna_logit": rna_l,
        "dna_prob": sigmoid(dna_l),
        "rna_prob": sigmoid(rna_l),
        "pearson_r": float(r_geuv),
        "pearson_p": float(p_geuv),
        "spearman_rho": float(rho_geuv),
    }).to_csv(OUT_DIR / "panel_e_trackg_geuvadis.csv", index=False)

    # Stage-Matched Precision Drug Prioritization (require d_M5 <= 0.10 to prevent paradoxical fibrosis spikes!)
    selected_leads = {}
    for st_name, _ in stage_configs:
        df_s, _ = stage_dfs[st_name]
        df_s_dd = df_s.sort_values("n_renal_sigs", ascending=False).drop_duplicates("name_lower")
        elig = df_s_dd[
            df_s_dd["is_clin"]
            & (~df_s_dd["is_topical"])
            & (df_s_dd["tdiki_tier"] != "High")
            & (df_s_dd["rtps"] >= 20.0)
            & (df_s_dd["d_logit"] <= -0.15)
            & (df_s_dd["d_M5"] <= 0.05)
            & (df_s_dd["moa"] != "")
        ].copy()
        elig["triaxial_score"] = (elig["rtps"] / 100.0) + (-elig["d_logit"])
        elig = elig.sort_values("triaxial_score", ascending=False)
        chosen_moas = set()
        for _, r in elig.iterrows():
            ms = r["moa_short"]
            if ms in chosen_moas:
                continue
            chosen_moas.add(ms)
            selected_leads[r["name_lower"]] = (r["pert_iname"], ms, r["tdiki_tier"])
            if len(chosen_moas) >= 4:
                break
    lead_rows = []
    for st_name, _ in stage_configs:
        df_s, _ = stage_dfs[st_name]
        df_s_dd = df_s.sort_values("n_renal_sigs", ascending=False).drop_duplicates("name_lower")
        for nl, (disp_name, ms, ttier) in selected_leads.items():
            sub = df_s_dd[df_s_dd["name_lower"] == nl]
            if len(sub) == 0:
                continue
            r = sub.iloc[0]
            lead_rows.append({
                "stage": st_name,
                "compound": disp_name,
                "moa_short": ms,
                "compound_label": f"{disp_name} ({ms})",
                "rtps": float(r["rtps"]),
                "d_logit": float(r["d_logit"]),
                "risk_reduction": float(r["risk_reduction"]),
                "d_M2": float(r["d_M2"]),
                "d_M5": float(r["d_M5"]),
                "tdiki_tier": ttier,
                "is_dual_rescue": int((r["rtps"] >= 20.0) and (r["d_logit"] <= -0.15) and (r["d_M5"] <= 0.05)),
            })
    pd.DataFrame(lead_rows).to_csv(OUT_DIR / "panel_e_stage_matched_leads.csv", index=False)

    # =========================================================================
    # SUPPLEMENTARY S1 & S2
    # =========================================================================
    arch_ab_path = bm_dir / "bm_arch_ablations.csv"
    ext_merged = ext_df.merge(pd.read_csv(arch_ab_path), on=["cohort", "view"], how="left") if arch_ab_path.exists() else ext_df
    ext_long = ext_merged.melt(
        id_vars=["cohort", "domain", "tissue", "view", "n_pos", "n_neg"],
        value_vars=[
            "CG_MetaFormer_AUROC",
            "Ablation_NoBioPriors_AUROC",
            "Ablation_NoAttention_AUROC",
            "Ablation_NoRankHybrid_AUROC",
            "Ablation_NoLinearBranch_AUROC",
            "Ablation_All1600_AUROC",
            "VanillaMLP_AUROC",
            "ElasticNet_AUROC",
            "RandomForest_AUROC",
            "LightGBM_AUROC",
        ],
        var_name="model",
        value_name="auroc",
    )
    ext_long["model"] = ext_long["model"].str.replace("_AUROC", "", regex=False)
    ext_long.to_csv(OUT_DIR / "supp_s1_full_ext_matrix.csv", index=False)

    # Internal LOSO removed per external-only benchmark design

    par = track_t_rep["runtime_parity"]
    pd.DataFrame([
        {"backend": "PyTorch CUDA (GPU)", "batch16_ms": float(par["gpu_ms"]), "max_diff": float(par["max_diff_gpu_cpu"]), "size_mb": float(e2e_rep["artifacts"]["pt_mb"])},
        {"backend": "PyTorch CPU (1-Core)", "batch16_ms": float(par["cpu_torch_ms"]), "max_diff": 0.0, "size_mb": float(e2e_rep["artifacts"]["pt_mb"])},
        {"backend": "NumPy-Lite (0-PyTorch)", "batch16_ms": float(par["cpu_numpy_lite_ms"]), "max_diff": float(par["max_diff_cpu_lite"]), "size_mb": float(e2e_rep["artifacts"]["lite_npz_mb"])},
    ]).to_csv(OUT_DIR / "supp_s1_runtime_parity.csv", index=False)

    tau_rows = []
    for tis, tlbl in [
        ("kidney_biopsy", "Kidney Biopsy"),
        ("urine_sediment", "Urine Sediment"),
        ("blood_pbmc", "Blood / PBMC"),
        ("in_vitro", "In Vitro Perturb"),
    ]:
        arr = tau_npz[f"track_t_{tis}"].astype(np.float32)
        probs_t = sigmoid(arr)
        for lv, pv in zip(arr, probs_t):
            tau_rows.append({"tissue": tlbl, "bg_logit": float(lv), "bg_prob": float(pv)})
    pd.DataFrame(tau_rows).to_csv(OUT_DIR / "supp_s1_tau_null.csv", index=False)

    pd.DataFrame(track_g_rep["top_heritable_chr16_19_22_genes"]).to_csv(OUT_DIR / "supp_s2_heritable_genes.csv", index=False)

    tg_e2e = e2e_rep["track_g_real_1000g_vcf_e2e"]
    pd.DataFrame([
        {
            "mode": "Pure DNA Only\n(has_demo = 0)",
            "pure_dna_prob": float(tg_e2e["mode_dna_only"]["pure_genetic_or_tx_prob"]),
            "calibrated_prob": float(tg_e2e["mode_dna_only"]["calibrated_warning_prob"]),
            "gl_risk_tau": float(tg_e2e["mode_dna_only"]["gl_risk_tau"]),
        },
        {
            "mode": "DNA + Low-Risk Demo\n(Age 27, BMI 20)",
            "pure_dna_prob": float(tg_e2e["mode_dna_plus_low_demo"]["pure_genetic_or_tx_prob"]),
            "calibrated_prob": float(tg_e2e["mode_dna_plus_low_demo"]["calibrated_warning_prob"]),
            "gl_risk_tau": float(tg_e2e["mode_dna_plus_low_demo"]["gl_risk_tau"]),
        },
        {
            "mode": "DNA + High-Risk Demo\n(Age 72, BMI 35)",
            "pure_dna_prob": float(tg_e2e["mode_dna_plus_high_demo"]["pure_genetic_or_tx_prob"]),
            "calibrated_prob": float(tg_e2e["mode_dna_plus_high_demo"]["calibrated_warning_prob"]),
            "gl_risk_tau": float(tg_e2e["mode_dna_plus_high_demo"]["gl_risk_tau"]),
        },
    ]).to_csv(OUT_DIR / "supp_s2_demo_audit.csv", index=False)

    moa_valid = df_dkd_land[df_dkd_land["moa"] != ""].copy()
    mc = moa_valid["moa"].value_counts()
    keep_moas = mc[mc >= 10].index.tolist()
    moa_atlas = moa_valid[moa_valid["moa"].isin(keep_moas)].groupby("moa").agg(
        n=("pert_id", "count"),
        mean_risk_red=("risk_reduction", "mean"),
        se_risk_red=("risk_reduction", lambda x: float(np.std(x, ddof=1) / np.sqrt(len(x)))),
        mean_rtps=("rtps", "mean"),
        mean_tdiki=("tdiki_prob", "mean"),
        mean_dM1=("d_M1", "mean"),
        mean_dM2=("d_M2", "mean"),
        mean_dM5=("d_M5", "mean"),
    ).reset_index()
    moa_atlas["moa_short"] = [short_moa(m) for m in moa_atlas["moa"]]
    moa_atlas.to_csv(OUT_DIR / "supp_s2_moa_cf_atlas.csv", index=False)

    rep_drugs = [
        "bardoxolone-methyl", "vorinostat", "romidepsin", "cerulenin", "budesonide",
        "pioglitazone", "rosiglitazone", "tamoxifen", "progesterone", "dexamethasone",
        "sirolimus", "cyclosporin-a", "tacrolimus", "atorvastatin",
    ]
    sel_epos, sel_names = [], []
    for nm in rep_drugs:
        sub = df_dedup[df_dedup["name_lower"] == nm]
        if len(sub) > 0:
            sel_epos.append(pid_to_epipos[sub.iloc[0]["pert_id"]])
            sel_names.append(sub.iloc[0]["pert_iname"])
    mat_m = dmet_dkd_epi[sel_epos, :]
    m_std = mat_m.std(axis=0)
    # Pick top 4 metabolites per module by std across representative drugs (20 total)
    met_hm_idxs = []
    for mod in ["M1", "M2", "M3", "M4", "M5"]:
        m_mask = np.where((met["module"] == mod).to_numpy())[0]
        top_mod = m_mask[np.argsort(m_std[m_mask])[-4:][::-1]]
        met_hm_idxs.extend(top_mod.tolist())
    hm_rows = []
    for di, dname in enumerate(sel_names):
        for mi in met_hm_idxs:
            mid = str(met.iloc[mi]["met_id"])
            mmod = str(met.iloc[mi]["module"])
            mlbl = met_short_names.get(mid, str(met.iloc[mi]["name"])[:22])
            hm_rows.append({
                "drug": dname,
                "met_id": mid,
                "met_label": f"[{mmod}] {mlbl}",
                "module": mmod,
                "d_metab": float(mat_m[di, mi]),
            })
    pd.DataFrame(hm_rows).to_csv(OUT_DIR / "supp_s2_metab96_drug_heatmap.csv", index=False)

    print("Exported updated CSVs to:", OUT_DIR)
    print("Panel A negctrl summary:")
    print(df_spec.groupby("group")["prob_final"].agg(["count", "median", "mean"]))
    print(f"p_vs_dkd_igan={p_dkd_igan:.2e}, p_vs_dkd_ln={p_dkd_ln:.2e}")
    print("Panel C query recovery:")
    print(pd.DataFrame(recovery_rows).to_string(index=False))
    print("Panel E leads:")
    print(pd.DataFrame(lead_rows)[["stage", "compound_label", "rtps", "d_logit", "d_M5"]].to_string(index=False))


if __name__ == "__main__":
    main()
