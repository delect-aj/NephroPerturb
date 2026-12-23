#!/usr/bin/env python
"""Deterministic data export for RTPS Main & Supplementary Figures (Plan A: 3-gene tau ensemble + decoupled safety & kidney-context evaluation)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.stats import fisher_exact, spearmanr, wilcoxon


def compute_fisher_ci(a: int, b: int, c: int, d: int) -> tuple[float, float, float, float]:
    or_val, p_val = fisher_exact([[a, b], [c, d]], alternative="greater")
    aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    log_or = np.log((aa * dd) / (bb * cc))
    se = np.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    return float(or_val), float(np.exp(log_or - 1.96 * se)), float(np.exp(log_or + 1.96 * se)), float(p_val)


def main() -> None:
    root = Path("/public/home/dongb/agent/renalkb")
    sys.path.insert(0, str(root / "backend"))
    out_dir = root / "results" / "rtps" / "data"
    out_dir.mkdir(parents=True, exist_ok=True)

    from app.core.store import get_store
    from app.engine import scoring

    store = get_store()
    cp = store.cp_index.copy()
    comp = store.compounds.copy()
    pids = cp["pert_id"].to_numpy()
    n_lib = len(pids)
    pid_to_idx = {p: i for i, p in enumerate(pids)}

    comp_reset = comp.reset_index(drop=True)
    comp_reset["name_lower"] = comp_reset["pert_iname"].fillna("").str.lower().str.strip()
    name_to_pids = comp_reset.groupby("name_lower")["pert_id"].apply(list).to_dict()
    in_lib = set(pids)

    tdiki_prob = comp["tdiki_prob"].reindex(pids).fillna(0.5).to_numpy(dtype=np.float32)
    tdiki_tier = comp["tdiki_tier"].reindex(pids).fillna("Moderate").to_numpy()
    diril_lbl = comp["diril_label"].reindex(pids).fillna(-1).to_numpy()
    pert_iname = cp["pert_iname"].fillna(cp["pert_id"]).to_numpy()
    inchikey14 = comp["inchikey14"].reindex(pids).fillna(cp["pert_id"]).to_numpy()
    moa_arr = comp["moa"].reindex(pids).fillna("").astype(str).to_numpy()
    disease_area = comp["disease_area"].reindex(pids).fillna("").astype(str).str.lower().to_numpy()
    indication_arr = comp["indication"].reindex(pids).fillna("").astype(str).str.lower().to_numpy()
    is_topical = (
        pd.Series(disease_area).str.contains("dermatol|dental|ophthalm", regex=True).to_numpy()
        | pd.Series(indication_arr).str.contains("disinfectant|antiseptic|topical|scabi|bacteriostat", regex=True).to_numpy()
        | pd.Series(pert_iname).str.contains("chlorophene|triclosan|chlorhexidine|benzethonium|cetylpyridinium", case=False, regex=True).to_numpy()
    )
    clin_phase = comp["clinical_phase"].reindex(pids).fillna("").str.lower().to_numpy()
    is_clin = np.array([any(k in s for k in ("launched", "approved", "phase")) for s in clin_phase])
    is_approved = np.array([any(k in s for k in ("launched", "approved")) for s in clin_phase])
    has_renal = (cp["n_renal_sigs"].to_numpy() > 0)
    matched_mask = is_clin & has_renal
    idx_matched = np.where(matched_mask)[0]
    n_matched = len(idx_matched)

    # ---------------- Supp Fig 4A-C: Raw vs Empirical Tau Calibration (DKD_tub, all-tissue N=21,299) ----------------
    sigs_bm2 = json.loads((root / "benchmarks" / "outputs" / "bm2_cohort_signatures.json").read_text())["cohorts"]
    dkd_tub = sigs_bm2["DKD_tub"]
    df_dkd_pan = scoring.rank_all(dkd_tub["up"], dkd_tub["down"], context="pan")

    kernel_labels = {"xsum": "XSum", "zhang": "Zhang", "wtcs": "WTCS", "func": "Func"}
    dist_frames = []
    for k, klbl in kernel_labels.items():
        dist_frames.append(pd.DataFrame({
            "pert_id": df_dkd_pan["pert_id"],
            "kernel": klbl,
            "scale_type": "Raw kernel score",
            "value": df_dkd_pan[f"score_{k}"].astype(float),
        }))
        dist_frames.append(pd.DataFrame({
            "pert_id": df_dkd_pan["pert_id"],
            "kernel": klbl,
            "scale_type": "Empirical tau [-100, 100]",
            "value": df_dkd_pan[f"tau_{k}"].astype(float),
        }))
    pd.concat(dist_frames, ignore_index=True).to_csv(out_dir / "panel_a_distributions.csv", index=False)

    corr_rows = []
    for k1, l1 in kernel_labels.items():
        for k2, l2 in kernel_labels.items():
            r, _ = spearmanr(df_dkd_pan[f"tau_{k1}"], df_dkd_pan[f"tau_{k2}"])
            corr_rows.append({"kernel_x": l1, "kernel_y": l2, "spearman_r": round(float(r), 4)})
    pd.DataFrame(corr_rows).to_csv(out_dir / "panel_a_corr.csv", index=False)

    # ---------------- Panel A, Panel B, & Supp Fig 4D: 10 Human Biopsy Cohorts ----------------
    pos_cfg = yaml.safe_load((root / "config" / "bm2_clinical_positives.yaml").read_text())["tier_a"]
    bm2_cohorts = {k: v for k, v in sigs_bm2.items() if v.get("passed")}
    ladder_rows = []
    pareto_rows = []
    supp_d_rows = []
    pan_ranks_mat = scoring._ranks_for(store, "pan")

    w2_sweep = (0.0, 0.05, 0.10, 0.25, 0.50, 0.75, 1.00, 2.00)
    top50_sets: dict[float, dict[str, set[int]]] = {w2: {} for w2 in w2_sweep}
    top50_sets[-1.0] = {}

    for cid in sorted(bm2_cohorts.keys()):
        spec = bm2_cohorts[cid]
        disease = spec["disease"]
        dis_group = "Immune / Acute" if disease in ("AKI", "LN", "IgAN") else "Chronic Metabolic"
        up, dn = spec["up"], spec["down"]

        pos_pids = {
            p
            for d_entry in pos_cfg.get(disease, [])
            for p in name_to_pids.get(d_entry["name"].lower(), [])
            if p in in_lib and diril_lbl[pid_to_idx[p]] != 1
        }
        pos_mask = np.isin(pids, list(pos_pids))

        cols_500, _ = store.resolve_genes(spec["top500_abs"])
        es_500 = -scoring.signed_es(pan_ranks_mat, cols_500, pan_ranks_mat.shape[1])

        df_pan = scoring.rank_all(up, dn, context="pan")
        df_ren = scoring.rank_all(up, dn, context="renal_epi")

        tau3 = df_pan["renalconn"].to_numpy()
        tau4 = (
            df_pan["tau_xsum"].to_numpy()
            + df_pan["tau_zhang"].to_numpy()
            + df_pan["tau_wtcs"].to_numpy()
            + df_pan["tau_func"].to_numpy()
        ) / 4.0
        tau3_ren = df_ren["renalconn"].to_numpy()

        # Panel A: Pure disease-reversal benchmark (decoupled from T-DIKI)
        method_scores = [
            ("Unsplit-500", "Baseline", es_500),
            ("Func", "Single method", df_pan["score_func"].to_numpy()),
            ("XSum", "Single method", df_pan["score_xsum"].to_numpy()),
            ("Zhang", "Single method", df_pan["score_zhang"].to_numpy()),
            ("WTCS", "Single method", df_pan["score_wtcs"].to_numpy()),
            ("4-Method", "4-method (+Func)", tau4),
            ("3-Gene", "3-gene combined", tau3),
        ]

        full_pct_map = {}
        for mname, mgroup, sc_arr in method_scores:
            order = np.argsort(-sc_arr, kind="stable")
            rank_pos = np.empty(n_lib, dtype=np.int32)
            rank_pos[order] = np.arange(n_lib)
            pcts = rank_pos[pos_mask] / n_lib
            med_p = float(np.median(pcts))
            full_pct_map[mname] = med_p
            ladder_rows.append({
                "cohort": cid,
                "study_id": spec.get("study_id", spec["gse"]),
                "disease": disease,
                "disease_group": dis_group,
                "method": mname,
                "method_group": mgroup,
                "median_pct": round(med_p, 6),
                "recovery_pct": round((1.0 - med_p) * 100.0, 4),
                "recall_10pct": round(float((pcts <= 0.10).mean() * 100.0), 4),
            })

        # Supp Fig 4D: Matched clinical + renal-tested context comparison (N = 2,264)
        pm_m = pos_mask[idx_matched]
        for ctx_lbl, arr in [("All-tissue 3-gene", tau3), ("Kidney-cell routed", tau3_ren)]:
            sub_arr = arr[idx_matched]
            o_m = np.argsort(-sub_arr, kind="stable")
            rp_m = np.empty(n_matched, dtype=np.int32)
            rp_m[o_m] = np.arange(n_matched)
            med_m = float(np.median(rp_m[pm_m] / n_matched))
            supp_d_rows.append({
                "cohort": cid,
                "disease": disease,
                "disease_group": dis_group,
                "context_method": ctx_lbl,
                "matched_n": n_matched,
                "matched_median_pct": round(med_m, 6),
                "full_3gene_pct": round(full_pct_map["3-Gene"], 6),
                "full_4method_pct": round(full_pct_map["4-Method"], 6),
            })

        # Panel B: Decoupled efficacy-safety Pareto curve
        for w2 in w2_sweep:
            sc_arr = tau3 - w2 * 100.0 * tdiki_prob
            order = np.argsort(-sc_arr, kind="stable")
            rank_pos = np.empty(n_lib, dtype=np.int32)
            rank_pos[order] = np.arange(n_lib)
            clin_top50 = order[is_clin[order]][:50]
            top50_sets[w2][cid] = set(clin_top50.tolist())
            pareto_rows.append({
                "cohort": cid,
                "disease": disease,
                "w2": w2,
                "is_safety_only": False,
                "median_pct": float(np.median(rank_pos[pos_mask] / n_lib)),
                "top50_rev_mean": float(tau3[clin_top50].mean()),
                "clin_top50_high_tdiki": int((tdiki_tier[clin_top50] == "High").sum()),
                "clin_top50_diril_pos": int((diril_lbl[clin_top50] == 1).sum()),
                "clin_top50_mean_risk": float(tdiki_prob[clin_top50].mean() * 100.0),
            })

        # Safety-only anchor (w2 = -1.0, pure -tdiki_prob, zero transcriptomic signal)
        sc_safe = -100.0 * tdiki_prob
        order_safe = np.argsort(-sc_safe, kind="stable")
        rank_pos_safe = np.empty(n_lib, dtype=np.int32)
        rank_pos_safe[order_safe] = np.arange(n_lib)
        clin_top50_safe = order_safe[is_clin[order_safe]][:50]
        top50_sets[-1.0][cid] = set(clin_top50_safe.tolist())
        pareto_rows.append({
            "cohort": cid,
            "disease": disease,
            "w2": -1.0,
            "is_safety_only": True,
            "median_pct": float(np.median(rank_pos_safe[pos_mask] / n_lib)),
            "top50_rev_mean": float(tau3[clin_top50_safe].mean()),
            "clin_top50_high_tdiki": int((tdiki_tier[clin_top50_safe] == "High").sum()),
            "clin_top50_diril_pos": int((diril_lbl[clin_top50_safe] == 1).sum()),
            "clin_top50_mean_risk": float(tdiki_prob[clin_top50_safe].mean() * 100.0),
        })

    ladder_df = pd.DataFrame(ladder_rows)
    ladder_df.to_csv(out_dir / "panel_b_bm2_ladder.csv", index=False)

    pval_pairs = [
        ("3-Gene", "Unsplit-500"),
        ("3-Gene", "WTCS"),
        ("3-Gene", "4-Method"),
        ("3-Gene", "XSum"),
        ("3-Gene", "Zhang"),
    ]
    pval_rows = []
    for ma, mb in pval_pairs:
        va = ladder_df[ladder_df["method"] == ma].set_index("cohort")["median_pct"]
        vb = ladder_df[ladder_df["method"] == mb].set_index("cohort")["median_pct"]
        _, p = wilcoxon(va, vb)
        pval_rows.append({
            "group1": ma,
            "group2": mb,
            "p_value": float(p),
            "wins": int((va < vb).sum()),
            "mean_a": float(va.mean()),
            "mean_b": float(vb.mean()),
        })
    pd.DataFrame(pval_rows).to_csv(out_dir / "panel_b_pvalues.csv", index=False)

    supp_d_df = pd.DataFrame(supp_d_rows)
    supp_d_df.to_csv(out_dir / "supp_d_context_ablation.csv", index=False)
    va_ctx = supp_d_df[supp_d_df["context_method"] == "All-tissue 3-gene"].set_index("cohort")["matched_median_pct"]
    vb_ctx = supp_d_df[supp_d_df["context_method"] == "Kidney-cell routed"].set_index("cohort")["matched_median_pct"]
    _, p_ctx = wilcoxon(va_ctx, vb_ctx)
    pd.DataFrame([{
        "group1": "All-tissue 3-gene",
        "group2": "Kidney-cell routed",
        "matched_n": n_matched,
        "mean_all_tissue": float(va_ctx.mean()),
        "mean_kidney_routed": float(vb_ctx.mean()),
        "wins": int((va_ctx < vb_ctx).sum()),
        "p_value": float(p_ctx),
    }]).to_csv(out_dir / "supp_d_pvalues.csv", index=False)

    pareto_df = pd.DataFrame(pareto_rows)
    pareto_df.to_csv(out_dir / "panel_c_pareto_cohorts.csv", index=False)
    n_coh = pareto_df["cohort"].nunique()
    cids_sorted = sorted(bm2_cohorts.keys())
    spec_stats = {}
    for w2_key, c_dict in top50_sets.items():
        jvals = []
        for i in range(len(cids_sorted)):
            for j in range(i + 1, len(cids_sorted)):
                sa, sb = c_dict[cids_sorted[i]], c_dict[cids_sorted[j]]
                jvals.append(len(sa & sb) / len(sa | sb))
        spec_stats[w2_key] = (float(np.mean(jvals)), len(set().union(*c_dict.values())))

    pareto_sum = pareto_df.groupby(["w2", "is_safety_only"], as_index=False).agg(
        median_pct_mean=("median_pct", "mean"),
        median_pct_sem=("median_pct", lambda s: float(s.std(ddof=1) / np.sqrt(n_coh))),
        rev_mean=("top50_rev_mean", "mean"),
        rev_sem=("top50_rev_mean", lambda s: float(s.std(ddof=1) / np.sqrt(n_coh))),
        high_tdiki_mean=("clin_top50_high_tdiki", "mean"),
        high_tdiki_sem=("clin_top50_high_tdiki", lambda s: float(s.std(ddof=1) / np.sqrt(n_coh))),
        diril_pos_mean=("clin_top50_diril_pos", "mean"),
        diril_pos_sem=("clin_top50_diril_pos", lambda s: float(s.std(ddof=1) / np.sqrt(n_coh))),
        mean_risk=("clin_top50_mean_risk", "mean"),
    )
    pareto_sum["mean_pairwise_jaccard"] = pareto_sum["w2"].map(lambda x: spec_stats[float(x)][0])
    pareto_sum["n_unique_drugs"] = pareto_sum["w2"].map(lambda x: spec_stats[float(x)][1])
    pareto_sum.to_csv(out_dir / "panel_c_pareto_summary.csv", index=False)

    # ---------------- Panel C: 2D RTPS Decision Landscape on DKD_tub (All-tissue N=21,299) ----------------
    dkd_safe_pids = {
        p
        for d_entry in pos_cfg["DKD"]
        for p in name_to_pids.get(d_entry["name"].lower(), [])
        if p in in_lib and diril_lbl[pid_to_idx[p]] != 1
    }

    rc_dkd = df_dkd_pan["renalconn"].to_numpy()
    risk_100 = tdiki_prob * 100.0
    rtps_dkd = rc_dkd - 0.5 * risk_100
    is_dkd_safe = np.isin(pids, list(dkd_safe_pids))

    cat = np.where(
        is_dkd_safe,
        "Curated clinical positive",
        np.where(
            diril_lbl == 1,
            "FDA DIRIL+ nephrotoxic",
            np.where(is_approved & (tdiki_tier == "Low") & (rc_dkd >= 75.0),
                     "NephroSafe approved lead", "Library compound"),
        ),
    )

    land_df = pd.DataFrame({
        "pert_id": pids,
        "pert_iname": pert_iname,
        "inchikey14": inchikey14,
        "moa": moa_arr,
        "is_topical": is_topical,
        "renalconn": np.round(rc_dkd, 3),
        "risk_100": np.round(risk_100, 3),
        "rtps": np.round(rtps_dkd, 3),
        "tdiki_tier": tdiki_tier,
        "diril_label": diril_lbl.astype(int),
        "category": cat,
    })
    land_df.to_csv(out_dir / "panel_d_landscape.csv", index=False)

    sys_land = land_df[(land_df["moa"] != "") & (~land_df["is_topical"])].copy()
    tiera_hits = (
        land_df[(land_df["category"] == "Curated clinical positive") & (land_df["risk_100"] < 66.0) & (land_df["rtps"] > 45.0)]
        .sort_values("rtps", ascending=False)
        .drop_duplicates("pert_iname")
        .head(3)
    )
    safe_hits = (
        sys_land[(sys_land["category"] == "NephroSafe approved lead") & (sys_land["risk_100"] < 30.0)]
        .sort_values("rtps", ascending=False)
        .drop_duplicates("moa")
        .head(4)
    )
    trap_hits = (
        sys_land[(sys_land["category"] == "FDA DIRIL+ nephrotoxic") & (sys_land["renalconn"] > 75.0) & (sys_land["risk_100"] > 66.0)]
        .sort_values("renalconn", ascending=False)
        .drop_duplicates("moa")
        .head(5)
    )
    callouts_df = pd.concat([tiera_hits, safe_hits, trap_hits], ignore_index=True).drop_duplicates("pert_iname")
    callouts_df.to_csv(out_dir / "panel_d_callouts.csv", index=False)

    # ---------------- Panel D & E: 22 Cohorts Paired KB Enrichment & Kidney-Target-Gated Leads ----------------
    cases_all = yaml.safe_load((root / "config" / "renal_cases.yaml").read_text())["cases"]
    gc_arr = store.genetic_causal_cp["genetic_causal_score"].reindex(pids).fillna(0.0).to_numpy() > 0
    mimic_arr = store.genetic_mimicry_cp["mimicry_max"].reindex(pids).fillna(0.0).to_numpy() > 0
    expr_wk_arr = store.expr_kidney_cp["whole_kidney"].reindex(pids).fillna(0.0).to_numpy() > 0
    kb_cnt = expr_wk_arr.astype(int) + mimic_arr.astype(int) + gc_arr.astype(int)
    kb_multi = kb_cnt >= 2

    enrich_rows = []
    cohort_matrices = {}
    featured_cohorts = [
        "DKD_tub", "ERCB_LN_glom", "ERCB_IgAN_glom", "AKI",
        "Human_aPT_VCAM1", "Human_KPMP_MYOF_FIB", "Human_KPMP_DKD_PT", "Human_DKD_PODO",
    ]

    for cid, spec in cases_all.items():
        tier = spec.get("case_tier", "bulk_biopsy_bm2")
        df_pan_case = scoring.rank_all(spec["up"], spec["down"], context="pan")
        rc = df_pan_case["renalconn"].to_numpy()
        rtps_arr = rc - 0.5 * 100.0 * tdiki_prob

        for mode_lbl, score_vec in [
            ("Reversal only (w2 = 0.00)", rc),
            ("Safety-filtered RTPS (w2 = 0.50)", rtps_arr),
        ]:
            order = np.argsort(-score_vec, kind="stable")
            top100 = np.zeros(n_lib, dtype=bool)
            top100[order[:100]] = True

            a = int((top100 & kb_multi).sum())
            b = int((top100 & ~kb_multi).sum())
            c = int((~top100 & kb_multi).sum())
            d = int((~top100 & ~kb_multi).sum())
            or_v, ci_l, ci_h, p_v = compute_fisher_ci(a, b, c, d)

            enrich_rows.append({
                "cohort": cid,
                "case_tier": "Single-Cell Human" if tier == "single_cell_human" else "Bulk Biopsy",
                "disease_code": spec.get("disease_code", "Renal"),
                "mode": mode_lbl,
                "top100_multi_kb": a,
                "bg_multi_kb_pct": round(float(kb_multi.mean() * 100.0), 2),
                "top100_expr": int((top100 & expr_wk_arr).sum()),
                "top100_mimicry": int((top100 & mimic_arr).sum()),
                "top100_genetic": int((top100 & gc_arr).sum()),
                "odds_ratio": round(or_v, 3),
                "ci_low": round(ci_l, 3),
                "ci_high": round(ci_h, 3),
                "p_value": p_v,
                "neg_log10_p": round(float(-np.log10(max(p_v, 1e-300))), 3),
            })

        if cid in featured_cohorts:
            cohort_matrices[cid] = pd.DataFrame({
                "pert_id": pids,
                "pert_iname": pert_iname,
                "inchikey14": inchikey14,
                "moa": moa_arr,
                "is_topical": is_topical,
                "is_approved": is_approved,
                "tdiki_tier": tdiki_tier,
                "diril_label": diril_lbl,
                "expr_kidney": expr_wk_arr,
                "genetic_causal": gc_arr,
                "mimicry": mimic_arr,
                "rtps": rtps_arr,
                "renalconn": rc,
                "kb_count": kb_cnt,
            })

    enrich_df = pd.DataFrame(enrich_rows)
    enrich_df.to_csv(out_dir / "panel_e_cohort_enrichment.csv", index=False)

    # Panel E: Post-screening kidney-target-gated, diverse-MoA approved leads
    stacked = pd.concat(
        [m.assign(cohort=cid) for cid, m in cohort_matrices.items()], ignore_index=True
    )
    elig = stacked[
        stacked["is_approved"]
        & stacked["tdiki_tier"].isin(["Low", "Moderate"])
        & (stacked["diril_label"] != 1)
        & (stacked["moa"] != "")
        & (~stacked["is_topical"])
        & stacked["expr_kidney"]
    ]
    drug_rank = (
        elig.groupby(["pert_id", "pert_iname", "inchikey14", "moa", "kb_count"], as_index=False)["rtps"]
        .mean()
        .sort_values("rtps", ascending=False)
        .drop_duplicates("pert_iname")
        .drop_duplicates("inchikey14")
        .drop_duplicates("moa")
        .head(8)
    )
    selected_pids = drug_rank["pert_id"].tolist()

    lead_rows = []
    for cid in featured_cohorts:
        sub = cohort_matrices[cid]
        sub_sel = sub[sub["pert_id"].isin(selected_pids)]
        for _, r in sub_sel.iterrows():
            parts = [p.strip() for p in str(r["moa"]).split("|") if p.strip()]
            short_moa = min(parts, key=len)
            short_moa = (
                short_moa.replace("receptor", "R")
                .replace("antagonist", "antag.")
                .replace("agonist", "ag.")
                .replace("inhibitor", "inh.")
                .replace("activator", "act.")
            )
            lead_rows.append({
                "cohort": cid,
                "case_tier": "Single-Cell" if cid.startswith("Human_") else "Bulk Biopsy",
                "compound": r["pert_iname"],
                "moa": short_moa,
                "compound_label": f"{r['pert_iname']} ({short_moa})",
                "rtps": round(float(r["rtps"]), 2),
                "renalconn": round(float(r["renalconn"]), 2),
                "tdiki_tier": r["tdiki_tier"],
                "kb_count": int(r["kb_count"]),
                "expr_kidney": bool(r["expr_kidney"]),
                "genetic_causal": bool(r["genetic_causal"]),
                "mimicry": bool(r["mimicry"]),
            })
    lead_df = pd.DataFrame(lead_rows)
    lead_df.to_csv(out_dir / "panel_e_sc_leads.csv", index=False)

    print("=== EXPORT COMPLETE ===")
    print("\nPanel A means:")
    print(ladder_df.groupby("method", as_index=False)["median_pct"].mean().sort_values("median_pct", ascending=False).to_string(index=False))
    print("\nPanel A p-values:")
    print(pd.DataFrame(pval_rows).to_string(index=False))
    print("\nSupp Fig 4D matched context ablation:")
    print(pd.read_csv(out_dir / "supp_d_pvalues.csv").to_string(index=False))
    print("\nPanel B Pareto summary:")
    print(pareto_sum[["w2", "is_safety_only", "median_pct_mean", "median_pct_sem", "rev_mean", "high_tdiki_mean", "diril_pos_mean", "mean_pairwise_jaccard", "n_unique_drugs"]].to_string(index=False))
    print("\nPanel C callouts (MoA-diversified):")
    print(callouts_df[["pert_iname", "moa", "category", "renalconn", "risk_100", "rtps"]].to_string(index=False))
    print("\nPanel D enrichment summary:")
    for mode_lbl, g in enrich_df.groupby("mode"):
        print(f"  {mode_lbl}: sig={(g['p_value']<0.05).sum()}/22, median OR={g['odds_ratio'].median():.3f}, range=[{g['odds_ratio'].min():.3f}, {g['odds_ratio'].max():.3f}], max_p={g['p_value'].max():.2e}")
    print("\nPanel E Kidney-Target-Gated Leads:")
    print(drug_rank[["pert_iname", "moa", "kb_count", "rtps"]].to_string(index=False))


if __name__ == "__main__":
    main()
