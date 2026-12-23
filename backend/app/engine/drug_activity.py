"""Target-Guided Drug Activity, Stereochemistry/Direction Gates, Pocket QC, 41-ADMET & Me-Better Engine.

Unifies:
1. 27-char InChIKey stereochemistry & bidirectional LOF/GOF direction checks (14,690 mechanism edges).
2. Structure & pocket quality gates (16 crystal re-docking benchmarks + 60 AlphaFold pockets + gnomAD LOEUF).
3. 41-endpoint ADMET clinical risk auditing (precomputed atlas + SQLite cache + optional live ADMET-AI CPU fallback).
4. Target-guided screening run queries (4 validated targets TGFBR1/NR3C2/PPARA/JAK2 + custom user runs).
5. Head-to-head Me-Better comparison against clinical reference drugs.
"""
from __future__ import annotations

import json
import os
from pathlib import Path
import sqlite3
import threading
from typing import Any, Sequence

import pandas as pd

from ..core.store import get_store
from .admet import DEFAULT_ADMET_PYTHON, compute_physchem_and_alerts, score_admet_batch
from .lookup import (
    clean_record_dict,
    get_target_genetics,
    get_target_mechanism_edges,
    get_target_therapeutic_direction,
    summarize_compound_target_direction,
)
from .screening import get_run_dir

ASSETS_DIR = Path(__file__).resolve().parents[2] / "assets"
DA_DATA_DIR = Path(os.environ.get("NEPHRO_DA_DATA", str(ASSETS_DIR / "drug_activity_data")))

_LOCK = threading.Lock()
_CSV_CACHE: dict[str, pd.DataFrame] = {}

BENCHMARK_TARGETS = {
    "TGFBR1": {"pdb_id": "3TZM", "cohort": "Human_KPMP_MYOF_FIB", "direction": "inhibit", "ref": "Galunisertib"},
    "NR3C2": {"pdb_id": "2AA2", "cohort": "DKD_tub", "direction": "inhibit", "ref": "Eplerenone"},
    "PPARA": {"pdb_id": "2P54", "cohort": "Human_KPMP_DKD_PT", "direction": "enhance", "ref": "Fenofibrate"},
    "JAK2": {"pdb_id": "3KRR", "cohort": "ERCB_LN_glom", "direction": "inhibit", "ref": "Ruxolitinib"},
}


def _state_db_path() -> Path:
    custom = os.environ.get("NEPHRO_STATE_DIR", "").strip()
    base = Path(custom) if custom else Path(__file__).resolve().parents[3] / "var"
    base.mkdir(parents=True, exist_ok=True)
    return base / "agent_state.db"


def _admet_cache_conn() -> sqlite3.Connection:
    con = sqlite3.connect(_state_db_path(), timeout=10.0)
    con.execute(
        """CREATE TABLE IF NOT EXISTS admet_41_cache (
            smiles TEXT PRIMARY KEY,
            payload_json TEXT NOT NULL,
            updated_at TEXT NOT NULL
        )"""
    )
    con.commit()
    return con


def _load_csv(name: str) -> pd.DataFrame:
    if name not in _CSV_CACHE:
        p = DA_DATA_DIR / name
        _CSV_CACHE[name] = pd.read_csv(p) if p.exists() else pd.DataFrame()
    return _CSV_CACHE[name]


def _classify_admet_flags(
    herg: float | None,
    dili: float | None,
    ames: float | None,
    clintox: float | None,
    cyp3a4: float | None,
    solubility: float | None,
    bioavail: float | None,
    pains: int | None,
) -> tuple[str, list[str], dict[str, str]]:
    """Aggregate core clinical safety endpoints into green/amber/red traffic lights."""
    lights: dict[str, str] = {}
    red_flags: list[str] = []

    def _risk_light(val: float | None, red_thr: float, amber_thr: float, label: str) -> str:
        if val is None:
            return "unknown"
        if val >= red_thr:
            red_flags.append(f"{label} high ({val:.2f})")
            return "red"
        if val >= amber_thr:
            return "amber"
        return "green"

    lights["hERG"] = _risk_light(herg, 0.75, 0.50, "hERG cardiotoxicity")
    lights["DILI"] = _risk_light(dili, 0.70, 0.45, "DILI hepatotoxicity")
    lights["AMES"] = _risk_light(ames, 0.65, 0.45, "AMES mutagenicity")
    lights["ClinTox"] = _risk_light(clintox, 0.50, 0.25, "ClinTox")
    lights["CYP3A4"] = _risk_light(cyp3a4, 0.80, 0.50, "CYP3A4 DDI")
    if solubility is not None:
        lights["Solubility"] = "amber" if solubility < -5.5 else "green"
    if bioavail is not None:
        lights["Bioavailability"] = "green" if bioavail >= 0.35 else "amber"
    if pains is not None and pains > 0:
        red_flags.append(f"PAINS alerts={pains}")
        lights["PAINS"] = "red"
    elif pains == 0:
        lights["PAINS"] = "green"

    safety_keys = ("hERG", "DILI", "AMES", "ClinTox", "CYP3A4", "PAINS")
    if red_flags:
        verdict = "Trap_Flagged"
    elif any(lights.get(k) == "amber" for k in safety_keys):
        verdict = "Caution"
    elif any(lights.get(k) == "green" for k in safety_keys):
        verdict = "Clean"
    else:
        verdict = "Not_Evaluated"
    return verdict, red_flags, lights


def _direction_align(disease_dir: str, comp_dir: str) -> str:
    d = str(disease_dir or "unknown").lower()
    c = str(comp_dir or "unknown").lower()
    if c == "conflicting":
        return "conflicting"
    if d == "inhibit":
        if c == "inhibitor":
            return "aligned"
        if c == "activator":
            return "opposite"
    elif d == "enhance":
        if c == "activator":
            return "aligned"
        if c == "inhibitor":
            return "opposite"
    if c in {"activator", "inhibitor", "modulator"} and d in {"unknown", "conflicting"}:
        return "direction_observed_target_unknown"
    return "unknown"


def check_stereo_and_direction(
    target_symbol: str,
    compound_tokens: Sequence[str] | None = None,
    smiles_list: Sequence[str] | None = None,
) -> dict[str, Any]:
    """Verify 27-char InChIKey stereochemistry and target LOF/GOF functional direction."""
    sym = str(target_symbol or "").strip().upper()
    if not sym:
        raise ValueError("target_symbol is required")

    tdir = get_target_therapeutic_direction(sym)
    edge_data = get_target_mechanism_edges(sym)
    edges = edge_data.get("edges") or []
    disease_dir = tdir.get("disease_therapeutic_direction", "unknown")

    lof_df = _load_csv("main1_panel_b_lof_gof_pairs.csv")
    lof_sub = lof_df[lof_df["hgnc_symbol"].astype(str).str.upper() == sym] if not lof_df.empty else pd.DataFrame()
    stereo_df = _load_csv("main1_panel_a_stereo_divergence.csv")

    store = get_store()
    checks: list[dict[str, Any]] = []

    def _eval_one(label: str, ik_full: str | None, ik14: str | None, pert_id: str | None = None, moa: str | None = None):
        s_res = summarize_compound_target_direction(edges, ik_full, ik14)
        cdir = s_res.get("compound_functional_direction", "unknown")
        align = _direction_align(disease_dir, cdir)

        lof_row = None
        if not lof_sub.empty and pert_id:
            m = lof_sub[lof_sub["pert_id"] == pert_id]
            if not m.empty:
                r0 = m.iloc[0]
                lof_row = {
                    "cos_lof": round(float(r0["cos_lof"]), 4),
                    "cos_gof": round(float(r0["cos_gof"]), 4),
                    "delta_cos_lof_minus_gof": round(float(r0["delta_cos_lof_minus_gof"]), 4),
                    "benchmark_direction_class": r0["direction_class"],
                }

        stereo_div = None
        if not stereo_df.empty and ik14:
            sd = stereo_df[stereo_df["inchikey14"].astype(str).str.upper() == ik14.upper()]
            if not sd.empty:
                r0 = sd.iloc[0]
                stereo_div = {
                    "example_pair": r0["pair_label"],
                    "tx_cosine_dist": round(float(r0["tx_cosine_dist"]), 4),
                    "abs_delta_rtps": round(float(r0["abs_delta_rtps"]), 2),
                    "abs_delta_tdiki": round(float(r0["abs_delta_tdiki"]), 4),
                }

        gate_status = "PASS"
        if s_res.get("stereoisomer_mismatch_edges"):
            gate_status = "BLOCKED_STEREO_MISMATCH"
        elif align in ("opposite", "conflicting"):
            gate_status = "BLOCKED_DIRECTION_CONFLICT"
        elif align == "unknown":
            gate_status = "UNVERIFIED_DIRECTION"

        checks.append({
            "compound": label,
            "pert_id": pert_id,
            "inchikey": ik_full,
            "inchikey14": ik14,
            "moa": moa,
            "compound_functional_direction": cdir,
            "evidence_level": s_res.get("evidence_level"),
            "direction_alignment": align,
            "gate_status": gate_status,
            "n_exact_27char_edges": len(s_res.get("matching_edges") or []),
            "n_stereoisomer_mismatch_edges": len(s_res.get("stereoisomer_mismatch_edges") or []),
            "stereoisomer_warning": s_res.get("stereoisomer_warning"),
            "lof_gof_transcriptomic_alignment": lof_row,
            "stereoisomer_divergence_evidence": stereo_div,
        })

    for tok in (compound_tokens or []):
        comp = store.get_compound_detail(tok)
        if comp is None:
            checks.append({"compound": tok, "gate_status": "NOT_IN_LIBRARY", "direction_alignment": "unknown"})
            continue
        _eval_one(
            str(comp.get("pert_iname") or comp["pert_id"]),
            clean_record_dict(comp.to_dict()).get("inchikey"),
            clean_record_dict(comp.to_dict()).get("inchikey14"),
            pert_id=str(comp["pert_id"]),
            moa=clean_record_dict(comp.to_dict()).get("moa"),
        )

    for smi in (smiles_list or []):
        try:
            from rdkit import Chem
            mol = Chem.MolFromSmiles(str(smi).strip())
            if mol is None:
                checks.append({"compound": smi, "gate_status": "INVALID_SMILES", "direction_alignment": "unknown"})
                continue
            ik = Chem.MolToInchiKey(mol).strip().upper()
            _eval_one(str(smi)[:40], ik, ik[:14])
        except Exception as exc:
            checks.append({"compound": smi, "gate_status": f"ERROR:{exc}", "direction_alignment": "unknown"})

    # Also summarize known target mechanism edges breakdown
    dir_counts: dict[str, int] = {}
    for e in edges:
        dc = str(e.get("direction_class") or "unknown")
        dir_counts[dc] = dir_counts.get(dc, 0) + 1

    return {
        "target_symbol": edge_data["gene"].get("hgnc_symbol") or sym,
        "disease_therapeutic_direction": disease_dir,
        "target_direction_reasons": tdir.get("reasons") or [],
        "gnomad_loeuf": tdir.get("gnomad_loeuf"),
        "essentiality_warning": bool(tdir.get("gnomad_loeuf") is not None and float(tdir["gnomad_loeuf"]) < 0.35),
        "total_curated_mechanism_edges": len(edges),
        "edge_direction_counts": dir_counts,
        "compound_checks": checks,
        "top_known_edges_preview": [
            {
                "compound_name": e.get("compound_name"),
                "inchikey": e.get("inchikey"),
                "direction_class": e.get("direction_class"),
                "action_type": e.get("action_type"),
                "max_clinical_stage": e.get("max_clinical_stage"),
                "source": e.get("source"),
            }
            for e in edges[:12]
        ],
    }


def inspect_target_structure_and_pockets(target_symbol: str) -> dict[str, Any]:
    """Check experimental crystal re-docking RMSD/metal gates + AlphaFold pocket pLDDT/PAE + LOEUF safety."""
    sym = str(target_symbol or "").strip().upper()
    if not sym:
        raise ValueError("target_symbol is required")

    redock_df = _load_csv("main1_panel_c_redock_benchmark.csv")
    af_df = _load_csv("main1_panel_c_af_pockets.csv")
    loeuf_df = _load_csv("main1_panel_e_loeuf_targets.csv")

    rd_sub = redock_df[redock_df["symbol"].astype(str).str.upper() == sym] if not redock_df.empty else pd.DataFrame()
    af_sub = af_df[af_df["symbol"].astype(str).str.upper() == sym] if not af_df.empty else pd.DataFrame()
    lo_sub = loeuf_df[loeuf_df["hgnc_symbol"].astype(str).str.upper() == sym] if not loeuf_df.empty else pd.DataFrame()

    crystal_structures = []
    passed_crystals = []
    blocked_crystals = []
    for r in rd_sub.to_dict("records"):
        item = {
            "pdb_id": r["pdb_id"],
            "biology": r["biology"],
            "gate_status": r["gate_status"],
            "passed": bool(r["passed"]),
            "cocrystal_resname": r["cocrystal_resname"],
            "rmsd_angstrom": None if pd.isna(r.get("rmsd_angstrom")) else round(float(r["rmsd_angstrom"]), 3),
            "redock_affinity_kcal_mol": None if pd.isna(r.get("redock_affinity_kcal_mol")) else round(float(r["redock_affinity_kcal_mol"]), 3),
            "reason": r["reason"],
        }
        crystal_structures.append(item)
        if item["passed"]:
            passed_crystals.append(item)
        else:
            blocked_crystals.append(item)

    af_pockets = []
    for r in af_sub.to_dict("records")[:6]:
        af_pockets.append({
            "uniprot_id": r["uniprot_id"],
            "pocket_id": r["pocket_id"],
            "rank": int(r["rank"]),
            "druggability_score": round(float(r["fpocket_druggability_score"]), 3),
            "volume": round(float(r["volume"]), 1),
            "mean_plddt": round(float(r["mean_plddt"]), 2),
            "min_plddt": round(float(r["min_plddt"]), 2),
            "max_cross_pae": round(float(r["max_cross_pae"]), 2),
            "quality_status": r["quality_status"],
            "druggability_hypothesis": r["druggability_hypothesis"],
        })

    # Genetics / LOEUF safety check
    genetics_summary = {}
    try:
        tg = get_target_genetics(sym, top_k_coloc=5, top_k_mimic=0)
        gen = tg.get("genetics") or {}
        genetics_summary = {
            "scorecard_tier": gen.get("scorecard_tier"),
            "scorecard_score": gen.get("scorecard_score"),
            "consensus_risk_dir": gen.get("consensus_risk_dir"),
            "gnomad_loeuf": gen.get("gnomad_loeuf"),
            "has_human_kidney_pqtl": gen.get("has_human_kidney_pqtl"),
            "has_mendelian_renal_disease": gen.get("has_mendelian_renal_disease"),
        }
    except Exception:
        if not lo_sub.empty:
            r0 = lo_sub.iloc[0]
            genetics_summary = {
                "scorecard_tier": r0.get("tier_short"),
                "scorecard_score": float(r0["scorecard_score"]) if pd.notna(r0.get("scorecard_score")) else None,
                "gnomad_loeuf": float(r0["gnomad_loeuf"]) if pd.notna(r0.get("gnomad_loeuf")) else None,
                "has_human_kidney_pqtl": bool(r0.get("has_human_kidney_pqtl")),
            }

    loeuf_val = genetics_summary.get("gnomad_loeuf")
    essential_flag = bool(loeuf_val is not None and float(loeuf_val) < 0.35)

    # Determine overall docking gate
    passed_af = [p for p in af_pockets if str(p.get("quality_status", "")).lower() in ("pass", "passed", "high_confidence")]
    if passed_crystals:
        docking_gate = "PASS"
        gate_reason = (
            f"{len(passed_crystals)} validated crystal structure(s) passed re-docking gate (RMSD <= 2.5 A): "
            + ", ".join(f"{c['pdb_id']} ({c['rmsd_angstrom']} A)" for c in passed_crystals)
        )
    elif blocked_crystals and not passed_af:
        docking_gate = "BLOCKED"
        gate_reason = (
            f"All evaluated structures failed docking quality gate: "
            + "; ".join(f"{c['pdb_id']} -> {c['reason']}" for c in blocked_crystals)
        )
    elif passed_af:
        docking_gate = "PASS_ALPHAFOLD"
        gate_reason = f"No crystal structure benchmarked; {len(passed_af)} AlphaFold pocket(s) passed pLDDT/PAE quality gate."
    elif af_pockets:
        docking_gate = "BLOCKED_LOW_CONFIDENCE"
        gate_reason = f"AlphaFold pockets for {sym} failed confidence gating (low pLDDT or high cross-PAE)."
    else:
        docking_gate = "NOT_BENCHMARKED"
        gate_reason = f"{sym} is not in the pre-validated 16-crystal / 10-AF target gate set; requires explicit PDB/AlphaFold validation before docking."

    return {
        "target_symbol": sym,
        "docking_gate": docking_gate,
        "gate_reason": gate_reason,
        "crystal_structures": crystal_structures,
        "alphafold_pockets": af_pockets,
        "genetics_and_essentiality": genetics_summary,
        "essential_gene_caution": essential_flag,
        "benchmark_run_available": sym in BENCHMARK_TARGETS,
    }


def _lookup_precomputed_admet(compound_name: str | None, pert_id: str | None) -> dict[str, Any] | None:
    """Lookup precomputed 41-endpoint ADMET summaries from drug_activity_data CSVs."""
    names_to_try = {str(x).strip().lower() for x in (compound_name, pert_id) if x and str(x).strip()}
    if not names_to_try:
        return None

    # 1) Full 41-endpoint atlas (clinical leads & references across 4 targets)
    atlas_df = _load_csv("supp_s2_admet41_atlas.csv")
    if not atlas_df.empty:
        sub = atlas_df[atlas_df["compound_name"].astype(str).str.lower().isin(names_to_try)]
        if not sub.empty:
            cname = str(sub.iloc[0]["compound_name"])
            sub_one = sub[sub["compound_name"] == cname]
            eps = {}
            for r in sub_one.to_dict("records"):
                eps[str(r["endpoint_id"])] = {
                    "value": round(float(r["value"]), 4),
                    "name": r["endpoint_name"],
                    "category": r["category"],
                    "favorable_direction": r["favorable_direction"],
                    "drugbank_approved_percentile": round(float(r["drugbank_pct"]), 1) if pd.notna(r.get("drugbank_pct")) else None,
                    "status": "evaluated",
                }
            herg = eps.get("hERG", {}).get("value")
            dili = eps.get("DILI", {}).get("value")
            ames = eps.get("AMES", {}).get("value")
            clintox = eps.get("ClinTox", {}).get("value")
            cyp3a4 = eps.get("CYP3A4_Veith", {}).get("value")
            sol = eps.get("Solubility_AqSolDB", {}).get("value")
            bio = eps.get("Bioavailability_Ma", {}).get("value")
            verdict, flags, lights = _classify_admet_flags(herg, dili, ames, clintox, cyp3a4, sol, bio, 0)
            return {
                "compound_id": pert_id or cname,
                "compound_name": cname,
                "admet_status": "ok_precomputed_41",
                "evaluated_endpoint_count": len(eps),
                "summary_metrics": {
                    "hERG": herg, "DILI": dili, "AMES": ames, "ClinTox": clintox,
                    "CYP3A4": cyp3a4, "Solubility": sol, "Bioavailability": bio,
                },
                "traffic_lights": lights,
                "red_flags": flags,
                "admet_verdict": verdict,
                "endpoints": eps,
            }

    # 2) Multi-parameter matrix or upstream RTPS/CG-MetaFormer audit table
    for fname in ("main2_panel_c_multiparam_matrix.csv", "supp_s2_rtps_cgmeta_audit.csv"):
        df = _load_csv(fname)
        if df.empty:
            continue
        sub = df[
            df["compound_id"].astype(str).str.lower().isin(names_to_try)
            | df["compound_name"].astype(str).str.lower().isin(names_to_try)
        ]
        if not sub.empty:
            r = sub.iloc[0]
            herg = float(r["hERG"]) if pd.notna(r.get("hERG")) else None
            dili = float(r["DILI"]) if pd.notna(r.get("DILI")) else None
            ames = float(r["AMES"]) if pd.notna(r.get("AMES")) else None
            clintox = float(r["ClinTox"]) if pd.notna(r.get("ClinTox")) else None
            cyp3a4 = float(r["CYP3A4"]) if pd.notna(r.get("CYP3A4")) else None
            sol = float(r["Solubility"]) if pd.notna(r.get("Solubility")) else None
            bio = float(r["Bioavailability"]) if pd.notna(r.get("Bioavailability")) else None
            pains = int(r["pains_count"]) if pd.notna(r.get("pains_count")) else 0
            verdict, flags, lights = _classify_admet_flags(herg, dili, ames, clintox, cyp3a4, sol, bio, pains)
            return {
                "compound_id": str(r["compound_id"]),
                "compound_name": str(r["compound_name"]),
                "admet_status": "ok_precomputed_core",
                "evaluated_endpoint_count": 7,
                "summary_metrics": {
                    "hERG": herg, "DILI": dili, "AMES": ames, "ClinTox": clintox,
                    "CYP3A4": cyp3a4, "Solubility": sol, "Bioavailability": bio,
                    "QED": round(float(r["QED"]), 3) if pd.notna(r.get("QED")) else None,
                    "SA_Score": round(float(r["SA_Score"]), 3) if pd.notna(r.get("SA_Score")) else None,
                    "pains_count": pains,
                },
                "traffic_lights": lights,
                "red_flags": flags,
                "admet_verdict": verdict,
                "endpoints": {},
            }
    return None


def audit_admet_41(
    items: Sequence[str | dict[str, Any]],
    run_live_if_missing: bool = True,
) -> dict[str, Any]:
    """Audit compounds across 41 ADMET endpoints (precomputed -> SQLite cache -> live CPU ADMET-AI -> Lite fallback)."""
    store = get_store()
    resolved_rows: list[dict[str, Any]] = []

    for idx, raw_item in enumerate(items[:25]):
        if isinstance(raw_item, dict):
            tok = str(raw_item.get("compound_id") or raw_item.get("pert_id") or raw_item.get("name") or f"item_{idx+1}")
            smi_in = raw_item.get("smiles") or raw_item.get("canonical_smiles")
        else:
            tok = str(raw_item).strip()
            smi_in = tok if any(ch in tok for ch in ("=", "(", ")", "#")) and len(tok) >= 8 and not tok.upper().startswith("BRD-") else None

        comp = None if smi_in else store.get_compound_detail(tok)
        if comp is not None:
            cd = clean_record_dict(comp.to_dict())
            cid = cd["pert_id"]
            cname = cd.get("pert_iname") or cid
            smi = cd.get("canonical_smiles") or cd.get("input_smiles")
            tdiki_prob = cd.get("tdiki_prob")
            tdiki_tier = cd.get("tdiki_tier") or "NA"
            diril = cd.get("diril_label")
        else:
            cid = tok
            cname = tok
            smi = smi_in
            tdiki_prob = None
            tdiki_tier = "NA"
            diril = None

        resolved_rows.append({
            "compound_id": cid,
            "compound_name": cname,
            "smiles": smi,
            "tdiki_prob": round(float(tdiki_prob), 4) if tdiki_prob is not None else None,
            "tdiki_tier": tdiki_tier,
            "diril_label": diril,
        })

    # Check precomputed tables & SQLite cache first
    results: list[dict[str, Any] | None] = [None] * len(resolved_rows)
    to_compute: list[tuple[int, dict[str, Any]]] = []

    con = _admet_cache_conn()
    try:
        for i, rr in enumerate(resolved_rows):
            pre = _lookup_precomputed_admet(rr["compound_name"], rr["compound_id"])
            if pre is not None:
                pre["tdiki_prob"] = rr["tdiki_prob"]
                pre["tdiki_tier"] = rr["tdiki_tier"]
                pre["diril_label"] = rr["diril_label"]
                results[i] = pre
                continue
            smi = rr.get("smiles")
            if smi:
                cached = con.execute("SELECT payload_json FROM admet_41_cache WHERE smiles = ?", (smi,)).fetchone()
                if cached is not None:
                    rec = json.loads(cached[0])
                    rec["compound_id"] = rr["compound_id"]
                    rec["compound_name"] = rr["compound_name"]
                    rec["tdiki_prob"] = rr["tdiki_prob"]
                    rec["tdiki_tier"] = rr["tdiki_tier"]
                    rec["diril_label"] = rr["diril_label"]
                    rec["cached"] = True
                    results[i] = rec
                    continue
            to_compute.append((i, rr))
    finally:
        con.close()

    # Live ADMET-AI inference if missing and binary exists (Full mode)
    admet_bin = os.environ.get("NEPHRO_ADMET_PYTHON", DEFAULT_ADMET_PYTHON)
    if to_compute and run_live_if_missing and Path(admet_bin).exists():
        batch_in = [{"compound_id": rr["compound_id"], "smiles": rr["smiles"]} for _, rr in to_compute]
        live = score_admet_batch(batch_in, admet_python=admet_bin, workers=2, timeout=180)
        from datetime import datetime, timezone
        now_iso = datetime.now(timezone.utc).isoformat()
        con2 = _admet_cache_conn()
        try:
            for (orig_i, rr), lrec in zip(to_compute, live.get("records") or []):
                eps = lrec.get("endpoints") or {}
                ps = lrec.get("physchem_alerts") or {}
                herg = (eps.get("hERG") or {}).get("value")
                dili = (eps.get("DILI") or {}).get("value")
                ames = (eps.get("AMES") or {}).get("value")
                clintox = (eps.get("ClinTox") or {}).get("value")
                cyp3a4 = (eps.get("CYP3A4_Veith") or {}).get("value")
                sol = (eps.get("Solubility_AqSolDB") or {}).get("value")
                bio = (eps.get("Bioavailability_Ma") or {}).get("value")
                pains = ps.get("pains_count")
                verdict, flags, lights = _classify_admet_flags(herg, dili, ames, clintox, cyp3a4, sol, bio, pains)
                rec_out = {
                    "compound_id": rr["compound_id"],
                    "compound_name": rr["compound_name"],
                    "admet_status": lrec.get("admet_status"),
                    "evaluated_endpoint_count": lrec.get("evaluated_endpoint_count", 0),
                    "summary_metrics": {
                        "hERG": herg, "DILI": dili, "AMES": ames, "ClinTox": clintox,
                        "CYP3A4": cyp3a4, "Solubility": sol, "Bioavailability": bio,
                        "QED": ps.get("qed"), "SA_Score": ps.get("sa_score"), "pains_count": pains,
                    },
                    "traffic_lights": lights,
                    "red_flags": flags,
                    "admet_verdict": verdict,
                    "physchem_alerts": ps,
                    "endpoints": eps,
                    "tdiki_prob": rr["tdiki_prob"],
                    "tdiki_tier": rr["tdiki_tier"],
                    "diril_label": rr["diril_label"],
                }
                results[orig_i] = rec_out
                if rr.get("smiles") and lrec.get("admet_status") in ("ok", "partial"):
                    con2.execute(
                        "INSERT OR REPLACE INTO admet_41_cache (smiles, payload_json, updated_at) VALUES (?,?,?)",
                        (rr["smiles"], json.dumps(rec_out), now_iso),
                    )
            con2.commit()
        finally:
            con2.close()

    # Lite / missing-binary fallback: always provide RDKit physchem/PAINS without fabricating ADMET
    for i, rr in enumerate(resolved_rows):
        if results[i] is not None:
            continue
        ps = compute_physchem_and_alerts(rr.get("smiles"))
        pains = ps.get("pains_count") if ps.get("status") == "ok" else None
        verdict, flags, lights = _classify_admet_flags(None, None, None, None, None, None, None, pains)
        results[i] = {
            "compound_id": rr["compound_id"],
            "compound_name": rr["compound_name"],
            "admet_status": "lite_physchem_only" if ps.get("status") == "ok" else "unavailable",
            "evaluated_endpoint_count": 0,
            "summary_metrics": {
                "QED": ps.get("qed"),
                "SA_Score": ps.get("sa_score"),
                "pains_count": pains,
            },
            "traffic_lights": lights,
            "red_flags": flags,
            "admet_verdict": verdict,
            "physchem_alerts": ps,
            "tdiki_prob": rr["tdiki_prob"],
            "tdiki_tier": rr["tdiki_tier"],
            "diril_label": rr["diril_label"],
            "note": "41-endpoint ADMET-AI subprocess unavailable in 1-core Lite mode for uncached compounds; RDKit physchem/PAINS evaluated.",
        }

    final_records = [r for r in results if r is not None]
    traps = [r["compound_name"] for r in final_records if r.get("admet_verdict") == "Trap_Flagged"]
    clean = [r["compound_name"] for r in final_records if r.get("admet_verdict") == "Clean"]
    return {
        "n_audited": len(final_records),
        "n_traps_flagged": len(traps),
        "flagged_traps": traps,
        "clean_candidates": clean,
        "records": final_records,
    }


def query_target_screening_results(target_or_run_id: str, top_k: int = 15) -> dict[str, Any]:
    """Unified query for 4 Manuscript target benchmarks (TGFBR1/NR3C2/PPARA/JAK2) or live var/runs/*."""
    tok = str(target_or_run_id or "").strip()
    if not tok:
        raise ValueError("Provide target symbol (TGFBR1, NR3C2, PPARA, JAK2) or screening run_id.")

    sym_candidate = tok.upper().replace("SCREEN_", "")
    if sym_candidate in BENCHMARK_TARGETS:
        meta = BENCHMARK_TARGETS[sym_candidate]
        summary_df = _load_csv("supp_s2_multitarget_summary.csv")
        funnel_df = _load_csv("main2_panel_a_funnel.csv")
        space_df = _load_csv("main2_panel_b_decision_space.csv")
        contacts_df = _load_csv("main2_panel_d_pocket_contacts.csv")
        mebetter_df = _load_csv("main2_panel_e_mebetter_deltas.csv")

        srow = summary_df[summary_df["target"] == sym_candidate].iloc[0].to_dict()
        funnel = _clean_records(funnel_df[funnel_df["target"] == sym_candidate])
        ds = space_df[space_df["target"] == sym_candidate].copy()
        leads = _clean_records(ds[~ds["is_reference"]].sort_values("rank").head(top_k))
        refs = _clean_records(ds[ds["is_reference"]])
        contacts = _clean_records(contacts_df[contacts_df["target"] == sym_candidate])
        mb = _clean_records(mebetter_df[mebetter_df["target"] == sym_candidate])

        return {
            "source": "manuscript_benchmark_validated",
            "run_id": f"screen_{sym_candidate}",
            "overall_status": "completed",
            "target_context": {
                "symbol": sym_candidate,
                "pdb_id": meta["pdb_id"],
                "cohort": meta["cohort"],
                "disease_therapeutic_direction": meta["direction"],
                "redock_rmsd": round(float(srow["redock_rmsd"]), 3),
                "reference_drug": meta["ref"],
            },
            "accounting": {
                "n_screened": int(srow["n_screened"]),
                "n_tier1": int(srow["n_tier1"]),
                "n_tier2": int(srow["n_tier2"]),
                "n_tier3": int(srow["n_tier3"]),
                "n_tier4_disqualified": int(srow["n_tier4_disqualified"]),
                "n_references": int(srow["n_references"]),
            },
            "funnel": funnel,
            "hits": leads,
            "reference_benchmarks": refs,
            "pocket_contacts": contacts[:20],
            "me_better_summary": mb,
        }

    # Fallback to custom user run in var/runs/<run_id>
    rdir = get_run_dir(tok)
    rpath = rdir / "results.json"
    if not rpath.exists():
        mpath = rdir / "manifest.json"
        if mpath.exists():
            m = json.loads(mpath.read_text(encoding="utf-8"))
            return {
                "source": "custom_screening_run",
                "run_id": tok,
                "overall_status": m.get("overall_status"),
                "results_ready": False,
                "hits": [],
                "reference_benchmarks": [],
            }
        raise FileNotFoundError(f"Screening run {tok} not found")
    data = json.loads(rpath.read_text(encoding="utf-8"))
    comp = data.get("comparison") or {}
    return {
        "source": "custom_screening_run",
        "run_id": tok,
        "overall_status": data.get("overall_status"),
        "target_context": data.get("target_context") or {},
        "accounting": data.get("accounting") or {},
        "structure_summary": {k: v for k, v in (data.get("structure") or {}).items() if k != "pockets"},
        "hits": (comp.get("hits") or [])[:top_k],
        "reference_benchmarks": comp.get("reference_benchmarks") or [],
    }


def compare_me_better_vs_clinical_ref(
    target_symbol: str,
    candidate: str | None = None,
    reference: str | None = None,
) -> dict[str, Any]:
    """Compare candidate against target's clinical reference drug using exact same-protocol deltas."""
    sym = str(target_symbol or "").strip().upper()
    mb_df = _load_csv("main2_panel_e_mebetter_deltas.csv")
    mp_df = _load_csv("main2_panel_c_multiparam_matrix.csv")

    if sym in BENCHMARK_TARGETS and not mb_df.empty:
        sub_mb = mb_df[mb_df["target"] == sym]
        if candidate:
            cand_m = sub_mb[sub_mb["lead_name"].str.lower() == candidate.strip().lower()]
            if not cand_m.empty:
                sub_mb = cand_m
        if not sub_mb.empty and (not candidate or sub_mb.iloc[0]["lead_name"].lower() == candidate.strip().lower()):
            r = sub_mb.iloc[0].to_dict()
            return {
                "source": "validated_benchmark_head_to_head",
                "target": sym,
                "pdb_id": r["pdb_id"],
                "lead_name": r["lead_name"],
                "lead_id": r["lead_id"],
                "ref_name": r["ref_name"],
                "ref_id": r["ref_id"],
                "ecfp4_tanimoto": round(float(r["ecfp4_tanimoto"]), 4),
                "verdict": r["verdict"],
                "lead_vina_kcal_mol": round(float(r["lead_vina"]), 3),
                "ref_vina_kcal_mol": round(float(r["ref_vina"]), 3),
                "lead_le": round(float(r["lead_le"]), 4),
                "ref_le": round(float(r["ref_le"]), 4),
                "delta_le": round(float(r["delta_le"]), 4),
                "lead_tdiki": round(float(r["lead_tdiki"]), 4),
                "ref_tdiki": round(float(r["ref_tdiki"]), 4),
                "delta_tdiki_reduction": round(float(r["delta_tdiki_reduction"]), 4),
                "delta_herg_reduction": round(float(r["delta_herg_reduction"]), 4),
                "delta_dili_reduction": round(float(r["delta_dili_reduction"]), 4),
                "delta_cyp3a4_reduction": round(float(r["delta_cyp3a4_reduction"]), 4),
                "delta_solubility_gain": round(float(r["delta_solubility_gain"]), 4),
                "lead_qed": round(float(r["lead_qed"]), 3),
                "ref_qed": round(float(r["ref_qed"]), 3),
                "lead_rtps": None if pd.isna(r.get("lead_rtps")) else round(float(r["lead_rtps"]), 2),
            }

    # Dynamic same-protocol comparison from multiparam matrix + live ADMET audit
    if not mp_df.empty and sym:
        t_sub = mp_df[mp_df["target"] == sym]
        if not t_sub.empty:
            cand_row = None
            ref_row = None
            if candidate:
                m = t_sub[t_sub["compound_name"].str.lower() == candidate.strip().lower()]
                if not m.empty:
                    cand_row = m.iloc[0]
            if reference:
                m = t_sub[t_sub["compound_name"].str.lower() == reference.strip().lower()]
                if not m.empty:
                    ref_row = m.iloc[0]
            else:
                m = t_sub[t_sub["role"] == "Clinical Reference"]
                if not m.empty:
                    ref_row = m.iloc[0]
            if cand_row is not None and ref_row is not None:
                return {
                    "source": "multiparam_matrix_head_to_head",
                    "target": sym,
                    "lead_name": cand_row["compound_name"],
                    "lead_id": cand_row["compound_id"],
                    "ref_name": ref_row["compound_name"],
                    "ref_id": ref_row["compound_id"],
                    "ecfp4_tanimoto": round(float(cand_row["ecfp4_tanimoto"]), 4),
                    "verdict": cand_row["me_better_verdict"],
                    "lead_vina_kcal_mol": round(-float(cand_row["neg_vina"]), 2),
                    "ref_vina_kcal_mol": round(-float(ref_row["neg_vina"]), 2),
                    "lead_le": round(float(cand_row["ligand_efficiency"]), 4),
                    "ref_le": round(float(ref_row["ligand_efficiency"]), 4),
                    "delta_le": round(float(cand_row["ligand_efficiency"] - ref_row["ligand_efficiency"]), 4),
                    "lead_tdiki": round(float(cand_row["tdiki_struct"]), 4),
                    "ref_tdiki": round(float(ref_row["tdiki_struct"]), 4),
                    "delta_tdiki_reduction": round(float(ref_row["tdiki_struct"] - cand_row["tdiki_struct"]), 4),
                    "delta_herg_reduction": round(float(ref_row["hERG"] - cand_row["hERG"]), 4),
                    "delta_dili_reduction": round(float(ref_row["DILI"] - cand_row["DILI"]), 4),
                    "delta_cyp3a4_reduction": round(float(ref_row["CYP3A4"] - cand_row["CYP3A4"]), 4),
                    "delta_solubility_gain": round(float(cand_row["Solubility"] - ref_row["Solubility"]), 4),
                    "lead_qed": round(float(cand_row["QED"]), 3),
                    "ref_qed": round(float(ref_row["QED"]), 3),
                }

    # General fallback via ADMET audit for arbitrary pair
    if candidate and reference:
        aud = audit_admet_41([candidate, reference])
        recs = aud.get("records") or []
        if len(recs) == 2:
            c_rec, r_rec = recs[0], recs[1]
            cm, rm = c_rec.get("summary_metrics") or {}, r_rec.get("summary_metrics") or {}
            def _diff(a, b):
                return None if a is None or b is None else round(float(a) - float(b), 4)
            return {
                "source": "admet_tdiki_head_to_head",
                "target": sym or "GENERAL",
                "lead_name": c_rec["compound_name"],
                "lead_id": c_rec["compound_id"],
                "ref_name": r_rec["compound_name"],
                "ref_id": r_rec["compound_id"],
                "lead_tdiki": c_rec.get("tdiki_prob"),
                "ref_tdiki": r_rec.get("tdiki_prob"),
                "delta_tdiki_reduction": _diff(r_rec.get("tdiki_prob"), c_rec.get("tdiki_prob")),
                "delta_herg_reduction": _diff(rm.get("hERG"), cm.get("hERG")),
                "delta_dili_reduction": _diff(rm.get("DILI"), cm.get("DILI")),
                "delta_cyp3a4_reduction": _diff(rm.get("CYP3A4"), cm.get("CYP3A4")),
                "delta_solubility_gain": _diff(cm.get("Solubility"), rm.get("Solubility")),
                "lead_admet_verdict": c_rec.get("admet_verdict"),
                "ref_admet_verdict": r_rec.get("admet_verdict"),
            }

    raise LookupError(f"Could not resolve head-to-head comparison for target={sym}, candidate={candidate}, reference={reference}")


def _clean_records(df: pd.DataFrame) -> list[dict[str, Any]]:
    import math
    if df.empty:
        return []
    rows = df.to_dict("records")
    out: list[dict[str, Any]] = []
    for r in rows:
        out.append({
            k: (None if (v is None or (isinstance(v, float) and not math.isfinite(v)) or pd.isna(v)) else v)
            for k, v in r.items()
        })
    return out


def get_drug_activity_overview() -> dict[str, Any]:
    """Serve precomputed Manuscript target-guided screening & 41-ADMET overview for /target-screening."""
    stereo_df = _load_csv("main1_panel_a_stereo_divergence.csv")
    if not stereo_df.empty and "is_named_clinical_pair" in stereo_df.columns:
        stereo_named = stereo_df[stereo_df["is_named_clinical_pair"] == True]  # noqa: E712
    else:
        stereo_named = pd.DataFrame()
    return {
        "multitarget_summary": _clean_records(_load_csv("supp_s2_multitarget_summary.csv")),
        "redock_benchmark": _clean_records(_load_csv("main1_panel_c_redock_benchmark.csv")),
        "af_pockets": _clean_records(_load_csv("main1_panel_c_af_pockets.csv")),
        "stereo_divergence_named": _clean_records(stereo_named),
        "funnel": _clean_records(_load_csv("main2_panel_a_funnel.csv")),
        "callouts": _clean_records(_load_csv("main2_panel_b_callouts.csv")),
        "multiparam_matrix": _clean_records(_load_csv("main2_panel_c_multiparam_matrix.csv")),
        "pocket_contacts": _clean_records(_load_csv("main2_panel_d_pocket_contacts.csv")),
        "mebetter_deltas": _clean_records(_load_csv("main2_panel_e_mebetter_deltas.csv")),
        "upstream_rtps_audit": _clean_records(_load_csv("supp_s2_rtps_cgmeta_audit.csv")),
    }
