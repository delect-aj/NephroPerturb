"""Extended tool schemas and deterministic dispatchers for CG-MetaFormer, T-DIKI v3 SMILES,
41-ADMET auditing, 27-char stereochemistry/direction gates, pocket QC, and Me-Better comparisons.
"""
from __future__ import annotations

from urllib.parse import quote
from typing import Any

from .agent_runner import _first_moa, _fmt_diril, _fmt_num, _resolve_compound_token
from .engine.drug_activity import (
    audit_admet_41,
    check_stereo_and_direction,
    compare_me_better_vs_clinical_ref,
    inspect_target_structure_and_pockets,
    query_target_screening_results,
)
from .engine.glycolipid import get_glycolipid_engine
from .engine.tdiki import score_smiles_tdiki
from .policy_gates import register_artifact, resolve_artifact_ref
from .verifier import EvidencePool

EXT_TOOL_SCHEMAS: dict[str, dict] = {
    "score_smiles_tdiki": {
        "type": "function",
        "function": {
            "name": "score_smiles_tdiki",
            "description": "Run frozen T-DIKI v3 nephrotoxicity prediction on arbitrary external SMILES (2D alerts, 3D pH 7.4->6.0 ionization, 6 renal transporters, applicability domain).",
            "parameters": {
                "type": "object",
                "properties": {
                    "smiles": {"type": "array", "items": {"type": "string"}, "description": "List of SMILES strings (1-10)."},
                    "compound_ids": {"type": "array", "items": {"type": "string"}},
                },
                "required": ["smiles"],
            },
        },
    },
    "predict_metabolic_risk_rna": {
        "type": "function",
        "function": {
            "name": "predict_metabolic_risk_rna",
            "description": "Predict early metabolic kidney risk (CG-MetaFormer Track-T) from RNA expression or Up/Down DEG lists; returns calibrated probability, tau, 5 module Z-scores (M1-M5), metabolites, and driving genes.",
            "parameters": {
                "type": "object",
                "properties": {
                    "up_genes": {"type": "array", "items": {"type": "string"}},
                    "down_genes": {"type": "array", "items": {"type": "string"}},
                    "sample_source": {"type": "string", "enum": ["kidney_biopsy", "urine_sediment", "blood_pbmc", "in_vitro"], "default": "kidney_biopsy"},
                    "input_format": {"type": "string", "enum": ["deg", "sample_rank", "cohort_z"], "default": "deg"},
                    "age": {"type": "number"},
                    "sex": {"type": "string"},
                    "bmi": {"type": "number"},
                },
            },
        },
    },
    "predict_metabolic_risk_dna": {
        "type": "function",
        "function": {
            "name": "predict_metabolic_risk_dna",
            "description": "Predict inherited metabolic kidney risk (CG-MetaFormer Track-G) from germline DNA variants (or built-in 1000G HG00403 sample) with optional Age/Sex/BMI calibration while preserving pure DNA baseline invariance.",
            "parameters": {
                "type": "object",
                "properties": {
                    "sample_id": {"type": "string", "default": "HG00403"},
                    "ancestry": {"type": "string", "enum": ["ALL", "AFR", "AMR", "EAS", "EUR", "SAS"], "default": "EAS"},
                    "age": {"type": "number"},
                    "sex": {"type": "string"},
                    "bmi": {"type": "number"},
                },
            },
        },
    },
    "screen_dual_benefit_rescue": {
        "type": "function",
        "function": {
            "name": "screen_dual_benefit_rescue",
            "description": "Co-screen 6,163 renal-active drugs uniting RTPS disease reversal, CG-MetaFormer metabolic risk reduction, and T-DIKI kidney safety; optionally focus on a specific pathway (M1..M5, e.g. M2 for tubular FAO).",
            "parameters": {
                "type": "object",
                "properties": {
                    "stage": {"type": "string", "description": "Optional stage hint: Early DN, Overt DKD, or Liver MASLD-CKM."},
                    "focus_module": {"type": "string", "description": "Optional module: M1, M2 (tubular FAO), M3, M4, or M5 (lipotoxicity/fibrosis)."},
                    "min_rtps": {"type": "number", "default": 20.0},
                    "min_risk_reduction": {"type": "number", "default": 0.15},
                    "max_tdiki_tier": {"type": "string", "enum": ["Low", "Moderate"], "default": "Moderate"},
                    "approved_only": {"type": "boolean", "default": False},
                    "top_k": {"type": "integer", "default": 15},
                },
            },
        },
    },
    "profile_compound_metabolic_rescue": {
        "type": "function",
        "function": {
            "name": "profile_compound_metabolic_rescue",
            "description": "Fetch CG-MetaFormer 5-module metabolic rescue shifts and top metabolite changes for named compounds or an artifact_ref handle.",
            "parameters": {
                "type": "object",
                "properties": {
                    "compounds": {"type": "array", "items": {"type": "string"}},
                    "artifact_ref": {"type": "string", "description": "Optional handle like '$rtps_1:top5' or '$dual_2:clean'."},
                },
            },
        },
    },
    "check_stereo_and_direction": {
        "type": "function",
        "function": {
            "name": "check_stereo_and_direction",
            "description": "Verify 27-char stereochemical InChIKey drug-target matching and bidirectional LOF/GOF functional direction concordance (inhibitor vs activator).",
            "parameters": {
                "type": "object",
                "properties": {
                    "target_symbol": {"type": "string"},
                    "compounds": {"type": "array", "items": {"type": "string"}},
                    "smiles": {"type": "array", "items": {"type": "string"}},
                    "artifact_ref": {"type": "string"},
                },
                "required": ["target_symbol"],
            },
        },
    },
    "inspect_target_structure_and_pockets": {
        "type": "function",
        "function": {
            "name": "inspect_target_structure_and_pockets",
            "description": "Check experimental crystal re-docking RMSD/metal-cofactor gates, AlphaFold pLDDT/PAE pocket quality, and gnomAD LOEUF essentiality before docking.",
            "parameters": {
                "type": "object",
                "properties": {
                    "target_symbol": {"type": "string"},
                },
                "required": ["target_symbol"],
            },
        },
    },
    "audit_admet_41": {
        "type": "function",
        "function": {
            "name": "audit_admet_41",
            "description": "Audit compounds across 41 ADMET endpoints (hERG, DILI, AMES, ClinTox, CYP3A4, Solubility, Bioavailability, PAINS) to quarantine systemic toxicity traps.",
            "parameters": {
                "type": "object",
                "properties": {
                    "compounds": {"type": "array", "items": {"type": "string"}},
                    "smiles": {"type": "array", "items": {"type": "string"}},
                    "artifact_ref": {"type": "string", "description": "Optional handle like '$dual_1:top8' or '$rtps_1:top6'."},
                },
            },
        },
    },
    "query_target_screening_results": {
        "type": "function",
        "function": {
            "name": "query_target_screening_results",
            "description": "Load validated target-guided screening results (TGFBR1, NR3C2, PPARA, JAK2) or custom run_id, including funnel retention, binding efficiency, pocket contacts, and Me-Better verdicts.",
            "parameters": {
                "type": "object",
                "properties": {
                    "target_or_run_id": {"type": "string", "description": "Target symbol (TGFBR1, NR3C2, PPARA, JAK2) or custom run_id."},
                    "top_k": {"type": "integer", "default": 12},
                },
                "required": ["target_or_run_id"],
            },
        },
    },
    "compare_me_better_vs_clinical_ref": {
        "type": "function",
        "function": {
            "name": "compare_me_better_vs_clinical_ref",
            "description": "Compare a lead candidate head-to-head against a target's clinical reference drug on Vina affinity, ligand efficiency, T-DIKI v3, hERG, DILI, CYP3A4, solubility, and ECFP4 similarity.",
            "parameters": {
                "type": "object",
                "properties": {
                    "target_symbol": {"type": "string"},
                    "candidate": {"type": "string"},
                    "reference": {"type": "string"},
                },
                "required": ["target_symbol"],
            },
        },
    },
}


def dispatch_extended_tool(
    name: str,
    args: dict[str, Any],
    tools: dict[str, Any],
    session_state: dict[str, Any],
    pool: EvidencePool,
    attachments: dict[str, Any] | None = None,
) -> tuple[dict, dict, str] | None:
    """Handle all extended multi-engine tools; returns None if tool name is not handled here."""
    att = attachments or {}

    if name == "score_smiles_tdiki":
        smis = [str(s).strip() for s in (args.get("smiles") or []) if str(s).strip()]
        if not smis and att.get("smiles"):
            smis = [str(att["smiles"]).strip()]
        if not smis:
            raise ValueError("Provide at least one SMILES string.")
        cids = args.get("compound_ids")
        res = score_smiles_tdiki(smis, compound_ids=cids)
        pool.ingest(res)
        recs = res.get("results") or []
        first = recs[0] if recs else {}
        pred = first.get("renal_injury_prediction") or {}
        handle = register_artifact(
            session_state,
            "tdiki",
            [
                {
                    "pert_id": r.get("matched_library_pert_id") or r.get("compound_id"),
                    "pert_iname": r.get("matched_library_name") or r.get("compound_id"),
                    "smiles": r.get("smiles"),
                    "tdiki_prob": (r.get("renal_injury_prediction") or {}).get("tdiki_struct"),
                    "tdiki_tier": (r.get("renal_injury_prediction") or {}).get("tdiki_tier"),
                }
                for r in recs
            ],
            summary=f"T-DIKI v3 SMILES score ({len(recs)})",
        )
        table = {
            "columns": [
                {"key": "compound", "label": "Input / Match"},
                {"key": "tdiki", "label": "T-DIKI v3 Tier"},
                {"key": "prob", "label": "Prob"},
                {"key": "tdiki_3d", "label": "3D Score"},
                {"key": "tdiki_tr", "label": "Transporter"},
                {"key": "in_dom", "label": "In-Domain"},
            ],
            "rows": [
                {
                    "compound": r.get("matched_library_name") or r.get("compound_id"),
                    "pert_id": r.get("matched_library_pert_id"),
                    "tdiki": (r.get("renal_injury_prediction") or {}).get("tdiki_tier") or "Unknown",
                    "prob": _fmt_num((r.get("renal_injury_prediction") or {}).get("tdiki_struct"), 3),
                    "tdiki_3d": _fmt_num((r.get("renal_injury_prediction") or {}).get("tdiki_3d"), 3),
                    "tdiki_tr": _fmt_num((r.get("renal_injury_prediction") or {}).get("tdiki_transporter"), 3),
                    "in_dom": "Yes" if (r.get("applicability_domain") or {}).get("in_domain") else "No",
                }
                for r in recs
            ],
        }
        digest = {"artifact_handle": handle, **res}
        ui = {
            "table": table,
            "tdiki_detail": first,
            "facts": [
                {"label": "Model", "value": "T-DIKI v3 (Frozen Read-Only)"},
                {"label": "Predicted Risk", "value": f"{pred.get('tdiki_tier', 'Unknown')} (p={_fmt_num(pred.get('tdiki_struct'), 3)})"},
                {"label": "PT Accum Clue", "value": _fmt_num((first.get("transporter_activity_clues") or {}).get("pt_accum_risk_clue"), 3)},
                {"label": "In Domain", "value": str((first.get("applicability_domain") or {}).get("in_domain"))},
            ],
        }
        return digest, ui, f"T-DIKI v3 SMILES -> {pred.get('tdiki_tier', 'Unknown')} (p={_fmt_num(pred.get('tdiki_struct'), 3)})"

    if name == "predict_metabolic_risk_rna":
        gl = get_glycolipid_engine()
        expr_map = att.get("expression_map")
        up = args.get("up_genes") or att.get("up_genes") or []
        dn = args.get("down_genes") or att.get("down_genes") or []
        src = str(args.get("sample_source") or att.get("sample_source") or "kidney_biopsy")
        fmt = str(args.get("input_format") or att.get("input_format") or ("sample_rank" if expr_map else "deg"))
        demo = {}
        for k in ("age", "sex", "bmi"):
            v = args.get(k) if args.get(k) is not None else att.get(k)
            if v is not None:
                demo[k] = v
        res = gl.predict_rna(
            up_genes=up,
            down_genes=dn,
            expression_map=expr_map,
            input_format=fmt,  # type: ignore[arg-type]
            sample_source=src,  # type: ignore[arg-type]
            demographics=demo or None,
        )
        pool.ingest(res)
        sc = res["scores"]
        session_state["active_metabolic_profile"] = {
            "track": res["track_used"],
            "risk_tier": sc["risk_tier"],
            "prob": sc["calibrated_warning_prob"],
            "tau": sc["gl_risk_tau"],
            "modules_z": res["functional_modules_z"],
        }
        facts = [
            {"label": "Track", "value": res["track_used"]},
            {"label": "Metabolic Risk Tier", "value": sc["risk_tier"]},
            {"label": "Warning Prob / Tau", "value": f"{sc['calibrated_warning_prob']} (tau={sc['gl_risk_tau']})"},
            {"label": "Matched Anchors", "value": f"{res.get('n_anchor_genes_matched', 0)} / 1600 ({res['confidence_gate']['status']})"},
        ]
        ui = {
            "facts": facts,
            "metabolic_profile": res,
            "links": [{"label": "Open CG-MetaFormer Lab", "href": "/metabolic-risk/"}],
        }
        return res, ui, f"CG-MetaFormer Track-T -> {sc['risk_tier']} (p={sc['calibrated_warning_prob']}, tau={sc['gl_risk_tau']})"

    if name == "predict_metabolic_risk_dna":
        gl = get_glycolipid_engine()
        vtext = att.get("variants_text")
        sid = str(args.get("sample_id") or att.get("sample_id") or "HG00403")
        anc = str(args.get("ancestry") or att.get("ancestry") or "EAS")
        demo = {}
        for k in ("age", "sex", "bmi"):
            v = args.get(k) if args.get(k) is not None else att.get(k)
            if v is not None:
                demo[k] = v
        res = gl.predict_dna(
            variants_text=vtext,
            sample_id=sid,
            ancestry=anc,  # type: ignore[arg-type]
            demographics=demo or None,
        )
        pool.ingest(res)
        sc = res["scores"]
        session_state["active_metabolic_profile"] = {
            "track": res["track_used"],
            "risk_tier": sc["risk_tier"],
            "prob": sc["calibrated_warning_prob"],
            "pure_prob": sc["pure_genetic_or_tx_prob"],
            "tau": sc["gl_risk_tau"],
            "modules_z": res["functional_modules_z"],
        }
        facts = [
            {"label": "Sample / Ancestry", "value": f"{res.get('sample_id')} ({anc})"},
            {"label": "Matched SNPs / Genes", "value": f"{res.get('n_variants_matched')} SNPs / {res.get('n_anchor_genes_with_dna')} genes"},
            {"label": "Pure DNA Prob / Tau", "value": f"{sc['pure_genetic_or_tx_prob']} (tau={sc['gl_risk_tau']})"},
            {"label": "Calibrated Warning Prob", "value": f"{sc['calibrated_warning_prob']} ({sc['risk_tier']})"},
        ]
        ui = {
            "facts": facts,
            "metabolic_profile": res,
            "links": [{"label": "Open CG-MetaFormer Lab", "href": "/metabolic-risk/"}],
        }
        return res, ui, f"CG-MetaFormer Track-G -> pure={sc['pure_genetic_or_tx_prob']}, calibrated={sc['calibrated_warning_prob']} ({sc['risk_tier']})"

    if name == "screen_dual_benefit_rescue":
        gl = get_glycolipid_engine()
        res = gl.screen_dual_benefit_rescue(
            stage=args.get("stage"),
            focus_module=args.get("focus_module"),
            min_rtps=float(args.get("min_rtps", 20.0)),
            min_risk_reduction=float(args.get("min_risk_reduction", 0.15)),
            max_tdiki_tier=str(args.get("max_tdiki_tier") or "Moderate"),
            approved_only=bool(args.get("approved_only", False)),
            top_k=int(args.get("top_k", 15)),
        )
        rows = res.get("results") or []
        pool.ingest(res)
        handle = register_artifact(session_state, "dual", rows, summary="Dual-benefit RTPS + CG-MetaFormer screen")
        session_state["candidates"] = [
            {
                "rank": r["rank"],
                "pert_id": r["pert_id"],
                "pert_iname": r["pert_iname"],
                "clinical_phase": r["clinical_phase"],
                "rtps": r["rtps"],
                "tdiki_tier": r["tdiki_tier"],
                "tdiki_prob": r["tdiki_prob"],
                "diril_label": r["diril_label"],
                "moa": _first_moa(r.get("moa")),
            }
            for r in rows[:15]
        ]
        table = {
            "columns": [
                {"key": "rank", "label": "#"},
                {"key": "compound", "label": "Dual-Benefit Candidate"},
                {"key": "rtps", "label": "RTPS"},
                {"key": "risk_red", "label": "Risk Red."},
                {"key": "d_m2", "label": "dM2 (FAO)"},
                {"key": "d_m5", "label": "dM5 (Fibrosis)"},
                {"key": "tdiki", "label": "T-DIKI"},
                {"key": "phase", "label": "Phase"},
            ],
            "rows": [
                {
                    "rank": r["rank"],
                    "pert_id": r["pert_id"],
                    "compound": r["pert_iname"],
                    "rtps": _fmt_num(r["rtps"], 1),
                    "risk_red": _fmt_num(r["risk_reduction"], 3),
                    "d_m2": _fmt_num(r["d_M2"], 3),
                    "d_m5": _fmt_num(r["d_M5"], 3),
                    "tdiki": r["tdiki_tier"],
                    "phase": r["clinical_phase"],
                }
                for r in rows
            ],
        }
        facts = [
            {"label": "Renal-Active Pool", "value": str(res["total_renal_active_pool"])},
            {"label": "Passing Dual Gate", "value": str(res["n_passing_dual_gate"])},
            {"label": "Focus Pathway", "value": str(args.get("focus_module") or "All (M1-M5)")},
            {"label": "Max T-DIKI Tier", "value": str(args.get("max_tdiki_tier") or "Moderate")},
        ]
        digest = {"artifact_handle": handle, **res}
        ui = {
            "table": table,
            "facts": facts,
            "raw_rows": rows,
            "links": [{"label": "Open CG-MetaFormer Lab", "href": "/metabolic-risk/"}],
        }
        return digest, ui, f"Dual-benefit rescue -> {len(rows)} leads (from {res['n_passing_dual_gate']} passing dual gate)"

    if name == "profile_compound_metabolic_rescue":
        gl = get_glycolipid_engine()
        tokens = [str(x).strip() for x in (args.get("compounds") or []) if str(x).strip()]
        if args.get("artifact_ref"):
            ref_items = resolve_artifact_ref(str(args["artifact_ref"]), session_state)
            tokens.extend([str(x.get("pert_id") or x.get("pert_iname")) for x in ref_items if x.get("pert_id") or x.get("pert_iname")])
        tokens = list(dict.fromkeys(tokens))[:12]
        res = gl.profile_compounds_metabolic_rescue(tokens)
        pool.ingest(res)
        return res, {"metabolic_rescue_compounds": res.get("compounds") or []}, f"Profiled metabolic rescue for {len(res.get('compounds') or [])} compounds"

    if name == "check_stereo_and_direction":
        sym = str(args.get("target_symbol") or "").strip().upper()
        compounds = [str(x).strip() for x in (args.get("compounds") or []) if str(x).strip()]
        if args.get("artifact_ref"):
            ref_items = resolve_artifact_ref(str(args["artifact_ref"]), session_state)
            compounds.extend([str(x.get("pert_id") or x.get("pert_iname")) for x in ref_items[:6]])
        smis = [str(s).strip() for s in (args.get("smiles") or []) if str(s).strip()]
        res = check_stereo_and_direction(sym, compound_tokens=compounds or None, smiles_list=smis or None)
        pool.ingest(res)
        ui = {
            "target_gate": {"stereo_direction": res},
            "links": [{"label": f"Open {sym} Target Page", "href": f"/target/?symbol={quote(sym, safe='')}"}],
        }
        return res, ui, f"Stereo & direction check for {sym}: dir={res['disease_therapeutic_direction']}, {len(res['compound_checks'])} compounds audited"

    if name == "inspect_target_structure_and_pockets":
        sym = str(args.get("target_symbol") or "").strip().upper()
        res = inspect_target_structure_and_pockets(sym)
        pool.ingest(res)
        facts = [
            {"label": "Target", "value": sym},
            {"label": "Docking Quality Gate", "value": res["docking_gate"]},
            {"label": "gnomAD LOEUF", "value": _fmt_num((res.get("genetics_and_essentiality") or {}).get("gnomad_loeuf"), 3)},
            {"label": "Benchmark Run", "value": "Validated" if res["benchmark_run_available"] else "Not in 4-target suite"},
        ]
        ui = {
            "facts": facts,
            "target_gate": {"pocket_qc": res},
            "links": [{"label": "Target Screening Lab", "href": "/target-screening/"}],
        }
        return res, ui, f"{sym} pocket gate = {res['docking_gate']}"

    if name == "audit_admet_41":
        items: list[Any] = []
        if args.get("artifact_ref"):
            ref_items = resolve_artifact_ref(str(args["artifact_ref"]), session_state)
            items.extend(ref_items)
        for c in args.get("compounds") or []:
            if str(c).strip():
                items.append(str(c).strip())
        for s in args.get("smiles") or []:
            if str(s).strip():
                items.append({"compound_id": str(s)[:20], "smiles": str(s).strip()})
        if not items and att.get("smiles"):
            items.append({"compound_id": "Query_SMILES", "smiles": str(att["smiles"]).strip()})
        if not items:
            items = resolve_artifact_ref("fallback", session_state)
        if not items:
            raise ValueError("Provide compounds, smiles, or artifact_ref for 41-ADMET audit.")
        res = audit_admet_41(items)
        pool.ingest(res)
        recs = res.get("records") or []
        handle = register_artifact(
            session_state,
            "admet",
            [
                {
                    "pert_id": r.get("compound_id"),
                    "pert_iname": r.get("compound_name"),
                    "tdiki_tier": r.get("tdiki_tier"),
                    "tdiki_prob": r.get("tdiki_prob"),
                    "diril_label": r.get("diril_label"),
                    "admet_verdict": r.get("admet_verdict"),
                    "red_flags": r.get("red_flags") or [],
                }
                for r in recs
            ],
            summary=f"41-ADMET audit ({res['n_traps_flagged']} traps)",
        )
        table = {
            "columns": [
                {"key": "compound", "label": "Compound"},
                {"key": "verdict", "label": "ADMET Verdict"},
                {"key": "herg", "label": "hERG"},
                {"key": "dili", "label": "DILI"},
                {"key": "ames", "label": "AMES"},
                {"key": "cyp", "label": "CYP3A4"},
                {"key": "tdiki", "label": "T-DIKI"},
            ],
            "rows": [
                {
                    "pert_id": r["compound_id"] if str(r["compound_id"]).startswith("BRD-") else None,
                    "compound": r["compound_name"],
                    "verdict": r["admet_verdict"],
                    "herg": _fmt_num((r.get("summary_metrics") or {}).get("hERG"), 3),
                    "dili": _fmt_num((r.get("summary_metrics") or {}).get("DILI"), 3),
                    "ames": _fmt_num((r.get("summary_metrics") or {}).get("AMES"), 3),
                    "cyp": _fmt_num((r.get("summary_metrics") or {}).get("CYP3A4"), 3),
                    "tdiki": r.get("tdiki_tier") or "NA",
                }
                for r in recs
            ],
        }
        digest = {"artifact_handle": handle, **res}
        ui = {
            "admet_audit": res,
            "table": table if not session_state.get("candidates") else None,
        }
        # Always include table if caller didn't produce a richer candidate table yet
        ui["admet_table"] = table
        return digest, ui, f"41-ADMET audit -> {res['n_audited']} compounds ({res['n_traps_flagged']} systemic traps quarantined)"

    if name == "query_target_screening_results":
        tok = str(args.get("target_or_run_id") or "").strip()
        top_k = max(5, min(30, int(args.get("top_k") or 12)))
        res = query_target_screening_results(tok, top_k=top_k)
        pool.ingest(res)
        hits = res.get("hits") or []
        tgt = res.get("target_context") or {}
        handle = register_artifact(session_state, "screen", hits, summary=f"Target screening {tok}")
        table = {
            "columns": [
                {"key": "rank", "label": "#"},
                {"key": "compound", "label": "Candidate"},
                {"key": "vina", "label": "Vina (kcal/mol)"},
                {"key": "le", "label": "Ligand Eff."},
                {"key": "tdiki", "label": "T-DIKI"},
                {"key": "sys_tox", "label": "Sys. Tox Mean"},
                {"key": "verdict", "label": "Verdict"},
            ],
            "rows": [
                {
                    "rank": h.get("rank") or idx,
                    "pert_id": h.get("compound_id") if str(h.get("compound_id", "")).startswith("BRD-") else None,
                    "compound": h.get("compound_name") or h.get("compound_id"),
                    "vina": _fmt_num(h.get("vina_affinity_kcal_mol") or (h.get("computational_binding_hypothesis") or {}).get("vina_affinity_kcal_mol"), 2),
                    "le": _fmt_num(h.get("ligand_efficiency") or (h.get("computational_binding_hypothesis") or {}).get("ligand_efficiency"), 3),
                    "tdiki": _fmt_num(h.get("tdiki_struct") or ((h.get("renal_safety_and_transporters") or {}).get("renal_injury_prediction") or {}).get("tdiki_struct"), 3),
                    "sys_tox": _fmt_num(h.get("sys_tox_mean"), 3),
                    "verdict": h.get("me_better_verdict") or "—",
                }
                for idx, h in enumerate(hits, 1)
            ],
        }
        facts = [
            {"label": "Target / PDB", "value": f"{tgt.get('symbol')} ({tgt.get('pdb_id') or 'custom'})"},
            {"label": "Cohort / Direction", "value": f"{tgt.get('cohort') or '—'} ({tgt.get('disease_therapeutic_direction')})"},
            {"label": "Re-dock RMSD", "value": f"{tgt.get('redock_rmsd', '—')} A"},
            {"label": "Screened / Refs", "value": f"{(res.get('accounting') or {}).get('n_screened', len(hits))} / {(res.get('accounting') or {}).get('n_references', 0)}"},
        ]
        digest = {"artifact_handle": handle, **res}
        ui = {
            "table": table,
            "facts": facts,
            "raw_rows": hits,
            "target_screening": res,
            "links": [{"label": "Open Target Screening Lab", "href": "/target-screening/"}],
        }
        return digest, ui, f"Loaded {tgt.get('symbol')} target screening ({len(hits)} top leads)"

    if name == "compare_me_better_vs_clinical_ref":
        sym = str(args.get("target_symbol") or "").strip().upper()
        cand = args.get("candidate")
        ref = args.get("reference")
        res = compare_me_better_vs_clinical_ref(sym, candidate=cand, reference=ref)
        pool.ingest(res)
        ui = {
            "me_better": res,
            "links": [{"label": "Open Target Screening Lab", "href": "/target-screening/"}],
        }
        return res, ui, f"Me-Better comparison for {sym}: {res.get('lead_name')} vs {res.get('ref_name')} (d_T-DIKI={res.get('delta_tdiki_reduction')})"

    return None
