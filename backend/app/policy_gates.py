"""Deterministic Domain Policy-Gate Middleware & Typed Artifact Bus.

Enforces non-negotiable scientific invariants in Python code (never relying solely
on LLM prompt compliance):
  - Gate 1 (Kidney Safety): Top-5 High T-DIKI / DIRIL=1 hits require safe re-screen or analog rescue.
  - Gate 2 (41-ADMET Systemic Trap): Translational leads must be audited; Trap_Flagged hits are quarantined.
  - Gate 3 (27-char Stereochemistry & LOF/GOF Direction): Mismatched stereoisomers or opposite MoA are blocked.
  - Gate 4 (Structure & Pocket QC): Unvalidated / metal-cofactor / RMSD > 2.5A structures block docking.
"""
from __future__ import annotations

from typing import Any


def register_artifact(
    session_state: dict,
    kind: str,
    items: list[dict[str, Any]],
    summary: str = "",
) -> str:
    """Store full structured records in typed working memory and return handle ID (e.g. '$rtps_1')."""
    bus = session_state.setdefault("artifact_bus", {})
    seq = int(session_state.get("artifact_seq", 0)) + 1
    session_state["artifact_seq"] = seq
    handle = f"${kind}_{seq}"
    compact_items = []
    for idx, r in enumerate(items[:50], 1):
        cid = r.get("pert_id") or r.get("compound_id") or r.get("lead_id") or r.get("gene")
        cname = r.get("pert_iname") or r.get("compound_name") or r.get("lead_name") or r.get("compound") or cid
        compact_items.append({
            "rank": r.get("rank") or idx,
            "pert_id": cid,
            "pert_iname": cname,
            "inchikey": r.get("inchikey"),
            "smiles": r.get("smiles") or r.get("canonical_smiles"),
            "tdiki_tier": r.get("tdiki_tier"),
            "tdiki_prob": r.get("tdiki_prob") if r.get("tdiki_prob") is not None else r.get("tdiki_struct"),
            "diril_label": r.get("diril_label"),
            "rtps": r.get("rtps"),
            "admet_verdict": r.get("admet_verdict"),
            "red_flags": r.get("red_flags") or [],
        })
    bus[handle] = {
        "handle": handle,
        "kind": kind,
        "count": len(items),
        "summary": summary,
        "items": compact_items,
    }
    # Bound working memory to latest 14 handles
    if len(bus) > 14:
        oldest = list(bus.keys())[:-14]
        for k in oldest:
            bus.pop(k, None)
    return handle


def resolve_artifact_ref(ref: str, session_state: dict | None) -> list[dict[str, Any]]:
    """Resolve '$rtps_1', '$dual_2:top5', '$admet_3:clean', or '#1,#2' into structured item dicts."""
    if not ref or not session_state:
        return []
    text = str(ref).strip()
    bus = session_state.get("artifact_bus") or {}

    if text.startswith("$"):
        parts = text.split(":", 1)
        handle = parts[0]
        mod = parts[1].lower() if len(parts) > 1 else ""
        entry = bus.get(handle)
        if not entry:
            return []
        items = list(entry.get("items") or [])
        if mod == "clean":
            items = [
                x for x in items
                if x.get("admet_verdict") != "Trap_Flagged"
                and x.get("tdiki_tier") != "High"
                and x.get("diril_label") != 1
            ]
        elif mod.startswith("top"):
            try:
                n = int(mod[3:])
                items = items[:max(1, n)]
            except ValueError:
                pass
        return items

    # Fallback: resolve from active candidates
    cands = session_state.get("candidates") or []
    return [
        {
            "rank": c.get("rank") or i + 1,
            "pert_id": c.get("pert_id"),
            "pert_iname": c.get("pert_iname") or c.get("pert_id"),
            "tdiki_tier": c.get("tdiki_tier"),
            "tdiki_prob": c.get("tdiki_prob"),
            "diril_label": c.get("diril_label"),
        }
        for i, c in enumerate(cands[:10])
    ]


def evaluate_policy_gates(
    tool_name: str,
    args: dict[str, Any],
    digest: dict[str, Any],
    ui: dict[str, Any],
    session_state: dict[str, Any],
) -> list[dict[str, Any]]:
    """Inspect deterministic tool output and emit enforceable Policy-Gate events."""
    gates_triggered: list[dict[str, Any]] = []
    ledger = session_state.setdefault("policy_gates_history", [])

    # Gate 1: Kidney Safety (T-DIKI High or DIRIL=1 in Top-5)
    if tool_name in ("run_cohort_case", "score_gene_signature"):
        rows = (ui.get("raw_rows") or digest.get("results") or [])[:5]
        flagged = [
            r.get("pert_iname") or r.get("pert_id")
            for r in rows
            if r.get("tdiki_tier") == "High" or r.get("diril_label") == 1
        ]
        already_filtered = bool(args.get("max_diki_tier") or args.get("approved_only"))
        if flagged and not already_filtered:
            g = {
                "gate": "GATE_1_KIDNEY_SAFETY",
                "status": "ACTION_REQUIRED",
                "severity": "warn",
                "message": (
                    f"Kidney Safety Gate triggered: {len(flagged)}/5 top hit(s) ({', '.join(flagged[:3])}) "
                    "carry High T-DIKI or FDA DIRIL=1 flags. Re-screen with max_diki_tier='Low' or rescue via find_safe_analogs."
                ),
                "flagged_compounds": flagged,
            }
            gates_triggered.append(g)
            ledger.append(g)
        else:
            g = {
                "gate": "GATE_1_KIDNEY_SAFETY",
                "status": "PASSED",
                "severity": "ok",
                "message": "Kidney Safety Gate passed: no unmitigated High T-DIKI / DIRIL=1 traps in top prioritized leads.",
            }
            gates_triggered.append(g)
            ledger.append(g)

    # Gate 2: 41-ADMET Trap Quarantine
    if tool_name == "audit_admet_41":
        traps = digest.get("flagged_traps") or []
        clean = digest.get("clean_candidates") or []
        # Annotate existing artifact_bus items with ADMET verdicts so subsequent steps can filter ':clean'
        rec_map = {str(r.get("compound_name", "")).lower(): r for r in digest.get("records") or []}
        rec_id_map = {str(r.get("compound_id", "")).lower(): r for r in digest.get("records") or []}
        for entry in (session_state.get("artifact_bus") or {}).values():
            for it in entry.get("items") or []:
                nm_k = str(it.get("pert_iname") or "").lower()
                id_k = str(it.get("pert_id") or "").lower()
                hit = rec_id_map.get(id_k) or rec_map.get(nm_k)
                if hit:
                    it["admet_verdict"] = hit.get("admet_verdict")
                    it["red_flags"] = hit.get("red_flags") or []
        if traps:
            g = {
                "gate": "GATE_2_ADMET_41",
                "status": "TRAPS_QUARANTINED",
                "severity": "warn",
                "message": (
                    f"41-ADMET Gate quarantined {len(traps)} systemic toxicity trap(s): {', '.join(traps[:4])}. "
                    f"Promote clean/caution alternatives ({', '.join(clean[:4]) or 'check next rank'})."
                ),
                "flagged_compounds": traps,
                "clean_candidates": clean,
            }
        else:
            g = {
                "gate": "GATE_2_ADMET_41",
                "status": "PASSED",
                "severity": "ok",
                "message": f"41-ADMET Gate passed across {digest.get('n_audited', 0)} compound(s); zero severe systemic traps.",
            }
        gates_triggered.append(g)
        ledger.append(g)

    # Gate 3: 27-char Stereochemistry & LOF/GOF Direction
    if tool_name == "check_stereo_and_direction":
        checks = digest.get("compound_checks") or []
        blocked = [
            f"{c.get('compound')} ({c.get('gate_status')})"
            for c in checks
            if str(c.get("gate_status", "")).startswith("BLOCKED")
        ]
        if blocked:
            g = {
                "gate": "GATE_3_STEREO_DIRECTION",
                "status": "BLOCKED",
                "severity": "bad",
                "message": (
                    f"Stereochemistry/Direction Gate blocked: {'; '.join(blocked[:3])}. "
                    "Do NOT claim aligned target mechanism for blocked stereoisomers or opposing MoA."
                ),
                "blocked": blocked,
            }
        else:
            g = {
                "gate": "GATE_3_STEREO_DIRECTION",
                "status": "PASSED",
                "severity": "ok",
                "message": f"Stereochemistry & Direction Gate checked for {digest.get('target_symbol')}.",
            }
        gates_triggered.append(g)
        ledger.append(g)

    # Gate 4: Protein Structure & Pocket Quality Gate
    if tool_name == "inspect_target_structure_and_pockets":
        dgate = digest.get("docking_gate") or "NOT_BENCHMARKED"
        if dgate.startswith("BLOCKED"):
            g = {
                "gate": "GATE_4_POCKET_QC",
                "status": "BLOCKED",
                "severity": "bad",
                "message": (
                    f"Structure Pocket Gate BLOCKED docking for {digest.get('target_symbol')}: {digest.get('gate_reason')}. "
                    "Do NOT launch or cite docking poses; pivot to genetic/transcriptomic evidence."
                ),
            }
        elif dgate.startswith("PASS"):
            g = {
                "gate": "GATE_4_POCKET_QC",
                "status": "PASSED",
                "severity": "ok",
                "message": f"Structure Pocket Gate passed for {digest.get('target_symbol')}: {digest.get('gate_reason')}",
            }
        else:
            g = {
                "gate": "GATE_4_POCKET_QC",
                "status": "UNBENCHMARKED",
                "severity": "warn",
                "message": digest.get("gate_reason") or "Structure requires manual pocket verification.",
            }
        gates_triggered.append(g)
        ledger.append(g)

    # Bound gate history
    if len(ledger) > 20:
        del ledger[:-20]
    return gates_triggered
