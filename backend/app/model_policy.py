"""Deterministic model execution policy, prompt builder, and token/loop guards."""
from dataclasses import dataclass
import json
import os


@dataclass(frozen=True)
class ModelExecutionPolicy:
    model: str
    base_url: str
    temperature: float = 0.0
    top_p: float = 1.0
    seed: int = 42
    max_steps_ceiling: int = 8
    max_tokens_step: int = 1600
    max_tokens_synthesis: int = 1600
    max_tokens_repair: int = 1200
    max_prompt_tokens: int = 24000
    max_wall_seconds: float = 75.0
    tool_digest_max_chars: int = 2400
    allow_llm_calls: bool = True

    def as_public_dict(self) -> dict:
        return {
            "model": self.model,
            "temperature": self.temperature,
            "top_p": self.top_p,
            "seed": self.seed,
            "max_steps_ceiling": self.max_steps_ceiling,
            "max_tokens_step": self.max_tokens_step,
            "max_tokens_synthesis": self.max_tokens_synthesis,
            "max_prompt_tokens": self.max_prompt_tokens,
            "max_wall_seconds": self.max_wall_seconds,
            "tool_digest_max_chars": self.tool_digest_max_chars,
        }


def get_policy() -> ModelExecutionPolicy:
    return ModelExecutionPolicy(
        model=os.environ.get("DEEPSEEK_MODEL", "deepseek-chat"),
        base_url=os.environ.get("DEEPSEEK_BASE_URL", "https://api.deepseek.com"),
    )


def canonical_call_key(tool_name: str, args: dict) -> str:
    """Stable key to detect duplicate identical tool invocations in one turn."""
    norm = {}
    for k, v in (args or {}).items():
        if isinstance(v, str):
            norm[k] = v.strip()
        elif isinstance(v, list):
            norm[k] = [str(x).strip() if isinstance(x, str) else x for x in v]
        else:
            norm[k] = v
    return f"{tool_name}:{json.dumps(norm, sort_keys=True, ensure_ascii=False)}"


def compact_digest(obj: dict, max_chars: int = 3000) -> str:
    """Serialize tool output compactly for LLM observation without corrupting entity keys."""
    raw = json.dumps(obj, ensure_ascii=False, separators=(",", ":"), default=str)
    if len(raw) <= max_chars:
        return raw
    trimmed = dict(obj)
    for list_key in (
        "results", "papers", "trials", "mimicking_compounds", "top_up_genes",
        "top_down_genes", "records", "hits", "stage_matched_benchmarks",
        "pocket_contacts", "top_known_edges_preview",
    ):
        if isinstance(trimmed.get(list_key), list) and len(trimmed[list_key]) > 6:
            trimmed[list_key] = trimmed[list_key][:6]
            trimmed[f"{list_key}_truncated_for_llm"] = True
            raw = json.dumps(trimmed, ensure_ascii=False, separators=(",", ":"), default=str)
            if len(raw) <= max_chars:
                return raw
    for list_key in ("results", "papers", "trials", "compounds", "records", "hits"):
        if isinstance(trimmed.get(list_key), list) and len(trimmed[list_key]) > 3:
            trimmed[list_key] = trimmed[list_key][:3]
            raw = json.dumps(trimmed, ensure_ascii=False, separators=(",", ":"), default=str)
            if len(raw) <= max_chars:
                return raw
    if len(raw) <= max_chars:
        return raw
    return json.dumps(
        {
            "artifact_handle": trimmed.get("artifact_handle"),
            "summary_note": "Payload condensed; use artifact_handle downstream.",
            "keys": list(trimmed.keys())[:16],
        },
        ensure_ascii=False,
    )


def format_session_ledger(session_state: dict | None) -> str:
    """Render compact multi-turn state + typed Artifact Bus handles for DeepSeek."""
    if not session_state:
        return "Session ledger: empty (new research session)."
    lines = []
    if session_state.get("active_case_id") or session_state.get("active_disease"):
        lines.append(
            f"Active disease context: {session_state.get('active_disease') or 'kidney disease'} "
            f"(case={session_state.get('active_case_id') or 'none'})"
        )
    if session_state.get("active_metabolic_profile"):
        mp = session_state["active_metabolic_profile"]
        lines.append(
            f"Active CG-MetaFormer profile: track={mp.get('track')}, tier={mp.get('risk_tier')}, "
            f"prob={mp.get('prob')}, tau={mp.get('tau')}"
        )
    cands = (session_state.get("candidates") or [])[:8]
    if cands:
        cand_strs = [
            f"#{c.get('rank', i + 1)} {c.get('pert_iname') or c.get('pert_id')} "
            f"[{c.get('pert_id')}] (T-DIKI={c.get('tdiki_tier') or 'NA'}"
            + (f", RTPS={c['rtps']}" if c.get("rtps") is not None else "")
            + ")"
            for i, c in enumerate(cands)
        ]
        lines.append("Recent ranked candidates: " + "; ".join(cand_strs))

    bus = session_state.get("artifact_bus") or {}
    if bus:
        handles = []
        for h, entry in list(bus.items())[-5:]:
            top_names = [
                f"{it.get('pert_iname')}[{it.get('admet_verdict') or it.get('tdiki_tier') or 'ok'}]"
                for it in (entry.get("items") or [])[:3]
            ]
            handles.append(f"{h} ({entry.get('kind')}, n={entry.get('count')}): {', '.join(top_names)}")
        lines.append("Working Memory Artifact Handles (pass via artifact_ref): " + " | ".join(handles))

    lit = session_state.get("literature_by_entity") or {}
    if lit:
        lit_strs = [
            f"{ent}: tier={info.get('evidence_tier')}, pmids={info.get('pmids', [])[:4]}, ncts={info.get('ncts', [])[:3]}"
            for ent, info in list(lit.items())[:5]
        ]
        lines.append("Previously audited evidence: " + " | ".join(lit_strs))
    turns = (session_state.get("turns") or [])[-2:]
    if turns:
        lines.append(
            "Recent turns: "
            + " || ".join(
                f"User='{t.get('query', '')[:80]}' -> Skill={t.get('skill_id')}: {t.get('short_outcome', '')[:120]}"
                for t in turns
            )
        )
    return "\n".join(lines) if lines else "Session ledger: empty."


def build_system_prompt(
    skill,
    session_state: dict | None,
    include_literature: bool = True,
    active_tools: list[str] | None = None,
    is_multi_engine: bool = False,
) -> str:
    """Build strictly grounded, policy-gated system prompt for RenalKB–NephroAgent."""
    lit_rule = (
        "Literature tools ARE enabled for this turn."
        if include_literature
        else "Literature tools are DISABLED by user toggle for this turn; rely strictly on computational tools."
    )
    tool_list = active_tools or list(skill.allowed_tools)
    ledger = format_session_ledger(session_state)
    multi_note = (
        "MULTI-ENGINE MODE ACTIVE: Dynamically chain tools across RTPS, T-DIKI v3, CG-MetaFormer, "
        "Target/Pocket QC, 41-ADMET, and Literature as dictated by deterministic tool outputs and Policy Gates."
        if is_multi_engine
        else "Stay focused on the active workflow and obey any triggered Policy Gate escalation."
    )
    return (
        f"You are NephroAgent (RenalKB–NephroAgent v2.0), a strictly grounded multi-engine kidney drug-discovery orchestrator.\n"
        f"Primary Output Format: {skill.id} ({skill.name}).\n"
        f"Unlocked Tools: {', '.join(tool_list)}.\n"
        f"{multi_note}\n"
        f"{lit_rule}\n\n"
        f"{skill.instructions}\n\n"
        f"POLICY-GATE & WORKING MEMORY RULES (ENFORCED BY MIDDLEWARE):\n"
        f"- Use `artifact_ref` (e.g. `\"$rtps_1:top8\"` or `\"$dual_2:clean\"`) when passing candidate pools between tools instead of re-typing IDs/SMILES.\n"
        f"- Gate 1 (Kidney Safety): If top hits include High T-DIKI or DIRIL=1, you MUST re-screen safely or call `find_safe_analogs`.\n"
        f"- Gate 2 (41-ADMET): When selecting translational/dual-benefit leads, audit via `audit_admet_41` and quarantine `Trap_Flagged` compounds (e.g. high hERG/DILI/AMES).\n"
        f"- Gate 3 (Stereochemistry & Direction): Respect `BLOCKED_STEREO_MISMATCH` and `BLOCKED_DIRECTION_CONFLICT` blocks.\n"
        f"- Gate 4 (Pocket QC): If `inspect_target_structure_and_pockets` returns `BLOCKED` (e.g. unparameterized metal site or RMSD > 2.5A), NEVER recommend docking poses.\n\n"
        f"GROUNDING & CITATION CONTRACT (ZERO HALLUCINATION):\n"
        f"- Copy numbers (RTPS, tau, T-DIKI v3 prob, Vina, LE, hERG/DILI/AMES, pathway Z) faithfully from tool outputs AND pair every score strictly with its exact compound.\n"
        f"- Cite retrieved papers ONLY as [PMID:<digits>] and trials ONLY as [NCT<8-digits>] from tool outputs or session ledger.\n"
        f"- NEVER invent PMIDs, NCT IDs, BRD IDs, SMILES, or numbers. Do NOT manually draw large data tables if UI cards already render them; keep inline tables compact (<=4 rows) or rely on prose.\n"
        f"- MUST follow the Skill's exact `###` numbered headings verbatim.\n"
        f"- Do NOT append a manual References bibliography; the system auto-appends verified References.\n"
        f"- Keep synthesis focused (~260-420 words) in clean English biomedical prose.\n\n"
        f"SESSION LEDGER:\n{ledger}"
    )
