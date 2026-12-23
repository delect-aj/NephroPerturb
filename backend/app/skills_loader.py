"""Declarative SKILL.md loader, router, and dynamic cross-engine orchestration planner."""
from dataclasses import dataclass
from pathlib import Path
import re

import yaml

from .agent import _extract_smiles, _rule_route
from .agent_runner import _extract_compound_candidates

SKILLS_DIR = Path(__file__).resolve().parent / "skills"


@dataclass(frozen=True)
class SkillSpec:
    id: str
    name: str
    short_label: str
    description: str
    color: str
    max_steps: int
    allowed_tools: tuple[str, ...]
    requires_literature: bool
    output_sections: tuple[str, ...]
    example_prompt: str
    instructions: str


_CACHE: dict[str, SkillSpec] | None = None


def _parse_skill_md(path: Path) -> SkillSpec:
    raw = path.read_text(encoding="utf-8")
    if not raw.startswith("---"):
        raise ValueError(f"Missing YAML frontmatter in {path}")
    parts = raw.split("---", 2)
    if len(parts) < 3:
        raise ValueError(f"Malformed frontmatter in {path}")
    meta = yaml.safe_load(parts[1]) or {}
    body = parts[2].strip()
    return SkillSpec(
        id=str(meta["id"]),
        name=str(meta["name"]),
        short_label=str(meta.get("short_label") or meta["name"]),
        description=str(meta["description"]),
        color=str(meta.get("color") or "#2563eb"),
        max_steps=max(1, min(6, int(meta.get("max_steps", 5)))),
        allowed_tools=tuple(meta.get("allowed_tools") or ()),
        requires_literature=bool(meta.get("requires_literature", True)),
        output_sections=tuple(meta.get("output_sections") or ()),
        example_prompt=str(meta.get("example_prompt") or ""),
        instructions=body,
    )


def load_skills(force_reload: bool = False) -> dict[str, SkillSpec]:
    global _CACHE
    if _CACHE is not None and not force_reload:
        return _CACHE
    loaded = {}
    for p in sorted(SKILLS_DIR.glob("*/SKILL.md")):
        spec = _parse_skill_md(p)
        loaded[spec.id] = spec
    _CACHE = loaded
    return _CACHE


def list_skills() -> list[dict]:
    order = [
        "disease-repurposing",
        "metabolic-rescue",
        "target-admet-evaluation",
        "toxicity-rescue",
        "target-to-lead",
        "structure-moa-evidence",
        "literature-evidence",
        "compound-compare",
    ]
    skills = load_skills()
    items = [skills[k] for k in order if k in skills] + [
        v for k, v in skills.items() if k not in order
    ]
    return [
        {
            "id": s.id,
            "name": s.name,
            "short_label": s.short_label,
            "description": s.description,
            "color": s.color,
            "max_steps": s.max_steps,
            "allowed_tools": list(s.allowed_tools),
            "requires_literature": s.requires_literature,
            "output_sections": list(s.output_sections),
            "example_prompt": s.example_prompt,
        }
        for s in items
    ]


def get_skill(skill_id: str) -> SkillSpec | None:
    return load_skills().get(skill_id)


_COMPARE_RE = re.compile(
    r"\b(compare|comparison|versus|vs\.?|head[- ]?to[- ]?head|difference between|contrast|me[- ]?better)\b|"
    r"对比|比较|哪个更好|谁更安全",
    re.I,
)
_LIT_RE = re.compile(
    r"\b(literature|pubmed|europe\s*pmc|papers?|publications?|citations?|clinical\s*trials?|nct\d{6,}|evidence|novelty)\b|"
    r"文献|论文|临床试验|循证|新颖度",
    re.I,
)
_METABOLIC_RE = re.compile(
    r"\b(cg-?metaformer|glycolipid|metabolic\s+(?:risk|rescue|signature|pathway|liver|dysfunction|kidney)|"
    r"early\s+(?:dn|diabetic)|fatty\s+acid\s+oxidation|\bfao\b|lipotox\w*|dual[- ]?(?:benefit|rescue)|"
    r"track[- ]?[tg]|germline|\bvcf\b|hg00403|\bdna\b|ancestry|\bbmi\b|\bm[1-5]\b|metabolite)\b|"
    r"糖脂|代谢风险|双效拯救|脂肪酸氧化|脂毒|胚系",
    re.I,
)
_TARGET_ADMET_RE = re.compile(
    r"\b(41[- ]?admet|admet|\bherg\b|\bdili\b|\bames\b|clintox|cyp3a4|me[- ]?better|"
    r"pocket\s*(?:qc|quality|gate|contact)|re-?dock\w*|rmsd|crystal\s+structure|alphafold|plddt|"
    r"stereo\w*|enantiomer|inchikey|lof|gof|loeuf|docking\s+gate|target[- ]?guided)\b|"
    r"手性|立体化学|口袋|对接|金属位点|心毒|肝毒",
    re.I,
)
_RTPS_RE = re.compile(
    r"\b(up:|down:|dkd|ln|igan|aki|ckd|fsgs|cohort|case|inhibit|activate|pathway|smad|ppara|tgfb|revers\w*|rtps|repurpos\w*)\b|"
    r"上调|下调|队列|案例|通路|抑制|激活|反转",
    re.I,
)
_COMPUTE_SCREEN_RE = re.compile(
    r"\b(up:|down:|dkd|ln|igan|aki|ckd|fsgs|cohort|case|inhibit|activate|pathway|smad|ppara|tgfb|"
    r"knockdown|knockout|mimic|smiles|similar|analog\w*|brd-|repurpos\w*|metabolic|cg-?metaformer|"
    r"admet|herg|dili|ames|pocket|rmsd|dock|stereo|me[- ]?better|vcf|hg00403)\b|"
    r"上调|下调|队列|案例|通路|抑制|激活|敲低|敲除|结构|相似|类似物|代谢|手性|口袋",
    re.I,
)
_ORDINAL_OR_REF_RE = re.compile(
    r"#\s*[1-9]\b|\$\w+_\d+|\b(first|second|third|top\s*[234]|previous|above|these|those|them|it)\b|"
    r"第\s*[123一二三]\s*个?|前\s*[23两三]\s*个?|刚才|上面|这些药",
    re.I,
)
_ANALOG_RESCUE_RE = re.compile(
    r"\b(?:safer\b.{0,28}\b(?:analog\w*|alternative\w*)|less\s+toxic|"
    r"nephrotoxic\w*.{0,45}\b(?:analog\w*|alternative\w*)|"
    r"rescue|replace\w*|low[- ]?diki|t-?diki|diril)\b|"
    r"低肾毒类似|更安全.*类似|替代|减毒",
    re.I,
)


def select_skill(
    query: str,
    session_state: dict | None = None,
    preferred_skill: str | None = None,
    attachments: dict | None = None,
) -> tuple[SkillSpec | None, dict]:
    """Route query + attachments + session context to the primary SkillSpec or OUT_OF_SCOPE."""
    text = (query or "").strip()
    skills = load_skills()
    att = attachments or {}

    m_run = re.search(r"\b(?:run_id\s*[:=]\s*)?(run_[A-Za-z0-9_-]{4,}|screen_[A-Za-z0-9_]+|[A-Za-z0-9_.-]+_e2e)\b", text)
    if m_run:
        return skills["target-admet-evaluation"], {
            "reason": "Explicit target screening run_id provided",
            "sop_hint": "SCREEN_RUN",
            "route_params": {"run_id": m_run.group(1)},
        }

    if preferred_skill and preferred_skill in skills:
        r = _rule_route(text)
        return skills[preferred_skill], {
            "reason": f"Explicitly selected skill '{preferred_skill}'",
            "sop_hint": r.get("sop_id"),
            "route_params": r.get("params") or {},
        }

    # DNA / VCF / RNA metabolic attachment routing
    if att.get("variants_text") or att.get("sample_id") or att.get("expression_map"):
        return skills["metabolic-rescue"], {
            "reason": "Patient RNA/DNA attachment detected -> CG-MetaFormer metabolic workflow",
            "sop_hint": "METABOLIC",
            "route_params": {},
        }

    has_metab = bool(_METABOLIC_RE.search(text))
    has_tgt_admet = bool(_TARGET_ADMET_RE.search(text))
    has_rtps = bool(_RTPS_RE.search(text))
    has_smiles = bool(_extract_smiles(text) or att.get("smiles"))

    # Metabolic risk & dual rescue queries (when not purely a structural ADMET/pocket check)
    if has_metab and not (has_tgt_admet and not has_rtps):
        # If cohort/signature + metabolic rescue are combined, disease-repurposing or metabolic-rescue both work;
        # prefer metabolic-rescue whenever patient risk / Track-T/G / dual-benefit rescue is central.
        if re.search(r"\b(track-?[tg]|cg-?metaformer|vcf|hg00403|germline|dna|age|bmi|early\s+(?:dn|metabolic)|assess.*metabolic\s+risk)\b", text, re.I):
            return skills["metabolic-rescue"], {
                "reason": "Matched CG-MetaFormer metabolic risk / dual-benefit rescue intent",
                "sop_hint": "METABOLIC",
                "route_params": {},
            }
        if not has_rtps or re.search(r"\b(dual[- ]?(?:benefit|rescue)|fao|lipotox|m[1-5])\b", text, re.I):
            return skills["metabolic-rescue"], {
                "reason": "Matched metabolic pathway rescue intent",
                "sop_hint": "METABOLIC",
                "route_params": {},
            }

    # Target pocket QC / stereochemistry / 41-ADMET / Me-Better queries
    if has_tgt_admet and not (has_smiles and not re.search(r"\b(tgfbr1|nr3c2|ppara|jak2|ace|target|pocket|rmsd|stereo|me[- ]?better)\b", text, re.I)):
        if not _COMPARE_RE.search(text) or re.search(r"\b(tgfbr1|nr3c2|ppara|jak2|ace|pocket|rmsd|stereo|me[- ]?better|screen)\b", text, re.I):
            return skills["target-admet-evaluation"], {
                "reason": "Matched target structure gate, stereochemistry, 41-ADMET, or Me-Better intent",
                "sop_hint": "TARGET_ADMET",
                "route_params": {},
            }

    if _COMPARE_RE.search(text):
        return skills["compound-compare"], {
            "reason": "Matched head-to-head comparison keywords",
            "sop_hint": "COMPARE",
            "route_params": {},
        }

    # Toxicity rescue / safer analogs on an active compound or SMILES
    if _ANALOG_RESCUE_RE.search(text) and not re.search(
        r"\b(up:|down:|dkd|ln|igan|aki|ckd|fsgs|cohort|case|pathway|signaling|"
        r"inhibit|activate|knockdown|knockout|mimic|smad|ppara|tgfb)\b|"
        r"上调|下调|队列|案例|通路|抑制|激活|敲低|敲除",
        text,
        re.I,
    ):
        return skills["toxicity-rescue"], {
            "reason": "Matched NephroSafe T-DIKI v3 safety & analog rescue intent",
            "sop_hint": "SOP-2",
            "route_params": {"smiles": _extract_smiles(text) or att.get("smiles")},
        }

    # Pure literature / clinical trials check
    has_lit = bool(_LIT_RE.search(text))
    has_screen = bool(_COMPUTE_SCREEN_RE.search(text))
    if has_lit and not has_screen:
        return skills["literature-evidence"], {
            "reason": "Matched literature / clinical trials audit intent",
            "sop_hint": "LIT",
            "route_params": {},
        }

    # Delegate to deterministic SOP router for core workflows
    r = _rule_route(text)
    sop_id = r.get("sop_id", "OUT_OF_SCOPE")

    if sop_id == "OUT_OF_SCOPE":
        has_candidates = bool((session_state or {}).get("candidates") or (session_state or {}).get("artifact_bus"))
        if has_candidates and (_ORDINAL_OR_REF_RE.search(text) or len(_extract_compound_candidates(text)) >= 1):
            return skills["literature-evidence"], {
                "reason": "Follow-up query referencing active session candidates",
                "sop_hint": "SESSION_FOLLOWUP",
                "route_params": {},
            }
        # Also allow arbitrary SMILES toxicity evaluation even without renal keywords
        if has_smiles:
            return skills["toxicity-rescue"], {
                "reason": "External SMILES safety evaluation",
                "sop_hint": "SMILES_TDIKI",
                "route_params": {"smiles": _extract_smiles(text) or att.get("smiles")},
            }
        return None, {
            "reason": r.get("message") or "Outside RenalKB–NephroAgent kidney research scope",
            "sop_hint": "OUT_OF_SCOPE",
            "route_params": {},
        }

    sop_to_skill = {
        "SOP-1": "disease-repurposing",
        "SOP-3": "disease-repurposing",
        "SOP-6": "disease-repurposing",
        "SOP-2": "toxicity-rescue",
        "SOP-4": "target-to-lead",
        "SOP-5": "structure-moa-evidence",
    }
    sid = sop_to_skill.get(sop_id, "disease-repurposing")
    return skills[sid], {
        "reason": f"Deterministic route {sop_id} -> {sid}",
        "sop_hint": sop_id,
        "route_params": r.get("params") or {},
    }


def select_orchestration_plan(
    query: str,
    session_state: dict | None = None,
    preferred_skill: str | None = None,
    include_literature: bool = True,
    attachments: dict | None = None,
) -> tuple[SkillSpec | None, dict]:
    """Select primary SkillSpec AND dynamically unlock cross-engine tools when queries span domains."""
    skill, meta = select_skill(
        query, session_state=session_state, preferred_skill=preferred_skill, attachments=attachments
    )
    if skill is None:
        return None, meta

    text = (query or "").strip()
    att = attachments or {}
    has_metab = bool(_METABOLIC_RE.search(text) or att.get("variants_text") or att.get("expression_map"))
    has_tgt_admet = bool(_TARGET_ADMET_RE.search(text))
    has_rtps = bool(_RTPS_RE.search(text))
    has_smiles = bool(_extract_smiles(text) or att.get("smiles"))
    has_session_data = bool((session_state or {}).get("candidates") or (session_state or {}).get("artifact_bus"))

    tools = list(skill.allowed_tools)

    def _unlock(*names: str):
        for n in names:
            if n not in tools:
                tools.append(n)

    if has_metab or skill.id in ("metabolic-rescue", "disease-repurposing"):
        _unlock(
            "predict_metabolic_risk_rna",
            "predict_metabolic_risk_dna",
            "screen_dual_benefit_rescue",
            "profile_compound_metabolic_rescue",
            "audit_admet_41",
        )
    if has_tgt_admet or skill.id in ("target-admet-evaluation", "target-to-lead", "compound-compare"):
        _unlock(
            "inspect_target_structure_and_pockets",
            "check_stereo_and_direction",
            "query_target_screening_results",
            "audit_admet_41",
            "compare_me_better_vs_clinical_ref",
            "profile_target",
        )
    if has_smiles or skill.id in ("toxicity-rescue", "structure-moa-evidence"):
        _unlock("score_smiles_tdiki", "explain_tdiki", "audit_admet_41", "find_safe_analogs")
    if has_rtps:
        _unlock("run_cohort_case", "score_gene_signature", "query_pathway_tf", "find_safe_analogs")
    if has_session_data or _COMPARE_RE.search(text):
        _unlock(
            "profile_compound",
            "compare_compounds",
            "audit_admet_41",
            "profile_compound_metabolic_rescue",
            "check_stereo_and_direction",
            "compare_me_better_vs_clinical_ref",
        )

    if not include_literature:
        tools = [t for t in tools if t not in ("search_literature", "search_clinical_trials")]
    elif "search_literature" not in tools:
        tools.extend(["search_literature", "search_clinical_trials"])

    n_domains = sum([has_metab, has_tgt_admet, has_rtps, has_smiles])
    is_multi_engine = n_domains >= 2 or (has_session_data and (has_metab or has_tgt_admet))
    max_steps = 8 if is_multi_engine else min(6, skill.max_steps)

    meta["is_multi_engine"] = is_multi_engine
    meta["unlocked_tools"] = tools
    meta["max_steps"] = max_steps
    return skill, meta
