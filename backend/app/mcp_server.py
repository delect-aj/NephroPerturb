"""Native MCP server exposing RenalKB–NephroAgent tools across all 4 engines."""
import os

from mcp.server.mcpserver import MCPServer
from mcp.server.transport_security import TransportSecuritySettings

from .core.store import get_store
from .engine.compare import compare_compounds
from .engine.drug_activity import (
    audit_admet_41,
    check_stereo_and_direction,
    compare_me_better_vs_clinical_ref,
    inspect_target_structure_and_pockets,
    query_target_screening_results,
)
from .engine.glycolipid import get_glycolipid_engine
from .engine.literature import search_clinical_trials, search_kidney_literature
from .engine.lookup import (
    clean_val,
    expand_kidney_network,
    get_target_genetics,
    structure_similarity_search,
    target_mimicry_top,
)
from .engine.scoring import score_pathway_tf, score_signature
from .engine.tdiki import score_smiles_tdiki

mcp = MCPServer(
    "RenalKB-NephroAgent",
    description="Human kidney multi-omics knowledge base with T-DIKI v3, RTPS, CG-MetaFormer, 41-ADMET & target-guided screening",
    version="2.0.0",
)


@mcp.tool()
def nephro_query_signature(up_genes: list[str], down_genes: list[str],
                           context: str = "pan", gene_tier: str = "all",
                           kidney_compartment: str | None = None,
                           top_k: int = 25) -> dict:
    """Reverse a kidney disease signature against perturbation profiles (RTPS = w1*RenalConn - w2*100*P_TDIKI)."""
    return score_signature(up_genes, down_genes, context=context, gene_tier=gene_tier,
                           compartment=kidney_compartment, top_k=top_k)


@mcp.tool()
def nephro_profile_compound(token: str) -> dict:
    """Full kidney profile of a compound (name, BRD id, InChIKey or SMILES)."""
    store = get_store()
    comp = store.find_compound(token)
    if comp is None:
        return {"error": "compound not found"}
    return {"pert_id": comp["pert_id"], "pert_iname": clean_val(comp.get("pert_iname")),
            "inchikey": clean_val(comp.get("inchikey")), "moa": clean_val(comp.get("moa")),
            "clinical_phase": clean_val(comp.get("clinical_phase")),
            "tdiki_prob": None if comp.get("tdiki_prob") is None or comp.get("tdiki_prob") != comp.get("tdiki_prob") else float(comp["tdiki_prob"]),
            "tdiki_tier": clean_val(comp.get("tdiki_tier")),
            "diril_label": None if comp.get("diril_label") is None or comp.get("diril_label") != comp.get("diril_label") else int(comp["diril_label"])}


@mcp.tool()
def nephro_query_pathway_tf(targets: dict[str, float], top_k: int = 20) -> dict:
    """Find compounds matching desired pathway/TF directions, e.g. {"SMAD3": -1}."""
    return score_pathway_tf(targets, top_k=top_k)


@mcp.tool()
def nephro_target_mimicry(symbol: str, top_k: int = 25) -> dict:
    """Compounds whose perturbation profile mimics the genetic knockdown of a target gene."""
    hits = target_mimicry_top(symbol, top_k=top_k)
    if not hits:
        return {"gene": symbol, "results": [], "note": "no genetic perturbation"}
    return {"gene": symbol, "results": hits}


@mcp.tool()
def nephro_infer_moa(smiles: str | None = None, pert_id: str | None = None,
                     top_k: int = 15) -> dict:
    """Structure-neighbour MoA inference for an unknown molecule."""
    try:
        results = structure_similarity_search(smiles=smiles, pert_id=pert_id, top_k=top_k)
        return {"results": results}
    except (LookupError, ValueError, NotImplementedError) as exc:
        return {"error": str(exc)}


@mcp.tool()
def nephro_list_renal_cases(case_tier: str | None = None) -> dict:
    """List the built-in kidney disease validation cohorts (optional case_tier filter)."""
    import json
    import pandas as pd
    store = get_store()
    con = store.db()
    try:
        frame = pd.read_sql("SELECT * FROM renal_case_studies", con)
    finally:
        con.close()
    if case_tier and "case_tier" in frame.columns:
        frame = frame[frame["case_tier"] == case_tier]
    return {"cases": json.loads(frame.to_json(orient="records"))}


@mcp.tool()
def nephro_search_literature(
    entity: str,
    disease_context: str = "kidney disease",
    include_safety: bool = True,
    max_papers: int = 6,
) -> dict:
    """Bidirectional Europe PMC / PubMed search for kidney efficacy and nephrotoxicity."""
    try:
        return search_kidney_literature(
            entity,
            disease_context=disease_context,
            include_safety=include_safety,
            max_papers=max_papers,
        )
    except ValueError as exc:
        return {"error": str(exc)}


@mcp.tool()
def nephro_search_clinical_trials(
    compound: str,
    condition: str = "kidney disease",
    max_trials: int = 5,
) -> dict:
    """Query ClinicalTrials.gov v2 for registered kidney disease trials of a compound."""
    try:
        return search_clinical_trials(compound, condition=condition, max_trials=max_trials)
    except ValueError as exc:
        return {"error": str(exc)}


@mcp.tool()
def nephro_compare_compounds(tokens: list[str]) -> dict:
    """Side-by-side comparison of 2-4 compounds on T-DIKI safety, PROGENy pathways & renal modules."""
    try:
        return compare_compounds(tokens)
    except (LookupError, ValueError) as exc:
        return {"error": str(exc)}


@mcp.tool()
def nephro_target_genetics(symbol: str) -> dict:
    """Pure-human target genetics (Susztak Scorecard, pQTL/eQTL coloc, Open Targets L2G/LOEUF/Mendelian) & HPA v26/GTEx v10 expression."""
    try:
        return get_target_genetics(symbol)
    except LookupError as exc:
        return {"error": str(exc)}


@mcp.tool()
def nephro_network_expand(
    genes: list[str],
    context: str = "kidney",
    min_prob: float = 0.65,
    top_k: int = 25,
) -> dict:
    """1-hop expansion in HumanBase pure-human kidney functional networks (kidney, renal_glomerulus, renal_tubule, podocyte)."""
    try:
        return expand_kidney_network(genes=genes, context=context, min_prob=min_prob, top_k=top_k)
    except (ValueError, RuntimeError) as exc:
        return {"error": str(exc)}


@mcp.tool()
def nephro_target_mechanism_edges(symbol: str) -> dict:
    """Raw per-(compound, target, source) mechanism/activity edges preserving opposing actions and stereochemistry."""
    from .engine.lookup import get_target_mechanism_edges, get_target_therapeutic_direction
    try:
        edges = get_target_mechanism_edges(symbol)
        tdir = get_target_therapeutic_direction(symbol)
        return {"therapeutic_direction": tdir, **edges}
    except LookupError as exc:
        return {"error": str(exc)}


@mcp.tool()
def nephro_screening_run_status(run_id: str) -> dict:
    """Read manifest & stage progress of an isolated target-compound screening run."""
    import json
    from .engine.screening import get_run_dir
    try:
        rdir = get_run_dir(run_id)
        mpath = rdir / "manifest.json"
        if not mpath.exists():
            return {"error": f"run not found: {run_id}"}
        return json.loads(mpath.read_text(encoding="utf-8"))
    except (ValueError, PermissionError) as exc:
        return {"error": str(exc)}


@mcp.tool()
def nephro_screening_run_results(run_id: str, offset: int = 0, limit: int = 20) -> dict:
    """Read paginated hits, reference benchmarks, and accounting from a completed or partial screening run."""
    import json
    from .engine.screening import get_run_dir
    try:
        rdir = get_run_dir(run_id)
        rpath = rdir / "results.json"
        if not rpath.exists():
            return {"error": f"results.json not available yet for run {run_id}"}
        data = json.loads(rpath.read_text(encoding="utf-8"))
        comp = data.get("comparison") or {}
        hits = comp.get("hits") or []
        off = max(0, int(offset))
        lim = max(1, min(100, int(limit)))
        return {
            "run_id": data.get("run_id"),
            "overall_status": data.get("overall_status"),
            "blocking_reasons": data.get("blocking_reasons"),
            "accounting": data.get("accounting"),
            "target_context": data.get("target_context"),
            "structure_summary": data.get("structure_summary"),
            "total_hits": len(hits),
            "offset": off,
            "limit": lim,
            "hits": hits[off: off + lim],
            "reference_benchmarks": comp.get("reference_benchmarks") or [],
        }
    except (ValueError, PermissionError) as exc:
        return {"error": str(exc)}


@mcp.tool()
def nephro_bridge_hits_to_screening(
    pert_ids: list[str],
    target: str,
    route: str = "known_target",
    pdb_id: str | None = None,
    uniprot_id: str | None = None,
    allow_network: bool = False,
    source_label: str = "mcp_upstream_hits",
) -> dict:
    # Bridge upstream screened pert_ids directly into a target-specific docking, T-DIKI v3, and ADMET screening run manifest.
    from .main import ScreeningRunRequest, api_create_screening_run
    try:
        req = ScreeningRunRequest(
            pert_ids=pert_ids,
            source_label=source_label,
            target=target,
            route=route,
            pdb_id=pdb_id,
            uniprot_id=uniprot_id,
            allow_network=allow_network,
            submit_pbs=False,
        )
        return api_create_screening_run(req)
    except Exception as exc:
        return {"error": str(exc)}


def create_mcp_asgi_app(path: str = "/mcp"):
    return mcp.streamable_http_app(
        streamable_http_path=path,
        transport_security=TransportSecuritySettings(enable_dns_rebinding_protection=False),
    )


@mcp.tool()
def nephro_score_smiles_tdiki(smiles: list[str]) -> dict:
    """Run frozen T-DIKI v3 nephrotoxicity prediction on external SMILES (2D, 3D ionization, 6 renal transporters, AD)."""
    return score_smiles_tdiki(smiles)


@mcp.tool()
def nephro_predict_metabolic_risk_rna(
    up_genes: list[str],
    down_genes: list[str],
    sample_source: str = "kidney_biopsy",
) -> dict:
    """CG-MetaFormer Track-T early metabolic risk, 5 pathway Z-scores (M1-M5), and top metabolite shifts."""
    return get_glycolipid_engine().predict_rna(up_genes=up_genes, down_genes=down_genes, sample_source=sample_source)  # type: ignore[arg-type]


@mcp.tool()
def nephro_predict_metabolic_risk_dna(
    sample_id: str = "HG00403",
    ancestry: str = "EAS",
    age: float | None = None,
    bmi: float | None = None,
) -> dict:
    """CG-MetaFormer Track-G germline DNA baseline risk + optional age/BMI calibration."""
    demo = {k: v for k, v in (("age", age), ("bmi", bmi)) if v is not None}
    return get_glycolipid_engine().predict_dna(sample_id=sample_id, ancestry=ancestry, demographics=demo or None)  # type: ignore[arg-type]


@mcp.tool()
def nephro_dual_benefit_rescue(focus_module: str | None = None, max_tdiki_tier: str = "Moderate", top_k: int = 15) -> dict:
    """Co-screen 6,163 renal-active drugs uniting RTPS reversal, CG-MetaFormer risk reduction, and T-DIKI safety."""
    return get_glycolipid_engine().screen_dual_benefit_rescue(focus_module=focus_module, max_tdiki_tier=max_tdiki_tier, top_k=top_k)


@mcp.tool()
def nephro_audit_admet_41(compounds: list[str]) -> dict:
    """Audit compounds across 41 ADMET endpoints (hERG, DILI, AMES, ClinTox, CYP3A4, Solubility, PAINS)."""
    return audit_admet_41(compounds)


@mcp.tool()
def nephro_target_pocket_and_stereo_gate(target_symbol: str, compounds: list[str] | None = None) -> dict:
    """Inspect crystal/AlphaFold pocket QC gates + 27-char stereochemical & LOF/GOF direction checks."""
    return {
        "pocket_qc": inspect_target_structure_and_pockets(target_symbol),
        "stereo_direction": check_stereo_and_direction(target_symbol, compound_tokens=compounds),
    }


@mcp.tool()
def nephro_me_better_compare(target_symbol: str, candidate: str | None = None, reference: str | None = None) -> dict:
    """Compare target screening lead vs clinical reference drug across Vina, LE, T-DIKI v3, and 41-ADMET."""
    try:
        return compare_me_better_vs_clinical_ref(target_symbol, candidate=candidate, reference=reference)
    except LookupError as exc:
        return {"error": str(exc)}


def main():
    transport = os.environ.get("NEPHRO_MCP_TRANSPORT", "stdio")
    if transport == "stdio":
        mcp.run(transport="stdio")
    else:
        mcp.run(transport="streamable-http",
                host=os.environ.get("NEPHRO_MCP_HOST", "0.0.0.0"),
                port=int(os.environ.get("NEPHRO_MCP_PORT", "8092")))


if __name__ == "__main__":
    main()
