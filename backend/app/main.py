"""RenalKB–NephroAgent REST API (OpenAPI 3.1 via FastAPI) + unified MCP & static UI."""
import asyncio
from contextlib import asynccontextmanager
import hashlib
import json
import os
import threading
import uuid
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import quote
from typing import Dict, List, Optional

import numpy as np
import pandas as pd
from fastapi import FastAPI, HTTPException, Request
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import FileResponse, RedirectResponse, StreamingResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field
from starlette.datastructures import MutableHeaders
from starlette.middleware.gzip import GZipMiddleware
from starlette.routing import Route

from .agent import route as agent_route, summarize as agent_summarize
from .agent_runner import run_agent
from .core.store import get_store
from .engine import tdiki as tdiki_explain
from .engine.compare import compare_compounds
from .engine.literature import search_clinical_trials, search_kidney_literature
from .engine.lookup import (
    clean_record_dict,
    expand_kidney_network,
    get_target_genetics,
    structure_similarity_search,
    target_mimicry_top,
)
from .engine.scoring import score_pathway_tf, score_signature
from .model_policy import get_policy
from .rate_limit import check_llm_quota, extract_client_ip
from .react_agent import execute_agent_stream
from .session_store import delete_session, load_session
from .skills_loader import list_skills

_MOUNT_MCP = os.environ.get("NEPHRO_MOUNT_MCP", "0") == "1"
_STATIC_DIR = os.environ.get("NEPHRO_STATIC_DIR", "").strip()
_COMPUTE_LOCK = threading.Lock()


@asynccontextmanager
async def lifespan(app: FastAPI):
    if _MOUNT_MCP:
        from .mcp_server import mcp
        async with mcp.session_manager.run():
            yield
    else:
        yield


class _SelectiveGZipAndCacheMiddleware:
    """Compress API/HTML/CSS/JS/SVG while bypassing /mcp streams & .gz downloads."""

    def __init__(self, app):
        self.app = app
        self.gzip_app = GZipMiddleware(app, minimum_size=512)

    async def __call__(self, scope, receive, send):
        if scope["type"] != "http":
            await self.app(scope, receive, send)
            return
        path = scope.get("path", "")
        if (
            path == "/mcp"
            or path.startswith("/mcp/")
            or path == "/api/v1/agent/stream"
            or (path.startswith("/downloads/") and path != "/downloads/")
        ):
            await self.app(scope, receive, send)
            return
        method = scope.get("method", "GET")

        async def send_with_cache(message):
            if message["type"] == "http.response.start" and method == "GET":
                headers = MutableHeaders(scope=message)
                if "cache-control" not in headers:
                    ctype = headers.get("content-type", "")
                    if path.startswith("/_next/static/"):
                        headers["cache-control"] = "public, max-age=31536000, immutable"
                    elif path.endswith(".svg"):
                        headers["cache-control"] = "public, max-age=86400"
                    elif "text/html" in ctype:
                        headers["cache-control"] = "no-cache"
            await send(message)

        await self.gzip_app(scope, receive, send_with_cache)


app = FastAPI(title="RenalKB–NephroAgent API", version="2.0.0", lifespan=lifespan)
app.add_middleware(_SelectiveGZipAndCacheMiddleware)
app.add_middleware(CORSMiddleware, allow_origins=["*"], allow_methods=["*"],
                   allow_headers=["*"])

_DOWNLOADS_DIR = get_store().store / "downloads"


@app.get("/downloads/{filename}")
def download_file(filename: str):
    base = _DOWNLOADS_DIR.resolve()
    target = (base / filename).resolve()
    if target.parent != base or not target.is_file():
        raise HTTPException(status_code=404, detail="download not found")
    return FileResponse(path=str(target), filename=target.name)

if _MOUNT_MCP:
    from .mcp_server import create_mcp_asgi_app
    _mcp_sub = create_mcp_asgi_app("/mcp")
    for _r in _mcp_sub.routes:
        if getattr(_r, "path", None) == "/mcp":
            app.router.routes.append(_r)
            app.router.routes.append(Route("/mcp/", endpoint=_r.endpoint,
                                           methods=getattr(_r, "methods", None)))


class SignatureRequest(BaseModel):
    up_genes: List[str] = Field(default_factory=list)
    down_genes: List[str] = Field(default_factory=list)
    context: str = "pan"
    gene_tier: str = "all"
    kidney_compartment: Optional[str] = None
    weights: Dict = Field(default_factory=dict)
    filters: Dict = Field(default_factory=dict)
    unbiased_discovery: bool = False
    human_genetic_support_only: bool = False
    top_k: int = 50


class NetworkExpandRequest(BaseModel):
    genes: List[str]
    context: str = "kidney"
    min_prob: float = 0.65
    top_k: int = 25


class PathwayRequest(BaseModel):
    targets: Dict[str, float]
    top_k: int = 20


class StructureRequest(BaseModel):
    smiles: Optional[str] = None
    pert_id: Optional[str] = None
    top_k: int = 20


class AgentRequest(BaseModel):
    text: str
    use_llm: bool = True


class AgentRunRequest(BaseModel):
    text: str
    use_llm: bool = False


class AgentStreamRequest(BaseModel):
    text: str
    session_id: Optional[str] = None
    mode: str = "auto"
    skill_id: Optional[str] = None
    include_literature: bool = True
    attachments: Optional[Dict] = None


class TdikiScoreRequest(BaseModel):
    smiles: List[str] = Field(..., min_length=1, max_length=20)
    compound_ids: Optional[List[str]] = None


class MetabolicRnaRequest(BaseModel):
    up_genes: List[str] = Field(default_factory=list)
    down_genes: List[str] = Field(default_factory=list)
    expression_map: Optional[Dict[str, float]] = None
    input_format: str = "deg"
    sample_source: str = "kidney_biopsy"
    age: Optional[float] = None
    sex: Optional[str] = None
    bmi: Optional[float] = None


class MetabolicDnaRequest(BaseModel):
    variants_text: Optional[str] = None
    sample_id: str = "HG00403"
    ancestry: str = "EAS"
    age: Optional[float] = None
    sex: Optional[str] = None
    bmi: Optional[float] = None


class DualRescueRequest(BaseModel):
    stage: Optional[str] = None
    focus_module: Optional[str] = None
    min_rtps: float = 20.0
    min_risk_reduction: float = 0.15
    max_tdiki_tier: str = "Moderate"
    approved_only: bool = False
    top_k: int = 20


class AdmetAuditRequest(BaseModel):
    compounds: List[str] = Field(default_factory=list)
    smiles: List[str] = Field(default_factory=list)


class LiteratureSearchRequest(BaseModel):
    entity: str
    disease_context: str = "kidney disease"
    include_safety: bool = True
    max_papers: int = 6
    include_trials: bool = True


class CompareRequest(BaseModel):
    tokens: List[str]


class SummarizeRequest(BaseModel):
    results: Dict
    question: str = ""
    use_llm: bool = True


@app.get("/health")
def health():
    store = get_store()
    return {"status": "ok",
            "version": "2.0.0",
            "agent_version": "2.0.0",
            "llm_configured": bool(os.environ.get("DEEPSEEK_API_KEY", "").strip()),
            "mode": "lite" if store.is_lite else "full",
            "mcp_mounted": _MOUNT_MCP,
            "compounds": int(len(store.cp_index)),
            "matrices": ["pan", "renal_epi", "renal_endo", "renal_immune"]}


def persist_job(store, sop_id, params, result, llm_used=0):
    job_id = uuid.uuid4().hex
    try:
        con = store.db()
        con.execute(
            "INSERT INTO job_provenance (job_id, created_at, query_modality, sop_id,"
            " params_json, input_hash, result_summary_json, llm_used)"
            " VALUES (?,?,?,?,?,?,?,?)",
            (job_id, datetime.now(timezone.utc).isoformat(), "transcriptome", sop_id,
             json.dumps(params, ensure_ascii=False, default=str),
             result.get("provenance", {}).get("input_hash", ""),
             json.dumps({"n_results": len(result.get("results", []))}), int(llm_used)))
        con.commit()
        con.close()
    except Exception:
        pass
    return job_id


@app.post("/api/v1/query/signature")
def query_signature(req: SignatureRequest):
    filters = dict(req.filters or {})
    if req.unbiased_discovery:
        filters["unbiased_discovery"] = True
    if req.human_genetic_support_only:
        filters["human_genetic_support_only"] = True
    try:
        with _COMPUTE_LOCK:
            result = score_signature(req.up_genes, req.down_genes, context=req.context,
                                     gene_tier=req.gene_tier,
                                     compartment=req.kidney_compartment,
                                     weights=req.weights, filters=filters,
                                     top_k=req.top_k)
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc))
    result["job_id"] = persist_job(get_store(), "SOP-1", req.model_dump(), result)
    return result


@app.post("/api/v1/query/pathway-tf")
def query_pathway_tf(req: PathwayRequest):
    try:
        with _COMPUTE_LOCK:
            result = score_pathway_tf(req.targets, top_k=req.top_k)
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc))
    result["job_id"] = persist_job(get_store(), "SOP-3", req.model_dump(), result)
    return result


@app.get("/api/v1/compound/{token}")
def compound_profile(token: str, top_genes: int = 12):
    store = get_store()
    comp = store.get_compound_detail(token)
    if comp is None:
        raise HTTPException(status_code=404, detail="compound not found")
    pid = comp["pert_id"]
    row = int(comp["matrix_row_idx"])
    genes = store.genes

    if store.is_lite:
        tg = store.lite_top_genes()
        k = min(int(top_genes), tg["up_idx"].shape[1])
        up = [{"symbol": genes["symbol"].iloc[int(tg["up_idx"][row, j])],
               "z": float(tg["up_z"][row, j])} for j in range(k)]
        dn = [{"symbol": genes["symbol"].iloc[int(tg["dn_idx"][row, j])],
               "z": float(tg["dn_z"][row, j])} for j in range(k)]
    else:
        matrix = store.matrix("pan")
        profile = np.asarray(matrix[row])
        order = np.argsort(-profile)
        up = [{"symbol": genes["symbol"].iloc[i], "z": float(profile[i])}
              for i in order[:top_genes]]
        dn = [{"symbol": genes["symbol"].iloc[i], "z": float(profile[i])}
              for i in order[::-1][:top_genes]]

    brothers = store.compounds[store.compounds["inchikey14"] == comp.get("inchikey14")]
    con = store.db()
    try:
        targets = pd.read_sql(
            "SELECT target_symbol, entrez_id, moa FROM drug_targets WHERE pert_id = ?",
            con, params=(pid,)).to_dict("records")
    finally:
        con.close()
    expr = store.kidney_expression
    tgen_map = {}
    con2 = store.db()
    try:
        if targets:
            eids = [str(t.get("entrez_id")) for t in targets if t.get("entrez_id")]
            if eids and con2.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='target_genetics_human'").fetchone():
                ph = ",".join("?" for _ in eids)
                tg_rows = pd.read_sql(
                    f"SELECT entrez_id, scorecard_tier, scorecard_score, consensus_risk_dir, gnomad_loeuf, has_mendelian_renal_disease FROM target_genetics_human WHERE entrez_id IN ({ph})",
                    con2, params=eids,
                )
                tgen_map = tg_rows.set_index("entrez_id").to_dict("index")
    finally:
        con2.close()
    for t in targets:
        key = str(t.get("entrez_id"))
        if key in expr.index:
            t.update(clean_record_dict(expr.loc[key]))
        if key in tgen_map:
            t.update(clean_record_dict(tgen_map[key]))

    gc_info = {}
    gc_df = store.genetic_causal_cp
    if pid in gc_df.index:
        gc_info = clean_record_dict(gc_df.loc[pid])

    func = {}
    if store.is_lite:
        fblk = store.lite_func_block("pan")
        f_row = row
        for name, prefix in (("progeny", "pw"), ("collectri", "tf"), ("renal_modules", "mod")):
            cols = [f"{prefix}_{c}" for c in fblk[f"{name}_cols"]]
            vals = fblk[f"{name}_raw"][f_row].astype(float)
            s = pd.Series(vals, index=cols)
            func[name] = (s.sort_values(ascending=False).head(10).round(3).to_dict()
                          if name == "renal_modules" else s.round(3).to_dict())
    else:
        for name in ("progeny", "collectri", "renal_modules"):
            frame = store.func_matrix(name)
            if pid in frame.index:
                vals = frame.loc[pid].astype(float)
                func[name] = (vals.sort_values(ascending=False).head(10).round(3)
                              .to_dict()) if name == "renal_modules" else vals.round(3).to_dict()

    return {
        "compound": json.loads(comp.to_frame().T.to_json(orient="records"))[0],
        "scaffold_siblings": brothers["pert_id"].tolist(),
        "top_up_genes": up, "top_down_genes": dn,
        "targets": targets, "functional_activity": func,
        "genetic_causal": gc_info,
        "tdiki": {"prob": float(comp.get("tdiki_prob") or 0),
                  "tier": comp.get("tdiki_tier") or "NA",
                  "struct": None if pd.isna(comp.get("tdiki_struct")) else float(comp.get("tdiki_struct")),
                  "tx": None if pd.isna(comp.get("tdiki_tx")) else float(comp.get("tdiki_tx")),
                  "score_3d": None if pd.isna(comp.get("tdiki_3d")) else float(comp.get("tdiki_3d")),
                  "transporter": None if pd.isna(comp.get("tdiki_transporter")) else float(comp.get("tdiki_transporter")),
                  "uncert": None if pd.isna(comp.get("tdiki_uncert")) else float(comp.get("tdiki_uncert")),
                  "ad_sim": None if pd.isna(comp.get("tdiki_ad_sim")) else float(comp.get("tdiki_ad_sim")),
                  "in_domain": None if pd.isna(comp.get("tdiki_in_domain")) else int(comp.get("tdiki_in_domain")),
                  "diril_label": None if pd.isna(comp.get("diril_label")) else int(comp["diril_label"])},
    }


@app.get("/api/v1/compound/{token}/explain")
def compound_explain(token: str, top_n: int = 10):
    store = get_store()
    comp = store.find_compound(token)
    if comp is None:
        raise HTTPException(status_code=404, detail="compound not found")
    try:
        return tdiki_explain.explain(comp["pert_id"], top_n=top_n)
    except Exception as exc:
        raise HTTPException(status_code=503, detail=f"explanation unavailable: {exc}")


@app.get("/api/v1/target/{symbol}")
def target_profile(symbol: str, top_k: int = 50):
    store = get_store()
    hgene = store.resolve_human_gene(symbol)
    if hgene is None:
        raise HTTPException(status_code=404, detail="gene not found")
    eid = str(hgene["entrez_id"])
    hgnc_sym = str(hgene["hgnc_symbol"])
    in_l1000 = int(hgene.get("in_l1000") or 0) == 1
    gene_dict = clean_record_dict(hgene)
    gene_dict["symbol"] = hgnc_sym
    if in_l1000 and hgene.get("l1000_col_idx") is not None:
        col = int(hgene["l1000_col_idx"])
        if 0 <= col < len(store.genes):
            g_row = clean_record_dict(store.genes.iloc[col])
            g_row.update({k: v for k, v in gene_dict.items() if v is not None})
            gene_dict = g_row

    expr = store.kidney_expression
    expression = clean_record_dict(expr.loc[eid]) if eid in expr.index else {}

    con = store.db()
    try:
        drugs = pd.read_sql(
            "SELECT pert_id, target_symbol, moa FROM drug_targets "
            "WHERE entrez_id = ? OR UPPER(target_symbol) = ?",
            con, params=(eid, hgnc_sym.upper()))
        if store.is_lite:
            ko_rows = pd.read_sql(
                "SELECT pert_id, pert_type, n_sigs FROM perturbations_genetic "
                "WHERE target_entrez_id = ? OR UPPER(pert_iname) = ?",
                con, params=(eid, hgnc_sym.upper())).to_dict("records")
        else:
            genetic = store.genetic_index_map()
            ko = genetic[genetic["pert_iname"].fillna("").str.upper() == hgnc_sym.upper()]
            ko_rows = ko[["pert_id", "pert_type", "n_sigs"]].to_dict("records")
    finally:
        con.close()

    if len(drugs):
        drugs = drugs.drop_duplicates("pert_id").copy()
        cp = store.compounds[~store.compounds.index.duplicated(keep="first")]
        drugs["pert_iname"] = drugs["pert_id"].map(cp["pert_iname"])
        drugs["clinical_phase"] = drugs["pert_id"].map(cp["clinical_phase"])

    mimic = []
    if in_l1000 or len(ko_rows) > 0:
        with _COMPUTE_LOCK:
            mimic = target_mimicry_top(hgnc_sym, top_k=top_k)

    genetics_data = {}
    try:
        genetics_data = get_target_genetics(hgnc_sym, top_k_coloc=25, top_k_mimic=0)
    except Exception:
        pass

    return {"gene": gene_dict, "kidney_expression": expression,
            "genetics": genetics_data.get("genetics", {}),
            "trait_colocalisations": genetics_data.get("trait_colocalisations", []),
            "clinical_reference_drugs": genetics_data.get("clinical_reference_drugs", []),
            "targeting_drugs": json.loads(drugs.to_json(orient="records")),
            "genetic_perturbations": ko_rows,
            "mimicking_compounds": mimic}


@app.get("/api/v1/target/{symbol}/genetics")
def target_genetics(symbol: str):
    try:
        with _COMPUTE_LOCK:
            return get_target_genetics(symbol)
    except LookupError as exc:
        raise HTTPException(status_code=404, detail=str(exc))


@app.post("/api/v1/network/expand")
def network_expand(req: NetworkExpandRequest):
    try:
        return expand_kidney_network(
            genes=req.genes, context=req.context, min_prob=req.min_prob, top_k=req.top_k
        )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc))
    except RuntimeError as exc:
        raise HTTPException(status_code=503, detail=str(exc))


@app.post("/api/v1/similarity/structure")
def similarity(req: StructureRequest):
    try:
        with _COMPUTE_LOCK:
            results = structure_similarity_search(
                smiles=req.smiles, pert_id=req.pert_id, top_k=req.top_k
            )
    except LookupError as exc:
        raise HTTPException(status_code=404, detail=str(exc))
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc))
    except NotImplementedError as exc:
        raise HTTPException(status_code=501, detail=str(exc))
    return {"results": results}


@app.get("/api/v1/cases")
def list_cases(case_tier: Optional[str] = None):
    store = get_store()
    con = store.db()
    try:
        frame = pd.read_sql("SELECT * FROM renal_case_studies", con)
    finally:
        con.close()
    if case_tier and "case_tier" in frame.columns:
        frame = frame[frame["case_tier"] == case_tier]
    return {"cases": json.loads(frame.to_json(orient="records"))}


@app.get("/api/v1/cases/{case_id}")
def get_case(case_id: str, context: str = "pan"):
    store = get_store()
    con = store.db()
    try:
        frame = pd.read_sql("SELECT * FROM renal_case_studies WHERE case_id = ?",
                            con, params=(case_id,))
    finally:
        con.close()
    if frame.empty:
        raise HTTPException(status_code=404, detail="case not found")
    row = frame.iloc[0]
    up = json.loads(row["up_genes_json"])
    down = json.loads(row["down_genes_json"])
    disease_code = row["disease_code"] if "disease_code" in row.index else None
    with _COMPUTE_LOCK:
        result = score_signature(up, down, context=context,
                                 disease=disease_code,
                                 compartment=row["compartment"], top_k=25)
    result["case"] = json.loads(frame.to_json(orient="records"))[0]
    result["job_id"] = persist_job(get_store(), "SOP-6", {"case_id": case_id, "context": context}, result)
    return result


def get_case_filtered(case_id: str, filters: Dict = None, top_k: int = 15, context: str = "pan"):
    store = get_store()
    con = store.db()
    try:
        frame = pd.read_sql("SELECT * FROM renal_case_studies WHERE case_id = ?",
                            con, params=(case_id,))
    finally:
        con.close()
    if frame.empty:
        raise HTTPException(status_code=404, detail="case not found")
    row = frame.iloc[0]
    up = json.loads(row["up_genes_json"])
    down = json.loads(row["down_genes_json"])
    disease_code = row["disease_code"] if "disease_code" in row.index else None
    with _COMPUTE_LOCK:
        result = score_signature(up, down, context=context,
                                 disease=disease_code,
                                 compartment=row["compartment"],
                                 filters=filters or {},
                                 top_k=top_k)
    result["case"] = json.loads(frame.to_json(orient="records"))[0]
    result["job_id"] = persist_job(get_store(), "SOP-6", {"case_id": case_id, "filters": filters or {}}, result)
    return result


_AGENT_TOOLS = {
    "signature": lambda **kw: query_signature(SignatureRequest(**kw)),
    "pathway": lambda **kw: query_pathway_tf(PathwayRequest(**kw)),
    "compound": compound_profile,
    "explain": compound_explain,
    "target": target_profile,
    "target_genetics": target_genetics,
    "network_expand": lambda **kw: network_expand(NetworkExpandRequest(**kw)),
    "structure": lambda **kw: similarity(StructureRequest(**kw)),
    "list_cases": list_cases,
    "case": get_case,
    "case_filtered": get_case_filtered,
    "compare": compare_compounds,
    "find_compound": lambda tok: get_store().find_compound(tok),
}


@app.post("/api/v1/agent/route")
def api_agent_route(req: AgentRequest):
    return agent_route(req.text, use_llm=req.use_llm)


@app.post("/api/v1/agent/run")
def api_agent_run(req: AgentRunRequest):
    return run_agent(req.text, use_llm=req.use_llm, tools=_AGENT_TOOLS)


@app.get("/api/v1/agent/skills")
def api_agent_skills():
    return {
        "skills": list_skills(),
        "policy": get_policy().as_public_dict(),
    }


@app.get("/api/v1/agent/status")
def api_agent_status(request: Request):
    client_ip = extract_client_ip(request)
    policy = get_policy()
    return {
        "version": "2.0.0",
        "llm_configured": bool(os.environ.get("DEEPSEEK_API_KEY", "").strip()),
        "model": policy.model,
        "quota": check_llm_quota(client_ip),
        "literature_primary": "Europe PMC",
        "literature_fallback": "NCBI PubMed",
        "clinical_trials": "ClinicalTrials.gov v2",
        "skills_count": len(list_skills()),
        "engines": ["RTPS", "T-DIKI v3", "CG-MetaFormer", "Target-Guided 41-ADMET"],
    }


@app.get("/api/v1/agent/session/{session_id}")
def api_get_session(session_id: str):
    return load_session(session_id)


@app.delete("/api/v1/agent/session/{session_id}")
def api_delete_session(session_id: str):
    return {"deleted": delete_session(session_id), "session_id": session_id}


def _sse_frame(event_name: str, data: dict) -> bytes:
    payload = json.dumps(data, ensure_ascii=False, default=str)
    return f"event: {event_name}\ndata: {payload}\n\n".encode("utf-8")


@app.post("/api/v1/agent/stream")
async def api_agent_stream(req: AgentStreamRequest, request: Request):
    client_ip = extract_client_ip(request)
    loop = asyncio.get_running_loop()
    queue: asyncio.Queue = asyncio.Queue()
    cancel_event = threading.Event()
    sentinel = object()

    def emit(ev: str, payload: dict):
        loop.call_soon_threadsafe(queue.put_nowait, (ev, payload))

    def worker():
        try:
            execute_agent_stream(
                query=req.text,
                tools=_AGENT_TOOLS,
                emit=emit,
                session_id=req.session_id,
                mode=req.mode,
                skill_id=req.skill_id,
                include_literature=req.include_literature,
                client_ip=client_ip,
                cancel_event=cancel_event,
                attachments=req.attachments,
            )
        except Exception as exc:
            emit("error", {"message": str(exc)[:240]})
        finally:
            loop.call_soon_threadsafe(queue.put_nowait, sentinel)

    thread = threading.Thread(target=worker, daemon=True)
    thread.start()

    async def event_generator():
        try:
            while True:
                if await request.is_disconnected():
                    cancel_event.set()
                    break
                try:
                    item = await asyncio.wait_for(queue.get(), timeout=2.0)
                except asyncio.TimeoutError:
                    yield b": keepalive\n\n"
                    continue
                if item is sentinel:
                    break
                ev_name, data = item
                yield _sse_frame(ev_name, data)
        finally:
            cancel_event.set()

    return StreamingResponse(
        event_generator(),
        media_type="text/event-stream",
        headers={
            "Cache-Control": "no-cache",
            "Connection": "keep-alive",
            "X-Accel-Buffering": "no",
        },
    )


@app.post("/api/v1/literature/search")
def api_literature_search(req: LiteratureSearchRequest):
    try:
        lit = search_kidney_literature(
            req.entity,
            disease_context=req.disease_context,
            include_safety=req.include_safety,
            max_papers=req.max_papers,
        )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc))
    trials = None
    if req.include_trials:
        trials = search_clinical_trials(req.entity, condition=req.disease_context, max_trials=5)
    return {"literature": lit, "clinical_trials": trials}


@app.post("/api/v1/compounds/compare")
def api_compounds_compare(req: CompareRequest):
    try:
        return compare_compounds(req.tokens)
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc))
    except LookupError as exc:
        raise HTTPException(status_code=404, detail=str(exc))


@app.post("/api/v1/agent/summarize")
def api_agent_summarize(req: SummarizeRequest):
    return agent_summarize(req.results, req.question, use_llm=req.use_llm)


@app.post("/api/v1/tdiki/score")
def api_tdiki_score(req: TdikiScoreRequest):
    try:
        with _COMPUTE_LOCK:
            return tdiki_explain.score_smiles_tdiki(req.smiles, compound_ids=req.compound_ids)
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc))


@app.post("/api/v1/glycolipid/predict-rna")
def api_glycolipid_predict_rna(req: MetabolicRnaRequest):
    from .engine.glycolipid import get_glycolipid_engine
    demo = {}
    for k in ("age", "sex", "bmi"):
        v = getattr(req, k)
        if v is not None:
            demo[k] = v
    try:
        with _COMPUTE_LOCK:
            return get_glycolipid_engine().predict_rna(
                up_genes=req.up_genes,
                down_genes=req.down_genes,
                expression_map=req.expression_map,
                input_format=req.input_format,  # type: ignore[arg-type]
                sample_source=req.sample_source,  # type: ignore[arg-type]
                demographics=demo or None,
            )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc))


@app.post("/api/v1/glycolipid/predict-dna")
def api_glycolipid_predict_dna(req: MetabolicDnaRequest):
    from .engine.glycolipid import get_glycolipid_engine
    demo = {}
    for k in ("age", "sex", "bmi"):
        v = getattr(req, k)
        if v is not None:
            demo[k] = v
    try:
        with _COMPUTE_LOCK:
            return get_glycolipid_engine().predict_dna(
                variants_text=req.variants_text,
                sample_id=req.sample_id,
                ancestry=req.ancestry,  # type: ignore[arg-type]
                demographics=demo or None,
            )
    except (ValueError, FileNotFoundError) as exc:
        raise HTTPException(status_code=422, detail=str(exc))


@app.post("/api/v1/glycolipid/dual-rescue")
def api_glycolipid_dual_rescue(req: DualRescueRequest):
    from .engine.glycolipid import get_glycolipid_engine
    try:
        return get_glycolipid_engine().screen_dual_benefit_rescue(
            stage=req.stage,
            focus_module=req.focus_module,
            min_rtps=req.min_rtps,
            min_risk_reduction=req.min_risk_reduction,
            max_tdiki_tier=req.max_tdiki_tier,
            approved_only=req.approved_only,
            top_k=req.top_k,
        )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc))


@app.get("/api/v1/glycolipid/benchmarks")
def api_glycolipid_benchmarks():
    from .engine.glycolipid import get_glycolipid_engine
    return get_glycolipid_engine().get_benchmarks()


@app.post("/api/v1/admet/audit")
def api_admet_audit(req: AdmetAuditRequest):
    from .engine.drug_activity import audit_admet_41
    items: list = list(req.compounds or [])
    for idx, s in enumerate(req.smiles or [], 1):
        items.append({"compound_id": f"SMILES_{idx}", "smiles": s})
    if not items:
        raise HTTPException(status_code=422, detail="Provide compounds or smiles.")
    with _COMPUTE_LOCK:
        return audit_admet_41(items)


@app.get("/api/v1/drug-activity/overview")
def api_drug_activity_overview():
    from .engine.drug_activity import get_drug_activity_overview
    return get_drug_activity_overview()


@app.get("/api/v1/drug-activity/target/{symbol}")
def api_drug_activity_target(symbol: str):
    from .engine.drug_activity import (
        BENCHMARK_TARGETS,
        check_stereo_and_direction,
        compare_me_better_vs_clinical_ref,
        inspect_target_structure_and_pockets,
        query_target_screening_results,
    )
    sym = symbol.strip().upper()
    out = {
        "pocket_qc": inspect_target_structure_and_pockets(sym),
        "stereo_direction": check_stereo_and_direction(sym),
    }
    if sym in BENCHMARK_TARGETS:
        out["screening"] = query_target_screening_results(sym, top_k=20)
        out["me_better"] = compare_me_better_vs_clinical_ref(sym)
    return out


@app.get("/api/v1/drug-activity/structures/{filename}")
def api_drug_activity_structure_png(filename: str):
    from .engine.drug_activity import DA_DATA_DIR
    base = (DA_DATA_DIR / "structures").resolve()
    target = (base / filename).resolve()
    if target.parent != base or not target.is_file() or target.suffix.lower() != ".png":
        raise HTTPException(status_code=404, detail="structure image not found")
    return FileResponse(path=str(target), media_type="image/png")


_DOWNLOAD_CACHE = {}


@app.get("/api/v1/downloads")
def downloads():
    store = get_store()
    folder = store.store / "downloads"
    items = []
    for path in sorted(folder.glob("*")):
        if not path.is_file():
            continue
        key = str(path)
        if key not in _DOWNLOAD_CACHE:
            digest = hashlib.sha256()
            with open(path, "rb") as fh:
                for chunk in iter(lambda: fh.read(1 << 20), b""):
                    digest.update(chunk)
            _DOWNLOAD_CACHE[key] = digest.hexdigest()
        items.append({"file": path.name, "bytes": path.stat().st_size,
                      "sha256": _DOWNLOAD_CACHE[key],
                      "url": f"/downloads/{path.name}"})
    return {"downloads": items}


class ScreeningHitsLibraryRequest(BaseModel):
    pert_ids: List[str] = Field(..., min_length=1, max_length=10000)
    source_label: str = Field("upstream_screened_hits", max_length=120)


class ScreeningRunRequest(BaseModel):
    library_id: Optional[str] = None
    pert_ids: Optional[List[str]] = Field(None, max_length=10000)
    source_label: str = Field("upstream_screened_hits", max_length=120)
    target: str
    route: str = Field("known_target", pattern="^(known_target|novel_target)$")
    therapeutic_direction: Optional[str] = Field(None, pattern="^(enhance|inhibit|unknown)$")
    isoform: Optional[str] = None
    pdb_id: Optional[str] = None
    uniprot_id: Optional[str] = None
    chain: Optional[str] = None
    pocket_center: Optional[List[float]] = None
    pocket_size: Optional[List[float]] = None
    allow_network: bool = False
    allow_cofactor_strip: bool = False
    refine_top_k: int = Field(50, ge=1, le=500)
    workers: int = Field(4, ge=1, le=8)
    queue: str = "debug"
    submit_pbs: bool = False


@app.get("/api/v1/target/{symbol}/mechanism-edges")
def api_target_mechanism_edges(symbol: str):
    from .engine.lookup import get_target_mechanism_edges, get_target_therapeutic_direction
    try:
        return {
            "therapeutic_direction": get_target_therapeutic_direction(symbol),
            **get_target_mechanism_edges(symbol),
        }
    except LookupError as exc:
        raise HTTPException(status_code=404, detail=str(exc))


@app.post("/api/v1/screening/libraries/from-hits")
def api_create_library_from_hits(req: ScreeningHitsLibraryRequest):
    from .engine.screening import build_library_from_pert_ids
    store = get_store()
    try:
        res = build_library_from_pert_ids(req.pert_ids, store=store, source_label=req.source_label)
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc))
    return {
        "library_id": res["library_id"],
        "filename": res["filename"],
        "format": res["format"],
        "input_sha256": res["input_sha256"],
        "accounting": res["accounting"],
        "source_type": res["source_type"],
        "source_label": res["source_label"],
        "n_requested": res["n_requested"],
        "n_resolved": res["n_resolved"],
        "unresolved_pert_ids": res["unresolved_pert_ids"],
        "missing_smiles_pert_ids": res["missing_smiles_pert_ids"],
        "suggested_targets": res["suggested_targets"],
    }


@app.post("/api/v1/screening/libraries")
async def api_upload_screening_library(request: Request):
    from fastapi import UploadFile
    from .engine.screening import (
        MAX_LIBRARY_RECORDS,
        get_libraries_root,
        ingest_and_standardize_library,
        validate_safe_id,
    )
    form = await request.form()
    up = form.get("file")
    if up is None or not hasattr(up, "read"):
        raise HTTPException(status_code=422, detail="Multipart 'file' upload required")
    raw_bytes = await up.read()
    if len(raw_bytes) == 0:
        raise HTTPException(status_code=422, detail="Uploaded file is empty")
    if len(raw_bytes) > 10 * 1024 * 1024:
        raise HTTPException(status_code=413, detail="Uploaded library exceeds 10 MB limit")

    orig_name = Path(getattr(up, "filename", "library.csv") or "library.csv").name
    ext = orig_name.split(".")[-1].lower() if "." in orig_name else "csv"
    if ext not in {"csv", "tsv", "txt", "smi", "smiles", "sdf"}:
        raise HTTPException(status_code=422, detail=f"Unsupported library format .{ext}")

    lib_id = validate_safe_id(f"lib_{uuid.uuid4().hex[:12]}", "library_id")
    lib_dir = get_libraries_root()
    dest = lib_dir / f"{lib_id}.{ext}"
    dest.write_bytes(raw_bytes)
    try:
        ing = ingest_and_standardize_library(dest, fmt=ext, max_records=MAX_LIBRARY_RECORDS)
    except Exception as exc:
        dest.unlink(missing_ok=True)
        raise HTTPException(status_code=422, detail=str(exc))

    return {
        "library_id": lib_id,
        "filename": orig_name,
        "format": ext,
        "input_sha256": ing["input_sha256"],
        "accounting": ing["accounting"],
    }


def _find_library_file(library_id: str) -> Path:
    from .engine.screening import get_libraries_root, validate_safe_id
    lid = validate_safe_id(library_id, "library_id")
    lib_dir = get_libraries_root().resolve()
    matches = sorted(p for p in lib_dir.glob(f"{lid}.*") if p.is_file())
    if not matches:
        raise HTTPException(status_code=404, detail=f"Library {lid} not found")
    return matches[0]


@app.post("/api/v1/screening/runs")
def api_create_screening_run(req: ScreeningRunRequest):
    """Register an isolated run_id manifest and optionally submit to PBS (NEVER runs docking inside uvicorn)."""
    import shutil
    import subprocess
    from .engine.screening import (
        atomic_write_json,
        compute_model_hashes,
        get_run_dir,
        init_or_validate_manifest,
        sha256_file,
        validate_safe_id,
    )

    from .engine.screening import build_library_from_pert_ids
    bridge_meta = None
    if req.library_id:
        lib_path = _find_library_file(req.library_id)
        source_type = "uploaded_external_library"
    elif req.pert_ids:
        try:
            bridge_meta = build_library_from_pert_ids(
                req.pert_ids, store=get_store(), source_label=req.source_label
            )
        except ValueError as exc:
            raise HTTPException(status_code=422, detail=str(exc))
        lib_path = Path(bridge_meta["library_path"])
        source_type = "upstream_screened_hits"
    else:
        raise HTTPException(status_code=422, detail="Either library_id or pert_ids must be provided")
    run_id = validate_safe_id(f"run_{uuid.uuid4().hex[:12]}", "run_id")
    run_dir = get_run_dir(run_id)
    run_dir.mkdir(parents=True, exist_ok=True)

    params = {
        "target": req.target.strip(),
        "route": req.route,
        "species": "Homo sapiens",
        "isoform": req.isoform,
        "therapeutic_direction_override": req.therapeutic_direction,
        "pdb": None,
        "pdb_id": req.pdb_id.upper() if req.pdb_id else None,
        "uniprot_id": req.uniprot_id.upper() if req.uniprot_id else None,
        "chain": req.chain,
        "pocket_center": req.pocket_center,
        "pocket_size": req.pocket_size,
        "references": None,
        "activity_table": None,
        "coarse_exhaustiveness": 4,
        "refine_exhaustiveness": 8,
        "refine_top_k": int(req.refine_top_k),
        "max_pockets": 1,
        "allow_cofactor_strip": bool(req.allow_cofactor_strip),
        "seed": 20261119,
    }
    manifest = init_or_validate_manifest(
        run_id=run_id,
        route=req.route,
        target_query=req.target.strip(),
        params=params,
        input_sha256=sha256_file(lib_path),
        model_hashes=compute_model_hashes(),
        tool_versions={"submission_mode": "pbs" if req.submit_pbs else "queued_manual_cli", "library_source_type": source_type, "source_label": req.source_label if bridge_meta else None},
        resume=False,
    )

    root_dir = Path(__file__).resolve().parents[2]
    cli_parts = [
        "/public/home/dongb/miniforge3/envs/nephro_cadd/bin/python",
        str(root_dir / "scripts" / "screen_library.py"),
        "--run-id", run_id,
        "--target", req.target.strip(),
        "--route", req.route,
        "--library", str(lib_path.resolve()),
        "--workers", str(req.workers),
        "--refine-top-k", str(req.refine_top_k),
        "--resume",
    ]
    if req.therapeutic_direction:
        cli_parts.extend(["--therapeutic-direction", req.therapeutic_direction])
    if req.pdb_id:
        cli_parts.extend(["--pdb-id", req.pdb_id.upper()])
    if req.uniprot_id:
        cli_parts.extend(["--uniprot-id", req.uniprot_id.upper()])
    if req.chain:
        cli_parts.extend(["--chain", req.chain])
    if req.pocket_center:
        cli_parts.extend(["--pocket-center", ",".join(str(x) for x in req.pocket_center)])
    if req.pocket_size:
        cli_parts.extend(["--pocket-size", ",".join(str(x) for x in req.pocket_size)])
    if req.allow_network:
        cli_parts.append("--allow-network")
    if req.allow_cofactor_strip:
        cli_parts.append("--allow-cofactor-strip")
    cli_cmd = " ".join(cli_parts)

    pbs_job_id = None
    if req.submit_pbs and shutil.which("qsub"):
        pbs_script = run_dir / f"pbs_{run_id}.sh"
        runs_env = f"export NEPHRO_RUNS_DIR={os.environ['NEPHRO_RUNS_DIR']}\n" if os.environ.get("NEPHRO_RUNS_DIR") else ""
        pbs_script.write_text(
            f"#!/bin/bash\n#PBS -N rkb_{run_id[:10]}\n#PBS -q {req.queue}\n"
            f"#PBS -l nodes=1:ppn={req.workers},walltime=02:00:00\n"
            f"#PBS -j oe\n#PBS -o {run_dir / 'pbs.log'}\n"
            f"cd {root_dir}\n{runs_env}{cli_cmd}\n",
            encoding="utf-8",
        )
        cp = subprocess.run(["qsub", str(pbs_script)], capture_output=True, text=True, check=False, timeout=20)
        if cp.returncode == 0:
            pbs_job_id = cp.stdout.strip()
            manifest["overall_status"] = "queued"
            manifest["pbs_job_id"] = pbs_job_id
        else:
            manifest["overall_status"] = "queued_manual_cli"
            manifest["pbs_submit_error"] = (cp.stderr or cp.stdout)[:240]
    else:
        manifest["overall_status"] = "queued_manual_cli"

    manifest["cli_command"] = cli_cmd
    atomic_write_json(run_dir / "manifest.json", manifest)
    return {
        "run_id": run_id,
        "library_id": bridge_meta["library_id"] if bridge_meta else req.library_id,
        "source_type": source_type,
        "status": manifest["overall_status"],
        "pbs_job_id": pbs_job_id,
        "cli_command": cli_cmd,
        "manifest": manifest,
    }


@app.get("/api/v1/screening/runs/{run_id}")
def api_get_screening_run(run_id: str):
    from .engine.screening import get_run_dir
    try:
        rdir = get_run_dir(run_id)
    except (ValueError, PermissionError) as exc:
        raise HTTPException(status_code=422, detail=str(exc))
    mpath = rdir / "manifest.json"
    if not mpath.exists():
        raise HTTPException(status_code=404, detail=f"Screening run {run_id} not found")
    return json.loads(mpath.read_text(encoding="utf-8"))


@app.get("/api/v1/screening/runs/{run_id}/results")
def api_get_screening_results(run_id: str, offset: int = 0, limit: int = 25):
    from .engine.screening import get_run_dir
    try:
        rdir = get_run_dir(run_id)
    except (ValueError, PermissionError) as exc:
        raise HTTPException(status_code=422, detail=str(exc))
    rpath = rdir / "results.json"
    if not rpath.exists():
        mpath = rdir / "manifest.json"
        if mpath.exists():
            m = json.loads(mpath.read_text(encoding="utf-8"))
            return {"run_id": run_id, "overall_status": m.get("overall_status"), "results_ready": False, "hits": [], "total_hits": 0}
        raise HTTPException(status_code=404, detail=f"Screening run {run_id} not found")
    data = json.loads(rpath.read_text(encoding="utf-8"))
    comp = data.get("comparison") or {}
    hits = comp.get("hits") or []
    off = max(0, int(offset))
    lim = max(1, min(100, int(limit)))
    return {
        "run_id": data.get("run_id"),
        "overall_status": data.get("overall_status"),
        "results_ready": True,
        "blocking_reasons": data.get("blocking_reasons") or [],
        "accounting": data.get("accounting") or {},
        "target_context": data.get("target_context") or {},
        "structure_summary": data.get("structure_summary") or {},
        "total_hits": len(hits),
        "offset": off,
        "limit": lim,
        "hits": hits[off: off + lim],
        "reference_benchmarks": comp.get("reference_benchmarks") or [],
    }


@app.get("/api/v1/screening/runs/{run_id}/download/{artifact}")
def api_download_screening_artifact(run_id: str, artifact: str):
    from .engine.screening import resolve_run_artifact
    try:
        target = resolve_run_artifact(run_id, artifact)
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc))
    except PermissionError as exc:
        raise HTTPException(status_code=403, detail=str(exc))
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc))
    return FileResponse(path=str(target), filename=target.name)


if _STATIC_DIR and Path(_STATIC_DIR).is_dir():
    _static_root = Path(_STATIC_DIR)

    @app.get("/compound/{token}")
    def _redirect_compound(token: str):
        static_file = _static_root / "compound" / token
        if static_file.is_file():
            return FileResponse(str(static_file))
        return RedirectResponse(url=f"/compound/?id={quote(token, safe='')}")

    @app.get("/target/{symbol}")
    def _redirect_target(symbol: str):
        static_file = _static_root / "target" / symbol
        if static_file.is_file():
            return FileResponse(str(static_file))
        return RedirectResponse(url=f"/target/?symbol={quote(symbol, safe='')}")

    @app.get("/downloads")
    @app.get("/downloads/")
    def _downloads_page():
        return FileResponse(str(Path(_STATIC_DIR) / "downloads" / "index.html"))

    app.mount("/", StaticFiles(directory=_STATIC_DIR, html=True), name="static_ui")
