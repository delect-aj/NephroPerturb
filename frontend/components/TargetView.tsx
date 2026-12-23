"use client";
import { useEffect, useMemo, useState } from "react";
import Link from "next/link";
import { HorizontalBarChart } from "@/components/Chart";
import { useAgent } from "@/components/AgentContext";
import { apiJson } from "@/lib/api";

const LABELS: Record<string, string> = {
  sc_pt: "Proximal tubule (PT)",
  sc_tal: "Thick ascending limb (TAL)",
  sc_dct: "Distal convoluted tubule (DCT)",
  sc_cd: "Collecting duct (CD)",
  sc_podocyte: "Podocyte",
  sc_endo: "Endothelium",
  sc_immune: "Immune",
  hpa_kidney_ntpm: "HPA kidney (nTPM)",
  gtex_cortex_tpm: "GTEx cortex (TPM)",
  gtex_medulla_tpm: "GTEx medulla (TPM)",
};

export default function TargetView({ symbol }: { symbol: string }) {
  const { fill } = useAgent();
  const [data, setData] = useState<any>(null);
  const [netData, setNetData] = useState<any>(null);
  const [netCtx, setNetCtx] = useState("all");
  const [error, setError] = useState("");
  const [mechData, setMechData] = useState<any>(null);
  const [route, setRoute] = useState<"known_target" | "novel_target">("known_target");
  const [tdirOverride, setTdirOverride] = useState("");
  const [pdbId, setPdbId] = useState("");
  const [uniprotId, setUniprotId] = useState("");
  const [allowNetwork, setAllowNetwork] = useState(false);
  const [submitPbs, setSubmitPbs] = useState(false);
  const [libInfo, setLibInfo] = useState<any>(null);
  const [pertIdsInput, setPertIdsInput] = useState("");
  const [bridgeSource, setBridgeSource] = useState("upstream_screened_hits");
  const [runIdInput, setRunIdInput] = useState("");
  const [runStatus, setRunStatus] = useState<any>(null);
  const [runResults, setRunResults] = useState<any>(null);
  const [runOffset, setRunOffset] = useState(0);
  const [screenMsg, setScreenMsg] = useState("");
  const [screenBusy, setScreenBusy] = useState(false);

  useEffect(() => {
    if (!symbol) return;
    setData(null);
    setNetData(null);
    setError("");
    apiJson(`/api/v1/target/${encodeURIComponent(symbol)}`)
      .then(setData)
      .catch((e) => setError(String(e.message || e)));
    apiJson(`/api/v1/target/${encodeURIComponent(symbol)}/mechanism-edges`)
      .then(setMechData)
      .catch(() => setMechData(null));
  }, [symbol]);

  useEffect(() => {
    if (!symbol) return;
    apiJson("/api/v1/network/expand", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ genes: [symbol], context: netCtx, min_prob: 0.6, top_k: 12 }),
    })
      .then(setNetData)
      .catch(() => setNetData(null));
  }, [symbol, netCtx]);

  async function handleFromHitsBridge(tokens: string[], sourceLabel = "upstream_screened_hits") {
    const clean = tokens.map((s) => s.trim()).filter(Boolean);
    if (!clean.length) return;
    setScreenBusy(true);
    setScreenMsg("");
    try {
      const body = await apiJson("/api/v1/screening/libraries/from-hits", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ pert_ids: clean, source_label: sourceLabel }),
      });
      setLibInfo(body);
      setBridgeSource(sourceLabel);
      setPertIdsInput(clean.join(", "));
      setScreenMsg(
        `Bridged ${body.n_resolved}/${body.n_requested} upstream hits (${body.accounting?.n_unique_valid} valid unique) from ${sourceLabel}`
      );
    } catch (e: any) {
      setScreenMsg(String(e?.message || e));
    } finally {
      setScreenBusy(false);
    }
  }

  useEffect(() => {
    try {
      const params = new URLSearchParams(window.location.search);
      if (params.get("from_hits") === "1") {
        const raw = window.sessionStorage.getItem("nephro_bridged_hits");
        if (raw) {
          const parsed = JSON.parse(raw);
          if (Array.isArray(parsed?.pertIds) && parsed.pertIds.length > 0) {
            handleFromHitsBridge(parsed.pertIds, String(parsed.sourceLabel || "upstream_screened_hits"));
          }
        }
      }
    } catch {
      // ignore storage errors
    }
  }, [symbol]);

  async function handleLibraryUpload(file: File | null) {
    if (!file) return;
    setScreenBusy(true);
    setScreenMsg("");
    try {
      const fd = new FormData();
      fd.append("file", file);
      const res = await fetch("/api/v1/screening/libraries", { method: "POST", body: fd });
      const body = await res.json();
      if (!res.ok) throw new Error(body?.detail || `Upload failed (${res.status})`);
      setLibInfo(body);
      setScreenMsg(`Uploaded ${body.filename} (${body.accounting?.n_unique_valid}/${body.accounting?.n_input} valid unique)`);
    } catch (e: any) {
      setScreenMsg(String(e?.message || e));
    } finally {
      setScreenBusy(false);
    }
  }

  async function handleSubmitRun() {
    if (!libInfo?.library_id || !data?.gene?.symbol) return;
    setScreenBusy(true);
    setScreenMsg("");
    try {
      const body = await apiJson("/api/v1/screening/runs", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({
          library_id: libInfo.library_id,
          target: data.gene.symbol,
          route,
          therapeutic_direction: tdirOverride || null,
          pdb_id: pdbId.trim() || null,
          uniprot_id: uniprotId.trim() || null,
          allow_network: allowNetwork,
          submit_pbs: submitPbs,
          workers: 4,
        }),
      });
      setRunIdInput(body.run_id);
      setRunStatus(body.manifest);
      setRunResults(null);
      setScreenMsg(
        body.pbs_job_id
          ? `Submitted PBS job ${body.pbs_job_id} for run ${body.run_id}`
          : `Run ${body.run_id} queued for standalone CLI execution`
      );
    } catch (e: any) {
      setScreenMsg(String(e?.message || e));
    } finally {
      setScreenBusy(false);
    }
  }

  async function loadRunStatusAndResults(rid: string, offset = 0) {
    const clean = rid.trim();
    if (!clean) return;
    setScreenBusy(true);
    setScreenMsg("");
    try {
      const man = await apiJson(`/api/v1/screening/runs/${encodeURIComponent(clean)}`);
      setRunStatus(man);
      const res = await apiJson(`/api/v1/screening/runs/${encodeURIComponent(clean)}/results?offset=${offset}&limit=15`);
      setRunResults(res);
      setRunOffset(offset);
    } catch (e: any) {
      setScreenMsg(String(e?.message || e));
    } finally {
      setScreenBusy(false);
    }
  }

  const exprItems = useMemo(() => {
    if (!data?.kidney_expression) return [];
    return Object.entries(data.kidney_expression)
      .filter(([k, v]) => LABELS[k] && v != null)
      .map(([k, v]) => ({ label: LABELS[k], value: Number(v) || 0 }));
  }, [data]);

  if (error) return <div className="card">Gene not found: {error}</div>;
  if (!data) {
    return (
      <div className="card row">
        <span className="spinner" />
        <span className="muted">Loading target genetics...</span>
      </div>
    );
  }

  const g = data.genetics || {};
  const tsCls = data.tissue_specificity_class;
  const tsBadge =
    tsCls === "renal_enriched"
      ? "green"
      : tsCls === "ckm_shared"
      ? "blue"
      : tsCls === "low_renal_presence"
      ? "amber"
      : "grey";

  return (
    <>
      <div className="page-head">
        <h1>{data.gene.symbol}</h1>
        <span className="badge grey mono">Entrez {data.gene.entrez_id}</span>
        {data.gene.is_landmark === 1 && <span className="badge green">Landmark</span>}
        {data.gene.is_bing === 1 && <span className="badge blue">BING</span>}
        {tsCls && <span className={`badge ${tsBadge}`}>{tsCls}</span>}
        {g.scorecard_tier && g.scorecard_tier !== "None" && (
          <span className={`badge ${g.is_convergent_causal ? "green" : "blue"}`}>
            {g.scorecard_tier}
          </span>
        )}
        <span className="spacer" />
        <Link href={`/target-screening/?target=${encodeURIComponent(data.gene.symbol)}`} prefetch={false}>
          <button type="button" className="ghost mini">
            Pocket QC &amp; Screening →
          </button>
        </Link>
        <button
          type="button"
          className="ghost mini"
          onClick={() => fill(`Analyze ${data.gene.symbol} in kidney disease: check nephron expression, causal human genetics, pocket QC gate, top knockdown-mimicking drugs, lead safety, and literature evidence`, "target-to-lead")}
        >
          Ask Agent
        </button>
      </div>
      <div className="sub">{data.gene.title || `Target ${data.gene.symbol}`}</div>
      {data.renal_presence_warning && (
        <div
          className="card small"
          style={{ marginBottom: 12, borderColor: "#fcd34d", background: "#fffbeb", color: "#92400e" }}
        >
          Low basal renal presence in normal human kidney (`{tsCls}`): prioritize pathologic induction or systemic/immune mechanisms carefully.
        </div>
      )}

      <div className="grid cols-2">
        <div className="card">
          <h2>Pure-Human Causal Genetics &amp; Tolerance (Homo sapiens)</h2>
          <div className="kv">
            <div>Scorecard Tier / Score</div>
            <div>
              <strong>{g.scorecard_tier || "Unscored"}</strong>
              {g.scorecard_score != null ? ` (${Number(g.scorecard_score).toFixed(3)})` : ""}
            </div>
            <div>Human Evidence Layers</div>
            <div>{g.n_human_evidence_layers ?? "—"} / 7</div>
            <div>Kidney pQTL / Susztak cf-eQTL / meQTL</div>
            <div>
              pQTL: {g.has_human_kidney_pqtl ? "Yes" : "No"} · cf-eQTL: {g.has_cf_eqtl ? "Yes" : "No"} · meQTL: {g.has_meqtl_support ? "Yes" : "No"}
            </div>
            <div>Max Renal Coloc H4 / OT L2G</div>
            <div>
              {g.max_renal_coloc_h4 != null ? Number(g.max_renal_coloc_h4).toFixed(3) : "—"} /{" "}
              {g.max_ot_l2g_score != null ? Number(g.max_ot_l2g_score).toFixed(3) : "—"}
            </div>
            <div>Genetic Risk Polarity (Upreg)</div>
            <div>
              {g.consensus_risk_dir === 1
                ? "↑ Risk (+1: inhibition preferred)"
                : g.consensus_risk_dir === -1
                ? "↓ Protective (-1: activation preferred)"
                : "Neutral / Ambiguous (0)"}
            </div>
            <div>gnomAD LOEUF / Mendelian Renal</div>
            <div>
              {g.gnomad_loeuf != null ? Number(g.gnomad_loeuf).toFixed(3) : "—"}
              {g.gnomad_loeuf_caution && <span className="badge red" style={{ marginLeft: 6 }}>LoF Caution</span>}
              {" · "}
              {g.has_mendelian_renal_disease ? "Mendelian Yes" : "Mendelian No"}
            </div>
          </div>
          {g.mendelian_renal_phenotypes?.length ? (
            <div className="small muted" style={{ marginTop: 8 }}>
              Mendelian traits: {g.mendelian_renal_phenotypes.slice(0, 4).map((p: any) => p.label || p).join("; ")}
            </div>
          ) : null}
        </div>

        <div className="card">
          <div className="row" style={{ marginBottom: 8 }}>
            <h2 style={{ margin: 0 }}>Kidney Functional Network (HumanBase)</h2>
            <span className="spacer" />
            <select
              value={netCtx}
              onChange={(e) => setNetCtx(e.target.value)}
              style={{ width: "auto", padding: "3px 8px", fontSize: 12 }}
            >
              <option value="all">All Renal Contexts</option>
              <option value="kidney">Whole Kidney</option>
              <option value="renal_glomerulus">Glomerulus</option>
              <option value="renal_tubule">Renal Tubule</option>
              <option value="podocyte">Podocyte</option>
            </select>
          </div>
          {netData?.neighbors?.length ? (
            <div className="scroll" style={{ maxHeight: 240 }}>
              <table>
                <thead>
                  <tr>
                    <th>Neighbor</th>
                    <th>Posterior Prob</th>
                    <th>Genetics Tier</th>
                    <th>Drugs</th>
                  </tr>
                </thead>
                <tbody>
                  {netData.neighbors.map((n: any) => (
                    <tr key={n.entrez_id}>
                      <td>
                        <Link href={`/target/?symbol=${encodeURIComponent(n.hgnc_symbol)}`} prefetch={false}>
                          {n.hgnc_symbol}
                        </Link>
                      </td>
                      <td className="mono">{Number(n.max_posterior_prob).toFixed(3)}</td>
                      <td className="small">{n.scorecard_tier || "—"}</td>
                      <td className="mono">{n.n_targeting_drugs ?? 0}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          ) : (
            <div className="muted small">No edges above 0.60 in {netCtx} context</div>
          )}
        </div>
      </div>

      <div className="grid cols-2" style={{ marginTop: 16 }}>
        <div className="card">
          <h2>Kidney compartment expression</h2>
          {exprItems.length > 0 ? (
            <HorizontalBarChart items={exprItems} color="#14b8a6" height={320} />
          ) : (
            <div className="muted small">No expression data available</div>
          )}
        </div>
        <div className="card">
          <h2>Direct targeting drugs ({data.targeting_drugs?.length || 0})</h2>
          <div className="scroll" style={{ maxHeight: 360 }}>
            {data.targeting_drugs?.length ? (
              <table>
                <thead>
                  <tr>
                    <th>Compound</th>
                    <th>Phase</th>
                    <th>MoA</th>
                  </tr>
                </thead>
                <tbody>
                  {data.targeting_drugs.map((d: any) => (
                    <tr key={d.pert_id}>
                      <td>
                        <Link
                          href={`/compound/?id=${encodeURIComponent(d.pert_id)}`}
                          prefetch={false}
                        >
                          {d.pert_iname || d.pert_id}
                        </Link>
                        <div className="small muted mono">{d.pert_id}</div>
                      </td>
                      <td className="small">{d.clinical_phase || "—"}</td>
                      <td className="small">{d.moa || "—"}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            ) : (
              <div className="muted small" style={{ padding: 12 }}>
                No curated direct targeting drugs
              </div>
            )}
          </div>
        </div>
      </div>

      <div className="grid cols-2" style={{ marginTop: 16 }}>
        <div className="card">
          <h2>LINCS genetic perturbations</h2>
          {(data.genetic_perturbations || []).length ? (
            <table>
              <thead>
                <tr>
                  <th>pert_id</th>
                  <th>Type</th>
                  <th>Signatures</th>
                </tr>
              </thead>
              <tbody>
                {data.genetic_perturbations.map((g: any) => (
                  <tr key={g.pert_id}>
                    <td className="mono small">{g.pert_id}</td>
                    <td>{g.pert_type}</td>
                    <td>{g.n_sigs}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          ) : (
            <div className="muted small">No matching genetic perturbations</div>
          )}
        </div>
        <div className="card">
          <div className="row" style={{ marginBottom: 6 }}>
            <h2 style={{ margin: 0 }}>Compounds mimicking gene knockdown ({(data.mimicking_compounds || []).length})</h2>
            <span className="spacer" />
            {(data.mimicking_compounds || []).length ? (
              <button
                type="button"
                className="ghost mini"
                disabled={screenBusy}
                onClick={() =>
                  handleFromHitsBridge(
                    (data.mimicking_compounds || []).slice(0, 25).map((c: any) => c.pert_id).filter(Boolean),
                    `knockdown_mimics_${data.gene.symbol}`
                  )
                }
              >
                Dock Top 25 vs {data.gene.symbol}
              </button>
            ) : null}
          </div>
          {(data.mimicking_compounds || []).length ? (
            <div className="scroll" style={{ maxHeight: 360 }}>
              <table>
                <thead>
                  <tr>
                    <th>#</th>
                    <th>Compound</th>
                    <th>Cosine Similarity</th>
                  </tr>
                </thead>
                <tbody>
                  {(data.mimicking_compounds || []).map((c: any, i: number) => (
                    <tr key={c.pert_id}>
                      <td className="mono muted">{i + 1}</td>
                      <td>
                        <Link
                          href={`/compound/?id=${encodeURIComponent(c.pert_id)}`}
                          prefetch={false}
                        >
                          {c.pert_iname || c.pert_id}
                        </Link>
                      </td>
                      <td className="mono">{Number(c.similarity).toFixed(3)}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          ) : (
            <div className="muted small" style={{ padding: 12 }}>
              No LINCS knockdown mimicry profiles available for {data.gene.symbol}
            </div>
          )}
        </div>
      </div>

      {(data.clinical_reference_drugs?.length || data.trait_colocalisations?.length) ? (
        <div className="grid cols-2" style={{ marginTop: 16 }}>
          <div className="card">
            <h2>Open Targets / ChEMBL Clinical Drugs ({data.clinical_reference_drugs?.length || 0})</h2>
            {data.clinical_reference_drugs?.length ? (
              <div className="scroll" style={{ maxHeight: 280 }}>
                <table>
                  <thead>
                    <tr>
                      <th>Drug</th>
                      <th>Phase</th>
                      <th>Action</th>
                      <th>T-DIKI</th>
                      <th>LINCS</th>
                    </tr>
                  </thead>
                  <tbody>
                    {data.clinical_reference_drugs.map((d: any) => (
                      <tr key={d.chembl_id}>
                        <td>
                          <strong>{d.drug_name}</strong>
                          <div className="small muted mono">{d.chembl_id}</div>
                        </td>
                        <td>Phase {d.max_clinical_phase ?? 0}</td>
                        <td className="small">{d.action_type || "—"}</td>
                        <td className="mono">{d.tdiki_struct_prob != null ? Number(d.tdiki_struct_prob).toFixed(2) : "—"}</td>
                        <td>{d.has_perturbation_profile ? <span className="badge green">Yes</span> : <span className="badge grey">Ref</span>}</td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            ) : (
              <div className="muted small">No clinical ChEMBL drugs mapped</div>
            )}
          </div>
          <div className="card">
            <h2>Renal Trait Colocalisations &amp; L2G ({data.trait_colocalisations?.length || 0})</h2>
            {data.trait_colocalisations?.length ? (
              <div className="scroll" style={{ maxHeight: 280 }}>
                <table>
                  <thead>
                    <tr>
                      <th>Trait</th>
                      <th>Source / Study</th>
                      <th>Tissue</th>
                      <th>H4 / L2G</th>
                    </tr>
                  </thead>
                  <tbody>
                    {data.trait_colocalisations.slice(0, 25).map((c: any, idx: number) => (
                      <tr key={`${c.trait_id}-${c.source_study}-${idx}`}>
                        <td className="small">{c.trait_label}</td>
                        <td className="small muted">{c.evidence_source}</td>
                        <td className="small">{c.qtl_tissue}</td>
                        <td className="mono">
                          {c.coloc_h4 != null ? Number(c.coloc_h4).toFixed(3) : c.ot_l2g_score != null ? Number(c.ot_l2g_score).toFixed(3) : "—"}
                        </td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            ) : (
              <div className="muted small">No trait colocalization records</div>
            )}
          </div>
        </div>
      ) : null}

      <div className="card" style={{ marginTop: 16 }}>
        <div className="row" style={{ marginBottom: 8 }}>
          <h2 style={{ margin: 0 }}>
            Per-Target Mechanism Edges ({mechData?.edge_count ?? 0})
          </h2>
          <span className="spacer" />
          <span className="badge blue">
            Disease Direction: {mechData?.therapeutic_direction?.disease_therapeutic_direction || "unknown"}
          </span>
        </div>
        <div className="small muted" style={{ marginBottom: 8 }}>
          Target-specific mechanism &amp; bioactivity edges preserve opposing actions, assay endpoints, and full stereochemical InChIKey.
          LINCS knockdown mimicry and ECFP4 similarity are supplemental cues only and do NOT prove direct physical binding.
        </div>
        {mechData?.edges?.length ? (
          <div className="scroll" style={{ maxHeight: 240 }}>
            <table>
              <thead>
                <tr>
                  <th>Compound</th>
                  <th>InChIKey (Full)</th>
                  <th>Action / Direction</th>
                  <th>Endpoint</th>
                  <th>Source</th>
                </tr>
              </thead>
              <tbody>
                {mechData.edges.slice(0, 30).map((e: any, idx: number) => (
                  <tr key={`${e.chembl_id}-${e.inchikey}-${idx}`}>
                    <td><strong>{e.compound_name || e.chembl_id}</strong></td>
                    <td className="mono small">{e.inchikey || "—"}</td>
                    <td className="small">{e.action_type || "—"} ({e.direction_class || "unknown"})</td>
                    <td className="small">{e.endpoint_type || "MOA"}{e.value != null ? ` ${e.relation || "="} ${e.value} ${e.units || ""}` : ""}</td>
                    <td className="small muted">{e.source}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        ) : (
          <div className="muted small">No curated target-specific mechanism edges recorded for {data.gene.symbol}.</div>
        )}
      </div>

      <div className="card" style={{ marginTop: 16 }}>
        <div className="row" style={{ marginBottom: 8 }}>
          <h2 style={{ margin: 0 }}>Mechanism-Driven Library Screening (Routes A &amp; B)</h2>
          <span className="spacer" />
          <div className="chip-row">
            <button
              type="button"
              className={`chip ${route === "known_target" ? "active" : ""}`}
              onClick={() => setRoute("known_target")}
            >
              Route A: Known Target (Me-better)
            </button>
            <button
              type="button"
              className={`chip ${route === "novel_target" ? "active" : ""}`}
              onClick={() => setRoute("novel_target")}
            >
              Route B: Novel Target (Pockets &amp; FIC)
            </button>
          </div>
        </div>
        <div className="small muted" style={{ marginBottom: 8 }}>
          <strong>Primary Pipeline:</strong> Bridge upstream screened candidates (from Disease Signature / Cohort / Knockdown Mimics) below, or <strong>Bypass:</strong> upload an external compound library (≤10,000 molecules).
        </div>
        <div className="row" style={{ gap: 8, flexWrap: "wrap", marginBottom: 8 }}>
          <input
            type="text"
            placeholder="Upstream pert_ids or compound names (comma-separated)"
            value={pertIdsInput}
            onChange={(e) => setPertIdsInput(e.target.value)}
            style={{ flex: 1, minWidth: 260 }}
          />
          <button
            type="button"
            className="ghost"
            disabled={screenBusy || !pertIdsInput.trim()}
            onClick={() => handleFromHitsBridge(pertIdsInput.split(/[\s,;]+/), bridgeSource || "manual_pert_ids")}
          >
            Load Upstream Hits
          </button>
        </div>
        <div className="row" style={{ gap: 8, flexWrap: "wrap", marginBottom: 10 }}>
          <input
            type="file"
            accept=".csv,.tsv,.smi,.smiles,.sdf,.txt"
            onChange={(e) => handleLibraryUpload(e.target.files?.[0] || null)}
          />
          <input
            type="text"
            placeholder={route === "known_target" ? "Holo PDB ID (e.g. 3TZM)" : "PDB ID (optional)"}
            value={pdbId}
            onChange={(e) => setPdbId(e.target.value)}
            style={{ width: 150 }}
          />
          <input
            type="text"
            placeholder="UniProt ID (e.g. P36897)"
            value={uniprotId}
            onChange={(e) => setUniprotId(e.target.value)}
            style={{ width: 150 }}
          />
          <select value={tdirOverride} onChange={(e) => setTdirOverride(e.target.value)} style={{ width: "auto" }}>
            <option value="">Direction: Auto (Genetics)</option>
            <option value="inhibit">inhibit</option>
            <option value="enhance">enhance</option>
            <option value="unknown">unknown</option>
          </select>
          <label className="small row" style={{ gap: 4 }}>
            <input type="checkbox" checked={allowNetwork} onChange={(e) => setAllowNetwork(e.target.checked)} />
            Allow RCSB/AFDB Fetch
          </label>
          <label className="small row" style={{ gap: 4 }}>
            <input type="checkbox" checked={submitPbs} onChange={(e) => setSubmitPbs(e.target.checked)} />
            Submit PBS
          </label>
          <button type="button" disabled={screenBusy || !libInfo?.library_id} onClick={handleSubmitRun}>
            Create Run
          </button>
        </div>

        <div className="row" style={{ gap: 8, marginBottom: 10 }}>
          <input
            type="text"
            placeholder="Load existing run_id (e.g. run_...)"
            value={runIdInput}
            onChange={(e) => setRunIdInput(e.target.value)}
            style={{ width: 240 }}
          />
          <button type="button" className="ghost" disabled={screenBusy || !runIdInput.trim()} onClick={() => loadRunStatusAndResults(runIdInput, 0)}>
            Refresh Status / Results
          </button>
          {screenMsg && <span className="small muted">{screenMsg}</span>}
        </div>

        {runStatus && (
          <div className="small" style={{ marginBottom: 10 }}>
            <strong>Run:</strong> <span className="mono">{runStatus.run_id}</span> ·{" "}
            <strong>Status:</strong> <span className="badge blue">{runStatus.overall_status}</span>
            {runStatus.cli_command && (
              <div className="muted mono" style={{ marginTop: 4, fontSize: 11, wordBreak: "break-all" }}>
                CLI: {runStatus.cli_command}
              </div>
            )}
          </div>
        )}

        {runResults?.results_ready && (
          <>
            <div className="row small" style={{ gap: 10, marginBottom: 8 }}>
              <span>Hits: {runResults.total_hits}</span>
              <a href={`/api/v1/screening/runs/${encodeURIComponent(runResults.run_id)}/download/results.json`} target="_blank">results.json</a>
              <a href={`/api/v1/screening/runs/${encodeURIComponent(runResults.run_id)}/download/results.csv`} target="_blank">results.csv</a>
              <a href={`/api/v1/screening/runs/${encodeURIComponent(runResults.run_id)}/download/poses.sdf`} target="_blank">poses.sdf</a>
              <a href={`/api/v1/screening/runs/${encodeURIComponent(runResults.run_id)}/download/report.md`} target="_blank">report.md</a>
              <span className="spacer" />
              {runOffset > 0 && (
                <button type="button" className="ghost mini" onClick={() => loadRunStatusAndResults(runResults.run_id, Math.max(0, runOffset - 15))}>
                  Prev
                </button>
              )}
              {runOffset + 15 < (runResults.total_hits || 0) && (
                <button type="button" className="ghost mini" onClick={() => loadRunStatusAndResults(runResults.run_id, runOffset + 15)}>
                  Next
                </button>
              )}
            </div>
            <div className="scroll" style={{ maxHeight: 340 }}>
              <table>
                <thead>
                  <tr>
                    <th>#</th>
                    <th>Compound</th>
                    <th>Compound Direction</th>
                    <th>Pocket / Vina</th>
                    <th>T-DIKI (In-Domain / UQ)</th>
                    <th>ADMET (hERG / DILI)</th>
                    <th>Verdict &amp; Reference Deltas</th>
                  </tr>
                </thead>
                <tbody>
                  {(runResults.hits || []).map((h: any) => {
                    const dock = h.computational_binding_hypothesis || {};
                    const td = h.renal_safety_and_transporters || {};
                    const tdp = td.renal_injury_prediction || {};
                    const ad = td.applicability_domain || {};
                    const uq = td.uncertainty || {};
                    const eps = (h.general_admet || {}).endpoints || {};
                    const rc0 = (h.reference_comparisons || [])[0];
                    return (
                      <tr key={h.compound_id}>
                        <td className="mono">{h.rank}</td>
                        <td>
                          <strong>{h.compound_id}</strong>
                          <div className="small muted">{h.evidence_tier_label}</div>
                        </td>
                        <td className="small">
                          {h.compound_functional_direction} ({h.direction_alignment})
                        </td>
                        <td className="mono small">
                          {dock.pocket_id || "—"} / {dock.vina_affinity_kcal_mol ?? "—"}
                        </td>
                        <td className="mono small">
                          {tdp.tdiki_struct ?? td.status} ({ad.in_domain ? "In-AD" : "OOD"} / UQ={uq.empirical_uncertainty ?? "—"})
                        </td>
                        <td className="mono small">
                          {eps.hERG?.value ?? "—"} / {eps.DILI?.value ?? "—"}
                        </td>
                        <td className="small">
                          <strong>{h.me_better_verdict}</strong>
                          {rc0 && (
                            <div className="muted">
                              +{rc0.advantages?.length || 0} adv / -{rc0.regressions?.length || 0} reg / ?{rc0.unknowns?.length || 0} unk
                            </div>
                          )}
                        </td>
                      </tr>
                    );
                  })}
                </tbody>
              </table>
            </div>
          </>
        )}
      </div>
    </>
  );
}
