"use client";
import { useEffect, useState } from "react";
import Link from "next/link";
import { DikiBadge, DirilBadge } from "@/components/Badges";
import { useAgent } from "@/components/AgentContext";
import { apiJson } from "@/lib/api";

const RNA_PRESETS = [
  {
    id: "dkd-fao",
    label: "DKD Tubular FAO Collapse",
    sample_source: "kidney_biopsy",
    up: "COL1A1, COL3A1, FN1, TGFB1, SERPINE1, LCN2, HAVCR1, CD36, FABP4, SCD",
    down: "PPARA, PPARGC1A, CPT1A, ACOX1, ACADM, SLC27A2, HMGCS2, EHHADH, NPHS1, NPHS2",
  },
  {
    id: "lipotoxic-podocyte",
    label: "Glomerular Lipotoxicity",
    sample_source: "kidney_biopsy",
    up: "SREBF1, FASN, CD36, PLIN2, APOL1, TGFB1, CCN2",
    down: "NPHS1, NPHS2, PODXL, PPARA, CPT1A, ABCG1",
  },
  {
    id: "urine-dkd",
    label: "Urine Sediment Non-Invasive",
    sample_source: "urine_sediment",
    up: "LCN2, HAVCR1, CD36, CXCL10, CCL2, FN1",
    down: "PPARGC1A, CPT1A, UMOD, SLC34A1",
  },
];

export default function MetabolicRiskPage() {
  const { fill } = useAgent();
  const [tab, setTab] = useState<"rna" | "dna" | "rescue" | "bench">("rna");

  // Track-T state
  const [upGenes, setUpGenes] = useState(RNA_PRESETS[0].up);
  const [downGenes, setDownGenes] = useState(RNA_PRESETS[0].down);
  const [sampleSource, setSampleSource] = useState("kidney_biopsy");
  const [rnaAge, setRnaAge] = useState("");
  const [rnaSex, setRnaSex] = useState("");
  const [rnaBmi, setRnaBmi] = useState("");

  // Track-G state
  const [sampleId, setSampleId] = useState("HG00403");
  const [ancestry, setAncestry] = useState("EAS");
  const [dnaAge, setDnaAge] = useState("68");
  const [dnaSex, setDnaSex] = useState("M");
  const [dnaBmi, setDnaBmi] = useState("34");
  const [variantsText, setVariantsText] = useState("");

  // Shared prediction output
  const [predLoading, setPredLoading] = useState(false);
  const [predError, setPredError] = useState("");
  const [predResult, setPredResult] = useState<any>(null);

  // Dual-benefit rescue state
  const [focusModule, setFocusModule] = useState("M2");
  const [minRtps, setMinRtps] = useState("25");
  const [minRiskRed, setMinRiskRed] = useState("0.2");
  const [maxTdiki, setMaxTdiki] = useState("Low");
  const [approvedOnly, setApprovedOnly] = useState(true);
  const [rescueLoading, setRescueLoading] = useState(false);
  const [rescueData, setRescueData] = useState<any>(null);

  // Benchmarks
  const [benchmarks, setBenchmarks] = useState<any>(null);

  useEffect(() => {
    apiJson("/api/v1/glycolipid/benchmarks").then(setBenchmarks).catch(() => {});
    runRescueScreen();
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  async function runTrackT() {
    setPredLoading(true);
    setPredError("");
    try {
      const up = upGenes.split(/[\s,;]+/).map((s) => s.trim()).filter(Boolean);
      const down = downGenes.split(/[\s,;]+/).map((s) => s.trim()).filter(Boolean);
      const res = await apiJson("/api/v1/glycolipid/predict-rna", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({
          up_genes: up,
          down_genes: down,
          input_format: "deg",
          sample_source: sampleSource,
          age: rnaAge ? Number(rnaAge) : null,
          sex: rnaSex || null,
          bmi: rnaBmi ? Number(rnaBmi) : null,
        }),
      });
      setPredResult(res);
    } catch (e: any) {
      setPredError(String(e?.message || e));
    } finally {
      setPredLoading(false);
    }
  }

  async function runTrackG() {
    setPredLoading(true);
    setPredError("");
    try {
      const res = await apiJson("/api/v1/glycolipid/predict-dna", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({
          sample_id: sampleId,
          ancestry,
          variants_text: variantsText.trim() || null,
          age: dnaAge ? Number(dnaAge) : null,
          sex: dnaSex || null,
          bmi: dnaBmi ? Number(dnaBmi) : null,
        }),
      });
      setPredResult(res);
    } catch (e: any) {
      setPredError(String(e?.message || e));
    } finally {
      setPredLoading(false);
    }
  }

  async function runRescueScreen() {
    setRescueLoading(true);
    try {
      const res = await apiJson("/api/v1/glycolipid/dual-rescue", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({
          focus_module: focusModule || null,
          min_rtps: Number(minRtps) || 20,
          min_risk_reduction: Number(minRiskRed) || 0.15,
          max_tdiki_tier: maxTdiki,
          approved_only: approvedOnly,
          top_k: 20,
        }),
      });
      setRescueData(res);
    } catch (e: any) {
      setPredError(String(e?.message || e));
    } finally {
      setRescueLoading(false);
    }
  }

  const modEntries = predResult?.functional_modules_z ? Object.entries(predResult.functional_modules_z) : [];
  const lStats = benchmarks?.landscape_stats?.[0];

  return (
    <>
      <div className="page-head">
        <h1>CG-MetaFormer · Glycolipid Risk &amp; Dual-Benefit Rescue</h1>
        <span className="badge green">Zero-PyTorch Lite Ready</span>
        {lStats && (
          <span className="badge blue mono">
            {lStats.n_compounds} renal-active drugs · r={Number(lStats.r_rtps_neg_dlogit).toFixed(3)}
          </span>
        )}
      </div>
      <div className="sub">
        Predict renal glycolipid risk across RNA (Track-T) or genetics (Track-G) with strict separation of biological risk vs. clinical demographic calibration, inspect M1–M5 metabolic modules and causal metabolite shifts, and screen Dual-Benefit rescue leads.
      </div>

      <div className="tab-bar" style={{ marginTop: 0, marginBottom: 14 }}>
        <button type="button" className={`tab-btn ${tab === "rna" ? "active" : ""}`} onClick={() => setTab("rna")}>
          Track-T · RNA / DEG Risk
        </button>
        <button type="button" className={`tab-btn ${tab === "dna" ? "active" : ""}`} onClick={() => setTab("dna")}>
          Track-G · DNA + Demographics
        </button>
        <button type="button" className={`tab-btn ${tab === "rescue" ? "active" : ""}`} onClick={() => setTab("rescue")}>
          Dual-Benefit Drug Rescue (6,163)
        </button>
        <button type="button" className={`tab-btn ${tab === "bench" ? "active" : ""}`} onClick={() => setTab("bench")}>
          Manuscript Benchmarks
        </button>
      </div>

      {tab === "rna" && (
        <div className="card">
          <div className="row" style={{ marginBottom: 10 }}>
            <h2 style={{ margin: 0 }}>Track-T Transcriptomic Input</h2>
            <span className="spacer" />
            <div className="chip-row">
              {RNA_PRESETS.map((p) => (
                <button
                  key={p.id}
                  type="button"
                  className="chip"
                  onClick={() => {
                    setUpGenes(p.up);
                    setDownGenes(p.down);
                    setSampleSource(p.sample_source);
                  }}
                >
                  {p.label}
                </button>
              ))}
            </div>
          </div>
          <div className="grid cols-2" style={{ gap: 10 }}>
            <div>
              <label className="small muted">Up-Regulated Genes</label>
              <textarea style={{ minHeight: 82 }} value={upGenes} onChange={(e) => setUpGenes(e.target.value)} />
            </div>
            <div>
              <label className="small muted">Down-Regulated Genes</label>
              <textarea style={{ minHeight: 82 }} value={downGenes} onChange={(e) => setDownGenes(e.target.value)} />
            </div>
          </div>
          <div className="row" style={{ marginTop: 10, gap: 8, flexWrap: "wrap" }}>
            <select value={sampleSource} onChange={(e) => setSampleSource(e.target.value)}>
              <option value="kidney_biopsy">kidney_biopsy</option>
              <option value="urine_sediment">urine_sediment</option>
              <option value="blood_pbmc">blood_pbmc</option>
              <option value="in_vitro">in_vitro</option>
            </select>
            <input type="number" placeholder="Age (opt)" style={{ width: 100 }} value={rnaAge} onChange={(e) => setRnaAge(e.target.value)} />
            <select value={rnaSex} onChange={(e) => setRnaSex(e.target.value)}>
              <option value="">Sex (opt)</option>
              <option value="M">M</option>
              <option value="F">F</option>
            </select>
            <input type="number" placeholder="BMI (opt)" style={{ width: 100 }} value={rnaBmi} onChange={(e) => setRnaBmi(e.target.value)} />
            <button type="button" onClick={runTrackT} disabled={predLoading}>
              {predLoading ? "Scoring..." : "Predict Track-T Risk"}
            </button>
            <button
              type="button"
              className="ghost"
              onClick={() =>
                fill(
                  `Predict CG-MetaFormer Track-T glycolipid risk from up genes (${upGenes}) and down genes (${downGenes}) in ${sampleSource}, and screen Dual-Benefit rescue drugs`,
                  "metabolic-rescue"
                )
              }
            >
              Ask Agent (Full Cross-Engine)
            </button>
          </div>
        </div>
      )}

      {tab === "dna" && (
        <div className="card">
          <div className="row" style={{ marginBottom: 8 }}>
            <h2 style={{ margin: 0 }}>Track-G Genetics + Clinical Demographics (Pure DNA Invariance)</h2>
            <span className="spacer" />
            <span className="badge blue">pure_genetic_or_tx_prob invariant to Age/BMI</span>
          </div>
          <div className="grid cols-5" style={{ gap: 8 }}>
            <div>
              <label className="small muted">Sample Reference</label>
              <select value={sampleId} onChange={(e) => setSampleId(e.target.value)}>
                <option value="HG00403">HG00403 (7,450 variants)</option>
              </select>
            </div>
            <div>
              <label className="small muted">Ancestry</label>
              <select value={ancestry} onChange={(e) => setAncestry(e.target.value)}>
                {["EAS", "EUR", "AFR", "AMR", "SAS", "ALL"].map((a) => (
                  <option key={a} value={a}>{a}</option>
                ))}
              </select>
            </div>
            <div>
              <label className="small muted">Age (yrs)</label>
              <input type="number" value={dnaAge} onChange={(e) => setDnaAge(e.target.value)} />
            </div>
            <div>
              <label className="small muted">Sex</label>
              <select value={dnaSex} onChange={(e) => setDnaSex(e.target.value)}>
                <option value="">Omitted</option>
                <option value="M">M</option>
                <option value="F">F</option>
              </select>
            </div>
            <div>
              <label className="small muted">BMI (kg/m2)</label>
              <input type="number" value={dnaBmi} onChange={(e) => setDnaBmi(e.target.value)} />
            </div>
          </div>
          <div style={{ marginTop: 8 }}>
            <label className="small muted">Optional Custom Variants TSV / VCF Lines (leave blank to use HG00403 curated variant table)</label>
            <textarea
              style={{ minHeight: 54 }}
              placeholder="rsid / chr:pos / dosage lines (optional)..."
              value={variantsText}
              onChange={(e) => setVariantsText(e.target.value)}
            />
          </div>
          <div className="row" style={{ marginTop: 8, gap: 8 }}>
            <button type="button" onClick={runTrackG} disabled={predLoading}>
              {predLoading ? "Computing..." : "Predict Track-G Risk"}
            </button>
            <button
              type="button"
              className="ghost"
              onClick={() => {
                setDnaAge("");
                setDnaSex("");
                setDnaBmi("");
              }}
            >
              Clear Demographics (Test Pure DNA Baseline)
            </button>
            <button
              type="button"
              className="ghost"
              onClick={() =>
                fill(
                  `Predict metabolic glycolipid risk for sample ${sampleId} with ${ancestry} ancestry${dnaAge ? `, age ${dnaAge}` : ""}${dnaBmi ? `, BMI ${dnaBmi}` : ""}, and screen Dual-Benefit rescue drugs`,
                  "metabolic-rescue"
                )
              }
            >
              Ask Agent (Track-G + Rescue)
            </button>
          </div>
        </div>
      )}

      {predError && (
        <div className="card" style={{ marginTop: 12, borderColor: "#fca5a5", background: "#fef2f2", color: "var(--bad)" }}>
          {predError}
        </div>
      )}

      {predResult && (tab === "rna" || tab === "dna") && (
        <div className="card" style={{ marginTop: 14 }}>
          <div className="row" style={{ marginBottom: 10 }}>
            <h2 style={{ margin: 0 }}>CG-MetaFormer Prediction ({predResult.track_used})</h2>
            <span className={`badge ${predResult.confidence_gate?.status === "PASS" ? "green" : "amber"}`}>
              Gate: {predResult.confidence_gate?.status}
            </span>
            <span className="spacer" />
            <span className="small muted mono">{predResult.metabolic_phenotype_verdict}</span>
          </div>
          <div className="grid cols-4" style={{ gap: 8, marginBottom: 12 }}>
            <div className="fact-tile">
              <div className="small muted">Pure Biological / Tx Prob</div>
              <div style={{ fontWeight: 700, fontSize: 16 }} className="mono">
                {predResult.scores?.pure_genetic_or_tx_prob}
              </div>
              <div className="small muted">Zero demographic leakage</div>
            </div>
            <div className="fact-tile">
              <div className="small muted">Calibrated Warning Prob</div>
              <div style={{ fontWeight: 700, fontSize: 16 }} className="mono">
                {predResult.scores?.calibrated_warning_prob}
              </div>
              <div className="small muted">Tier: {predResult.scores?.risk_tier}</div>
            </div>
            <div className="fact-tile">
              <div className="small muted">GL Risk Tau</div>
              <div style={{ fontWeight: 700, fontSize: 16 }} className="mono">
                {predResult.scores?.gl_risk_tau}
              </div>
              <div className="small muted">Percentile rank vs 600-null</div>
            </div>
            <div className="fact-tile">
              <div className="small muted">Matched Anchors</div>
              <div style={{ fontWeight: 700, fontSize: 16 }} className="mono">
                {predResult.n_anchor_genes_matched ?? predResult.n_variants_matched ?? "—"}
              </div>
              <div className="small muted">Coverage: {predResult.confidence_gate?.anchor_coverage ?? "—"}</div>
            </div>
          </div>

          {modEntries.length > 0 && (
            <div style={{ marginBottom: 12 }}>
              <h2>Renal Glycolipid Module Latent Z-Scores (M1–M5)</h2>
              <div style={{ display: "flex", flexDirection: "column", gap: 6 }}>
                {modEntries.map(([k, rv]) => {
                  const v = Number(rv || 0);
                  const pct = Math.min(100, Math.abs(v) * 60);
                  return (
                    <div key={k} className="mod-bar-row">
                      <div className="small" style={{ minWidth: 240 }}>
                        <strong className="mono">{k}</strong> · {predResult.module_labels?.[k] || k}
                      </div>
                      <div className="mod-bar-track">
                        <div
                          className="mod-bar-fill"
                          style={{
                            width: `${Math.max(4, pct)}%`,
                            background: v < 0 ? "#dc2626" : "#059669",
                          }}
                        />
                      </div>
                      <span className="mono small" style={{ minWidth: 56, textAlign: "right" }}>
                        {v >= 0 ? `+${v.toFixed(2)}` : v.toFixed(2)}
                      </span>
                    </div>
                  );
                })}
              </div>
            </div>
          )}

          <div className="grid cols-2" style={{ gap: 10 }}>
            <div>
              <h2>Inferred Metabolite Shifts (Top 8)</h2>
              <div style={{ display: "flex", flexWrap: "wrap", gap: 6 }}>
                {(predResult.inferred_metabolite_shifts_top8 || []).map((m: any, i: number) => {
                  const z = m.predicted_z_shift ?? m.predicted_z ?? 0;
                  const lbl = m.name || m.metabolite || m.met_id;
                  return (
                    <span key={i} className={`badge ${Number(z) >= 0 ? "amber" : "blue"} mono`}>
                      {lbl}: {Number(z) >= 0 ? `+${z}` : z}
                    </span>
                  );
                })}
              </div>
            </div>
            <div>
              <h2>Top Driving Causal Anchors</h2>
              <div style={{ display: "flex", flexWrap: "wrap", gap: 6 }}>
                {(predResult.top_driving_causal_genes || []).map((g: any, i: number) => (
                  <Link key={i} href={`/target/?symbol=${encodeURIComponent(g.symbol || g.gene)}`} prefetch={false} className="badge grey mono">
                    {g.symbol || g.gene}: {g.weight ?? g.contribution ?? g.z ?? ""}
                  </Link>
                ))}
              </div>
            </div>
          </div>
        </div>
      )}

      {tab === "rescue" && (
        <div className="card">
          <div className="row" style={{ marginBottom: 10 }}>
            <h2 style={{ margin: 0 }}>Dual-Benefit Rescue Screener (6,163 Renal-Active Drugs)</h2>
            <span className="spacer" />
            {rescueData && (
              <span className="badge green">
                {rescueData.n_passing_dual_gate} passing dual gate (pool {rescueData.total_renal_active_pool})
              </span>
            )}
          </div>
          <div className="row" style={{ gap: 8, marginBottom: 12, flexWrap: "wrap" }}>
            <select value={focusModule} onChange={(e) => setFocusModule(e.target.value)}>
              <option value="M2">M2: Tubular FAO &amp; Organic Acid</option>
              <option value="M1">M1: Hepatorenal Lipid IR</option>
              <option value="M3">M3: Urate / Purine Endo</option>
              <option value="M4">M4: Amino Acid Detox / Redox</option>
              <option value="M5">M5: Lipotoxicity &amp; Fibrosis</option>
              <option value="">All Modules</option>
            </select>
            <label className="small muted">Min RTPS:</label>
            <input type="number" style={{ width: 70 }} value={minRtps} onChange={(e) => setMinRtps(e.target.value)} />
            <label className="small muted">Min dRisk:</label>
            <input type="number" step="0.05" style={{ width: 70 }} value={minRiskRed} onChange={(e) => setMinRiskRed(e.target.value)} />
            <select value={maxTdiki} onChange={(e) => setMaxTdiki(e.target.value)}>
              <option value="Low">Low T-DIKI only</option>
              <option value="Moderate">Low / Moderate T-DIKI</option>
            </select>
            <label className="small" style={{ display: "flex", alignItems: "center", gap: 4 }}>
              <input type="checkbox" checked={approvedOnly} onChange={(e) => setApprovedOnly(e.target.checked)} />
              Approved Only
            </label>
            <button type="button" onClick={runRescueScreen} disabled={rescueLoading}>
              {rescueLoading ? "Screening..." : "Screen Dual-Benefit"}
            </button>
          </div>

          {rescueData?.results?.length > 0 && (
            <div className="scroll">
              <table>
                <thead>
                  <tr>
                    <th>#</th>
                    <th>Compound</th>
                    <th>MoA</th>
                    <th>RTPS</th>
                    <th>dRisk</th>
                    <th>d_M2 (FAO)</th>
                    <th>d_M5 (Fibrosis)</th>
                    <th>T-DIKI</th>
                    <th>DIRIL</th>
                    <th></th>
                  </tr>
                </thead>
                <tbody>
                  {rescueData.results.map((r: any) => (
                    <tr key={r.pert_id}>
                      <td className="mono muted">{r.rank}</td>
                      <td>
                        <Link href={`/compound/?id=${encodeURIComponent(r.pert_id)}`} prefetch={false}>{r.pert_iname}</Link>
                        <div className="small muted mono">{r.pert_id} · {r.clinical_phase}</div>
                      </td>
                      <td className="small">{r.moa}</td>
                      <td className="mono">{r.rtps}</td>
                      <td className="mono" style={{ color: "var(--good)", fontWeight: 700 }}>{r.risk_reduction}</td>
                      <td className="mono">{r.d_M2}</td>
                      <td className="mono">{r.d_M5}</td>
                      <td><DikiBadge tier={r.tdiki_tier} /></td>
                      <td><DirilBadge value={r.diril_label} /></td>
                      <td>
                        <button
                          type="button"
                          className="ghost mini"
                          onClick={() =>
                            fill(
                              `Audit ${r.pert_iname} (${r.pert_id}) on 41-ADMET systemic safety, T-DIKI v3, and kidney metabolic rescue literature`,
                              "metabolic-rescue"
                            )
                          }
                        >
                          Audit
                        </button>
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          )}
        </div>
      )}

      {tab === "bench" && benchmarks && (
        <div className="grid cols-2" style={{ gap: 14 }}>
          <div className="card">
            <h2>Cohort AUROC Benchmarks</h2>
            <div className="scroll" style={{ maxHeight: 340 }}>
              <table>
                <thead>
                  <tr>
                    <th>Cohort</th>
                    <th>Model</th>
                    <th>AUROC</th>
                  </tr>
                </thead>
                <tbody>
                  {(benchmarks.cohort_benchmark || []).map((r: any, i: number) => (
                    <tr key={i}>
                      <td className="small">{r.cohort}</td>
                      <td className="small muted">{r.model}</td>
                      <td className="mono">{Number(r.auroc).toFixed(3)}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </div>

          <div className="card">
            <h2>Stage-Matched Glycolipid Leads</h2>
            <div className="scroll" style={{ maxHeight: 340 }}>
              <table>
                <thead>
                  <tr>
                    <th>Stage</th>
                    <th>Compound</th>
                    <th>RTPS</th>
                    <th>dRisk</th>
                    <th>T-DIKI</th>
                  </tr>
                </thead>
                <tbody>
                  {(benchmarks.stage_matched_leads || []).map((r: any, i: number) => (
                    <tr key={i}>
                      <td className="small">{r.stage}</td>
                      <td><strong>{r.compound}</strong> <span className="small muted">({r.moa_short})</span></td>
                      <td className="mono">{Number(r.rtps).toFixed(1)}</td>
                      <td className="mono">{Number(r.risk_reduction).toFixed(3)}</td>
                      <td><DikiBadge tier={r.tdiki_tier} /></td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </div>
        </div>
      )}
    </>
  );
}
