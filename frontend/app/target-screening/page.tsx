"use client";
import { useEffect, useState } from "react";
import Link from "next/link";
import { DikiBadge } from "@/components/Badges";
import { useAgent } from "@/components/AgentContext";
import { apiJson } from "@/lib/api";

const TARGET_PRESETS = [
  { sym: "TGFBR1", label: "TGFBR1 (3TZM)" },
  { sym: "NR3C2", label: "NR3C2 (2AA2)" },
  { sym: "PPARA", label: "PPARA (2P54)" },
  { sym: "JAK2", label: "JAK2 (3KRR)" },
  { sym: "ACE", label: "ACE (1O86 Blocked)" },
];

const SMILES_PRESETS = [
  { label: "MK-0767 (PPARA Lead)", smiles: "COc1ccc(CC2OC(=O)NC2=O)cc1C(=O)NCc1ccc(C(F)(F)F)cc1" },
  { label: "Ibuprofen (OAT1/OCT2)", smiles: "CC(C)Cc1ccc(cc1)C(C)C(=O)O" },
  { label: "Metformin", smiles: "CN(C)C(=N)N=C(N)N" },
];

function imgName(pngPath?: string | null): string | null {
  if (!pngPath) return null;
  const parts = String(pngPath).split("/");
  return parts[parts.length - 1] || null;
}

export default function TargetScreeningPage() {
  const { fill } = useAgent();
  const [activeTarget, setActiveTarget] = useState("PPARA");
  const [customTarget, setCustomTarget] = useState("");
  const [overview, setOverview] = useState<any>(null);
  const [targetData, setTargetData] = useState<any>(null);
  const [targetError, setTargetError] = useState("");
  const [loadingTarget, setLoadingTarget] = useState(false);

  // Live SMILES scorer
  const [smilesInput, setSmilesInput] = useState(SMILES_PRESETS[0].smiles);
  const [smilesBusy, setSmilesBusy] = useState(false);
  const [smilesTdiki, setSmilesTdiki] = useState<any>(null);
  const [smilesAdmet, setSmilesAdmet] = useState<any>(null);

  useEffect(() => {
    const q = typeof window !== "undefined" ? new URLSearchParams(window.location.search).get("target") : null;
    if (q) setActiveTarget(q.trim().toUpperCase());
    apiJson("/api/v1/drug-activity/overview").then(setOverview).catch(() => {});
  }, []);

  useEffect(() => {
    if (!activeTarget) return;
    setLoadingTarget(true);
    setTargetError("");
    apiJson(`/api/v1/drug-activity/target/${encodeURIComponent(activeTarget)}`)
      .then(setTargetData)
      .catch((e) => setTargetError(String(e?.message || e)))
      .finally(() => setLoadingTarget(false));
  }, [activeTarget]);

  async function runSmilesAudit() {
    if (!smilesInput.trim()) return;
    setSmilesBusy(true);
    try {
      const [td, ad] = await Promise.all([
        apiJson("/api/v1/tdiki/score", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ smiles: [smilesInput.trim()], compound_ids: ["Query_SMILES"] }),
        }),
        apiJson("/api/v1/admet/audit", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ smiles: [smilesInput.trim()] }),
        }),
      ]);
      setSmilesTdiki(td?.results?.[0] || td?.records?.[0] || null);
      setSmilesAdmet(ad?.records?.[0] || ad?.results?.[0] || null);
    } catch {}
    setSmilesBusy(false);
  }

  const pq = targetData?.pocket_qc;
  const c0 = (pq?.crystal_structures || [])[0];
  const pqTarget = pq?.target_symbol || activeTarget;
  const pqPdb = c0?.pdb_id || pq?.pdb_id || "—";
  const pqBio = c0?.biology || pq?.biology || "Renal cohort target";
  const pqRmsd = c0?.rmsd_angstrom ?? pq?.redock_rmsd;
  const sd = targetData?.stereo_direction;
  const mb = targetData?.me_better;
  const hits = targetData?.screening?.hits || [];
  const mbDeltaRow = (overview?.mebetter_deltas || []).find((r: any) => r.target === activeTarget);
  const leadImg = imgName(mbDeltaRow?.lead_png);
  const refImg = imgName(mbDeltaRow?.ref_png);

  return (
    <>
      <div className="page-head">
        <h1>Target Pocket QC, Me-Better Leads &amp; 41-ADMET Lab</h1>
        <span className="badge blue">16-Crystal Suite · 41 ADMET Endpoints</span>
      </div>
      <div className="sub">
        Enforce Gate-4 structure pocket validation (blocking flawed pockets such as Zn-free ACE 1O86), verify stereochemistry &amp; disease direction, compare Me-Better leads against clinical reference drugs, quarantine 41-ADMET systemic traps, and score custom SMILES with T-DIKI v3.
      </div>

      {/* Target Selector */}
      <div className="card" style={{ marginBottom: 14 }}>
        <div className="row" style={{ gap: 8, flexWrap: "wrap" }}>
          <div className="chip-row">
            {TARGET_PRESETS.map((t) => (
              <button
                key={t.sym}
                type="button"
                className={`chip ${activeTarget === t.sym ? "active" : ""}`}
                onClick={() => setActiveTarget(t.sym)}
              >
                {t.label}
              </button>
            ))}
          </div>
          <span className="spacer" />
          <input
            type="text"
            style={{ width: 150 }}
            placeholder="Other gene (e.g. CCN2)"
            value={customTarget}
            onChange={(e) => setCustomTarget(e.target.value)}
            onKeyDown={(e) => {
              if (e.key === "Enter" && customTarget.trim()) {
                setActiveTarget(customTarget.trim().toUpperCase());
              }
            }}
          />
          <button
            type="button"
            className="ghost mini"
            onClick={() => customTarget.trim() && setActiveTarget(customTarget.trim().toUpperCase())}
          >
            Inspect Target
          </button>
          <button
            type="button"
            className="mini"
            onClick={() =>
              fill(
                `Evaluate ${activeTarget} target structure pocket quality gate, stereochemical direction, top screening hits, and Me-Better comparison vs its clinical reference`,
                "target-admet-evaluation"
              )
            }
          >
            Ask Agent
          </button>
        </div>
      </div>

      {loadingTarget && (
        <div className="card row" style={{ marginBottom: 14 }}>
          <span className="spinner" />
          <span className="muted">Evaluating {activeTarget} structure gate &amp; screening profile...</span>
        </div>
      )}
      {targetError && <div className="card" style={{ marginBottom: 14, color: "var(--bad)" }}>{targetError}</div>}

      {/* Target QC & Me-Better */}
      {pq && (
        <div className="grid cols-2" style={{ gap: 14, marginBottom: 14 }}>
          <div
            className="card"
            style={
              String(pq.docking_gate).includes("BLOCK")
                ? { borderColor: "#fecaca", background: "#fef2f2" }
                : undefined
            }
          >
            <div className="row" style={{ marginBottom: 8 }}>
              <h2 style={{ margin: 0 }}>Gate-4 Pocket &amp; Gate-3 Direction: {pqTarget}</h2>
              <span className="spacer" />
              <span className={`badge ${String(pq.docking_gate).includes("BLOCK") ? "red" : "green"}`}>
                {pq.docking_gate}
              </span>
            </div>
            <div className="kv">
              <div>Primary Crystal / Biology</div>
              <div>{pqPdb} ({pqBio})</div>
              <div>Re-dock RMSD</div>
              <div className="mono">{pqRmsd != null ? `${Number(pqRmsd).toFixed(3)} A` : "— (Blocked / N/A)"}</div>
              <div>Disease Direction (Human Genetics)</div>
              <div><span className="badge blue">{sd?.disease_therapeutic_direction || "—"}</span></div>
              <div>gnomAD LOEUF / Score Tier</div>
              <div className="mono">{pq.genetics_and_essentiality?.gnomad_loeuf ?? "—"} · {pq.genetics_and_essentiality?.scorecard_tier || "—"}</div>
            </div>
            {pq.gate_reason && <div className="small" style={{ marginTop: 8 }}>{pq.gate_reason}</div>}
          </div>

          {mb ? (
            <div className="card">
              <div className="row" style={{ marginBottom: 8 }}>
                <h2 style={{ margin: 0 }}>Me-Better vs. Clinical Reference</h2>
                <span className="spacer" />
                <span className="badge green">{mb.verdict}</span>
              </div>
              <div className="grid cols-2" style={{ gap: 10 }}>
                <div className="fact-tile">
                  <div className="small muted">Lead Candidate</div>
                  <div style={{ fontWeight: 700 }}>{mb.lead_name} <span className="small muted mono">({mb.lead_id})</span></div>
                  {leadImg && (
                    <img
                      src={`/api/v1/drug-activity/structures/${encodeURIComponent(leadImg)}`}
                      alt={mb.lead_name}
                      style={{ width: "100%", maxHeight: 110, objectFit: "contain", margin: "6px 0" }}
                    />
                  )}
                  <div className="small mono muted">Vina {mb.lead_vina_kcal_mol} · LE {mb.lead_le} · T-DIKI {mb.lead_tdiki}</div>
                </div>
                <div className="fact-tile">
                  <div className="small muted">Clinical Reference</div>
                  <div style={{ fontWeight: 700 }}>{mb.ref_name} <span className="small muted mono">({mb.ref_id})</span></div>
                  {refImg && (
                    <img
                      src={`/api/v1/drug-activity/structures/${encodeURIComponent(refImg)}`}
                      alt={mb.ref_name}
                      style={{ width: "100%", maxHeight: 110, objectFit: "contain", margin: "6px 0" }}
                    />
                  )}
                  <div className="small mono muted">Vina {mb.ref_vina_kcal_mol} · LE {mb.ref_le} · T-DIKI {mb.ref_tdiki}</div>
                </div>
              </div>
              <div className="row" style={{ gap: 6, marginTop: 8, flexWrap: "wrap" }}>
                <span className="badge green mono">dT-DIKI: -{mb.delta_tdiki_reduction}</span>
                <span className="badge blue mono">dhERG: -{mb.delta_herg_reduction}</span>
                <span className="badge blue mono">dDILI: -{mb.delta_dili_reduction}</span>
                <span className="badge grey mono">ECFP4 Tanimoto: {mb.ecfp4_tanimoto}</span>
              </div>
            </div>
          ) : (
            <div className="card">
              <h2>Me-Better Lead Comparison</h2>
              <div className="muted small">
                {String(pq.docking_gate).includes("BLOCK")
                  ? `Blocked by Gate-4 Pocket QC (${pqPdb}): downstream Me-Better screening is halted until a co-factor-complete structure is validated.`
                  : "No precomputed clinical reference pair for this custom target."}
              </div>
            </div>
          )}
        </div>
      )}

      {/* Screened Hits Table */}
      {hits.length > 0 && (
        <div className="card" style={{ marginBottom: 14 }}>
          <div className="row" style={{ marginBottom: 8 }}>
            <h2 style={{ margin: 0 }}>{activeTarget} Multi-Parameter Screened Leads ({hits.length})</h2>
            <span className="spacer" />
            <span className="small muted">Vina + LE + T-DIKI v3 + 41-ADMET Systemic Safety</span>
          </div>
          <div className="scroll" style={{ maxHeight: 320 }}>
            <table>
              <thead>
                <tr>
                  <th>#</th>
                  <th>Candidate</th>
                  <th>Vina (kcal/mol)</th>
                  <th>LE</th>
                  <th>T-DIKI v3</th>
                  <th>Sys. Tox Mean</th>
                  <th>QED</th>
                  <th>Verdict</th>
                </tr>
              </thead>
              <tbody>
                {hits.map((h: any, idx: number) => (
                  <tr key={idx}>
                    <td className="mono muted">{h.rank || idx + 1}</td>
                    <td>
                      {String(h.compound_id || "").startsWith("BRD-") ? (
                        <Link href={`/compound/?id=${encodeURIComponent(h.compound_id)}`} prefetch={false}>
                          {h.compound_name}
                        </Link>
                      ) : (
                        <strong>{h.compound_name}</strong>
                      )}
                      <div className="small muted mono">{h.compound_id}</div>
                    </td>
                    <td className="mono">{h.vina_affinity_kcal_mol}</td>
                    <td className="mono">{h.ligand_efficiency}</td>
                    <td className="mono">{h.tdiki_struct}</td>
                    <td className="mono">{h.sys_tox_mean}</td>
                    <td className="mono">{h.qed}</td>
                    <td>
                      <span className={`badge ${String(h.me_better_verdict).includes("ref") ? "grey" : "blue"}`}>
                        {h.me_better_verdict}
                      </span>
                    </td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        </div>
      )}

      {/* Live Custom SMILES T-DIKI v3 + 41-ADMET Scorer */}
      <div className="card" style={{ marginBottom: 14 }}>
        <div className="row" style={{ marginBottom: 8 }}>
          <h2 style={{ margin: 0 }}>Live SMILES T-DIKI v3 &amp; 41-ADMET Auditor</h2>
          <span className="spacer" />
          <div className="chip-row">
            {SMILES_PRESETS.map((p) => (
              <button key={p.label} type="button" className="chip" onClick={() => setSmilesInput(p.smiles)}>
                {p.label}
              </button>
            ))}
          </div>
        </div>
        <div className="row" style={{ gap: 8 }}>
          <input
            type="text"
            style={{ flex: 1 }}
            value={smilesInput}
            onChange={(e) => setSmilesInput(e.target.value)}
            placeholder="Paste canonical SMILES..."
          />
          <button type="button" onClick={runSmilesAudit} disabled={smilesBusy}>
            {smilesBusy ? "Scoring..." : "Score T-DIKI v3 + 41-ADMET"}
          </button>
          <button
            type="button"
            className="ghost"
            onClick={() =>
              fill(
                `Evaluate T-DIKI v3 nephrotoxicity, transporter clues, and 41-ADMET audit for SMILES ${smilesInput.trim()}`,
                "toxicity-rescue"
              )
            }
          >
            Ask Agent
          </button>
        </div>
        {(smilesTdiki || smilesAdmet) && (
          <div className="grid cols-2" style={{ gap: 10, marginTop: 10 }}>
            {smilesTdiki && (
              <div className="fact-tile">
                <div className="row" style={{ gap: 6, marginBottom: 4 }}>
                  <strong>T-DIKI v3 {smilesTdiki.status === "lite_proxy_only" ? "(Lite Proxy)" : "Frozen Read-Only"}</strong>
                  <DikiBadge tier={smilesTdiki.renal_injury_prediction?.tdiki_tier} />
                  {smilesTdiki.renal_injury_prediction?.tdiki_struct != null && (
                    <span className="small muted mono">p={smilesTdiki.renal_injury_prediction.tdiki_struct}</span>
                  )}
                </div>
                {smilesTdiki.status === "lite_proxy_only" ? (
                  <div className="small muted">{smilesTdiki.note}</div>
                ) : (
                  <div className="small mono muted">
                    3D={smilesTdiki.renal_injury_prediction?.tdiki_3d ?? "—"} · Tr={smilesTdiki.renal_injury_prediction?.tdiki_transporter ?? "—"} · AD={smilesTdiki.applicability_domain?.in_domain ? "In-Domain" : "OOD"}
                  </div>
                )}
              </div>
            )}
            {smilesAdmet && (
              <div className="fact-tile">
                <div className="row" style={{ gap: 6, marginBottom: 4 }}>
                  <strong>41-ADMET Systemic Gate</strong>
                  <span className={`badge ${smilesAdmet.admet_verdict === "Clean" ? "green" : smilesAdmet.admet_verdict === "Caution" ? "amber" : "red"}`}>
                    {smilesAdmet.admet_verdict}
                  </span>
                </div>
                <div className="small mono muted">
                  hERG={smilesAdmet.summary_metrics?.hERG ?? "—"} · DILI={smilesAdmet.summary_metrics?.DILI ?? "—"} · AMES={smilesAdmet.summary_metrics?.AMES ?? "—"} · CYP3A4={smilesAdmet.summary_metrics?.CYP3A4 ?? "—"}
                </div>
              </div>
            )}
          </div>
        )}
      </div>

      {/* 16-Crystal Benchmark & Upstream Trap Audit */}
      {overview && (
        <div className="grid cols-2" style={{ gap: 14 }}>
          <div className="card">
            <h2>16-Crystal Re-Dock &amp; Gate-4 Suite</h2>
            <div className="scroll" style={{ maxHeight: 300 }}>
              <table>
                <thead>
                  <tr>
                    <th>Target</th>
                    <th>PDB</th>
                    <th>RMSD (A)</th>
                    <th>Gate</th>
                    <th>Reason</th>
                  </tr>
                </thead>
                <tbody>
                  {(overview.redock_benchmark || []).map((r: any, i: number) => (
                    <tr key={i}>
                      <td><strong>{r.symbol}</strong></td>
                      <td className="mono">{r.pdb_id}</td>
                      <td className="mono">{r.rmsd_angstrom != null ? Number(r.rmsd_angstrom).toFixed(2) : "—"}</td>
                      <td>
                        <span className={`badge ${r.passed ? "green" : "red"}`}>
                          {r.gate_status}
                        </span>
                      </td>
                      <td className="small muted">{r.reason}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </div>

          <div className="card">
            <h2>Upstream RTPS / 41-ADMET Trap Audit</h2>
            <div className="scroll" style={{ maxHeight: 300 }}>
              <table>
                <thead>
                  <tr>
                    <th>Compound</th>
                    <th>DKD_tub RTPS</th>
                    <th>T-DIKI</th>
                    <th>hERG</th>
                    <th>AMES</th>
                    <th>CYP3A4</th>
                  </tr>
                </thead>
                <tbody>
                  {(overview.upstream_rtps_audit || []).map((r: any, i: number) => (
                    <tr key={i}>
                      <td>
                        <Link href={`/compound/?id=${encodeURIComponent(r.compound_id)}`} prefetch={false}>{r.compound_name}</Link>
                        <div className="small muted">{r.moa}</div>
                      </td>
                      <td className="mono">{r.rtps_dkd_tub}</td>
                      <td><DikiBadge tier={r.tdiki_tier} /></td>
                      <td className="mono" style={{ color: r.hERG != null && Number(r.hERG) >= 0.7 ? "var(--bad)" : undefined }}>
                        {r.hERG != null ? Number(r.hERG).toFixed(3) : "—"}
                      </td>
                      <td className="mono" style={{ color: r.AMES != null && Number(r.AMES) >= 0.7 ? "var(--bad)" : undefined }}>
                        {r.AMES != null ? Number(r.AMES).toFixed(3) : "—"}
                      </td>
                      <td className="mono" style={{ color: r.CYP3A4 != null && Number(r.CYP3A4) >= 0.7 ? "var(--bad)" : undefined }}>
                        {r.CYP3A4 != null ? Number(r.CYP3A4).toFixed(3) : "—"}
                      </td>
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
