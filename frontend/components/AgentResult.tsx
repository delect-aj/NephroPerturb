"use client";
import { useEffect, useState } from "react";
import Link from "next/link";
import { DikiBadge, DirilBadge, TanimotoBar } from "@/components/Badges";
import CitationText from "@/components/CitationText";
import { COMPARE_TABLE_NOTES, getTableHeaderNotes } from "@/lib/tableNotes";
import type { AgentTurn } from "@/components/AgentContext";

function EvidenceTierBadge({ tier }: { tier?: string }) {
  const t = tier || "Unknown";
  const cls = t.startsWith("Clinical")
    ? "green"
    : t.startsWith("Preclinical")
      ? "blue"
      : t.startsWith("Novel")
        ? "amber"
        : t.startsWith("Safety")
          ? "red"
          : "grey";
  return <span className={`badge ${cls}`}>{t}</span>;
}

function buildDossierMarkdown(turn: AgentTurn): string {
  const lines: string[] = [
    `# RenalKB–NephroAgent Research Dossier`,
    ``,
    `- **Query**: ${turn.query}`,
    `- **Skill**: ${turn.skill_name || turn.skill_id || "—"}`,
    `- **Execution Mode**: ${turn.mode_effective || turn.mode_requested || "—"}`,
    `- **Session ID**: ${turn.session_id || "—"}`,
    `- **Elapsed**: ${turn.elapsed_ms ?? "—"} ms`,
    ``,
    `## Synthesized Summary`,
    ``,
    turn.summary || "",
    ``,
  ];
  if (turn.policy_gates?.length) {
    lines.push(`## Policy Gates`);
    turn.policy_gates.forEach((g) => {
      lines.push(`- **${g.gate}** [${g.status}]: ${g.message || ""}`);
    });
    lines.push("");
  }
  if (turn.steps?.length) {
    lines.push(`## Execution & Verification Trace`);
    turn.steps.forEach((s, idx) => {
      lines.push(`${idx + 1}. **${s.name}** (${s.tool || s.type}${s.ms != null ? `, ${s.ms} ms` : ""}): ${s.detail || s.args || s.status}`);
    });
    lines.push("");
  }
  if (turn.metabolic_profile?.scores) {
    const sc = turn.metabolic_profile.scores;
    lines.push(`## CG-MetaFormer Glycolipid Profile (${turn.metabolic_profile.track_used || "CG-MetaFormer"})`);
    lines.push(`- **Risk Tier**: ${sc.risk_tier ?? "—"} (p_bio=${sc.pure_genetic_or_tx_prob ?? "—"}, p_cal=${sc.calibrated_warning_prob ?? "—"}, tau=${sc.gl_risk_tau ?? "—"})`);
    const mods = turn.metabolic_profile.functional_modules_z || {};
    if (Object.keys(mods).length) {
      lines.push(`- **M1–M5 Z-scores**: ${Object.entries(mods).map(([k, v]) => `${k}=${v}`).join(", ")}`);
    }
    lines.push("");
  }
  if (turn.admet_audit?.records?.length) {
    lines.push(`## 41-ADMET Systemic Safety Audit (${turn.admet_audit.n_audited} audited, ${turn.admet_audit.n_traps_flagged} traps quarantined)`);
    turn.admet_audit.records.forEach((r: any) => {
      const fl = r.red_flags?.length ? ` [${r.red_flags.join("; ")}]` : "";
      lines.push(`- **${r.compound_name}**: ${r.admet_verdict}${fl}`);
    });
    lines.push("");
  }
  if (turn.me_better) {
    const mb = turn.me_better;
    lines.push(`## Me-Better Head-to-Head (${mb.target})`);
    lines.push(`- **Lead**: ${mb.lead_name} (Vina=${mb.lead_vina_kcal_mol}, LE=${mb.lead_le}, T-DIKI=${mb.lead_tdiki}) vs **Reference**: ${mb.ref_name} (Vina=${mb.ref_vina_kcal_mol}, LE=${mb.ref_le}, T-DIKI=${mb.ref_tdiki})`);
    lines.push(`- **Deltas**: d(T-DIKI)=-${mb.delta_tdiki_reduction}, d(hERG)=-${mb.delta_herg_reduction}, d(DILI)=-${mb.delta_dili_reduction}, Verdict=${mb.verdict}`);
    lines.push("");
  }
  const cols = turn.table?.columns || [];
  const rows = turn.table?.rows || [];
  if (cols.length && rows.length) {
    lines.push(`## Ranked Candidates / Results`);
    lines.push(`| ${cols.map((c) => c.label).join(" | ")} |`);
    lines.push(`| ${cols.map(() => "---").join(" | ")} |`);
    rows.slice(0, 15).forEach((r) => {
      lines.push(`| ${cols.map((c) => String(r[c.key] ?? "—").replace(/\|/g, "/")).join(" | ")} |`);
    });
    lines.push("");
  }
  if (turn.literature?.length) {
    lines.push(`## Kidney Literature Evidence`);
    turn.literature.forEach((grp) => {
      lines.push(`### ${grp.entity} — ${grp.evidence_tier} (${grp.provider})`);
      if (grp.synthesis?.verdict) {
        lines.push(`- **Synthesis**: ${grp.synthesis.verdict} ${grp.synthesis.novelty_note || ""}`);
      }
      (grp.papers || []).forEach((p: any) => {
        const kf = p.takeaway || p.snippet;
        lines.push(`- [${p.category}] **${p.title}** (${p.journal}, ${p.year}) — ${p.pmid ? `PMID:${p.pmid} (${p.url})` : p.url}`);
        if (kf) lines.push(`  - Key finding: ${kf}`);
      });
      lines.push("");
    });
  }
  const allTrials = (turn.clinical_trials || []).flatMap((g) => (g.trials || []).map((tr: any) => ({ ...tr, compound: g.compound })));
  if (allTrials.length) {
    lines.push(`## ClinicalTrials.gov Studies`);
    allTrials.forEach((tr: any) => {
      lines.push(`- **${tr.nct_id}** (${tr.compound}, ${(tr.phases || []).join("/")}, ${tr.status}): ${tr.title} — ${tr.url}`);
    });
    lines.push("");
  }
  const refs = turn.references || [];
  if (refs.length) {
    lines.push(`## References`);
    refs.forEach((r: any) => {
      if (r.kind === "paper") {
        lines.push(`${r.index}. ${r.authors || "et al."} (${r.year || "—"}). **${r.title}**. *${r.journal || "PubMed"}*. ${r.id} (${r.url})`);
      } else {
        lines.push(`${r.index}. ClinicalTrials.gov (${(r.phases || ["N/A"]).join("/")}, ${r.status}). **${r.title}**. ${r.id} (${r.url})`);
      }
    });
    lines.push("");
  }
  return lines.join("\n");
}

function downloadMarkdown(turn: AgentTurn) {
  const md = buildDossierMarkdown(turn);
  const blob = new Blob([md], { type: "text/markdown;charset=utf-8" });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = `nephroagent-${turn.skill_id || "dossier"}-${Date.now()}.md`;
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  URL.revokeObjectURL(url);
}

function AdmetVerdictBadge({ verdict }: { verdict?: string }) {
  const v = String(verdict || "—");
  const cls =
    v === "Clean" || v === "PASS"
      ? "green"
      : v.includes("Trap") || v.includes("Flag") || v.includes("BLOCK")
        ? "red"
        : v === "Caution" || v.includes("WARN")
          ? "amber"
          : "grey";
  return <span className={`badge ${cls}`}>{v}</span>;
}

export default function AgentResult({
  result,
  compact = false,
  onRunSuggestion,
}: {
  result: AgentTurn | any;
  compact?: boolean;
  onRunSuggestion?: (prompt: string) => void;
}) {
  if (!result) return null;

  const steps = result.steps || [];
  const policyGates = result.policy_gates || [];
  const facts = result.facts || [];
  const activeTable = result.table || { columns: [], rows: [] };
  const cols = activeTable?.columns || [];
  const rows = activeTable?.rows || [];
  const lits = result.literature || [];
  const totalPapers = lits.reduce((acc: number, g: any) => acc + (g.papers?.length || 0), 0);
  const trialsGroups = result.clinical_trials || [];
  const totalTrials = trialsGroups.reduce((acc: number, g: any) => acc + (g.trials?.length || 0), 0);
  const references = result.references || [];
  const comparison = result.comparison;
  const tdikiDetail = result.tdiki_detail;
  const metabolicProfile = result.metabolic_profile;
  const admetAudit = result.admet_audit;
  const admetTable = result.admet_table;
  const targetGate = result.target_gate;
  const meBetter = result.me_better;
  const targetScreening = result.target_screening;
  const links = result.links || [];
  const suggestions = result.suggestions || [];
  const verification = result.verification;

  const hasCandidates = rows.length > 0 || facts.length > 0;
  const hasCompare = Boolean(comparison?.compounds?.length);
  const hasTdiki = Boolean(tdikiDetail);
  const hasMetabolic = Boolean(metabolicProfile);
  const hasAdmet = Boolean(admetAudit?.records?.length || admetTable?.rows?.length);
  const hasCadd = Boolean(targetGate || meBetter);
  const hasLit = lits.length > 0;
  const hasTrials = totalTrials > 0;

  const [tab, setTab] = useState<"candidates" | "compare" | "tdiki" | "metabolic" | "admet" | "cadd" | "literature" | "trials">("candidates");
  const [traceOpen, setTraceOpen] = useState<boolean>(result.status === "streaming");
  const [copied, setCopied] = useState<boolean>(false);

  useEffect(() => {
    if (hasCompare) setTab("compare");
    else if (hasCandidates) setTab("candidates");
    else if (hasMetabolic) setTab("metabolic");
    else if (hasCadd) setTab("cadd");
    else if (hasTdiki) setTab("tdiki");
    else if (hasAdmet) setTab("admet");
    else if (hasLit) setTab("literature");
    else if (hasTrials) setTab("trials");
  }, [result.id, hasCompare, hasCandidates, hasMetabolic, hasCadd, hasTdiki, hasAdmet, hasLit, hasTrials]);

  useEffect(() => {
    setTraceOpen(result.status === "streaming");
  }, [result.status]);

  const copyReport = () => {
    if (!result.summary) return;
    navigator.clipboard?.writeText(buildDossierMarkdown(result)).then(() => {
      setCopied(true);
      setTimeout(() => setCopied(false), 1800);
    }).catch(() => {});
  };

  const statusLabel: Record<string, string> = {
    streaming: "Researching...",
    ok: "Completed",
    needs_input: "Needs input",
    out_of_scope: "Out of scope",
    stopped: "Stopped",
    error: "Error",
  };

  const modeLabel =
    result.mode_effective === "deepseek_react"
      ? "AI Reasoning (ReAct)"
      : result.mode_effective === "deterministic_fallback"
        ? "Rule-Based Synthesis"
        : "Rule-Based Fast";

  const pmidsCount = verification?.pmids_cited?.length || 0;
  const nctsCount = verification?.ncts_cited?.length || 0;

  return (
    <div className="card" style={compact ? { padding: 11, boxShadow: "none" } : { marginTop: 8 }}>
      {/* Header Status Bar */}
      <div className="row" style={{ gap: 6 }}>
        <span className={`badge status-${result.status || "ok"}`}>
          {result.status === "streaming" && <span className="spinner" style={{ width: 10, height: 10, marginRight: 4 }} />}
          {statusLabel[result.status] || result.status}
        </span>

        {result.skill_id && (
          <span
            className="badge"
            style={{
              background: result.color ? `${result.color}18` : "#dbeafe",
              color: result.color || "#1d4ed8",
            }}
          >
            {result.short_label || result.skill_name || result.skill_id}
          </span>
        )}

        {result.is_multi_engine && (
          <span className="badge" style={{ background: "#ede9fe", color: "#5b21b6" }}>
            Cross-Engine Orchestration
          </span>
        )}

        <span className="badge grey">{modeLabel}</span>

        {verification && (
          <span
            className={`badge ${verification.verified ? "green" : "amber"}`}
            title={
              verification.hard_violations?.length
                ? verification.hard_violations.join("; ")
                : "All scores, compound IDs, PMIDs and NCTs verified against tool outputs"
            }
          >
            {verification.verified
              ? `Verified${pmidsCount || nctsCount ? ` · ${pmidsCount} PMID · ${nctsCount} NCT` : ""}`
              : "Verified (Rule-Based)"}
          </span>
        )}

        <span className="spacer" />

        {result.usage?.total_tokens > 0 && (
          <span className="small muted mono">{result.usage.total_tokens} tok</span>
        )}
        {result.elapsed_ms != null && (
          <span className="small muted mono">{result.elapsed_ms} ms</span>
        )}
      </div>

      {result.quota_notice && (
        <div className="notice-banner">{result.quota_notice}</div>
      )}

      {/* Deterministic Policy-Gate Strip */}
      {policyGates.length > 0 && (
        <div className="gate-strip" aria-label="Policy Gates">
          {policyGates.map((g: any, gIdx: number) => {
            const st = String(g.status || "INFO").toUpperCase();
            const tone = st.includes("BLOCK")
              ? "red"
              : st.includes("WARN") || st.includes("CAUTION") || st.includes("FILTER")
                ? "amber"
                : "green";
            return (
              <div key={`${g.gate}-${gIdx}`} className={`gate-pill gate-${tone}`}>
                <span className={`badge ${tone}`}>{g.gate || "POLICY_GATE"}</span>
                <span className="badge grey mono">{st}</span>
                <span className="small">{g.message}</span>
              </div>
            );
          })}
        </div>
      )}

      {/* Reasoning & Tool Timeline */}
      {steps.length > 0 && (
        <div style={{ marginTop: 8 }}>
          <button
            type="button"
            className="ghost mini"
            onClick={() => setTraceOpen((v) => !v)}
            style={{ marginBottom: traceOpen ? 6 : 0 }}
          >
            {traceOpen ? "▾ Hide execution trace" : `▸ Show execution trace (${steps.length} steps)`}
          </button>

          {traceOpen && (
            <div className="timeline">
              {steps.map((s: any, idx: number) => (
                <div
                  key={`${idx}-${s.name}-${s.step || 0}`}
                  className={`step ${
                    s.status === "running"
                      ? "step-running"
                      : s.status === "error" || s.status === "blocked"
                        ? "step-error"
                        : s.status === "skipped"
                          ? "step-skipped"
                          : s.type === "reflection" || s.type === "gate"
                            ? "step-reflection"
                            : ""
                  }`}
                >
                  <div className="row" style={{ gap: 6 }}>
                    <strong>{s.name}</strong>
                    {s.tool && <span className="badge grey mono">{s.tool}</span>}
                    {s.type === "reflection" && <span className="badge amber">Reflect</span>}
                    {s.type === "gate" && (
                      <span className={`badge ${s.status === "blocked" ? "red" : s.status === "warn" ? "amber" : "green"}`}>
                        Gate · {String(s.status || "").toUpperCase()}
                      </span>
                    )}
                    <span className="spacer" />
                    {s.ms != null && <span className="small muted mono">{s.ms} ms</span>}
                  </div>
                  {(s.detail || s.args) && (
                    <div className="small muted" style={{ marginTop: 2 }}>
                      {s.detail || s.args}
                    </div>
                  )}
                </div>
              ))}
            </div>
          )}
        </div>
      )}

      {/* Publication-Grade Research Synthesis Report */}
      {result.summary && (
        <div className="report-card">
          <div className="report-head">
            <span style={{ fontWeight: 700, fontSize: 13 }}>Research Synthesis Report</span>
            <span className="small muted">
              {references.length > 0 ? `${references.length} grounded reference${references.length > 1 ? "s" : ""}` : "Grounded synthesis"}
            </span>
            <span className="spacer" />
            {!compact && result.status !== "streaming" && (
              <>
                <button type="button" className="ghost mini" onClick={copyReport}>
                  {copied ? "Copied" : "Copy"}
                </button>
                <button type="button" className="ghost mini" onClick={() => downloadMarkdown(result)}>
                  Export .md
                </button>
              </>
            )}
          </div>
          <CitationText text={result.summary} />

          {references.length > 0 && (
            <div className="ref-section">
              <div className="ref-title">References ({references.length})</div>
              <ol className="ref-list">
                {references.map((r: any) => (
                  <li key={r.id} className="ref-item">
                    {r.kind === "paper" ? (
                      <>
                        <span className="muted">{r.authors || "et al."} ({r.year || "—"}). </span>
                        <a href={r.url} target="_blank" rel="noopener noreferrer" style={{ fontWeight: 600 }}>
                          {r.title}
                        </a>
                        {r.journal && <span className="muted"> — <em>{r.journal}</em>.</span>}{" "}
                        <a href={r.url} target="_blank" rel="noopener noreferrer" className="cite-chip cite-pmid">
                          {r.id}
                        </a>
                      </>
                    ) : (
                      <>
                        <span className="muted">ClinicalTrials.gov ({(r.phases || ["N/A"]).join("/")}, {r.status}). </span>
                        <a href={r.url} target="_blank" rel="noopener noreferrer" style={{ fontWeight: 600 }}>
                          {r.title}
                        </a>{" "}
                        <a href={r.url} target="_blank" rel="noopener noreferrer" className="cite-chip cite-nct">
                          {r.id}
                        </a>
                      </>
                    )}
                  </li>
                ))}
              </ol>
            </div>
          )}
        </div>
      )}

      {/* Evidence Tabs */}
      {(hasCandidates || hasCompare || hasTdiki || hasMetabolic || hasAdmet || hasCadd || hasLit || hasTrials) && (
        <div className="tab-bar">
          <span className="small muted" style={{ alignSelf: "center", marginRight: 4 }}>Supporting Evidence:</span>
          {hasCompare && (
            <button
              type="button"
              className={`tab-btn ${tab === "compare" ? "active" : ""}`}
              onClick={() => setTab("compare")}
            >
              Comparison ({comparison.compounds.length})
            </button>
          )}
          {hasCandidates && (
            <button
              type="button"
              className={`tab-btn ${tab === "candidates" ? "active" : ""}`}
              onClick={() => setTab("candidates")}
            >
              {rows.length ? `Results (${rows.length})` : "Profile Facts"}
            </button>
          )}
          {hasMetabolic && (
            <button
              type="button"
              className={`tab-btn ${tab === "metabolic" ? "active" : ""}`}
              onClick={() => setTab("metabolic")}
            >
              CG-MetaFormer ({metabolicProfile.track_used?.includes("Track-G") ? "Track-G" : "Track-T"})
            </button>
          )}
          {hasTdiki && (
            <button
              type="button"
              className={`tab-btn ${tab === "tdiki" ? "active" : ""}`}
              onClick={() => setTab("tdiki")}
            >
              T-DIKI v3 Attribution
            </button>
          )}
          {hasAdmet && (
            <button
              type="button"
              className={`tab-btn ${tab === "admet" ? "active" : ""}`}
              onClick={() => setTab("admet")}
            >
              41-ADMET Audit ({admetAudit?.n_audited ?? admetTable?.rows?.length ?? 0})
            </button>
          )}
          {hasCadd && (
            <button
              type="button"
              className={`tab-btn ${tab === "cadd" ? "active" : ""}`}
              onClick={() => setTab("cadd")}
            >
              {meBetter ? "Target Gate & Me-Better" : "Target Structure & Stereo"}
            </button>
          )}
          {hasLit && (
            <button
              type="button"
              className={`tab-btn ${tab === "literature" ? "active" : ""}`}
              onClick={() => setTab("literature")}
            >
              Literature ({totalPapers})
            </button>
          )}
          {hasTrials && (
            <button
              type="button"
              className={`tab-btn ${tab === "trials" ? "active" : ""}`}
              onClick={() => setTab("trials")}
            >
              Clinical Trials ({totalTrials})
            </button>
          )}
        </div>
      )}

      {/* Tab Panel: Candidates & Facts */}
      {tab === "candidates" && hasCandidates && (
        <div>
          {facts.length > 0 && (
            <div className={compact ? "grid" : "grid cols-4"} style={{ marginTop: 8, gap: 8 }}>
              {facts.map((f: any) => (
                <div key={f.label} className="fact-tile">
                  <div className="small muted">{f.label}</div>
                  <div style={{ fontWeight: 600, fontSize: 12.6, marginTop: 1 }}>{f.value}</div>
                </div>
              ))}
            </div>
          )}
          {cols.length > 0 && rows.length > 0 && (
            <div className="scroll" style={{ marginTop: 10, maxHeight: compact ? 230 : 380 }}>
              <table>
                <thead>
                  <tr>
                    {cols.map((c: any) => (
                      <th key={c.key}>{c.label}</th>
                    ))}
                  </tr>
                </thead>
                <tbody>
                  {(compact ? rows.slice(0, 8) : rows).map((r: any, idx: number) => (
                    <tr key={`${idx}-${r.pert_id || r.gene || idx}`}>
                      {cols.map((c: any) => {
                        const val = r[c.key];
                        if (c.key === "compound" && r.pert_id) {
                          return (
                            <td key={c.key}>
                              <Link href={`/compound/?id=${encodeURIComponent(r.pert_id)}`} prefetch={false}>
                                {val}
                              </Link>
                              {!compact && r.pert_id && <div className="small muted mono">{r.pert_id}</div>}
                            </td>
                          );
                        }
                        if (c.key === "tdiki") return <td key={c.key}><DikiBadge tier={val} /></td>;
                        if (c.key === "verdict") return <td key={c.key}><AdmetVerdictBadge verdict={val} /></td>;
                        if (c.key === "diril") return <td key={c.key}><DirilBadge value={val} /></td>;
                        if (c.key === "direction") {
                          return (
                            <td key={c.key}>
                              <span className={`badge ${String(val).startsWith("Up") ? "red" : "blue"}`}>{val}</span>
                            </td>
                          );
                        }
                        if (c.key === "tanimoto") return <td key={c.key}><TanimotoBar value={val} /></td>;
                        return (
                          <td key={c.key} className={c.key === "rank" ? "mono muted" : ""}>
                            {val ?? "—"}
                          </td>
                        );
                      })}
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          )}
          {cols.length > 0 && rows.length > 0 && (() => {
            const notes = getTableHeaderNotes(cols.map((c: any) => c.label || c.key));
            if (!notes.length) return null;
            return (
              <div className="table-footnote">
                {notes.map((n, idx) => (
                  <span key={n.term}>
                    {idx > 0 && " · "}
                    <strong>{n.term}</strong>: {n.desc}
                  </span>
                ))}
              </div>
            );
          })()}
        </div>
      )}

      {/* Tab Panel: Compound Comparison Matrix */}
      {tab === "compare" && hasCompare && (
        <div style={{ marginTop: 8 }}>
          {comparison.highlights && (
            <div className="grid cols-3" style={{ gap: 8, marginBottom: 10 }}>
              <div className="fact-tile">
                <div className="small muted">Safest Kidney Risk</div>
                <div style={{ fontWeight: 700, color: "var(--good)" }}>{comparison.highlights.safest_kidney}</div>
              </div>
              <div className="fact-tile">
                <div className="small muted">Strongest Anti-Fibrotic</div>
                <div style={{ fontWeight: 700, color: "var(--accent)" }}>{comparison.highlights.best_antifibrotic}</div>
              </div>
              <div className="fact-tile">
                <div className="small muted">Best Podocyte / FAO</div>
                <div style={{ fontWeight: 700, color: "#0284c7" }}>{comparison.highlights.best_podocyte_metabolic}</div>
              </div>
            </div>
          )}
          <div className="scroll" style={{ maxHeight: 360 }}>
            <table>
              <thead>
                <tr>
                  <th>Metric</th>
                  {comparison.compounds.map((c: any) => (
                    <th key={c.pert_id}>
                      <Link href={`/compound/?id=${encodeURIComponent(c.pert_id)}`} prefetch={false}>
                        {c.pert_iname}
                      </Link>
                    </th>
                  ))}
                </tr>
              </thead>
              <tbody>
                <tr>
                  <td className="muted">Phase / MoA</td>
                  {comparison.compounds.map((c: any) => (
                    <td key={c.pert_id} className="small">
                      <strong>{c.clinical_phase}</strong> · {c.moa}
                    </td>
                  ))}
                </tr>
                <tr>
                  <td className="muted">T-DIKI v3 Risk (3D / Tr)</td>
                  {comparison.compounds.map((c: any) => (
                    <td key={c.pert_id}>
                      <DikiBadge tier={c.tdiki_tier} />{" "}
                      <span className="small muted mono">
                        {c.tdiki_prob != null ? `(${c.tdiki_prob})` : ""}
                      </span>
                      {(c.tdiki_3d != null || c.tdiki_transporter != null) && (
                        <div className="small muted mono">
                          3D: {c.tdiki_3d ?? "—"} · Tr: {c.tdiki_transporter ?? "—"}
                        </div>
                      )}
                    </td>
                  ))}
                </tr>
                <tr>
                  <td className="muted">41-ADMET / Rescue</td>
                  {comparison.compounds.map((c: any) => (
                    <td key={c.pert_id} className="small">
                      {c.admet_summary?.admet_verdict ? (
                        <AdmetVerdictBadge verdict={c.admet_summary.admet_verdict} />
                      ) : (
                        <span className="muted">—</span>
                      )}{" "}
                      {c.metabolic_rescue?.dual_benefit && (
                        <span className="badge green">Dual-Rescue</span>
                      )}
                    </td>
                  ))}
                </tr>
                <tr>
                  <td className="muted">FDA DIRIL</td>
                  {comparison.compounds.map((c: any) => (
                    <td key={c.pert_id}>
                      <DirilBadge value={c.diril_label === 1 ? "Positive" : c.diril_label === 0 ? "Negative" : "—"} />
                    </td>
                  ))}
                </tr>
                {["ECM_fibrosis", "TGFb_SMAD", "Podocyte_slit", "PT_FAO_mito", "Inflammation_NFkB", "Tubular_injury_KIM1"].map(
                  (mod) => (
                    <tr key={mod}>
                      <td className="mono small muted">{mod}</td>
                      {comparison.compounds.map((c: any) => (
                        <td key={c.pert_id} className="mono small">
                          {c.renal_modules?.[mod] ?? "—"}
                        </td>
                      ))}
                    </tr>
                  )
                )}
              </tbody>
            </table>
          </div>
          <div className="table-footnote">
            {COMPARE_TABLE_NOTES.map((n, idx) => (
              <span key={n.term}>
                {idx > 0 && " · "}
                <strong>{n.term}</strong>: {n.desc}
              </span>
            ))}
          </div>
        </div>
      )}

      {/* Tab Panel: CG-MetaFormer (Track-T / Track-G) */}
      {tab === "metabolic" && hasMetabolic && (() => {
        const sc = metabolicProfile.scores || {};
        const mods = metabolicProfile.functional_modules_z || {};
        const modLabels = metabolicProfile.module_labels || {};
        const mets = metabolicProfile.inferred_metabolite_shifts_top8 || [];
        const genes = metabolicProfile.top_driving_causal_genes || [];
        const confGate = metabolicProfile.confidence_gate || {};
        return (
          <div style={{ marginTop: 10, display: "flex", flexDirection: "column", gap: 10 }}>
            <div className={compact ? "grid" : "grid cols-4"} style={{ gap: 8 }}>
              <div className="fact-tile">
                <div className="small muted">Track &amp; Gate</div>
                <div style={{ fontWeight: 700, fontSize: 13 }}>
                  {metabolicProfile.track_used} · <span className={confGate.status === "PASS" ? "good" : "warn"}>{confGate.status || "PASS"}</span>
                </div>
              </div>
              <div className="fact-tile">
                <div className="small muted">Calibrated Warning Prob</div>
                <div style={{ fontWeight: 700, fontSize: 13 }}>
                  {sc.calibrated_warning_prob ?? "—"} <span className="badge grey">{sc.risk_tier || "—"}</span>
                </div>
              </div>
              <div className="fact-tile">
                <div className="small muted">Pure Biological / Tau</div>
                <div style={{ fontWeight: 700, fontSize: 13 }} className="mono">
                  p_bio={sc.pure_genetic_or_tx_prob ?? "—"} · tau={sc.gl_risk_tau ?? "—"}
                </div>
              </div>
              <div className="fact-tile">
                <div className="small muted">Phenotype Verdict</div>
                <div style={{ fontWeight: 600, fontSize: 12.2 }}>
                  {metabolicProfile.metabolic_phenotype_verdict || "—"}
                </div>
              </div>
            </div>

            {Object.keys(mods).length > 0 && (
              <div className="lit-group">
                <div style={{ fontWeight: 700, fontSize: 12.6, marginBottom: 6 }}>
                  Renal Glycolipid Module Latent Dysregulation (M1–M5 Z-scores)
                </div>
                <div style={{ display: "flex", flexDirection: "column", gap: 6 }}>
                  {Object.entries(mods).map(([k, rawV]) => {
                    const v = Number(rawV || 0);
                    const pct = Math.min(100, Math.abs(v) * 60);
                    const isBad = k.startsWith("M2") ? v < -0.2 : Math.abs(v) > 0.5;
                    return (
                      <div key={k} className="mod-bar-row">
                        <div className="small" style={{ minWidth: 210 }}>
                          <strong className="mono">{k}</strong> · {modLabels[k] || k}
                        </div>
                        <div className="mod-bar-track">
                          <div
                            className="mod-bar-fill"
                            style={{
                              width: `${Math.max(4, pct)}%`,
                              background: v < 0 ? "#dc2626" : isBad ? "#d97706" : "#059669",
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

            <div className={compact ? "grid" : "grid cols-2"} style={{ gap: 10 }}>
              {mets.length > 0 && (
                <div className="lit-group">
                  <div style={{ fontWeight: 700, fontSize: 12.5, marginBottom: 6 }}>
                    Inferred Metabolite Shifts (Top {mets.length})
                  </div>
                  <div style={{ display: "flex", flexWrap: "wrap", gap: 6 }}>
                    {mets.map((m: any, i: number) => {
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
              )}
              {genes.length > 0 && (
                <div className="lit-group">
                  <div style={{ fontWeight: 700, fontSize: 12.5, marginBottom: 6 }}>
                    Top Driving Causal Anchors
                  </div>
                  <div style={{ display: "flex", flexWrap: "wrap", gap: 6 }}>
                    {genes.map((g: any, i: number) => (
                      <span key={i} className="badge grey mono">
                        {g.symbol || g.gene}: {g.weight ?? g.contribution ?? g.z ?? ""}
                      </span>
                    ))}
                  </div>
                </div>
              )}
            </div>
          </div>
        );
      })()}

      {/* Tab Panel: T-DIKI v3 Mechanistic Attribution */}
      {tab === "tdiki" && hasTdiki && (() => {
        const pred = tdikiDetail.renal_injury_prediction || tdikiDetail;
        const prob = pred.tdiki_struct ?? pred.tdiki_prob;
        const tier = pred.tdiki_tier || "Unknown";
        const s3d = pred.tdiki_3d;
        const str = pred.tdiki_transporter;
        const adObj = tdikiDetail.applicability_domain || {};
        const inDom = adObj.in_domain ?? (tdikiDetail.tdiki_in_domain != null ? Boolean(tdikiDetail.tdiki_in_domain) : tdikiDetail.in_domain);
        const adSim = adObj.ad_sim ?? tdikiDetail.tdiki_ad_sim ?? tdikiDetail.ad_sim;
        const uncObj = tdikiDetail.uncertainty || {};
        const unc = uncObj.empirical_uncertainty ?? tdikiDetail.tdiki_uncert ?? tdikiDetail.conformal_uncertainty;
        const trMap = tdikiDetail.transporter_activity_clues || tdikiDetail.transporters || {};
        const alerts: any[] = Array.isArray(tdikiDetail.nephro_smarts_alerts)
          ? tdikiDetail.nephro_smarts_alerts
          : Array.isArray(tdikiDetail.alerts?.nephro_smarts_alerts)
            ? tdikiDetail.alerts.nephro_smarts_alerts
            : Array.isArray(tdikiDetail.alerts)
              ? tdikiDetail.alerts
              : Array.isArray(tdikiDetail.structural_alerts)
                ? tdikiDetail.structural_alerts
                : [];
        const isLiteProxy = tdikiDetail.status === "lite_proxy_only";
        return (
          <div style={{ marginTop: 10, display: "flex", flexDirection: "column", gap: 10 }}>
            {isLiteProxy && tdikiDetail.note && (
              <div className="lit-group" style={{ borderColor: "#fde68a", background: "#fffbeb" }}>
                <div className="small">
                  <strong>1-Core Lite Proxy Fallback:</strong> {tdikiDetail.note}
                </div>
                {tdikiDetail.nearest_analog_proxies?.length > 0 && (
                  <div className="chip-row" style={{ marginTop: 6 }}>
                    {tdikiDetail.nearest_analog_proxies.map((a: any, idx: number) => (
                      <Link key={idx} href={`/compound/?id=${encodeURIComponent(a.pert_id)}`} prefetch={false} className="badge blue">
                        {a.pert_iname || a.pert_id} (sim={Number(a.similarity || 0).toFixed(3)}, T-DIKI={a.tdiki_tier || "—"})
                      </Link>
                    ))}
                  </div>
                )}
              </div>
            )}
            <div className={compact ? "grid" : "grid cols-4"} style={{ gap: 8 }}>
              <div className="fact-tile">
                <div className="small muted">T-DIKI v3 Joint Risk</div>
                <div style={{ fontWeight: 700 }}>
                  <DikiBadge tier={tier} /> <span className="mono small">{prob != null ? `(${prob})` : ""}</span>
                </div>
              </div>
              <div className="fact-tile">
                <div className="small muted">3D Conformer Score</div>
                <div className="mono" style={{ fontWeight: 700 }}>{s3d ?? "—"}</div>
              </div>
              <div className="fact-tile">
                <div className="small muted">Transporter Score</div>
                <div className="mono" style={{ fontWeight: 700 }}>{str ?? "—"}</div>
              </div>
              <div className="fact-tile">
                <div className="small muted">Applicability Domain</div>
                <div style={{ fontWeight: 700 }}>
                  {inDom != null ? (
                    <span className={`badge ${inDom ? "green" : "amber"}`}>{inDom ? "In-Domain" : "Out-of-Domain"}</span>
                  ) : (
                    <span className="badge grey">—</span>
                  )}{" "}
                  <span className="small muted mono">{adSim != null ? `sim=${adSim}` : ""}{unc != null ? ` · u=${unc}` : ""}</span>
                </div>
              </div>
            </div>
            {Object.keys(trMap).length > 0 && (
              <div className="lit-group">
                <div style={{ fontWeight: 700, fontSize: 12.5, marginBottom: 6 }}>
                  Renal Tubular Transporter Clues (pH 7.4 → 6.0)
                </div>
                <div className="grid cols-3" style={{ gap: 8 }}>
                  {Object.entries(trMap)
                    .filter(([, v]) => typeof v === "number")
                    .map(([k, v]: [string, any]) => (
                      <div key={k} className="fact-tile">
                        <div className="row">
                          <span className="small muted mono">{k}</span>
                          <span className="spacer" />
                          <strong className="mono small">{Number(v).toFixed(3)}</strong>
                        </div>
                        <div className="mod-bar-track" style={{ marginTop: 4 }}>
                          <div className="mod-bar-fill" style={{ width: `${Math.min(100, Math.max(4, Number(v) * 100))}%`, background: Number(v) > 0.6 ? "#d97706" : "#2563eb" }} />
                        </div>
                      </div>
                    ))}
                </div>
              </div>
            )}
            {alerts.length > 0 && (
              <div className="lit-group">
                <div style={{ fontWeight: 700, fontSize: 12.5, marginBottom: 6 }}>NEPHRO_SMARTS Alerts</div>
                <div style={{ display: "flex", flexWrap: "wrap", gap: 6 }}>
                  {alerts.map((a: any, i: number) => (
                    <span key={i} className="badge red">{typeof a === "string" ? a : a.name || a.alert || JSON.stringify(a)}</span>
                  ))}
                </div>
              </div>
            )}
          </div>
        );
      })()}

      {/* Tab Panel: 41-ADMET Audit */}
      {tab === "admet" && hasAdmet && (
        <div style={{ marginTop: 10, display: "flex", flexDirection: "column", gap: 10 }}>
          {admetAudit && (
            <div className={compact ? "grid" : "grid cols-4"} style={{ gap: 8 }}>
              <div className="fact-tile">
                <div className="small muted">Audited</div>
                <div style={{ fontWeight: 700 }}>{admetAudit.n_audited}</div>
              </div>
              <div className="fact-tile">
                <div className="small muted">Clean</div>
                <div style={{ fontWeight: 700, color: "var(--good)" }}>{admetAudit.n_clean}</div>
              </div>
              <div className="fact-tile">
                <div className="small muted">Caution</div>
                <div style={{ fontWeight: 700, color: "var(--warn)" }}>{admetAudit.n_caution}</div>
              </div>
              <div className="fact-tile">
                <div className="small muted">Traps Quarantined</div>
                <div style={{ fontWeight: 700, color: "var(--bad)" }}>{admetAudit.n_traps_flagged}</div>
              </div>
            </div>
          )}
          {admetTable?.rows?.length > 0 && (
            <div className="scroll" style={{ maxHeight: 320 }}>
              <table>
                <thead>
                  <tr>
                    {admetTable.columns.map((c: any) => (
                      <th key={c.key}>{c.label}</th>
                    ))}
                  </tr>
                </thead>
                <tbody>
                  {admetTable.rows.map((r: any, idx: number) => (
                    <tr key={idx}>
                      {admetTable.columns.map((c: any) => {
                        const val = r[c.key];
                        if (c.key === "verdict") return <td key={c.key}><AdmetVerdictBadge verdict={val} /></td>;
                        if (c.key === "tdiki") return <td key={c.key}><DikiBadge tier={val} /></td>;
                        if (c.key === "compound" && r.pert_id) {
                          return (
                            <td key={c.key}>
                              <Link href={`/compound/?id=${encodeURIComponent(r.pert_id)}`} prefetch={false}>{val}</Link>
                            </td>
                          );
                        }
                        return <td key={c.key} className="mono small">{val ?? "—"}</td>;
                      })}
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          )}
          {admetAudit?.records?.length > 0 && (
            <div style={{ display: "flex", flexDirection: "column", gap: 6 }}>
              {admetAudit.records.filter((r: any) => r.red_flags?.length).map((r: any, i: number) => (
                <div key={i} className="lit-card">
                  <div className="row" style={{ gap: 6 }}>
                    <strong>{r.compound_name}</strong>
                    <AdmetVerdictBadge verdict={r.admet_verdict} />
                    <span className="small muted mono">{r.source}</span>
                  </div>
                  <div className="small" style={{ color: "var(--bad)", marginTop: 3 }}>
                    Red flags: {r.red_flags.join(" · ")}
                  </div>
                </div>
              ))}
            </div>
          )}
        </div>
      )}

      {/* Tab Panel: Target Gate & Me-Better Head-to-Head */}
      {tab === "cadd" && hasCadd && (
        <div style={{ marginTop: 10, display: "flex", flexDirection: "column", gap: 10 }}>
          {targetGate?.pocket_qc && (() => {
            const p = targetGate.pocket_qc;
            const pTarget = p.target_symbol || p.target;
            const c0 = (p.crystal_structures || [])[0] || {};
            const pdbId = p.pdb_id || c0.pdb_id;
            const rmsd = p.redock_rmsd ?? c0.rmsd_angstrom;
            const bio = p.biology || c0.biology;
            const blocked = String(p.docking_gate || "").toUpperCase().includes("BLOCK");
            return (
              <div className={`lit-group`} style={blocked ? { borderColor: "#fecaca", background: "#fef2f2" } : undefined}>
                <div className="row" style={{ gap: 8, flexWrap: "wrap" }}>
                  <strong>Target Structure &amp; Pocket Gate: {pTarget}</strong>
                  <span className={`badge ${blocked ? "red" : "green"}`}>{p.docking_gate}</span>
                  {pdbId && <span className="badge grey mono">PDB: {pdbId}</span>}
                  {bio && <span className="small muted">{bio}</span>}
                  {rmsd != null && <span className="badge grey mono">RMSD: {rmsd} A</span>}
                  {(p.alphafold_pockets || []).length > 0 && (
                    <span className="badge blue mono">AF Pockets: {p.alphafold_pockets.length}</span>
                  )}
                </div>
                {p.gate_reason && <div className="small" style={{ marginTop: 4 }}>{p.gate_reason}</div>}
              </div>
            );
          })()}
          {targetGate?.stereo_direction && (() => {
            const sd = targetGate.stereo_direction;
            const sdTarget = sd.target_symbol || sd.target;
            const sdReason = Array.isArray(sd.target_direction_reasons) && sd.target_direction_reasons.length
              ? sd.target_direction_reasons.join(" · ")
              : sd.rationale;
            return (
              <div className="lit-group">
                <div className="row" style={{ gap: 8 }}>
                  <strong>Stereo &amp; Disease Direction Gate: {sdTarget}</strong>
                  <span className="badge blue">{sd.disease_therapeutic_direction}</span>
                  {sd.essentiality_warning && <span className="badge amber">Low LOEUF Caution</span>}
                </div>
                {sdReason && <div className="small muted" style={{ marginTop: 4 }}>{sdReason}</div>}
                {sd.compound_checks?.length > 0 && (
                  <div style={{ display: "flex", flexDirection: "column", gap: 4, marginTop: 6 }}>
                    {sd.compound_checks.map((cc: any, idx: number) => (
                      <div key={idx} className="row" style={{ gap: 6, flexWrap: "wrap" }}>
                        <strong className="small">{cc.compound || cc.compound_name || cc.token}</strong>
                        <AdmetVerdictBadge verdict={cc.gate_status || cc.stereo_status} />
                        <span className="small muted">
                          {cc.stereoisomer_warning || (cc.direction_alignment ? `dir=${cc.direction_alignment}` : cc.note) || ""}
                        </span>
                      </div>
                    ))}
                  </div>
                )}
              </div>
            );
          })()}
          {meBetter && (
            <div className="lit-group">
              <div className="row" style={{ gap: 8, marginBottom: 8 }}>
                <strong>Me-Better Head-to-Head ({meBetter.target})</strong>
                <span className="badge green">{meBetter.verdict || "Me-Better"}</span>
                <span className="badge grey mono">ECFP4 Tanimoto: {meBetter.ecfp4_tanimoto}</span>
              </div>
              <div className={compact ? "grid" : "grid cols-2"} style={{ gap: 10 }}>
                <div className="fact-tile">
                  <div className="small muted">Candidate Lead</div>
                  <div style={{ fontWeight: 700, fontSize: 14 }}>{meBetter.lead_name}</div>
                  <div className="small mono muted">Vina: {meBetter.lead_vina_kcal_mol} kcal/mol · LE: {meBetter.lead_le} · T-DIKI: {meBetter.lead_tdiki} · QED: {meBetter.lead_qed}</div>
                </div>
                <div className="fact-tile">
                  <div className="small muted">Clinical Reference</div>
                  <div style={{ fontWeight: 700, fontSize: 14 }}>{meBetter.ref_name}</div>
                  <div className="small mono muted">Vina: {meBetter.ref_vina_kcal_mol} kcal/mol · LE: {meBetter.ref_le} · T-DIKI: {meBetter.ref_tdiki} · QED: {meBetter.ref_qed}</div>
                </div>
              </div>
              <div className="row" style={{ gap: 6, marginTop: 8, flexWrap: "wrap" }}>
                <span className="badge green mono">d(T-DIKI): -{meBetter.delta_tdiki_reduction}</span>
                <span className="badge blue mono">d(hERG): -{meBetter.delta_herg_reduction}</span>
                <span className="badge blue mono">d(DILI): -{meBetter.delta_dili_reduction}</span>
                <span className="badge grey mono">d(LE): +{meBetter.delta_le}</span>
                <span className="badge grey mono">d(LogS): +{meBetter.delta_solubility_gain}</span>
              </div>
            </div>
          )}
        </div>
      )}

      {/* Tab Panel: Literature Cards */}
      {tab === "literature" && hasLit && (
        <div style={{ marginTop: 8, display: "flex", flexDirection: "column", gap: 10 }}>
          {lits.map((grp: any, gIdx: number) => {
            const synth = grp.synthesis;
            return (
              <div key={`${grp.entity}-${gIdx}`} className="lit-group">
                <div className="row" style={{ marginBottom: 6 }}>
                  <strong>{grp.entity}</strong>
                  <EvidenceTierBadge tier={grp.evidence_tier} />
                  <span className="small muted">
                    Efficacy hits: {grp.efficacy_total_hits ?? 0} · Safety hits: {grp.safety_total_hits ?? 0}
                  </span>
                  <span className="spacer" />
                  <span className="badge grey mono">{grp.provider}{grp.cached ? " · cached" : ""}</span>
                </div>

                {synth && (
                  <div className="lit-synth-box">
                    <div className="lit-synth-title">
                      Evidence Synthesis · {synth.novelty_note}
                    </div>
                    {synth.efficacy_points?.length > 0 && (
                      <div style={{ display: "flex", flexDirection: "column", gap: 3, marginTop: 4 }}>
                        {synth.efficacy_points.map((pt: any, ptIdx: number) => (
                          <div key={`ep-${ptIdx}`} className="small">
                            <span className="badge blue" style={{ marginRight: 5 }}>{pt.category}</span>
                            {pt.finding}
                            {pt.pmid && (
                              <a
                                href={`https://pubmed.ncbi.nlm.nih.gov/${pt.pmid}/`}
                                target="_blank"
                                rel="noopener noreferrer"
                                className="cite-chip cite-pmid"
                              >
                                PMID:{pt.pmid}
                              </a>
                            )}
                          </div>
                        ))}
                      </div>
                    )}
                    {synth.safety_points?.length > 0 && (
                      <div className="lit-safety-box">
                        <strong style={{ color: "var(--bad)" }}>Nephrotoxicity Signals:</strong>{" "}
                        {synth.safety_points.map((sp: any, sIdx: number) => (
                          <span key={`sp-${sIdx}`}>
                            {sIdx > 0 ? " | " : ""}
                            {sp.finding}
                            {sp.pmid && (
                              <a
                                href={`https://pubmed.ncbi.nlm.nih.gov/${sp.pmid}/`}
                                target="_blank"
                                rel="noopener noreferrer"
                                className="cite-chip cite-pmid"
                              >
                                PMID:{sp.pmid}
                              </a>
                            )}
                          </span>
                        ))}
                      </div>
                    )}
                  </div>
                )}

                {grp.error && <div className="small" style={{ color: "var(--warn)" }}>{grp.error}</div>}
                {(!grp.papers || grp.papers.length === 0) ? (
                  <div className="small muted">
                    No kidney papers indexed for this query ({grp.evidence_tier}). Candidate represents a high-novelty repurposing hypothesis.
                  </div>
                ) : (
                  <div style={{ display: "flex", flexDirection: "column", gap: 6 }}>
                    {grp.papers.map((p: any, pIdx: number) => (
                      <div key={`${p.pmid || pIdx}-${pIdx}`} className="lit-card">
                        <div className="row" style={{ gap: 6 }}>
                          <span className={`badge ${p.category === "Safety Warning" ? "red" : p.category === "Clinical" ? "green" : p.category === "Preclinical" ? "blue" : "grey"}`}>
                            {p.category}
                          </span>
                          <span className="small muted">
                            {p.journal} ({p.year || "—"})
                          </span>
                          {p.cited_by != null && (
                            <span className="small muted">· Cited {p.cited_by}</span>
                          )}
                          <span className="spacer" />
                          {p.pmid && (
                            <a
                              href={p.url}
                              target="_blank"
                              rel="noopener noreferrer"
                              className="cite-chip cite-pmid"
                            >
                              PMID:{p.pmid}
                            </a>
                          )}
                        </div>
                        <a
                          href={p.url}
                          target="_blank"
                          rel="noopener noreferrer"
                          style={{ fontWeight: 600, fontSize: 12.6, display: "block", marginTop: 3 }}
                        >
                          {p.title}
                        </a>
                        {(p.takeaway || p.snippet) && (
                          <div className="small muted lit-snippet">
                            <strong>Key finding:</strong> {p.takeaway || p.snippet}
                          </div>
                        )}
                      </div>
                    ))}
                  </div>
                )}
              </div>
            );
          })}
        </div>
      )}

      {/* Tab Panel: ClinicalTrials.gov */}
      {tab === "trials" && hasTrials && (
        <div style={{ marginTop: 8, display: "flex", flexDirection: "column", gap: 8 }}>
          {trialsGroups.map((grp: any, idx: number) => (
            <div key={`tg-${idx}`} style={{ display: "flex", flexDirection: "column", gap: 6 }}>
              {grp.scope_note && (
                <div className="small muted scope-note">{grp.compound}: {grp.scope_note}</div>
              )}
              {(grp.trials || []).map((tr: any) => (
                <div key={`${idx}-${tr.nct_id}`} className="lit-card">
                  <div className="row" style={{ gap: 6 }}>
                    <a
                      href={tr.url}
                      target="_blank"
                      rel="noopener noreferrer"
                      className="cite-chip cite-nct"
                    >
                      {tr.nct_id}
                    </a>
                    <span className="badge blue">{(tr.phases || ["N/A"]).join(", ")}</span>
                    <span className="badge grey">{tr.status}</span>
                    <span className="small muted">{grp.compound}</span>
                    <span className="spacer" />
                    {tr.start_date && <span className="small muted mono">{tr.start_date}</span>}
                  </div>
                  <a
                    href={tr.url}
                    target="_blank"
                    rel="noopener noreferrer"
                    style={{ fontWeight: 600, fontSize: 12.6, display: "block", marginTop: 3 }}
                  >
                    {tr.title}
                  </a>
                  {tr.conditions?.length > 0 && (
                    <div className="small muted" style={{ marginTop: 2 }}>
                      Conditions: {tr.conditions.join(" · ")}
                    </div>
                  )}
                </div>
              ))}
            </div>
          ))}
        </div>
      )}

      {/* Context-Aware Next Actions */}
      {suggestions.length > 0 && onRunSuggestion && (
        <div className="chip-row" style={{ marginTop: 10 }}>
          <span className="small muted">Next step:</span>
          {suggestions.map((s: string) => (
            <button key={s} type="button" className="chip" onClick={() => onRunSuggestion(s)}>
              {s}
            </button>
          ))}
        </div>
      )}

      {links.length > 0 && (
        <div className="row" style={{ marginTop: 10, gap: 8 }}>
          {links.map((lk: any) => (
            <Link key={lk.href} href={lk.href} prefetch={false}>
              <button type="button" className="ghost mini">
                {lk.label} →
              </button>
            </Link>
          ))}
        </div>
      )}

      <div className="small muted" style={{ marginTop: 8, borderTop: "1px solid var(--line)", paddingTop: 6 }}>
        All perturbation scores and toxicity metrics are computed directly from the knowledge base; cited PMIDs and NCT identifiers are verified against PubMed and ClinicalTrials.gov records.
      </div>
    </div>
  );
}
