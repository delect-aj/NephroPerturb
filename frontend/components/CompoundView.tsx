"use client";
import { useEffect, useMemo, useState } from "react";
import Link from "next/link";
import { HorizontalBarChart } from "@/components/Chart";
import Structure from "@/components/Structure";
import { DikiBadge, DirilBadge } from "@/components/Badges";
import { useAgent } from "@/components/AgentContext";
import { apiJson } from "@/lib/api";

function fmt(v: any) {
  return v == null ? "—" : Number(v).toFixed(1);
}

export default function CompoundView({ id, onSelectCompound }: { id: string; onSelectCompound?: (tok: string) => void }) {
  const { fill } = useAgent();
  const [data, setData] = useState<any>(null);
  const [explain, setExplain] = useState<any>(null);
  const [admetRes, setAdmetRes] = useState<any>(null);
  const [admetBusy, setAdmetBusy] = useState(false);
  const [error, setError] = useState("");

  useEffect(() => {
    if (!id) return;
    setData(null);
    setExplain(null);
    setAdmetRes(null);
    setError("");
    apiJson(`/api/v1/compound/${encodeURIComponent(id)}`)
      .then(setData)
      .catch((e) => setError(String(e.message || e)));
    apiJson(`/api/v1/compound/${encodeURIComponent(id)}/explain`)
      .then(setExplain)
      .catch(() => {});
  }, [id]);

  async function runAdmetAudit(cid: string) {
    setAdmetBusy(true);
    try {
      const d = await apiJson("/api/v1/admet/audit", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ compounds: [cid] }),
      });
      setAdmetRes(d?.records?.[0] || null);
    } catch {}
    setAdmetBusy(false);
  }

  const moduleItems = useMemo(() => {
    if (!data?.functional_activity?.renal_modules) return [];
    return Object.entries(data.functional_activity.renal_modules).map(
      ([label, value]) => ({ label, value: Number(value) || 0 })
    );
  }, [data]);

  if (!id) {
    return (
      <div className="card">
        Provide a compound name, BRD ID, or InChIKey (e.g.,{" "}
        <Link href="/compound/?id=dexamethasone" prefetch={false}>
          dexamethasone
        </Link>
        ).
      </div>
    );
  }
  if (error) return <div className="card">Compound not found: {error}</div>;
  if (!data) {
    return (
      <div className="card row">
        <span className="spinner" />
        <span className="muted">Loading compound profile...</span>
      </div>
    );
  }

  const c = data.compound;
  const label = c.pert_iname || c.pert_id;
  return (
    <>
      <div className="page-head">
        <h1>{label}</h1>
        <span className="badge grey mono">{c.pert_id}</span>
        {c.clinical_phase && <span className="badge green">{c.clinical_phase}</span>}
        <span className="spacer" />
        <Link href={`/structure/?q=${encodeURIComponent(c.pert_id)}`} prefetch={false}>
          <button type="button" className="ghost mini">
            Find structural analogs →
          </button>
        </Link>
        <button
          type="button"
          className="ghost mini"
          onClick={() => fill(`Profile ${label} and audit its T-DIKI kidney safety, literature, and clinical trials`, "toxicity-rescue")}
        >
          Ask Agent
        </button>
      </div>
      <div className="sub">
        {c.moa ? `MoA: ${c.moa}` : "No MoA curated"} · {c.pert_id}
      </div>

      <div className="grid cols-2">
        <div className="card">
          <h2>Chemical structure</h2>
          <Structure smiles={c.canonical_smiles || c.input_smiles} />
          <div className="kv" style={{ marginTop: 12 }}>
            <div>InChIKey</div>
            <div className="mono small">{c.inchikey || "—"}</div>
            <div>Core Scaffold (InChIKey-14)</div>
            <div className="mono small">{c.inchikey14 || "—"}</div>
            <div>MW / LogP</div>
            <div>
              {c.mw ? Number(c.mw).toFixed(1) : "—"} / {c.logp ? Number(c.logp).toFixed(2) : "—"}
            </div>
            <div>TPSA / QED</div>
            <div>
              {c.tpsa ? Number(c.tpsa).toFixed(1) : "—"} / {c.qed ? Number(c.qed).toFixed(3) : "—"}
            </div>
            <div>Lipinski violations</div>
            <div>{c.lipinski_violations ?? "—"}</div>
            <div>PAINS alerts</div>
            <div>{c.pains_alerts ?? "—"}</div>
            <div>Signatures merged</div>
            <div>{c.n_sigs ?? "—"}</div>
            <div>Data Release</div>
            <div className="mono small">{c.data_release || "L1000_Phase1_2"}</div>
          </div>
          {data.genetic_causal && (
            <div style={{ marginTop: 12, paddingTop: 10, borderTop: "1px solid var(--line)" }}>
              <h2 style={{ marginBottom: 6 }}>Pure-Human Target Genetic Causality</h2>
              <div className="kv">
                <div>Genetic Causal Score</div>
                <div>{Number(data.genetic_causal.genetic_causal_score || 0).toFixed(3)}</div>
                <div>MoA / Risk Polarity</div>
                <div>
                  {data.genetic_causal.dir_concordance === 1 ? (
                    <span className="badge green">Concordant</span>
                  ) : data.genetic_causal.genetic_conflict_flag === 1 ? (
                    <span className="badge red">Conflict Flag</span>
                  ) : (
                    <span className="badge grey">Neutral / Unmapped</span>
                  )}
                </div>
                <div>Min Target gnomAD LOEUF</div>
                <div>
                  {data.genetic_causal.gnomad_loeuf_min != null
                    ? Number(data.genetic_causal.gnomad_loeuf_min).toFixed(3)
                    : "—"}
                </div>
                <div>Target Renal Specificity</div>
                <div>{data.genetic_causal.tissue_specificity_class || "—"}</div>
              </div>
            </div>
          )}
        </div>

        <div className="card">
          <div className="row" style={{ marginBottom: 8 }}>
            <h2 style={{ margin: 0 }}>Kidney safety &amp; T-DIKI v3 mechanism</h2>
            <span className="spacer" />
            <button
              type="button"
              className="ghost mini"
              disabled={admetBusy}
              onClick={() => runAdmetAudit(c.pert_id || label)}
            >
              {admetBusy ? "Auditing..." : "Run 41-ADMET Audit"}
            </button>
          </div>
          <div className="kv">
            <div>Predicted Risk Probability (T-DIKI v3)</div>
            <div>{Number(data.tdiki?.prob || 0).toFixed(3)}</div>
            <div>Chemical Structure Risk Score</div>
            <div>{data.tdiki?.struct != null ? Number(data.tdiki.struct).toFixed(3) : "—"}</div>
            <div>3D Conformer / Transporter Score</div>
            <div className="mono small">
              3D: {explain?.tdiki_3d != null ? Number(explain.tdiki_3d).toFixed(3) : "—"} · Tr:{" "}
              {explain?.tdiki_transporter != null ? Number(explain.tdiki_transporter).toFixed(3) : "—"}
            </div>
            <div>Applicability Domain / Conformal Unc.</div>
            <div>
              {(() => {
                const inDom =
                  explain?.applicability_domain?.in_domain ??
                  (explain?.tdiki_in_domain != null ? Boolean(explain.tdiki_in_domain) : null);
                const adSim = explain?.applicability_domain?.ad_sim ?? explain?.tdiki_ad_sim;
                const uncert =
                  explain?.tdiki_uncert ??
                  explain?.uncertainty?.empirical_uncertainty ??
                  explain?.conformal_uncertainty;
                return (
                  <>
                    {inDom != null ? (
                      <span className={`badge ${inDom ? "green" : "amber"}`}>
                        {inDom ? "In-Domain" : "Out-of-Domain"}
                      </span>
                    ) : "—"}{" "}
                    <span className="small muted mono">
                      {adSim != null ? `sim=${Number(adSim).toFixed(3)}` : ""}
                      {uncert != null ? ` · u=${Number(uncert).toFixed(3)}` : ""}
                    </span>
                  </>
                );
              })()}
            </div>
            <div>Renal Epithelial Transcriptomic Risk</div>
            <div>
              {data.tdiki?.tx != null
                ? Number(data.tdiki.tx).toFixed(3)
                : "Not measured (structure only)"}
            </div>
            <div>Predicted Risk Tier</div>
            <div>
              <DikiBadge tier={data.tdiki?.tier} />
            </div>
            <div>FDA Reference Classification (DIRIL)</div>
            <div>
              <DirilBadge value={data.tdiki?.diril_label} />
            </div>
          </div>

          {admetRes && (
            <div style={{ marginTop: 10, padding: "8px 10px", borderRadius: 8, border: "1px solid var(--line)", background: "var(--panel-soft)" }}>
              <div className="row" style={{ gap: 6, marginBottom: 4 }}>
                <strong className="small">41-ADMET Systemic Verdict:</strong>
                <span className={`badge ${admetRes.admet_verdict === "Clean" ? "green" : admetRes.admet_verdict === "Caution" ? "amber" : "red"}`}>
                  {admetRes.admet_verdict}
                </span>
                <span className="small muted mono">{admetRes.source}</span>
              </div>
              {admetRes.summary_metrics && (
                <div className="small mono muted">
                  hERG={admetRes.summary_metrics.hERG ?? "—"} · DILI={admetRes.summary_metrics.DILI ?? "—"} · AMES={admetRes.summary_metrics.AMES ?? "—"} · CYP3A4={admetRes.summary_metrics.CYP3A4 ?? "—"}
                </div>
              )}
              {admetRes.red_flags?.length > 0 && (
                <div className="small" style={{ color: "var(--bad)", marginTop: 3 }}>
                  Flags: {admetRes.red_flags.join(" · ")}
                </div>
              )}
            </div>
          )}

          {(() => {
            const trMap = explain?.transporter_activity_clues || explain?.transporters || {};
            const entries = Object.entries(trMap).filter(([, v]) => typeof v === "number");
            if (!entries.length) return null;
            return (
              <div style={{ marginTop: 12 }}>
                <h2>Renal Transporter Clues (pH 7.4 → 6.0)</h2>
                <div className="grid cols-3" style={{ gap: 6 }}>
                  {entries.map(([k, v]: [string, any]) => (
                    <div key={k} className="fact-tile">
                      <div className="small muted mono">{k}</div>
                      <div className="mono" style={{ fontWeight: 700, fontSize: 12.5 }}>{Number(v).toFixed(3)}</div>
                    </div>
                  ))}
                </div>
              </div>
            );
          })()}

          {explain?.ionization_3d_profile && Object.keys(explain.ionization_3d_profile).length > 0 && (
            <div style={{ marginTop: 10 }}>
              <div className="small muted" style={{ marginBottom: 4 }}>3D Conformational &amp; Ionization Profile (pH 7.4 → 6.0)</div>
              <div className="chip-row">
                {Object.entries(explain.ionization_3d_profile).map(([k, v]: [string, any]) => (
                  <span key={k} className="badge grey mono">{k}={v}</span>
                ))}
              </div>
            </div>
          )}

          {(() => {
            const alerts: any[] = Array.isArray(explain?.nephro_smarts_alerts)
              ? explain.nephro_smarts_alerts
              : Array.isArray(explain?.alerts)
                ? explain.alerts
                : Array.isArray(explain?.alerts?.nephro_smarts_alerts)
                  ? explain.alerts.nephro_smarts_alerts
                  : [];
            if (!alerts.length) return null;
            return (
              <div style={{ marginTop: 10 }}>
                <div className="small muted" style={{ marginBottom: 4 }}>NEPHRO_SMARTS Alerts</div>
                <div className="chip-row">
                  {alerts.map((a: any, i: number) => (
                    <span key={i} className="badge red">{typeof a === "string" ? a : a.name || a.alert || JSON.stringify(a)}</span>
                  ))}
                </div>
              </div>
            );
          })()}

          {explain?.contributions?.length ? (
            <>
              <h2 style={{ marginTop: 16 }}>T-DIKI v3 attribution (structure contributions)</h2>
              <table>
                <thead>
                  <tr>
                    <th>Feature</th>
                    <th>Contribution</th>
                    <th>Value</th>
                  </tr>
                </thead>
                <tbody>
                  {explain.contributions.map((x: any) => (
                    <tr key={x.feature}>
                      <td className="mono small">{x.feature}</td>
                      <td>{Number(x.contribution).toFixed(3)}</td>
                      <td>{Number(x.value).toFixed(3)}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </>
          ) : null}
          <h2 style={{ marginTop: 16 }}>Structurally Related Analogs (Shared Core Scaffold)</h2>
          <div className="chip-row">
            {(data.scaffold_siblings || []).slice(0, 12).map((p: string) =>
              onSelectCompound ? (
                <button
                  key={p}
                  type="button"
                  className="chip mono"
                  onClick={() => onSelectCompound(p)}
                >
                  {p}
                </button>
              ) : (
                <Link
                  key={p}
                  prefetch={false}
                  className="badge grey mono"
                  href={`/compound/?id=${encodeURIComponent(p)}`}
                >
                  {p}
                </Link>
              )
            )}
          </div>
        </div>
      </div>

      <div className="grid cols-2" style={{ marginTop: 16 }}>
        <div className="card">
          <h2>Top up / down genes</h2>
          <div className="grid cols-2">
            <table>
              <thead>
                <tr>
                  <th>Up-regulated</th>
                  <th>Z-score</th>
                </tr>
              </thead>
              <tbody>
                {data.top_up_genes.map((g: any) => (
                  <tr key={g.symbol}>
                    <td>
                      <Link href={`/target/?symbol=${encodeURIComponent(g.symbol)}`} prefetch={false}>
                        {g.symbol}
                      </Link>
                    </td>
                    <td className="mono">{Number(g.z).toFixed(2)}</td>
                  </tr>
                ))}
              </tbody>
            </table>
            <table>
              <thead>
                <tr>
                  <th>Down-regulated</th>
                  <th>Z-score</th>
                </tr>
              </thead>
              <tbody>
                {data.top_down_genes.map((g: any) => (
                  <tr key={g.symbol}>
                    <td>
                      <Link href={`/target/?symbol=${encodeURIComponent(g.symbol)}`} prefetch={false}>
                        {g.symbol}
                      </Link>
                    </td>
                    <td className="mono">{Number(g.z).toFixed(2)}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        </div>

        <div className="card">
          <h2>Renal pathology module activity</h2>
          {moduleItems.length > 0 ? (
            <HorizontalBarChart items={moduleItems} height={320} />
          ) : (
            <div className="muted small">No functional matrix available</div>
          )}
        </div>
      </div>

      <div className="card" style={{ marginTop: 16 }}>
        <h2>Drug targets & kidney compartment expression (nCPM / nTPM)</h2>
        {data.targets?.length ? (
          <div className="scroll">
            <table>
              <thead>
                <tr>
                  <th>Target</th>
                  <th>MoA</th>
                  <th>PT</th>
                  <th>TAL</th>
                  <th>DCT</th>
                  <th>CD</th>
                  <th>Podocyte</th>
                  <th>Endothelium</th>
                  <th>Immune</th>
                  <th>HPA kidney</th>
                  <th>GTEx cortex</th>
                </tr>
              </thead>
              <tbody>
                {data.targets.map((t: any) => (
                  <tr key={t.target_symbol}>
                    <td>
                      <Link
                        href={`/target/?symbol=${encodeURIComponent(t.target_symbol)}`}
                        prefetch={false}
                      >
                        {t.target_symbol}
                      </Link>
                    </td>
                    <td className="small">{t.moa || "—"}</td>
                    <td>{fmt(t.sc_pt)}</td>
                    <td>{fmt(t.sc_tal)}</td>
                    <td>{fmt(t.sc_dct)}</td>
                    <td>{fmt(t.sc_cd)}</td>
                    <td>{fmt(t.sc_podocyte)}</td>
                    <td>{fmt(t.sc_endo)}</td>
                    <td>{fmt(t.sc_immune)}</td>
                    <td>{fmt(t.hpa_kidney_ntpm)}</td>
                    <td>{fmt(t.gtex_cortex_tpm)}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        ) : (
          <div className="muted small">No direct target annotations</div>
        )}
      </div>
    </>
  );
}
