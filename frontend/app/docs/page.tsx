export default function DocsPage() {
  return (
    <>
      <div className="page-head">
        <h1>API &amp; MCP Docs</h1>
        <span className="badge blue">v2.0.0 RenalKB–NephroAgent</span>
      </div>
      <div className="sub">
        Policy-gated cross-engine DeepSeek ReAct agent with T-DIKI v3, CG-MetaFormer Track-T/G, Target CADD &amp; 41-ADMET, zero-hallucination numeric/citation verification, SSE streaming, and 22 MCP tools.
      </div>

      <div className="grid cols-2">
        <div className="card">
          <h2>REST Endpoints</h2>
          <table>
            <thead>
              <tr>
                <th>Endpoint</th>
                <th>Method</th>
                <th>Description</th>
              </tr>
            </thead>
            <tbody>
              {[
                ["/api/v1/agent/stream", "POST", "SSE multi-turn ReAct stream with multimodal attachments & Policy-Gate events"],
                ["/api/v1/agent/status", "GET", "Server LLM readiness, rolling IP hourly quota & provider info"],
                ["/api/v1/agent/skills", "GET", "List the 8 declarative SKILL.md playbooks & execution policy"],
                ["/api/v1/agent/session/{id}", "GET/DELETE", "Inspect or reset multi-turn session & typed artifact_bus ledger"],
                ["/api/v1/tdiki/score", "POST", "Score arbitrary SMILES via frozen T-DIKI v3 (3D pH 7.4->6.0 + 6 transporters + AD)"],
                ["/api/v1/glycolipid/predict-rna", "POST", "CG-MetaFormer Track-T RNA/DEG risk, M1-M5 modules & metabolites"],
                ["/api/v1/glycolipid/predict-dna", "POST", "CG-MetaFormer Track-G DNA/HG00403 invariance + demographic calibration"],
                ["/api/v1/glycolipid/dual-rescue", "POST", "Screen 6,163-drug Dual-Benefit rescue catalog (RTPS + Stage-II risk)"],
                ["/api/v1/glycolipid/benchmarks", "GET", "Precomputed CG-MetaFormer cohort, causal driver & parity benchmarks"],
                ["/api/v1/admet/audit", "POST", "41-ADMET systemic trap quarantine (hERG/DILI/AMES/CYP3A4/NR_AR)"],
                ["/api/v1/drug-activity/overview", "GET", "16-crystal pocket benchmark, screening funnel, Me-Better deltas & upstream traps"],
                ["/api/v1/drug-activity/target/{symbol}", "GET", "Target Gate-4 pocket QC, Gate-3 stereo check, top hits & Me-Better comparison"],
                ["/api/v1/literature/search", "POST", "Bidirectional kidney efficacy & nephrotoxicity literature + trials"],
                ["/api/v1/compounds/compare", "POST", "Head-to-head comparison (2-4 compounds) on T-DIKI v3, 41-ADMET & modules"],
                ["/api/v1/query/signature", "POST", "Multi-scale gene-signature reversal (pan-tissue 3-method RTPS 2.0)"],
                ["/api/v1/query/pathway-tf", "POST", "Pathway / TF / renal module search"],
                ["/api/v1/compound/{id}/explain", "GET", "T-DIKI v3 attribution (6 transporters, 3D shift & NEPHRO_SMARTS)"],
                ["/api/v1/target/{symbol}/genetics", "GET", "Pure-human causal genetics scorecard, 265,127 colocs & ChEMBL drugs"],
                ["/api/v1/cases", "GET", "22 curated GEO bulk & human single-cell cohorts (case_tier filter)"],
              ].map(([p, m, d]) => (
                <tr key={p}>
                  <td className="mono small">{p}</td>
                  <td>
                    <span className="badge grey mono">{m}</span>
                  </td>
                  <td className="small">{d}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>

        <div className="card">
          <h2>Execution Policy, Guardrails &amp; MCP</h2>
          <pre className="pre">{`# SSE Research Stream (Auto DeepSeek ReAct + quota fallback)
curl -N -X POST http://<host>:8091/api/v1/agent/stream \\
  -H "Content-Type: application/json" \\
  -d '{"text":"Find DKD reversal drugs & check literature","mode":"auto"}'

# Bidirectional Literature & ClinicalTrials Search
curl -X POST http://<host>:8091/api/v1/literature/search \\
  -H "Content-Type: application/json" \\
  -d '{"entity":"dexamethasone","disease_context":"DKD"}'

# MCP Streamable HTTP (22 tools on :8091/mcp)
{
  "mcpServers": {
    "renalkb-nephroagent": { "url": "http://<host>:8091/mcp" }
  }
}`}</pre>
          <ul className="small muted" style={{ paddingLeft: 18, marginTop: 8 }}>
            <li><strong>Policy Gates</strong>: 4 code-level gates enforce Kidney Safety rescue, 41-ADMET trap quarantine, Stereo/Direction matching, and Pocket QC before downstream recommendations.</li>
            <li><strong>Zero Hallucination</strong>: Automated verifier cross-checks every float, compound ID, PMID, NCT, and entity-metric pairing against retrieved tool records.</li>
            <li><strong>1-Core Lite Compatible</strong>: Degrades gracefully to zero-PyTorch numpy inference and SQLite/CSV caches when GPU or heavy CADD binaries are absent.</li>
          </ul>
        </div>
      </div>

      <div className="grid cols-2" style={{ marginTop: 12 }}>
        <div className="card">
          <h2>8 Modular Agent Skills</h2>
          <table>
            <thead>
              <tr>
                <th>Skill ID</th>
                <th>Steps</th>
                <th>Allowed Tools &amp; Playbook</th>
              </tr>
            </thead>
            <tbody>
              {[
                ["disease-repurposing", "7", "Cohort/signature screen -> Gate-1 T-DIKI rescue -> optional 41-ADMET/metabolic -> PubMed"],
                ["toxicity-rescue", "6", "Compound or novel SMILES -> T-DIKI v3 3D/transporter attribution -> safer analogs"],
                ["target-to-lead", "6", "Nephron target genetics + pocket QC -> knockdown mimicry -> lead safety -> PubMed"],
                ["structure-moa-evidence", "5", "ECFP4 Tanimoto scan -> consensus MoA -> neighbor safety -> kidney literature"],
                ["literature-evidence", "5", "Bidirectional Europe PMC / PubMed + ClinicalTrials.gov -> Novelty & evidence tier"],
                ["compound-compare", "5", "2-4 compound matrix (T-DIKI v3, 41-ADMET, rescue, 9 modules) + trials/papers"],
                ["metabolic-rescue", "6", "CG-MetaFormer Track-T/G (M1-M5, metabolites) -> Dual-Benefit rescue -> 41-ADMET"],
                ["target-admet-evaluation", "7", "Gate-4 pocket QC (ACE blocked / PPARA pass) -> screening -> Me-Better & 41-ADMET"],
              ].map(([id, st, desc]) => (
                <tr key={id}>
                  <td className="mono small">{id}</td>
                  <td className="mono small">{st}</td>
                  <td className="small">{desc}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>

        <div className="card">
          <h2>MCP Tool Inventory (v2.0 Key Tools)</h2>
          <table>
            <thead>
              <tr>
                <th>Tool Name</th>
                <th>Capability</th>
              </tr>
            </thead>
            <tbody>
              {[
                ["nephro_query_signature", "Multi-scale signature reversal + RTPS 2.0 + NephroSafe re-ranking"],
                ["nephro_profile_compound", "Compound kidney profile, genetic causality & T-DIKI v3 / DIRIL risk"],
                ["nephro_score_smiles_tdiki", "Score novel SMILES via frozen T-DIKI v3 (3D pH 7.4->6.0, transporters, AD)"],
                ["nephro_predict_metabolic_risk_rna", "CG-MetaFormer Track-T RNA/DEG risk & M1-M5 glycolipid modules"],
                ["nephro_predict_metabolic_risk_dna", "CG-MetaFormer Track-G DNA/HG00403 invariance + demographic calibration"],
                ["nephro_dual_benefit_rescue", "6,163-drug Dual-Benefit metabolic rescue catalog"],
                ["nephro_target_pocket_and_stereo_gate", "16-crystal pocket QC Gate (ACE 1O86 blocked) + stereochem direction gate"],
                ["nephro_audit_admet_41", "41-ADMET systemic trap quarantine (hERG/DILI/AMES/CYP3A4)"],
                ["nephro_get_screening_results", "Target multi-parameter screening hits (TGFBR1/NR3C2/PPARA/JAK2)"],
                ["nephro_me_better_compare", "Head-to-head Me-Better lead vs. clinical reference comparison"],
                ["nephro_target_genetics", "Pure-human target causal genetics, LOEUF & ChEMBL/OT clinical drugs"],
                ["nephro_target_mimicry", "Compounds mimicking genetic knockdown of a target"],
                ["nephro_query_pathway_tf", "Pathway / TF / renal module combination screen"],
                ["nephro_infer_moa", "ECFP4 structural neighbor MoA inference"],
                ["nephro_network_expand", "HumanBase kidney functional network 1-hop module expansion"],
                ["nephro_list_renal_cases", "22 curated GEO bulk & human single-cell cohorts"],
                ["nephro_search_literature / trials / compare", "Bidirectional literature, ClinicalTrials.gov v2 & head-to-head comparison"],
              ].map(([a, b]) => (
                <tr key={a}>
                  <td className="mono small">{a}</td>
                  <td className="small">{b}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      </div>
    </>
  );
}
