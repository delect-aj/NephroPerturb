export interface SkillStepDoc {
  step: number;
  title: string;
  tools: string[];
  stageTag?: "Scoring & Analysis" | "Safety Filtering" | "Literature & Trials" | "Synthesis & Verification";
  logic: string;
}

export interface SkillLogicDoc {
  id: string;
  shortLabel: string;
  name: string;
  color: string;
  maxSteps: number;
  whenUsed: string;
  allowedTools: string[];
  workflow: SkillStepDoc[];
  outputSections: string[];
  examplePrompt: string;
}

export const SHARED_SAFEGUARDS = [
  {
    title: "4 Deterministic Policy Gates",
    detail: "Hard code gates intercept High T-DIKI hits, quarantine 41-ADMET traps (hERG/DILI/AMES), enforce stereochemical direction, and block flawed crystal pockets (e.g., ACE 1O86).",
  },
  {
    title: "Typed Artifact Handles",
    detail: "Working memory stores structured outputs behind typed handles ($cand_1, $dna_1, $admet_1), so multi-turn orchestration never hallucinates compound IDs or scores.",
  },
  {
    title: "Dual Efficacy & Safety Literature",
    detail: "Searches Europe PMC and PubMed for both therapeutic evidence and drug-induced kidney injury alongside ClinicalTrials.gov records.",
  },
  {
    title: "Numeric & Entity-Pairing Audit",
    detail: "Zero-tolerance verifier cross-checks every float, compound ID, PMID, NCT, and entity-to-metric pairing directly against executed tool records.",
  },
];

export const SKILLS_CATALOG: SkillLogicDoc[] = [
  {
    id: "disease-repurposing",
    shortLabel: "Disease Repurposing",
    name: "Disease-to-Evidence Repurposing",
    color: "#2563eb",
    maxSteps: 7,
    whenUsed: "Screening 22 human kidney cohorts (DKD, LN, IgAN, CKD, AKI), custom Up/Down gene signatures, or pathway/TF combinations with optional cross-engine 41-ADMET and metabolic checks.",
    allowedTools: [
      "run_cohort_case",
      "score_gene_signature",
      "query_pathway_tf",
      "profile_compound",
      "audit_admet_41",
      "find_safe_analogs",
      "screen_dual_benefit_rescue",
      "search_literature",
      "search_clinical_trials",
    ],
    workflow: [
      {
        step: 1,
        title: "Rank Candidate Compounds",
        tools: ["run_cohort_case", "score_gene_signature", "query_pathway_tf"],
        stageTag: "Scoring & Analysis",
        logic: "Evaluates 21,299 compounds for disease-signature reversal and checks whether any top-ranked candidates carry high predicted nephrotoxicity.",
      },
      {
        step: 2,
        title: "Filter Out High-Risk Hits",
        tools: ["find_safe_analogs"],
        stageTag: "Safety Filtering",
        logic: "If top candidates show high predicted nephrotoxicity (T-DIKI) or positive FDA DIRIL status, automatically re-screens for safer approved compounds or structural analogs.",
      },
      {
        step: 3,
        title: "Profile Lead Candidate",
        tools: ["profile_compound"],
        stageTag: "Scoring & Analysis",
        logic: "Retrieves the top safe candidate's molecular targets, mechanism of action, signaling pathway activity, renal pathology modules, and kidney gene signature.",
      },
      {
        step: 4,
        title: "Synthesize Literature & Clinical Trials",
        tools: ["search_literature", "search_clinical_trials"],
        stageTag: "Literature & Trials",
        logic: "Queries Europe PMC / PubMed and ClinicalTrials.gov for therapeutic and renal safety studies on the leading candidates, then compiles a cited report.",
      },
    ],
    outputSections: [
      "1. Executive Synthesis & Prioritized Candidates",
      "2. Mechanistic & NephroSafe Rationale",
      "3. Integrated Literature & Clinical Review",
      "4. Translational Recommendation & Next Steps",
    ],
    examplePrompt:
      "Find reversal drugs for the DKD glomeruli case, auto-filter High T-DIKI hits if needed, and verify literature & clinical trials for top candidates",
  },
  {
    id: "toxicity-rescue",
    shortLabel: "T-DIKI v3 & Rescue",
    name: "T-DIKI v3 Safety & Toxicity Rescue",
    color: "#dc2626",
    maxSteps: 6,
    whenUsed: "Evaluating T-DIKI v3 nephrotoxicity for known drugs or novel SMILES (3D pH 7.4->6.0 ionization, 6 renal transporters, applicability domain), auditing 41-ADMET, and rescuing via safer analogs.",
    allowedTools: [
      "profile_compound",
      "explain_tdiki",
      "score_smiles_tdiki",
      "audit_admet_41",
      "find_safe_analogs",
      "search_literature",
      "search_clinical_trials",
    ],
    workflow: [
      {
        step: 1,
        title: "Evaluate Nephrotoxicity & Risk Drivers",
        tools: ["profile_compound", "explain_tdiki"],
        stageTag: "Scoring & Analysis",
        logic: "Computes predicted nephrotoxicity risk (T-DIKI v3), checks FDA DIRIL classification, and identifies 3D ionization, renal transporter, and structural features driving toxicity.",
      },
      {
        step: 2,
        title: "Identify Safer Structural Analogs",
        tools: ["find_safe_analogs"],
        stageTag: "Safety Filtering",
        logic: "When nephrotoxicity risk is Moderate or High (or safer alternatives are requested), searches structural neighbors (ECFP4) to identify lower-risk analogs.",
      },
      {
        step: 3,
        title: "Retrieve Renal Safety Literature & Trials",
        tools: ["search_literature", "search_clinical_trials"],
        stageTag: "Literature & Trials",
        logic: "Collects peer-reviewed publications on drug-induced kidney injury alongside registered clinical trials involving the compound.",
      },
      {
        step: 4,
        title: "Formulate Risk Mitigation Strategy",
        tools: [],
        stageTag: "Synthesis & Verification",
        logic: "Integrates toxicity attribution, analog availability, and clinical evidence into practical recommendations for monitoring or scaffold substitution.",
      },
    ],
    outputSections: [
      "1. NephroSafe Verdict & Attribution Rationale",
      "2. Safer Structural Analog Rescue",
      "3. Integrated Literature & Clinical Review",
      "4. Translational Recommendation & Next Steps",
    ],
    examplePrompt:
      "Is tacrolimus nephrotoxic? Explain its T-DIKI drivers, check nephrotoxicity literature, and find safer Low T-DIKI analogs",
  },
  {
    id: "target-to-lead",
    shortLabel: "Target & Mimicry",
    name: "Target-to-Lead & Genetic Mimicry",
    color: "#d97706",
    maxSteps: 5,
    whenUsed: "Investigating a disease target gene, its expression across nephron segments, and small molecules that mimic genetic knockdown.",
    allowedTools: [
      "profile_target",
      "profile_compound",
      "search_literature",
      "search_clinical_trials",
    ],
    workflow: [
      {
        step: 1,
        title: "Map Nephron Expression & Knockdown Mimics",
        tools: ["profile_target"],
        stageTag: "Scoring & Analysis",
        logic: "Examines target expression across kidney cell types, lists known direct drugs, and ranks compounds whose signatures mimic shRNA/CRISPR knockdown.",
      },
      {
        step: 2,
        title: "Assess Lead Compound Safety",
        tools: ["profile_compound"],
        stageTag: "Safety Filtering",
        logic: "Profiles the top knockdown-mimicking compound to evaluate its mechanism of action, renal pathway activity, and predicted nephrotoxicity risk.",
      },
      {
        step: 3,
        title: "Retrieve Target & Lead Literature",
        tools: ["search_literature", "search_clinical_trials"],
        stageTag: "Literature & Trials",
        logic: "Searches PubMed for studies on both the target gene and the lead mimicking compound, along with registered kidney clinical trials.",
      },
      {
        step: 4,
        title: "Prioritize Experimental Validation",
        tools: [],
        stageTag: "Synthesis & Verification",
        logic: "Combines target localization, transcriptional mimicry, safety metrics, and literature into a focused experimental validation plan.",
      },
    ],
    outputSections: [
      "1. Target Nephron Biology & Direct Drugs",
      "2. Knockdown-Mimicking Leads & Safety",
      "3. Integrated Literature & Clinical Review",
      "4. Translational Recommendation & Next Steps",
    ],
    examplePrompt:
      "Analyze TGFBR1 in kidney disease: check nephron expression, top knockdown-mimicking drugs, lead safety, and literature evidence",
  },
  {
    id: "structure-moa-evidence",
    shortLabel: "Structure & MoA",
    name: "Structure Similarity & MoA Validation",
    color: "#4f46e5",
    maxSteps: 4,
    whenUsed: "Querying a chemical structure (SMILES) or compound ID to find structural analogs, infer mechanism of action, and assess renal safety.",
    allowedTools: [
      "find_safe_analogs",
      "profile_compound",
      "search_literature",
    ],
    workflow: [
      {
        step: 1,
        title: "Search 2D Structural Neighbors",
        tools: ["find_safe_analogs"],
        stageTag: "Scoring & Analysis",
        logic: "Computes 2048-bit ECFP4 Tanimoto similarity across 21,299 compounds and infers the most likely mechanism of action from annotated neighbors.",
      },
      {
        step: 2,
        title: "Profile Closest Annotated Analog",
        tools: ["profile_compound"],
        stageTag: "Safety Filtering",
        logic: "Examines the nearest annotated analog for molecular targets, signaling pathways, renal pathology modules, and predicted nephrotoxicity risk.",
      },
      {
        step: 3,
        title: "Review Analog Kidney Literature",
        tools: ["search_literature"],
        stageTag: "Literature & Trials",
        logic: "Searches Europe PMC / PubMed for kidney efficacy and safety studies on the closest analog to contextualize the scaffold.",
      },
      {
        step: 4,
        title: "Summarize Pharmacology & Scaffold Advice",
        tools: [],
        stageTag: "Synthesis & Verification",
        logic: "Synthesizes structural similarity, inferred mechanism of action, renal safety, and published evidence to guide scaffold optimization.",
      },
    ],
    outputSections: [
      "1. Chemical Neighborhood & Consensus MoA",
      "2. Closest Neighbor Safety & Kidney Profile",
      "3. Integrated Literature & Clinical Review",
      "4. Translational Recommendation & Next Steps",
    ],
    examplePrompt:
      "Find structural analogs to CC(=O)OC1=CC=CC=C1C(=O)O, infer MoA and NephroSafe risk, and check kidney literature for the top neighbor",
  },
  {
    id: "literature-evidence",
    shortLabel: "Literature & Trials",
    name: "Bidirectional Literature & Clinical Audit",
    color: "#0284c7",
    maxSteps: 5,
    whenUsed: "Conducting focused PubMed and ClinicalTrials.gov evidence reviews, assessing repurposing novelty, or following up on ranked candidates (#1, #2).",
    allowedTools: [
      "search_literature",
      "search_clinical_trials",
      "profile_compound",
    ],
    workflow: [
      {
        step: 1,
        title: "Resolve Compounds, Genes & Disease Context",
        tools: [],
        stageTag: "Scoring & Analysis",
        logic: "Identifies the queried compounds or genes (including #1 / #2 references from earlier turns) and retains the active kidney disease context.",
      },
      {
        step: 2,
        title: "Retrieve Efficacy & Nephrotoxicity Studies",
        tools: ["search_literature"],
        stageTag: "Literature & Trials",
        logic: "Performs separate Title/Abstract searches in Europe PMC and PubMed for therapeutic efficacy and renal toxicity, then classifies evidence maturity.",
      },
      {
        step: 3,
        title: "Check Clinical Trials & Safety Baseline",
        tools: ["search_clinical_trials", "profile_compound"],
        stageTag: "Literature & Trials",
        logic: "Retrieves registered kidney clinical trials from ClinicalTrials.gov and adds NephroSafe toxicity metrics when not already profiled.",
      },
      {
        step: 4,
        title: "Compile Cited Evidence Review",
        tools: [],
        stageTag: "Synthesis & Verification",
        logic: "Synthesizes study findings, renal safety signals, and clinical trial phases into a cohesive review with a numbered reference list.",
      },
    ],
    outputSections: [
      "1. Executive Evidence Verdict & Novelty",
      "2. Synthesized Kidney Efficacy Literature",
      "3. Integrated Nephrotoxicity & Clinical Trials Review",
      "4. Translational Takeaway",
    ],
    examplePrompt:
      "Check Europe PMC literature, nephrotoxicity reports, and clinical trials for dexamethasone in diabetic kidney disease",
  },
  {
    id: "compound-compare",
    shortLabel: "Drug Comparison",
    name: "Head-to-Head Compound Comparison",
    color: "#0d9488",
    maxSteps: 5,
    whenUsed: "Comparing two to four compounds side-by-side across renal efficacy modules, pathway activity, nephrotoxicity risk, and clinical evidence.",
    allowedTools: [
      "compare_compounds",
      "search_literature",
      "search_clinical_trials",
    ],
    workflow: [
      {
        step: 1,
        title: "Assemble Side-by-Side Comparison Matrix",
        tools: ["compare_compounds"],
        stageTag: "Scoring & Analysis",
        logic: "Aligns 2-4 compounds across clinical development phase, mechanism of action, predicted nephrotoxicity, PROGENy pathways, and 9 renal pathology modules.",
      },
      {
        step: 2,
        title: "Retrieve Comparative Literature & Trials",
        tools: ["search_literature", "search_clinical_trials"],
        stageTag: "Literature & Trials",
        logic: "Gathers peer-reviewed kidney efficacy and toxicity publications along with clinical trial records for the compared compounds.",
      },
      {
        step: 3,
        title: "Evaluate Efficacy vs. Safety Trade-offs",
        tools: [],
        stageTag: "Safety Filtering",
        logic: "Contrasts anti-fibrotic potency against podocyte and tubular metabolic preservation alongside predicted renal risk.",
      },
      {
        step: 4,
        title: "Provide Context-Specific Recommendation",
        tools: [],
        stageTag: "Synthesis & Verification",
        logic: "Summarizes which candidate is preferable for renal safety versus anti-fibrotic efficacy and recommends the best translational option.",
      },
    ],
    outputSections: [
      "1. Head-to-Head Safety & Clinical Maturity",
      "2. Mechanistic & Renal Module Trade-offs",
      "3. Integrated Literature & Clinical Review",
      "4. Context-Dependent Recommendation",
    ],
    examplePrompt:
      "Compare dexamethasone and losartan head-to-head on renal fibrosis modules, podocyte protection, T-DIKI safety, and kidney literature",
  },
  {
    id: "metabolic-rescue",
    shortLabel: "Metabolic Rescue",
    name: "CG-MetaFormer & Dual-Benefit Rescue",
    color: "#059669",
    maxSteps: 6,
    whenUsed: "Predicting kidney glycolipid risk from RNA (Track-T) or genetics (Track-G + demographics), decomposing M1-M5 modules & metabolites, and screening 6,163-drug Dual-Benefit rescue leads.",
    allowedTools: [
      "predict_metabolic_risk_rna",
      "predict_metabolic_risk_dna",
      "screen_dual_benefit_rescue",
      "score_gene_signature",
      "audit_admet_41",
      "profile_compound",
      "search_literature",
    ],
    workflow: [
      {
        step: 1,
        title: "Track-T or Track-G Metabolic Inference",
        tools: ["predict_metabolic_risk_rna", "predict_metabolic_risk_dna"],
        stageTag: "Scoring & Analysis",
        logic: "Runs Track-T (DEG/ranked expression) or Track-G (variant panel e.g. HG00403 + ancestry) with strict separation of pure biological risk vs. age/sex/BMI calibration.",
      },
      {
        step: 2,
        title: "Decompose M1-M5 Modules & Metabolites",
        tools: [],
        stageTag: "Scoring & Analysis",
        logic: "Identifies suppressed M2 beta-oxidation/FAO vs. elevated M1/M3/M4 lipid accumulation alongside top shifted metabolites and driving causal anchors.",
      },
      {
        step: 3,
        title: "Screen 6,163-Drug Dual-Benefit Rescue",
        tools: ["screen_dual_benefit_rescue"],
        stageTag: "Safety Filtering",
        logic: "Filters approved or preclinical leads delivering both high RTPS transcriptomic reversal and Stage-II glycolipid risk reduction with Low T-DIKI.",
      },
      {
        step: 4,
        title: "41-ADMET Quarantine & Synthesis",
        tools: ["audit_admet_41", "search_literature"],
        stageTag: "Synthesis & Verification",
        logic: "Audits rescued metabolic candidates against 41 systemic ADMET endpoints and synthesizes supporting kidney literature.",
      },
    ],
    outputSections: [
      "1. Track-T/G Risk & Demographic Separation",
      "2. M1-M5 Dysregulation & Metabolite Drivers",
      "3. Dual-Benefit Rescue & 41-ADMET Verdict",
      "4. Clinical Translation & Evidence",
    ],
    examplePrompt:
      "Predict metabolic glycolipid risk for sample HG00403 with EAS ancestry, age 68, BMI 34, and screen Dual-Benefit rescue leads",
  },
  {
    id: "target-admet-evaluation",
    shortLabel: "Target & 41-ADMET",
    name: "Target Pocket Gate, 41-ADMET & Me-Better",
    color: "#7c3aed",
    maxSteps: 7,
    whenUsed: "Auditing target crystal/pocket integrity across the 16-crystal suite (blocking flawed pockets like ACE 1O86), stereochemical direction, Me-Better lead vs. clinical reference, and 41-ADMET systemic traps.",
    allowedTools: [
      "inspect_target_structure_and_pockets",
      "check_stereo_and_direction",
      "query_target_screening_results",
      "compare_me_better_vs_clinical_ref",
      "audit_admet_41",
      "score_smiles_tdiki",
      "profile_target",
      "search_literature",
    ],
    workflow: [
      {
        step: 1,
        title: "Enforce Gate-4 Pocket & Gate-3 Stereo QC",
        tools: ["inspect_target_structure_and_pockets", "check_stereo_and_direction"],
        stageTag: "Safety Filtering",
        logic: "Checks crystallographic pocket fidelity (blocks ACE 1O86 Zn-free RMSD failure while passing TGFBR1, NR3C2, PPARA, JAK2) and disease-matched therapeutic direction.",
      },
      {
        step: 2,
        title: "Retrieve Screened Leads & Reference Baseline",
        tools: ["query_target_screening_results"],
        stageTag: "Scoring & Analysis",
        logic: "Loads docking affinity (Vina kcal/mol), Ligand Efficiency (LE), T-DIKI v3 risk, and 41-ADMET systemic toxicity averages for validated targets.",
      },
      {
        step: 3,
        title: "Me-Better Head-to-Head vs. Clinical Reference",
        tools: ["compare_me_better_vs_clinical_ref"],
        stageTag: "Scoring & Analysis",
        logic: "Quantifies deltas vs. clinical reference drugs (e.g., MK-0767 vs. fenofibrate on PPARA; peficitinib vs. ruxolitinib on JAK2).",
      },
      {
        step: 4,
        title: "41-ADMET Systemic Trap Audit & Literature",
        tools: ["audit_admet_41", "search_literature"],
        stageTag: "Synthesis & Verification",
        logic: "Quarantines upstream traps (e.g., homoharringtonine hERG/CYP3A4, vorinostat AMES) and verifies translational evidence.",
      },
    ],
    outputSections: [
      "1. Target Pocket QC & Stereochemistry Gate",
      "2. Multi-Parameter Screening & 41-ADMET Audit",
      "3. Me-Better Lead vs. Clinical Reference",
      "4. Mechanistic Literature & Optimization Plan",
    ],
    examplePrompt:
      "Evaluate PPARA target structure pocket quality gate, retrieve target screening hits, and compare the top Me-Better lead against its clinical reference",
  },
];
