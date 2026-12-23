export interface ResearchPlaybook {
  id: string;
  skillId: string;
  badge: string;
  title: string;
  subtitle: string;
  color: string;
  prompt: string;
}

export const RESEARCH_PLAYBOOKS: ResearchPlaybook[] = [
  {
    id: "pb-disease-evidence",
    skillId: "disease-repurposing",
    badge: "Cross-Engine Repurposing",
    title: "DKD Reversal + FAO Modules + 41-ADMET",
    subtitle: "Cohort screen -> Gate-1 T-DIKI rescue -> Gate-2 41-ADMET trap quarantine -> PubMed",
    color: "#2563eb",
    prompt:
      "Find reversal drugs for DKD_tub, check mitochondrial FAO modules and 41-ADMET systemic safety traps, and summarize kidney literature",
  },
  {
    id: "pb-metabolic-rescue",
    skillId: "metabolic-rescue",
    badge: "CG-MetaFormer",
    title: "HG00403 DNA + Demographics -> Dual Rescue",
    subtitle: "Track-G pure genetic baseline invariance + clinical calibration + Stage-II rescue",
    color: "#059669",
    prompt:
      "Predict metabolic glycolipid risk for sample HG00403 with EAS ancestry, age 68, BMI 34, check M1-M5 modules, and find Stage-II Dual-Benefit rescue drugs",
  },
  {
    id: "pb-target-admet",
    skillId: "target-admet-evaluation",
    badge: "Target Gate & Me-Better",
    title: "PPARA vs. ACE Pocket Gate & Me-Better",
    subtitle: "16-crystal Gate-4 pocket QC -> screening hits -> Me-Better vs Fenofibrate",
    color: "#7c3aed",
    prompt:
      "Evaluate PPARA target structure pocket quality gate, retrieve target screening hits, and compare the top Me-Better lead against its clinical reference",
  },
  {
    id: "pb-tox-smiles",
    skillId: "toxicity-rescue",
    badge: "T-DIKI v3 & 3D/Transporter",
    title: "De Novo SMILES T-DIKI v3 + OAT1/OCT2",
    subtitle: "3D pH 7.4->6.0 ionization + transporter risk clues + safer structural analogs",
    color: "#dc2626",
    prompt:
      "Evaluate T-DIKI v3 nephrotoxicity, transporter clues, and 3D ionization for SMILES COc1ccc(CC2OC(=O)NC2=O)cc1C(=O)NCc1ccc(C(F)(F)F)cc1",
  },
];

export interface QuickExample {
  id: string;
  skillId: string | null;
  category: string;
  title: string;
  color: string;
  prompt: string;
}

export const QUICK_EXAMPLES: QuickExample[] = [
  {
    id: "qe-dkd",
    skillId: "disease-repurposing",
    category: "Cross-Engine",
    title: "DKD_tub + FAO + 41-ADMET Gate",
    color: "#2563eb",
    prompt:
      "Find reversal drugs for DKD_tub, check mitochondrial FAO modules and 41-ADMET systemic safety traps, and summarize literature",
  },
  {
    id: "qe-metabolic",
    skillId: "metabolic-rescue",
    category: "CG-MetaFormer",
    title: "HG00403 Track-G + Dual Rescue",
    color: "#059669",
    prompt:
      "Predict metabolic glycolipid risk for sample HG00403 with EAS ancestry, age 68, BMI 34, and screen Dual-Benefit rescue leads",
  },
  {
    id: "qe-target-gate-block",
    skillId: "target-admet-evaluation",
    category: "Gate-4 Block",
    title: "ACE (1O86) Pocket QC Gate",
    color: "#dc2626",
    prompt:
      "Inspect the target structure and pocket quality gate for ACE prior to virtual screening",
  },
  {
    id: "qe-target-mebetter",
    skillId: "target-admet-evaluation",
    category: "Me-Better Lead",
    title: "PPARA Screening & MK-0767",
    color: "#7c3aed",
    prompt:
      "Evaluate PPARA pocket QC gate, screening hits, and Me-Better comparison vs Fenofibrate",
  },
  {
    id: "qe-smiles-tdiki",
    skillId: "toxicity-rescue",
    category: "T-DIKI v3",
    title: "Score Novel SMILES (T-DIKI v3)",
    color: "#b91c1c",
    prompt:
      "Evaluate T-DIKI v3 nephrotoxicity and transporter risk for SMILES COc1ccc(CC2OC(=O)NC2=O)cc1C(=O)NCc1ccc(C(F)(F)F)cc1",
  },
  {
    id: "qe-target-tgfbr1",
    skillId: "target-to-lead",
    category: "Target & Genetics",
    title: "TGFBR1 Knockdown + Pocket QC",
    color: "#d97706",
    prompt:
      "Analyze TGFBR1 in kidney disease: check nephron expression, pocket gate, top knockdown-mimicking drugs, and literature evidence",
  },
  {
    id: "qe-compare",
    skillId: "compound-compare",
    category: "Compare Drugs",
    title: "Metformin vs. Bardoxolone-Methyl",
    color: "#0d9488",
    prompt:
      "Compare metformin and bardoxolone-methyl head-to-head across T-DIKI v3, 41-ADMET systemic traps, renal modules, and kidney literature",
  },
  {
    id: "qe-lit",
    skillId: "literature-evidence",
    category: "Literature Audit",
    title: "Empagliflozin Kidney Trials",
    color: "#0284c7",
    prompt:
      "Check Europe PMC literature, nephrotoxicity reports, and clinical trials for empagliflozin in diabetic kidney disease",
  },
];

export interface AgentExample {
  id: string;
  title: string;
  subtitle: string;
  sop: string;
  color: string;
  prompt: string;
}

export const AGENT_EXAMPLES: AgentExample[] = [
  {
    id: "fibrosis-safe",
    title: "Fibrosis Signature (Safe)",
    subtitle: "Approved drugs · Low T-DIKI filter",
    sop: "SOP-1",
    color: "#14b8a6",
    prompt:
      "Up: COL1A1 COL3A1 FN1 TGFB1 SERPINE1 LCN2 HAVCR1; Down: NPHS1 NPHS2 PODXL PPARA PPARGC1A CPT1A. Approved drugs only, low nephrotoxicity risk",
  },
  {
    id: "dex-profile",
    title: "Dexamethasone Profile",
    subtitle: "K-PRL signature, DIRIL & target expr",
    sop: "SOP-2",
    color: "#059669",
    prompt: "Profile dexamethasone",
  },
  {
    id: "tacrolimus-tox",
    title: "Tacrolimus Toxicity",
    subtitle: "T-DIKI v3 risk & DIRIL audit",
    sop: "SOP-2",
    color: "#dc2626",
    prompt: "Is tacrolimus nephrotoxic? Show its kidney safety profile",
  },
  {
    id: "pathway-smad-ppara",
    title: "SMAD3/TGFb − · PPARA +",
    subtitle: "Multi-target pathway & TF screen",
    sop: "SOP-3",
    color: "#7c3aed",
    prompt: "Inhibit SMAD3 and TGFb, activate PPARA",
  },
  {
    id: "tgfbr1-mimicry",
    title: "TGFBR1 Knockdown Mimic",
    subtitle: "Compounds matching shRNA/CRISPR",
    sop: "SOP-4",
    color: "#d97706",
    prompt: "Which compounds mimic knockdown of TGFBR1?",
  },
  {
    id: "aspirin-structure",
    title: "Aspirin Structure Match",
    subtitle: "ECFP4 Tanimoto scan from SMILES",
    sop: "SOP-5",
    color: "#4f46e5",
    prompt: "Find compounds structurally similar to CC(=O)OC1=CC=CC=C1C(=O)O",
  },
  {
    id: "dkd-cohort",
    title: "DKD Glomerular Cohort",
    subtitle: "GSE30528 reversal + NephroSafe flags",
    sop: "SOP-6",
    color: "#2563eb",
    prompt: "Find reversal drugs for the DKD glomeruli case",
  },
  {
    id: "ln-cohort",
    title: "LN Glomerular Cohort",
    subtitle: "Immune/epithelial context routing",
    sop: "SOP-6",
    color: "#0284c7",
    prompt: "Run the LN glomeruli case",
  },
];

export const SIGNATURE_PRESETS = [
  {
    id: "dkd-fibrosis",
    label: "DKD Fibrosis",
    context: "kprl",
    compartment: "whole_kidney",
    up: "COL1A1\nCOL3A1\nFN1\nTGFB1\nSERPINE1\nLCN2\nHAVCR1\nSPP1",
    down: "NPHS1\nNPHS2\nPODXL\nWT1\nPPARA\nPPARGC1A\nCPT1A",
  },
  {
    id: "ln-inflammation",
    label: "LN Inflammation",
    context: "renal_immune",
    compartment: "glomerulus",
    up: "STAT1\nIRF7\nCXCL10\nISG15\nMX1\nC3\nCCL2",
    down: "NPHS1\nNPHS2\nUMOD\nSLC34A1",
  },
  {
    id: "aki-injury",
    label: "AKI Tubular Injury",
    context: "renal_epi",
    compartment: "tubule",
    up: "HAVCR1\nLCN2\nSPP1\nSOX9\nKRT18\nVCAM1",
    down: "SLC34A1\nUMOD\nPPARGC1A\nCPT1A",
  },
  {
    id: "podocyte-loss",
    label: "Podocyte Injury",
    context: "kprl",
    compartment: "podocyte",
    up: "TGFB1\nSERPINE1\nCCN2\nFN1\nCOL4A1",
    down: "NPHS1\nNPHS2\nPODXL\nCD2AP\nSYNPO\nWT1",
  },
];

export const PATHWAY_PRESETS = [
  {
    id: "anti-fibrosis",
    label: "Inhibit SMAD3 + Activate PPARA",
    rows: [
      { name: "SMAD3", dir: -1 },
      { name: "PPARA", dir: 1 },
    ],
  },
  {
    id: "block-tgfb",
    label: "Inhibit TGFb + ECM_fibrosis",
    rows: [
      { name: "TGFb", dir: -1 },
      { name: "ECM_fibrosis", dir: -1 },
    ],
  },
  {
    id: "anti-inflamm",
    label: "Inhibit NFkB + STAT1",
    rows: [
      { name: "NFkB", dir: -1 },
      { name: "STAT1", dir: -1 },
    ],
  },
  {
    id: "tubular-rescue",
    label: "Restore PT_FAO_mito + Block Hypoxia",
    rows: [
      { name: "PT_FAO_mito", dir: 1 },
      { name: "Hypoxia", dir: -1 },
    ],
  },
];

export const COMPOUND_PRESETS = [
  "dexamethasone",
  "losartan",
  "empagliflozin",
  "metformin",
  "captopril",
  "tacrolimus",
];

export const STRUCTURE_PRESETS = [
  {
    label: "Aspirin (SMILES)",
    query: "CC(=O)OC1=CC=CC=C1C(=O)O",
  },
  {
    label: "Ibuprofen (SMILES)",
    query: "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
  },
  {
    label: "Caffeine (SMILES)",
    query: "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
  },
  {
    label: "Dexamethasone (Name)",
    query: "dexamethasone",
  },
];
