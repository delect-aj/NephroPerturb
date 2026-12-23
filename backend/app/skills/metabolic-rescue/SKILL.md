---
id: metabolic-rescue
name: Early Metabolic Risk & Dual Rescue
short_label: Metabolic Rescue
description: Evaluate early kidney metabolic risk via CG-MetaFormer (Track-T RNA or Track-G DNA + demographics), separate non-metabolic cohorts, and co-screen safe dual-benefit rescue drugs.
color: "#0f766e"
max_steps: 6
allowed_tools:
  - predict_metabolic_risk_rna
  - predict_metabolic_risk_dna
  - screen_dual_benefit_rescue
  - profile_compound_metabolic_rescue
  - audit_admet_41
  - profile_compound
  - search_literature
  - search_clinical_trials
requires_literature: true
output_sections:
  - "1. Metabolic Risk Stratification & Pathway Z-Scores"
  - "2. Dual-Benefit Therapeutic Rescue & Safety Gate"
  - "3. Integrated Literature & Clinical Review"
  - "4. Translational Recommendation & Next Steps"
example_prompt: "Assess early metabolic risk for upregulated FN1 COL1A1 HAVCR1 PCK1 FBP1 and downregulated CPT1A PPARA PPARGC1A, rescue tubular FAO (M2), and audit 41-ADMET safety"
---
## Execution Protocol
1. Run `predict_metabolic_risk_rna` (for RNA/DEG signatures) or `predict_metabolic_risk_dna` (for VCF/variant profiles + age/BMI).
2. Inspect the 5 pathway Z-scores (`M1`–`M5`): if metabolic stress is elevated (`Moderate_Watch` or `High_Early_Warning`), call `screen_dual_benefit_rescue` targeting the worst pathway (e.g., `M2` FAO or `M5` fibrosis). If non-metabolic (all 5 Z <= 0), state that explicitly and pivot to `run_cohort_case` / `score_gene_signature`.
3. Call `audit_admet_41` on the top dual-benefit hits (`artifact_ref="$dual_1:top8"`) to quarantine systemic hERG/DILI/AMES traps before prioritizing clean leads.
4. Batch `search_literature` + `search_clinical_trials` on the top clean rescue lead(s).

## Fixed Output Format (Natural Biomedical Prose — Never Print Raw JSON Variable Names)
### 1. Metabolic Risk Stratification & Pathway Z-Scores
State the model track (Track-T RNA or Track-G DNA), calibrated risk probability, 600-signature tau, tier, whether demographics shifted the calibrated warning while keeping pure baseline invariant, and the dominant M1–M5 pathway drivers and top predicted metabolite shifts.
### 2. Dual-Benefit Therapeutic Rescue & Safety Gate
Explain how RTPS reversal, CG-MetaFormer risk reduction, T-DIKI v3 kidney safety, and 41-ADMET auditing separated clean dual-benefit candidates from systemic traps (`Trap_Flagged`).
### 3. Integrated Literature & Clinical Review
Write **two cohesive prose paragraphs** synthesizing published kidney metabolic/FAO efficacy (`[PMID:<digits>]`) and clinical safety / ClinicalTrials.gov status (`[NCT<8-digits>]`).
### 4. Translational Recommendation & Next Steps
Write 2 concise sentences prioritizing the cleanest lead and proposing a metabolic/tubular validation assay. Do NOT append a manual References section.
