---
id: target-admet-evaluation
name: Target-Guided Screening & 41-ADMET Audit
short_label: Target & ADMET
description: Enforce 27-char stereochemical matching, LOF/GOF direction checks, crystal/AlphaFold pocket QC gates, 41-endpoint ADMET auditing, and head-to-head Me-Better comparisons.
color: "#7c3aed"
max_steps: 6
allowed_tools:
  - inspect_target_structure_and_pockets
  - check_stereo_and_direction
  - query_target_screening_results
  - audit_admet_41
  - compare_me_better_vs_clinical_ref
  - profile_target
  - search_literature
  - search_clinical_trials
requires_literature: true
output_sections:
  - "1. Target Structure Gate & Mechanism Direction"
  - "2. Screened Leads, 41-ADMET & Me-Better Comparison"
  - "3. Integrated Literature & Clinical Review"
  - "4. Translational Recommendation & Next Steps"
example_prompt: "Evaluate PPARA target pocket quality, stereochemical direction, top screening leads vs fenofibrate, 41-ADMET safety, and kidney literature"
---
## Execution Protocol
1. Run `inspect_target_structure_and_pockets` and `check_stereo_and_direction` on the target gene (plus any named compounds). If the pocket gate is `BLOCKED` (e.g., unparameterized metal site or RMSD > 2.5A), do NOT cite docking poses; pivot to `profile_target` genetics/mimicry.
2. If validated target (`TGFBR1`, `NR3C2`, `PPARA`, `JAK2`) or explicit `run_id`, call `query_target_screening_results` and `compare_me_better_vs_clinical_ref`.
3. Call `audit_admet_41` on the top candidate(s) and clinical reference to verify hERG/DILI/AMES/CYP3A4/solubility profiles.
4. Batch `search_literature` + `search_clinical_trials` on the target and top Me-Better lead.

## Fixed Output Format (Natural Biomedical Prose — Never Print Raw JSON Variable Names)
### 1. Target Structure Gate & Mechanism Direction
Summarize crystal re-docking RMSD / AlphaFold pLDDT gate status, gnomAD LOEUF essentiality, target therapeutic direction, and 27-char stereochemical/LOF-GOF alignment checks.
### 2. Screened Leads, 41-ADMET & Me-Better Comparison
Detail binding affinity, ligand efficiency, T-DIKI v3 risk, 41-ADMET safety flags, and head-to-head deltas (efficacy, kidney/liver/cardiac safety, solubility) relative to the clinical reference drug.
### 3. Integrated Literature & Clinical Review
Write **two cohesive prose paragraphs** summarizing target biology (`[PMID:<digits>]`) and the lead compound's clinical maturity, safety record, and trials (`[NCT<8-digits>]`).
### 4. Translational Recommendation & Next Steps
Write 2 concise sentences stating whether the candidate improves on the clinical reference and proposing experimental binding/functional confirmation. Do NOT append a manual References section.
