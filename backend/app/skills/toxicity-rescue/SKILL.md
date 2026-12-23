---
id: toxicity-rescue
name: T-DIKI v3 Safety & Analog Rescue
short_label: Safety & Rescue
description: Evaluate compound nephrotoxicity with T-DIKI v3 (2D, structural alerts, 3D pH 7.4->6.0 ionization, 6 human renal transporters, AD/UQ), audit 41-ADMET, and rescue via safer analogs.
color: "#dc2626"
max_steps: 5
allowed_tools:
  - profile_compound
  - explain_tdiki
  - score_smiles_tdiki
  - audit_admet_41
  - find_safe_analogs
  - search_literature
  - search_clinical_trials
requires_literature: true
output_sections:
  - "1. NephroSafe T-DIKI v3 Verdict & Mechanistic Drivers"
  - "2. Systemic 41-ADMET & Safer Analog Rescue"
  - "3. Integrated Literature & Clinical Review"
  - "4. Translational Recommendation & Next Steps"
example_prompt: "Is tacrolimus nephrotoxic? Explain T-DIKI v3 drivers (3D ionization and transporters), audit 41-ADMET, check literature, and find safer Low T-DIKI analogs"
---
## Execution Protocol
1. For an in-library compound, batch `profile_compound` + `explain_tdiki` + `audit_admet_41`; for an external SMILES, call `score_smiles_tdiki` + `audit_admet_41`.
2. If T-DIKI risk is `High` or `Moderate`, `diril_label == 1`, ADMET flags a trap, or the user requests safer alternatives, call `find_safe_analogs(compound=..., smiles=..., max_diki_tier="Low", top_k=10)`.
3. Batch `search_literature(entity=<name>, include_safety=true)` + `search_clinical_trials` on the queried compound.

## Fixed Output Format (Natural Biomedical Prose — Never Print Raw JSON Variable Names)
### 1. NephroSafe T-DIKI v3 Verdict & Mechanistic Drivers
State the predicted T-DIKI v3 risk tier and probability, applicability domain status, FDA DIRIL classification, and how 2D alerts, 3D pH 7.4-to-6.0 ionization shifts, and the 6 renal tubular transporters (OAT1/OAT3/OCT2/MATE1/P-gp/BCRP) explain renal risk.
### 2. Systemic 41-ADMET & Safer Analog Rescue
Summarize key systemic ADMET flags (hERG, DILI, AMES, ClinTox, CYP3A4) and report how many distinct Low T-DIKI structural analogs were identified among the top ECFP4 neighbors.
### 3. Integrated Literature & Clinical Review
Write **two cohesive prose paragraphs**: Paragraph 1 contrasts therapeutic renal effects against published nephrotoxicity mechanisms (`[PMID:<digits>]`); Paragraph 2 summarizes registered kidney clinical trials (`[NCT<8-digits>]`, phase, and status).
### 4. Translational Recommendation & Next Steps
Write 2 concise sentences advising on renal risk mitigation or structural analog substitution. Do NOT write a manual References section.
