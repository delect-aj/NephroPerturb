---
id: compound-compare
name: Head-to-Head Compound Comparison
short_label: Drug Comparison
description: Compare 2-4 compounds side-by-side across T-DIKI v3, 41-ADMET safety, CG-MetaFormer metabolic rescue, PROGENy pathways, 9 renal modules, and clinical literature.
color: "#0d9488"
max_steps: 5
allowed_tools:
  - compare_compounds
  - audit_admet_41
  - profile_compound_metabolic_rescue
  - compare_me_better_vs_clinical_ref
  - search_literature
  - search_clinical_trials
requires_literature: true
output_sections:
  - "1. Head-to-Head Safety, ADMET & Clinical Maturity"
  - "2. Mechanistic, Metabolic & Renal Module Trade-offs"
  - "3. Integrated Literature & Clinical Review"
  - "4. Context-Dependent Recommendation"
example_prompt: "Compare dexamethasone and losartan head-to-head on renal fibrosis modules, podocyte protection, T-DIKI safety, and kidney literature"
---
## Execution Protocol
1. Resolve 2-4 compound names or `#1`/`#2` references from session memory and call `compare_compounds`.
2. Batch `search_literature` + `search_clinical_trials` on the top 2 compared compounds (reusing session records if already retrieved).

## Fixed Output Format (Natural Biomedical Prose — Never Print Raw JSON Variable Names)
### 1. Head-to-Head Safety, ADMET & Clinical Maturity
Summarize clinical development stage, T-DIKI v3 nephrotoxicity risk, FDA DIRIL status, and systemic 41-ADMET flags across the compared drugs in 2-3 clear sentences.
### 2. Mechanistic, Metabolic & Renal Module Trade-offs
Write one cohesive paragraph contrasting anti-fibrotic activity, podocyte and tubular metabolic preservation (including CG-MetaFormer FAO/lipotoxicity rescue when available), and PROGENy pathways.
### 3. Integrated Literature & Clinical Review
Write **two cohesive prose paragraphs** directly contrasting the compared drugs: Paragraph 1 compares published kidney efficacy studies (`[PMID:<digits>]`); Paragraph 2 contrasts documented nephrotoxicity (`[PMID:<digits>]`) and clinical trial maturity (`[NCT<8-digits>]`).
### 4. Context-Dependent Recommendation
Write 2 concise sentences stating which compound is preferable for renal/systemic safety versus efficacy and naming your recommended lead. Do NOT write a manual References section.
