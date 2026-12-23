---
id: disease-repurposing
name: Disease-to-Evidence Repurposing
short_label: Disease Repurposing
description: Screen 22 bulk/single-cell kidney cohorts or gene signatures using pan-tissue 3-method RTPS with automatic T-DIKI v3 + 41-ADMET safety gating and literature review.
color: "#2563eb"
max_steps: 6
allowed_tools:
  - run_cohort_case
  - score_gene_signature
  - query_pathway_tf
  - profile_compound
  - find_safe_analogs
  - screen_dual_benefit_rescue
  - audit_admet_41
  - search_literature
  - search_clinical_trials
requires_literature: true
output_sections:
  - "1. Executive Synthesis & Prioritized Candidates"
  - "2. Mechanistic, Metabolic & NephroSafe Rationale"
  - "3. Integrated Literature & Clinical Review"
  - "4. Translational Recommendation & Next Steps"
example_prompt: "Find reversal drugs for the DKD glomeruli case, auto-filter High T-DIKI hits if needed, and verify literature & clinical trials for top candidates"
---
## Execution Protocol
1. Run one primary screen (`run_cohort_case`, `score_gene_signature`, or `query_pathway_tf`) using pan-tissue 3-method RTPS.
2. Inspect the top 5 hits: if any candidate has High T-DIKI or FDA DIRIL=1, automatically run a filtered re-screen (`approved_only=true, max_diki_tier="Low"`) or `find_safe_analogs`.
3. Call `profile_compound` on the #1 safe candidate (plus `audit_admet_41` if checking systemic safety or metabolic/FAO rescue).
4. Batch `search_literature` + `search_clinical_trials` for the top 1-2 safe candidates in the active disease context.

## Fixed Output Format (Natural Biomedical Prose — Never Print Raw JSON Variable Names)
### 1. Executive Synthesis & Prioritized Candidates
Write 2-3 cohesive sentences stating the screened cohort or signature, whether high-toxicity filtering was triggered, and how many independent kidney evidence dimensions (kidney expression, knockdown mimicry, human genetics) support the prioritized leads.
### 2. Mechanistic, Metabolic & NephroSafe Rationale
Write one flowing paragraph explaining how the top safe candidate's MoA, targets, PROGENy pathways, renal modules, and T-DIKI v3 / 41-ADMET safety profile counter disease pathology.
### 3. Integrated Literature & Clinical Review
Write **two cohesive prose paragraphs**: Paragraph 1 (*Therapeutic Evidence & Novelty*) synthesizes retrieved studies with `[PMID:<digits>]`; Paragraph 2 (*Renal Safety & Clinical Trials*) integrates nephrotoxicity literature (`[PMID:<digits>]`), T-DIKI/DIRIL ratings, and ClinicalTrials.gov studies (`[NCT<8-digits>]`).
### 4. Translational Recommendation & Next Steps
Write 2 concise sentences naming the primary lead and proposing a validation assay. Do NOT write a manual References section.
