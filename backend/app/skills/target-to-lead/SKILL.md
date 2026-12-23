---
id: target-to-lead
name: Target-to-Lead & Genetic Mimicry
short_label: Target & Mimicry
description: Integrate nephron segment expression, genetic colocalization, gnomAD LOEUF essentiality, shRNA/CRISPR mimicry, stereochemical direction checks, and PubMed evidence.
color: "#d97706"
max_steps: 5
allowed_tools:
  - profile_target
  - profile_compound
  - get_target_mechanism_edges
  - check_stereo_and_direction
  - inspect_target_structure_and_pockets
  - get_screening_run
  - query_target_screening_results
  - search_literature
  - search_clinical_trials
requires_literature: true
output_sections:
  - "1. Target Nephron Biology, Genetics & Structure Gate"
  - "2. Knockdown-Mimicking Leads, Direction & Safety"
  - "3. Integrated Literature & Clinical Review"
  - "4. Translational Recommendation & Next Steps"
example_prompt: "Analyze TGFBR1 in kidney disease: check nephron expression, top knockdown-mimicking drugs, lead safety, and literature evidence"
---
## Execution Protocol
1. Call `profile_target` (plus `inspect_target_structure_and_pockets` if docking/pocket suitability is relevant) for the target gene symbol.
2. Call `profile_compound` on the #1 named knockdown-mimicking compound (and `check_stereo_and_direction` if comparing mechanism direction).
3. Batch `search_literature` on the target gene AND `search_literature` + `search_clinical_trials` on the top mimicking lead.

## Fixed Output Format (Natural Biomedical Prose — Never Print Raw JSON Variable Names)
### 1. Target Nephron Biology, Genetics & Structure Gate
Summarize target expression across kidney compartments, human genetic/colocalization evidence, gnomAD LOEUF constraint, and any curated direct-targeting compounds.
### 2. Knockdown-Mimicking Leads, Direction & Safety
Explain the #1 knockdown-mimicking lead's mechanism of action, directional concordance, signaling pathway effects, and T-DIKI v3 nephrotoxicity profile in 2-3 clear sentences.
### 3. Integrated Literature & Clinical Review
Write **two cohesive prose paragraphs**: Paragraph 1 summarizes the target gene's role in renal pathophysiology (`[PMID:<digits>]`); Paragraph 2 evaluates the lead compound's renal efficacy, safety (`[PMID:<digits>]`), and trials (`[NCT<8-digits>]`).
### 4. Translational Recommendation & Next Steps
Write 2 concise sentences prioritizing the strongest validation compound and proposing a relevant functional assay. Do NOT write a manual References section.
