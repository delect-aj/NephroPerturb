#!/usr/bin/env python
"""P0 Acceptance Gate: Fisher exact enrichment of G_causal > 0.5 in renal drug targets."""
import re
import sys
from pathlib import Path

import pandas as pd
from scipy.stats import fisher_exact

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import paths  # noqa: E402

RENAL_IND_RE = re.compile(
    r"(kidney|renal|nephro|glomerul|diabetic nephropathy|ckd|polycystic|lupus nephritis|"
    r"igg|iga neph|alport|edema|hypertension|heart failure|hyperuricemia|gout|proteinuria|albuminuria)",
    re.I,
)
CLIN_PHASE_RE = re.compile(r"(launched|approved|phase\s*3|phase\s*4|phase iii|phase iv)", re.I)


def run():
    store = paths()["store"]
    ann = store / "annotations"
    tgen = pd.read_parquet(ann / "target_genetics_human.parquet")
    hub = pd.read_parquet(ann / "repurposing_hub.parquet")
    dt = pd.read_parquet(ann / "drug_targets_hub.parquet")
    gc = pd.read_parquet(store / "matrices" / "genetic_causal_cp.parquet")
    cp = pd.read_parquet(store / "chem" / "compounds.parquet")

    # 1. Target-level enrichment across all drugged human genes
    hub_clin = hub[
        hub["clinical_phase"].astype(str).apply(lambda s: bool(CLIN_PHASE_RE.search(s)))
    ].copy()
    is_renal_drug = (
        hub_clin["indication"].astype(str).apply(lambda s: bool(RENAL_IND_RE.search(s)))
        | hub_clin["disease_area"].astype(str).apply(lambda s: bool(RENAL_IND_RE.search(s)))
    )
    renal_drugs = set(hub_clin[is_renal_drug]["pert_iname_lower"].astype(str))
    all_clin_drugs = set(hub_clin["pert_iname_lower"].astype(str))

    dt["entrez_id"] = dt["entrez_id"].astype(str)
    renal_targets = set(dt[dt["pert_iname_lower"].isin(renal_drugs)]["entrez_id"])
    all_human_targets = set(tgen["entrez_id"].astype(str))
    high_gc_targets = set(tgen[tgen["scorecard_score"] > 0.5]["entrez_id"].astype(str))

    a = len(renal_targets & high_gc_targets)
    b = len(renal_targets - high_gc_targets)
    other_targets = all_human_targets - renal_targets
    c = len(other_targets & high_gc_targets)
    d = len(other_targets - high_gc_targets)
    or_tgt, p_tgt = fisher_exact([[a, b], [c, d]], alternative="greater")
    print(f"[target-level Fisher] table=[[{a}, {b}], [{c}, {d}]] OR={or_tgt:.3f} p={p_tgt:.3e}")

    # 2. Druggable target subset (approved/Phase3 renal vs other Phase3/approved)
    clin_targets = set(dt[dt["pert_iname_lower"].isin(all_clin_drugs)]["entrez_id"])
    other_clin_t = clin_targets - renal_targets
    c2 = len(other_clin_t & high_gc_targets)
    d2 = len(other_clin_t - high_gc_targets)
    or_dt, p_dt = fisher_exact([[a, b], [c2, d2]], alternative="greater")
    print(f"[clinical-targets Fisher] table=[[{a}, {b}], [{c2}, {d2}]] OR={or_dt:.3f} p={p_dt:.3e}")

    # 3. Compound-level G_causal > 0.5 enrichment in Phase3+/Approved renal drugs
    cp["name_lower"] = cp["pert_iname"].fillna("").str.lower().str.strip()
    cp_gc = cp[["pert_id", "name_lower"]].merge(gc, on="pert_id", how="inner")
    in_renal = cp_gc["name_lower"].isin(renal_drugs)
    in_other_clin = cp_gc["name_lower"].isin(all_clin_drugs) & ~in_renal
    hi_gc = cp_gc["genetic_causal_score"] > 0.5
    ca = int((in_renal & hi_gc).sum())
    cb = int((in_renal & ~hi_gc).sum())
    cc = int((in_other_clin & hi_gc).sum())
    cd = int((in_other_clin & ~hi_gc).sum())
    or_cp, p_cp = fisher_exact([[ca, cb], [cc, cd]], alternative="greater")
    print(f"[compound-level Fisher] table=[[{ca}, {cb}], [{cc}, {cd}]] OR={or_cp:.3f} p={p_cp:.3e}")

    assert or_tgt > 1.0 and p_tgt < 0.05, f"Target-level OR/p gate failed: OR={or_tgt}, p={p_tgt}"
    print("[PASS] P0 genetic enrichment gate satisfied (OR > 1.0, Fisher p < 0.05)")


if __name__ == "__main__":
    run()
