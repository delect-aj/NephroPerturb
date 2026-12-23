"""P0 Acceptance Gate tests: pure-human genetics, network, RTPS 2.0, MCP 10-11 & verifier."""
import re
import sqlite3
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts" / "etl"))

from enrich_human_renal_genetics import (
    align_alleles,
    allele_sign,
    is_palindromic,
    risk_direction_from_effects,
)


def _store():
    from backend.app.core.store import get_store
    return get_store()


def test_allele_alignment_and_polarity_rules():
    assert allele_sign("G", "A", "G", "A") == 1
    assert allele_sign("G", "A", "A", "G") == -1
    # Non-palindromic strand complement: C/A vs G/T
    assert allele_sign("C", "A", "G", "T") == 1
    assert allele_sign("C", "A", "T", "G") == -1
    assert align_alleles("G", "A", "A", "G", 0.25) == pytest.approx(-0.25)

    # Palindromic A/T or C/G without EAF / near 0.5 -> strictly ambiguous (0)
    assert is_palindromic("A", "T")
    assert is_palindromic("C", "G")
    assert allele_sign("A", "T", "A", "T") == 0
    assert allele_sign("C", "G", "G", "C", eaf1=0.49, eaf2=0.51) == 0
    assert align_alleles("A", "T", "A", "T", 0.30, eaf1=0.50, eaf2=0.50) is None
    # Clear frequency resolution on palindrome
    assert allele_sign("A", "T", "T", "A", eaf1=0.20, eaf2=0.80) == -1

    # Risk polarity: protective eGFR vs risk CKD
    assert risk_direction_from_effects(+5.0, -0.20, "Estimated glomerular filtration rate") == 1
    assert risk_direction_from_effects(+5.0, +0.20, "Estimated glomerular filtration rate") == -1
    assert risk_direction_from_effects(+0.15, +0.30, "Chronic kidney disease") == 1


def test_pure_human_schema_and_no_dirty_entrez():
    store = _store()
    ann = store.store / "annotations"
    digit_re = re.compile(r"^[1-9]\d*$")

    hg = pd.read_parquet(ann / "human_genes.parquet")
    assert len(hg) >= 19000
    assert hg["entrez_id"].astype(str).apply(lambda s: bool(digit_re.match(s))).all()
    assert not any("mgi" in c.lower() or "mouse" in c.lower() or "rat" in c.lower() for c in hg.columns)

    for fn, cols in [
        ("kidney_expression.parquet", ["entrez_id"]),
        ("target_genetics_human.parquet", ["entrez_id"]),
        ("target_trait_coloc.parquet", ["entrez_id"]),
        ("kidney_network_edges.parquet", ["entrez_a", "entrez_b"]),
    ]:
        p = ann / fn
        if not p.exists():
            pytest.skip(f"{p} not present in local test environment")
        df = pd.read_parquet(p)
        assert not any("mgi_id" in c.lower() or "mouse" in c.lower() or "rgd" in c.lower() for c in df.columns)
        for c in cols:
            sample = df[c].dropna().astype(str).head(5000)
            assert not sample.str.endswith(".0").any(), f"{fn}.{c} contains '.0' float suffix"
            assert sample.apply(lambda s: bool(digit_re.match(s))).all()


def test_kidney_expression_ckm_anti_dilution():
    store = _store()
    expr = store.kidney_expression
    hg = store.human_genes.set_index("hgnc_symbol")["entrez_id"].astype(str).to_dict()
    if "tissue_specificity_class" not in expr.columns:
        pytest.skip("P0.1 kidney_expression v2 not present")
    for sym in ("PPARA", "ACE"):
        eid = hg.get(sym)
        if eid and eid in expr.index:
            assert expr.loc[eid, "tissue_specificity_class"] == "ckm_shared", f"{sym} misclassified!"
    for sym in ("UMOD", "DPEP1", "SLC5A2", "NPHS1", "PKHD1"):
        eid = hg.get(sym)
        if eid and eid in expr.index:
            assert expr.loc[eid, "tissue_specificity_class"] == "renal_enriched", f"{sym} not renal_enriched!"


def test_target_genetics_l1000_inner_and_outer():
    store = _store()
    con = store.db()
    has_tgen = con.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='target_genetics_human'").fetchone()
    con.close()
    if not has_tgen:
        pytest.skip("SQLite target_genetics_human not built yet")

    from backend.app.engine.lookup import get_target_genetics
    from backend.app.main import compound_profile, target_profile

    for sym in ("UMOD", "DPEP1", "CASP9", "APOL1", "SLC5A2", "NPHS1", "PKHD1"):
        res = get_target_genetics(sym)
        assert res["gene"]["hgnc_symbol"] == sym
        assert res["provenance"]["species"] == "Homo sapiens"
        assert res["provenance"]["ncbi_taxon_id"] == 9606
        assert res["kidney_expression"].get("tissue_specificity_class") in {
            "renal_enriched", "ckm_shared", "broadly_expressed", "low_renal_presence"
        }
        assert res["genetics"].get("scorecard_tier") is not None

    umod = get_target_genetics("UMOD")
    assert umod["genetics"].get("consensus_risk_dir") == 1
    assert umod["genetics"].get("has_mendelian_renal_disease") == 1
    nphs1 = get_target_genetics("NPHS1")
    assert nphs1["genetics"].get("has_mendelian_renal_disease") == 1

    # Ensure REST target_profile handles non-L1000 & string columns without float() crash
    tp_nphs1 = target_profile("NPHS1")
    assert tp_nphs1["gene"]["hgnc_symbol"] == "NPHS1"
    tp_casp9 = target_profile("CASP9")
    assert tp_casp9["gene"]["hgnc_symbol"] == "CASP9"
    first_pid = str(store.cp_index["pert_id"].iloc[0])
    cp_prof = compound_profile(first_pid)
    assert "compound" in cp_prof


def test_network_expansion_orphan_genes():
    store = _store()
    con = store.db()
    has_net = con.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='kidney_network_edges'").fetchone()
    con.close()
    if not has_net:
        pytest.skip("SQLite kidney_network_edges not built yet")

    from backend.app.engine.lookup import expand_kidney_network
    res_podo = expand_kidney_network(["UMOD", "NPHS1"], context="podocyte", min_prob=0.60, top_k=15)
    assert res_podo["edge_semantics"] == "undirected_human_functional_association"
    assert len(res_podo["seeds"]) == 2
    assert len(res_podo["neighbors"]) > 0
    assert all(n["max_posterior_prob"] >= 0.60 for n in res_podo["neighbors"])

    res_kid = expand_kidney_network(["COL1A1", "CASP9"], context="kidney", min_prob=0.50, top_k=15)
    assert len(res_kid["neighbors"]) > 0

    res_all = expand_kidney_network(["UMOD", "NPHS1"], context="all", min_prob=0.60, top_k=15)
    assert len(res_all["neighbors"]) > 0


def test_rtps2_w5_zero_identity_and_unbiased_mode():
    from backend.app.engine.scoring import score_signature
    up = ["VCAM1", "HAVCR1", "COL1A1", "TIMP1", "MMP7", "CCL2", "TGFB1", "CTGF"]
    down = ["LRP2", "CUBN", "UMOD", "EGF", "PPARA", "SLC5A2", "AQP2", "SLC12A1"]

    res_default = score_signature(up, down, top_k=50)
    res_w5_zero = score_signature(up, down, weights={"w5": 0.0}, top_k=50)
    assert [r["pert_id"] for r in res_default["results"]] == [r["pert_id"] for r in res_w5_zero["results"]]
    assert np.array_equal(
        np.array([r["rtps"] for r in res_default["results"]]),
        np.array([r["rtps"] for r in res_w5_zero["results"]]),
    )
    assert res_default["provenance"]["weights"]["w5"] == 0.0

    # Verify RTPS 2.0 mathematical identity against v1.2.2 formula when w5=0
    for r in res_default["results"][:10]:
        risk = (0.5 if r.get("tdiki_prob") is None else float(r["tdiki_prob"])) * 100.0
        legacy_rtps = 1.0 * r["renalconn"] - 0.5 * risk + 0.2 * r["expr_kidney"] * 100.0 + 0.2 * r["mimicry"] * 100.0
        assert r["rtps"] == pytest.approx(legacy_rtps, rel=1e-5, abs=1e-4)

    res_unbiased = score_signature(up, down, filters={"unbiased_discovery": True}, top_k=20)
    assert res_unbiased["provenance"]["weights"]["w3"] == 0.0
    assert res_unbiased["provenance"]["weights"]["w4"] == 0.0
    assert res_unbiased["provenance"]["weights"]["w5"] == 0.0


def test_mcp_tools_10_11_and_verifier_allow_names():
    from backend.app import mcp_server
    from backend.app.agent import ALLOW_NAMES, verify_summary
    from backend.app.verifier import EvidencePool, verify_grounded_response

    for term in ("cis-pqtl", "cis-eqtl", "cf-eqtl", "loss-of-function", "on-target", "off-tissue", "single-cell", "cell-fraction"):
        assert term in ALLOW_NAMES

    tool_names = set()
    if hasattr(mcp_server.mcp, "_tool_manager"):
        tool_names = set(mcp_server.mcp._tool_manager._tools.keys())
    assert {"nephro_target_genetics", "nephro_network_expand"} <= tool_names

    pool = EvidencePool()
    pool.ingest({"hgnc_symbol": "UMOD", "trait_label": "Chronic kidney disease", "coloc_h4": 0.979})
    ok_res = verify_grounded_response(
        "UMOD has cis-pQTL and coloc H4=0.979 for Chronic kidney disease.",
        pool,
    )
    assert ok_res["verified"]
    ok_sum, reasons = verify_summary("Evaluated cis-pqtl and loss-of-function for BRD-TEST1", {"results": [{"pert_id": "BRD-TEST1", "pert_iname": "test", "rtps": 10.0}]})
    assert ok_sum, f"unexpected verifier failure: {reasons}"
