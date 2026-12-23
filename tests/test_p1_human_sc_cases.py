"""Stage P1 acceptance tests: pure-human single-cell donor pseudobulk cohorts & BM-2 lock."""
import json
import sys
from pathlib import Path

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "backend"))

BM2_CANONICAL_IDS = [
    "AKI", "CKD", "DKD_glom", "DKD_tub",
    "ERCB_DKD_glom", "ERCB_IgAN_glom", "ERCB_LN_glom",
    "LN2", "LN_glom", "LN_tub",
]


def test_p1_single_cell_cases_provenance_and_donors():
    cases_data = yaml.safe_load((ROOT / "config" / "renal_cases.yaml").read_text())["cases"]
    bm2 = {k: v for k, v in cases_data.items() if v.get("case_tier", "bulk_biopsy_bm2") == "bulk_biopsy_bm2"}
    sc = {k: v for k, v in cases_data.items() if v.get("case_tier") == "single_cell_human"}

    assert sorted(bm2.keys()) == BM2_CANONICAL_IDS
    assert len(sc) >= 5, f"expected >= 5 single_cell_human cohorts, got {len(sc)}"

    from app.core.store import get_store
    store = get_store()
    uni_syms = set(store.genes["symbol"].astype(str))

    for cid, spec in sc.items():
        assert int(spec["n_donors_case"]) >= 5, cid
        assert int(spec["n_donors_ctrl"]) >= 5, cid
        assert int(spec["top_n"]) == 150, cid
        up = list(spec["up"])
        down = list(spec["down"])
        assert len(up) == 150 and len(down) == 150, (cid, len(up), len(down))
        assert len(set(up) & set(down)) == 0, cid
        assert all(g in uni_syms for g in up), f"{cid} up genes missing from L1000 universe"
        assert all(g in uni_syms for g in down), f"{cid} down genes missing from L1000 universe"
        meta_blob = json.dumps({k: v for k, v in spec.items() if k not in ("up", "down")}).lower()
        assert "musculus" not in meta_blob and "norvegicus" not in meta_blob, cid


def test_p1_positive_control_markers_and_sc_pathology_table():
    from app.core.store import get_store
    store = get_store()
    con = store.db()
    try:
        rows = con.execute("SELECT COUNT(*) FROM sc_pathology_expr").fetchone()[0]
        assert rows > 10000, f"expected populated sc_pathology_expr, got {rows}"

        bad_eid = con.execute("SELECT COUNT(*) FROM sc_pathology_expr WHERE entrez_id LIKE '%.0'").fetchone()[0]
        assert bad_eid == 0

        min_donors = con.execute(
            "SELECT MIN(n_donors_case), MIN(n_donors_ctrl) FROM sc_pathology_expr"
        ).fetchone()
        assert min_donors[0] >= 5 and min_donors[1] >= 5

        df = pd.read_sql(
            """
            SELECT s.comparison_id, h.hgnc_symbol, s.log2fc, s.fdr
            FROM sc_pathology_expr s
            JOIN human_genes h ON s.entrez_id = h.entrez_id
            WHERE (s.comparison_id = 'Human_aPT_VCAM1' AND h.hgnc_symbol IN ('VCAM1', 'HAVCR1', 'LRP2', 'CUBN'))
               OR (s.comparison_id = 'Human_KPMP_aTAL' AND h.hgnc_symbol IN ('PROM1', 'UMOD'))
               OR (s.comparison_id = 'Human_DKD_PT_VCAM1' AND h.hgnc_symbol IN ('VCAM1', 'FABP1'))
               OR (s.comparison_id = 'Human_KPMP_MYOF_FIB' AND h.hgnc_symbol IN ('COL1A1'))
            """,
            con,
        )
    finally:
        con.close()

    m = {(r["comparison_id"], r["hgnc_symbol"]): float(r["log2fc"]) for _, r in df.iterrows()}
    assert m[("Human_aPT_VCAM1", "VCAM1")] > 1.0
    assert m[("Human_aPT_VCAM1", "HAVCR1")] > 1.0
    assert m[("Human_aPT_VCAM1", "LRP2")] < 0.0
    assert m[("Human_aPT_VCAM1", "CUBN")] < 0.0
    assert m[("Human_KPMP_aTAL", "PROM1")] > 1.0
    assert m[("Human_KPMP_aTAL", "UMOD")] < 0.0
    assert m[("Human_DKD_PT_VCAM1", "VCAM1")] > 1.0
    assert m[("Human_DKD_PT_VCAM1", "FABP1")] < 0.0
    assert m[("Human_KPMP_MYOF_FIB", "COL1A1")] > 0.0


def test_p1_case_tier_isolation_and_modules_locked():
    mods = yaml.safe_load((ROOT / "config" / "renal_modules.yaml").read_text())
    mod_items = mods.get("modules", mods)
    assert len(mod_items) == 13

    from app.main import list_cases
    from app.mcp_server import nephro_list_renal_cases
    from app.engine.scoring import score_signature

    bm2_rest = list_cases(case_tier="bulk_biopsy_bm2")["cases"]
    sc_rest = list_cases(case_tier="single_cell_human")["cases"]
    assert len(bm2_rest) == 10
    assert sorted(c["case_id"] for c in bm2_rest) == BM2_CANONICAL_IDS
    assert len(sc_rest) >= 5

    bm2_mcp = nephro_list_renal_cases(case_tier="bulk_biopsy_bm2")["cases"]
    sc_mcp = nephro_list_renal_cases(case_tier="single_cell_human")["cases"]
    assert len(bm2_mcp) == 10
    assert len(sc_mcp) >= 5

    # Run RTPS 2.0 on Human_aPT_VCAM1 end-to-end
    apt = next(c for c in sc_rest if c["case_id"] == "Human_aPT_VCAM1")
    up = json.loads(apt["up_genes_json"])
    down = json.loads(apt["down_genes_json"])
    scored = score_signature(up, down, context="kprl", top_k=10)
    assert len(scored["results"]) == 10
    assert scored["provenance"]["weights"]["w5"] == 0.0
