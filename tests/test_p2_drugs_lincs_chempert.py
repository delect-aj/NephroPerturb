"""Stage P2 acceptance tests: Open Targets clinical drugs, ChemPert human normal, and LINCS 2020."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "backend"))

MODERN_RENAL_REFS = (
    "FINERENONE", "SPARSENTAN", "IPTACOPAN", "ATRASENTAN", "INAXAPLIN",
    "BAXDROSTAT", "ROXADUSTAT", "DAPRODUSTAT", "VADADUSTAT",
    "EMPAGLIFLOZIN", "DAPAGLIFLOZIN", "TOLVAPTAN", "VOCLOSPORIN",
    "PIRFENIDONE", "BARDOXOLONE",
)


def test_p2_clinical_reference_drugs_and_collisions():
    from app.core.store import get_store
    from app.engine.lookup import get_target_genetics

    store = get_store()
    con = store.db()
    try:
        cnt = con.execute("SELECT COUNT(*) FROM clinical_reference_drugs").fetchone()[0]
        app_cnt = con.execute("SELECT COUNT(*) FROM clinical_reference_drugs WHERE is_approved = 1").fetchone()[0]
        col_cnt = con.execute("SELECT COUNT(*) FROM clinical_reference_drugs WHERE has_perturbation_profile = 1").fetchone()[0]
        names = set(
            r[0].upper()
            for r in con.execute("SELECT UPPER(drug_name) FROM clinical_reference_drugs").fetchall()
        )
        assert cnt >= 14000, cnt
        assert app_cnt >= 4000, app_cnt
        assert col_cnt >= 3000, col_cnt
        for ref in MODERN_RENAL_REFS:
            assert ref in names, f"missing clinical renal ref drug {ref}"
    finally:
        con.close()

    for sym, expected_drug in (("NR3C2", "FINERENONE"), ("SLC5A2", "EMPAGLIFLOZIN"), ("CFB", "IPTACOPAN"), ("AVPR2", "TOLVAPTAN"), ("EDNRA", "SPARSENTAN")):
        res = get_target_genetics(sym)
        dnames = {d["drug_name"].upper() for d in res["clinical_reference_drugs"]}
        assert expected_drug in dnames, (sym, expected_drug, dnames)
        for d in res["clinical_reference_drugs"]:
            if d.get("tdiki_struct_prob") is not None:
                assert 0.0 <= float(d["tdiki_struct_prob"]) <= 1.0


def test_p2_chempert_human_normal_species_and_tau():
    from app.core.store import get_store
    rel_dir = get_store().store.parent / "store" / "matrices" / "releases" / "chempert_human_normal"
    if not rel_dir.exists():
        rel_dir = get_store().store / "matrices" / "releases" / "chempert_human_normal"
    assert (rel_dir / "chempert_index.parquet").exists()
    assert (rel_dir / "pan_cp_zscore.npy").exists()
    assert (rel_dir / "tau_null_tables_chempert_human.npz").exists()

    idx = pd.read_parquet(rel_dir / "chempert_index.parquet")
    assert len(idx) >= 2000
    assert set(idx["species"].unique()) == {"Homo sapiens"}
    assert set(idx["ncbi_taxon_id"].astype(int).unique()) == {9606}
    assert (idx["n_renal_epi"] > 0).sum() >= 500
    assert (idx["n_endo"] > 0).sum() >= 100
    assert (idx["n_immune"] > 0).sum() >= 50

    pan = np.load(rel_dir / "pan_cp_zscore.npy", mmap_mode="r")
    assert pan.shape[0] == len(idx) and pan.shape[1] == 12328
    tau = np.load(rel_dir / "tau_null_tables_chempert_human.npz")
    assert tau["xsum_quantiles"].shape == (len(idx), 101)
    assert tau["zhang_quantiles"].shape == (len(idx), 101)


def test_p2_lincs2020_release_when_built():
    from app.core.store import get_store
    store_root = get_store().store.parent / "store"
    if not (store_root / "matrices").exists():
        store_root = get_store().store
    rel_2020 = store_root / "matrices" / "releases" / "lincs2020_human"
    if not (rel_2020 / "cp_index.parquet").exists():
        import pytest
        pytest.skip("lincs2020_human release still building")

    cp20 = pd.read_parquet(rel_2020 / "cp_index.parquet")
    assert len(cp20) >= 30000
    assert (rel_2020 / "matrices" / "tau_null_tables_kprl.npz").exists()
    # Ensure Phase 1/2 production matrix count remains unchanged (21,299)
    cp12 = pd.read_parquet(store_root / "cp_index.parquet")
    assert len(cp12) == 21299
