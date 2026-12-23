"""Acceptance & contract tests for mechanism-driven target-compound screening."""
import json
import os
from pathlib import Path
import sqlite3
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "backend"))
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts" / "etl"))


def test_library_ingestion_scope_limits_stereo_and_desalting(tmp_path):
    from app.engine.screening import ingest_and_standardize_library

    # 1. Reject > 10,000 records
    big = tmp_path / "big.csv"
    with open(big, "w") as fh:
        fh.write("compound_id,smiles\n")
        for i in range(10001):
            fh.write(f"C{i},CCO\n")
    with pytest.raises(ValueError, match="exceeding limit"):
        ingest_and_standardize_library(big, max_records=10000)

    # 2. Accounting, desalting, stereoisomer separation, invalid SMILES
    lib = tmp_path / "lib.csv"
    lib.write_text(
        "compound_id,smiles\n"
        "R_salted,C[C@H](O)C(=O)O.[Na+]\n"
        "S_iso,C[C@@H](O)C(=O)O\n"
        "Unspec,CC(O)C(=O)O\n"
        "Dup_S,C[C@@H](O)C(=O)O\n"
        "Bad,NOT_A_VALID_SMILES\n"
    )
    out = ingest_and_standardize_library(lib)
    acc = out["accounting"]
    assert acc["n_input"] == 5
    assert acc["n_valid"] == 4
    assert acc["n_unique_valid"] == 3  # R, S, Unspec kept distinct!
    assert acc["n_invalid"] == 1
    assert acc["n_desalted"] == 1
    assert acc["n_duplicate_exact"] == 1
    assert acc["n_stereo_unspecified"] == 1


def test_edge_provenance_stereoisomer_non_inheritance_and_legacy_db(tmp_path, monkeypatch):
    from app.engine.lookup import get_target_mechanism_edges, summarize_compound_target_direction
    from build_mechanism_edges import normalize_action_direction

    # Binding numbers / pure binding labels never auto-map to inhibitor/activator
    assert normalize_action_direction("BINDING AGENT") == "unknown"
    assert normalize_action_direction("IC50") == "unknown"
    assert normalize_action_direction("INHIBITOR") == "inhibitor"
    assert normalize_action_direction("AGONIST") == "activator"
    assert normalize_action_direction("AGONIST; INHIBITOR") == "conflicting"

    # Full-stereo match vs InChIKey-14-only mismatch
    edges = [
        {"inchikey": "IVRXNBXKWIJUQB-UHFFFAOYSA-N", "inchikey14": "IVRXNBXKWIJUQB", "direction_class": "inhibitor", "source": "S1"},
        {"inchikey": "IVRXNBXKWIJUQB-UHFFFAOYSA-N", "inchikey14": "IVRXNBXKWIJUQB", "direction_class": "activator", "source": "S2"},
    ]
    conflict = summarize_compound_target_direction(edges, "IVRXNBXKWIJUQB-UHFFFAOYSA-N")
    assert conflict["compound_functional_direction"] == "conflicting"
    assert len(conflict["matching_edges"]) == 2

    mismatch = summarize_compound_target_direction(edges, "IVRXNBXKWIJUQB-ZZZZZZZZZZ-N", "IVRXNBXKWIJUQB")
    assert mismatch["compound_functional_direction"] == "unknown"
    assert mismatch["evidence_level"] == "stereoisomer_mismatch_unverified"
    assert mismatch["stereoisomer_warning"]

    # Round-trip edge check in live store DB
    me = get_target_mechanism_edges("HTR1A")
    assert me["table_available"] is True
    assert me["edge_count"] > 0

    # Legacy DB missing target_mechanism_edges must report table_available=False cleanly
    legacy_db = tmp_path / "legacy.db"
    con = sqlite3.connect(legacy_db)
    con.execute("CREATE TABLE human_genes (entrez_id TEXT, hgnc_symbol TEXT)")
    con.execute("INSERT INTO human_genes VALUES ('7046', 'TGFBR1')")
    con.commit()
    con.close()

    from app.core.store import get_store
    st = get_store()
    monkeypatch.setattr(st, "db", lambda: sqlite3.connect(legacy_db))
    res_leg = get_target_mechanism_edges("TGFBR1")
    assert res_leg["table_available"] is False
    assert res_leg["edges"] == []


def test_safety_first_ranking_disqualifies_opposite_and_preserves_scope():
    from app.engine.compare import compare_screening_candidates

    target_ctx = {"symbol": "TEST_TARGET", "disease_therapeutic_direction": "inhibit"}
    cands = [
        {
            "compound_id": "OPPOSITE_LOW_TOX",
            "canonical_smiles": "CCO",
            "inchikey": "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
            "inchikey14": "LFQSCWFLJHTTHZ",
            "is_reference_drug": False,
            "mechanism_evidence": {"compound_functional_direction": "activator", "evidence_level": "direct_edge_curated", "matching_edges": []},
            "docking": {"pocket_id": "P1", "vina_affinity_kcal_mol": -9.5, "ligand_efficiency": 0.45, "has_steric_clash": False, "predicted_contacts": []},
            "tdiki": {"status": "ok", "conformer_failed": False, "renal_injury_prediction": {"tdiki_struct": 0.05}, "applicability_domain": {"in_domain": True}, "alerts": {"nephro_alert_total": 0}},
            "admet": {"admet_status": "ok", "endpoints": {"hERG": {"status": "evaluated", "value": 0.01}, "DILI": {"status": "evaluated", "value": 0.01}}},
        },
        {
            "compound_id": "ALIGNED_HIGH_TOX",
            "canonical_smiles": "c1ccccc1",
            "inchikey": "UHOVQNZJYSORNB-UHFFFAOYSA-N",
            "inchikey14": "UHOVQNZJYSORNB",
            "is_reference_drug": False,
            "mechanism_evidence": {"compound_functional_direction": "inhibitor", "evidence_level": "direct_edge_curated", "matching_edges": []},
            "docking": {"pocket_id": "P1", "vina_affinity_kcal_mol": -8.2, "ligand_efficiency": 0.38, "has_steric_clash": False, "predicted_contacts": []},
            "tdiki": {"status": "ok", "conformer_failed": False, "renal_injury_prediction": {"tdiki_struct": 0.72}, "applicability_domain": {"in_domain": True}, "alerts": {"nephro_alert_total": 1}},
            "admet": {"admet_status": "ok", "endpoints": {"hERG": {"status": "evaluated", "value": 0.65}, "DILI": {"status": "evaluated", "value": 0.65}}},
        },
        {
            "compound_id": "ALIGNED_SAFE_LEAD",
            "canonical_smiles": "Cc1ccccc1",
            "inchikey": "YXFVVABEGXRONW-UHFFFAOYSA-N",
            "inchikey14": "YXFVVABEGXRONW",
            "is_reference_drug": False,
            "mechanism_evidence": {"compound_functional_direction": "inhibitor", "evidence_level": "direct_edge_curated", "matching_edges": []},
            "docking": {"pocket_id": "P1", "vina_affinity_kcal_mol": -7.9, "ligand_efficiency": 0.36, "has_steric_clash": False, "predicted_contacts": []},
            "tdiki": {"status": "ok", "conformer_failed": False, "renal_injury_prediction": {"tdiki_struct": 0.18}, "applicability_domain": {"in_domain": True}, "alerts": {"nephro_alert_total": 0}},
            "admet": {"admet_status": "ok", "endpoints": {"hERG": {"status": "evaluated", "value": 0.10}, "DILI": {"status": "evaluated", "value": 0.12}}},
        },
        {
            "compound_id": "REF_NOT_IN_HITS",
            "canonical_smiles": "CC(=O)O",
            "inchikey": "QTBSBXVTEAMEQO-UHFFFAOYSA-N",
            "inchikey14": "QTBSBXVTEAMEQO",
            "is_reference_drug": True,
        },
    ]
    refs = [cands[-1]]
    res = compare_screening_candidates(target_ctx, cands, refs, route="known_target")
    hit_ids = [h["compound_id"] for h in res["hits"]]
    assert "REF_NOT_IN_HITS" not in hit_ids
    # Safe aligned must beat high-tox aligned, and opposite-direction low-tox MUST be last!
    assert hit_ids == ["ALIGNED_SAFE_LEAD", "ALIGNED_HIGH_TOX", "OPPOSITE_LOW_TOX"]


def test_run_isolation_path_traversal_lock_and_resume_mismatch(tmp_path, monkeypatch):
    from app.engine.screening import (
        ResumeMismatchError,
        RunLockError,
        compute_model_hashes,
        init_or_validate_manifest,
        resolve_run_artifact,
        run_file_lock,
    )

    monkeypatch.setenv("NEPHRO_RUNS_DIR", str(tmp_path))
    rdir = tmp_path / "run_demo_1"
    rdir.mkdir()
    (rdir / "report.md").write_text("# Demo\n")
    (rdir / "secret.txt").write_text("hidden")

    assert resolve_run_artifact("run_demo_1", "report.md").name == "report.md"
    with pytest.raises(PermissionError):
        resolve_run_artifact("run_demo_1", "secret.txt")
    with pytest.raises(ValueError):
        resolve_run_artifact("../etc", "report.md")

    # Lock prevents concurrent execution
    with run_file_lock(rdir):
        with pytest.raises(RunLockError):
            with run_file_lock(rdir):
                pass

    # Resume refuses changed params or input hash
    mh = compute_model_hashes()
    init_or_validate_manifest("run_demo_2", "novel_target", "TGFBR1", {"a": 1}, "sha_in_1", mh, {}, resume=False)
    with pytest.raises(ResumeMismatchError):
        init_or_validate_manifest("run_demo_2", "novel_target", "TGFBR1", {"a": 2}, "sha_in_1", mh, {}, resume=True)
    with pytest.raises(ResumeMismatchError):
        init_or_validate_manifest("run_demo_2", "novel_target", "TGFBR1", {"a": 1}, "sha_in_2", mh, {}, resume=True)


def test_route_b_blocked_without_structure_and_no_admet_fails(tmp_path, monkeypatch):
    from app.engine.admet import score_admet_batch

    # Missing ADMET binary must report status="failed", never completed
    ad = score_admet_batch([{"compound_id": "A", "canonical_smiles": "CCO"}], admet_python="/nonexistent/python")
    assert ad["status"] == "failed"
    assert ad["n_succeeded"] == 0

    # CLI Route B with no structure supplied must mark blocked (not completed)
    lib = tmp_path / "mini.csv"
    lib.write_text("compound_id,smiles\nASA,CC(=O)Oc1ccccc1C(=O)O\n")
    runs_dir = tmp_path / "runs"
    env = os.environ.copy()
    env["NEPHRO_RUNS_DIR"] = str(runs_dir)
    cp = subprocess.run(
        [
            "/public/home/dongb/miniforge3/envs/nephro_cadd/bin/python",
            str(ROOT / "scripts" / "screen_library.py"),
            "--run-id", "run_nostruct",
            "--target", "TGFBR1",
            "--route", "novel_target",
            "--library", str(lib),
            "--workers", "2",
        ],
        env=env, capture_output=True, text=True, check=False, timeout=120,
    )
    assert cp.returncode == 0, cp.stderr
    man = json.loads((runs_dir / "run_nostruct" / "manifest.json").read_text())
    assert man["overall_status"] == "blocked"
    assert man["stages"]["03_structure_pocket"]["status"] == "blocked"
    res = json.loads((runs_dir / "run_nostruct" / "results.json").read_text())
    assert res["comparison"]["n_references"] == 0
    assert res["comparison"]["hits"][0]["me_better_verdict"] == "no_reference_drugs"
    assert res["comparison"]["hits"][0]["compound_functional_direction"] == "unknown"


def test_alphafold_pae_cross_domain_false_pocket_rejected(tmp_path):
    from app.engine.structure import _evaluate_pocket_local_quality

    pdb = tmp_path / "af_fake.pdb"
    # 4 residues near origin: residues 1,2 with pLDDT=90; residues 10,11 with pLDDT=90
    pdb.write_text(
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 90.00           C\n"
        "ATOM      2  CA  GLY A   2       3.800   0.000   0.000  1.00 90.00           C\n"
        "ATOM      3  CA  LEU A  10       0.000   5.000   0.000  1.00 90.00           C\n"
        "ATOM      4  CA  VAL A  11       3.800   5.000   0.000  1.00 90.00           C\n"
        "END\n"
    )
    import numpy as np
    pae = np.zeros((15, 15), dtype=np.float32)
    pae[0:2, 9:11] = 24.5
    pae[9:11, 0:2] = 24.5
    q = _evaluate_pocket_local_quality(pdb, [1.5, 2.5, 0.0], radius=10.0, is_alphafold=True, pae_mat=pae)
    assert q["quality_status"] == "uncertain_cross_domain_pae"
    assert q["max_cross_pae"] >= 24.0


def test_upstream_hits_bridge_to_screening_api_and_mcp(tmp_path, monkeypatch):
    runs_dir = tmp_path / "runs"
    libs_dir = tmp_path / "libs"
    runs_dir.mkdir()
    libs_dir.mkdir()
    monkeypatch.setenv("NEPHRO_RUNS_DIR", str(runs_dir))
    monkeypatch.setenv("NEPHRO_LIBRARIES_DIR", str(libs_dir))

    from fastapi.testclient import TestClient
    from app.engine.scoring import score_signature
    from app.main import app
    from app.mcp_server import nephro_bridge_hits_to_screening

    sig = score_signature(
        ["COL1A1", "TGFB1", "HAVCR1", "LCN2"],
        ["NPHS1", "PPARA", "UMOD"],
        top_k=5,
    )
    top_pids = [r["pert_id"] for r in sig["results"][:3]]
    assert len(top_pids) == 3

    client = TestClient(app)
    r_lib = client.post(
        "/api/v1/screening/libraries/from-hits",
        json={"pert_ids": top_pids, "source_label": "pytest_signature_top3"},
    )
    assert r_lib.status_code == 200, r_lib.text
    lib_body = r_lib.json()
    assert lib_body["source_type"] == "upstream_screened_hits"
    assert lib_body["n_resolved"] >= 1
    assert lib_body["accounting"]["n_unique_valid"] >= 1

    r_run = client.post(
        "/api/v1/screening/runs",
        json={
            "pert_ids": top_pids,
            "source_label": "pytest_direct_bridge",
            "target": "TGFBR1",
            "route": "known_target",
            "pdb_id": "3TZM",
            "submit_pbs": False,
        },
    )
    assert r_run.status_code == 200, r_run.text
    run_body = r_run.json()
    assert run_body["source_type"] == "upstream_screened_hits"
    assert run_body["status"] == "queued_manual_cli"
    assert (runs_dir / run_body["run_id"] / "manifest.json").exists()

    mcp_res = nephro_bridge_hits_to_screening(top_pids, target="TGFBR1", route="known_target", pdb_id="3TZM")
    assert mcp_res.get("source_type") == "upstream_screened_hits"
    assert mcp_res.get("run_id")
