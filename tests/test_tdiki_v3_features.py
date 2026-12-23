"""Unit tests for T-DIKI v3 3D conformer features, SMARTS alerts, blend classifier, and UQ."""
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "backend"))


def test_3d_features_determinism_and_ion_trapping():
    from chem_3d_features import (
        compute_ion_trapping_features,
        extract_2d_and_alerts,
        extract_3d_physical_features,
        get_3d_feature_names,
        get_compact_3d_feature_names,
        standardize_mol,
    )

    # Furosemide: sulfonamide + carboxylic acid (anionic at pH 7.4, less ionized at pH 6.0)
    furo = "NS(=O)(=O)c1cc(C(=O)O)c(NCc2ccco2)cc1Cl"
    f1, _ = extract_3d_physical_features(furo, num_confs=4)
    f2, _ = extract_3d_physical_features(furo, num_confs=4)
    assert f1 == f2
    assert set(get_3d_feature_names()).issubset(f1.keys())
    assert len(get_compact_3d_feature_names()) == 33
    assert f1["conf_embed_ok"] == 1.0
    assert f1["ph74_net_charge"] < -0.5
    assert f1["is_anionic_ph74"] == 1.0

    d2, maccs, ecfp = extract_2d_and_alerts(furo)
    assert d2["alert_sulfonamide"] == 1.0
    assert d2["alert_carboxylic_acid"] == 1.0
    assert maccs.shape == (167,) and ecfp.shape == (2048,)

    # Metformin: strong base (cationic at pH 7.4)
    met = standardize_mol("CN(C)C(=N)N=C(N)N")
    ion_met = compute_ion_trapping_features(met)
    assert ion_met["is_cationic_ph74"] == 1.0


def test_weighted_blend_classifier_pickle_and_calibration(tmp_path):
    from sklearn.calibration import CalibratedClassifierCV
    from sklearn.ensemble import ExtraTreesClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import Pipeline
    from sklearn.preprocessing import StandardScaler

    from chem_3d_features import WeightedBlendClassifier, make_enet_estimator, make_et_estimator

    rng = np.random.default_rng(42)
    X = pd.DataFrame(rng.normal(size=(80, 210)), columns=[f"f{i}" for i in range(210)])
    y = (X["f0"].to_numpy() + 0.5 * X["f1"].to_numpy() > 0).astype(int)
    w = np.ones(len(y))

    blend = WeightedBlendClassifier(est_a_factory=make_et_estimator, est_b_factory=make_enet_estimator, w_a=0.6)
    blend.fit(X, y, sample_weight=w)
    assert blend.feature_importances_.shape == (210,)
    cal = CalibratedClassifierCV(blend, method="sigmoid", cv=3)
    cal.fit(X, y)
    p1 = cal.predict_proba(X)[:, 1]
    assert np.all((p1 >= 0.0) & (p1 <= 1.0))

    p = tmp_path / "blend.joblib"
    joblib.dump(cal, p)
    cal2 = joblib.load(p)
    p2 = cal2.predict_proba(X)[:, 1]
    np.testing.assert_allclose(p1, p2)


def test_frozen_external_tdiki_v3_contract(tmp_path):
    import pytest
    from app.engine.tdiki import score_external_compounds

    # 1. Missing model dir must raise FileNotFoundError (never train or fetch)
    with pytest.raises(FileNotFoundError):
        score_external_compounds([{"compound_id": "ASA", "smiles": "CC(=O)Oc1ccccc1C(=O)O"}], store_dir=tmp_path)

    # 2. Valid + invalid + giant (>100 heavy atoms -> conformer_failed) molecules
    giant_smi = "C" * 105
    res = score_external_compounds([
        {"compound_id": "GAL", "smiles": "Cc1cccc(-c2nn3c(c2-c2ccnc4ccc(C(N)=O)cc24)CCC3)n1"},
        {"compound_id": "GIANT", "smiles": giant_smi},
        {"compound_id": "BAD", "smiles": "NOT_SMILES"},
    ])
    assert len(res) == 3
    r0, r1, r2 = res
    assert r0["status"] == "ok"
    assert r0["conformer_failed"] is False
    assert 0.0 <= r0["renal_injury_prediction"]["tdiki_struct"] <= 1.0
    assert set(r0["transporter_activity_clues"].keys()) >= {"OAT1", "OAT3", "OCT2", "MATE1", "PGP", "BCRP"}
    assert "ad_sim" in r0["applicability_domain"] and "in_domain" in r0["applicability_domain"]
    assert "empirical_uncertainty" in r0["uncertainty"]

    # Giant molecule (>100 heavy atoms) fails 3D conformer generation and MUST NOT return Low zero-risk
    assert r1["status"] == "conformer_failed"
    assert r1["conformer_failed"] is True
    assert r1["renal_injury_prediction"]["tdiki_struct"] is None
    assert r1["renal_injury_prediction"]["tdiki_tier"] == "Unknown"

    assert r2["status"] == "invalid_smiles"
    assert r2["renal_injury_prediction"]["tdiki_struct"] is None
