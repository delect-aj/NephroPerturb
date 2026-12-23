#!/usr/bin/env python
"""3D conformer ensemble, physical geometry/electrostatics, dual-pH tubular
ion-trapping, nephrotoxic SMARTS alerts, and optional frozen Uni-Mol SE(3)
representation builder for T-DIKI v3.

All RDKit 3D descriptors are deterministic (ETKDGv3 + MMFF94s, randomSeed=20261119)
and Boltzmann-weighted across K low-energy conformers (T = 298.15 K).
"""
from __future__ import annotations

import hashlib
import math
import multiprocessing as mp
import os
from typing import Sequence

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Crippen, Descriptors, Descriptors3D, MACCSkeys, QED
from rdkit.Chem import rdFingerprintGenerator, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

RANDOM_SEED = 20261119
RT_KCAL_MOL = 0.5924847  # R * 298.15 K in kcal/mol

# 2D descriptors shared with T-DIKI v2 + extensions
STRUCT_2D_DESCRIPTORS = [
    "mw", "logp", "tpsa", "hbd", "hba", "rotb", "qed", "lipinski_violations",
    "fraction_csp3", "ring_count", "num_aromatic_rings", "heavy_atom_count",
    "formal_charge", "mol_mr", "pains_count",
]

# Literature-curated renal toxicity SMARTS structural alerts (Shi 2022 / FDA DIRIL mechanisms)
NEPHRO_SMARTS: dict[str, str] = {
    "alert_sulfonamide": "[SX4](=[OX1])(=[OX1])[NX3]",
    "alert_aminoglycoside_like": "[NX3;H2,H1][CX4][CX4]([OX2H1])[CX4][OX2]",
    "alert_polyamine_cation": "[NX3;H2,H1,H0;!$(NC=O)]~[CX4]~[CX4]~[NX3;H2,H1,H0;!$(NC=O)]",
    "alert_carboxylic_acid": "[CX3](=O)[OX2H1]",
    "alert_beta_lactam": "N1C(=O)CC1",
    "alert_nitro_aromatic": "[$([NX3](=O)=O),$([NX3+](=O)[O-])][c]",
    "alert_polyhalo_aryl": "c([F,Cl,Br,I])c([F,Cl,Br,I])",
    "alert_haloalkane": "[CX4][Cl,Br,I]",
    "alert_michael_acceptor": "[CX3]=[CX3][CX3](=O)",
    "alert_quinone_like": "O=C1[#6]=[#6]C(=O)[#6]=[#6]1",
    "alert_aniline": "[NX3;H2,H1][c]",
    "alert_phenol": "[OX2H1][c]",
    "alert_thiophene_furan": "[sX2,oX2]1cccc1",
    "alert_platinum_metal": "[Pt,Au,Bi,Li,As]",
    "alert_bisphosphonate": "[PX4](=O)([OX2])([OX2])[CX4][PX4](=O)([OX2])[OX2]",
    "alert_acyl_urea_carbamate": "[NX3][CX3](=O)[NX3,OX2]",
}

# Henderson-Hasselbalch approximate pKa centers for renal tubular ion-trapping (pH 7.4 -> 6.0)
_ACID_SMARTS: list[tuple[str, float]] = [
    ("carboxylic_acid", 4.2),
    ("tetrazole", 4.9),
    ("phosphonic_acid", 2.5),
    ("sulfonamide_nh", 8.5),
    ("phenol", 9.9),
]
_ACID_PATTERNS: dict[str, str] = {
    "carboxylic_acid": "[CX3](=O)[OX2H1]",
    "tetrazole": "c1nnnn1",
    "phosphonic_acid": "[PX4](=O)([OX2H1])[OX2H1,OX2-]",
    "sulfonamide_nh": "[SX4](=[OX1])(=[OX1])[NX3H1,NX3H2]",
    "phenol": "[OX2H1][c]",
}
_BASE_SMARTS: list[tuple[str, float]] = [
    ("guanidine_amidine", 12.5),
    ("aliph_amine", 9.8),
    ("pyridine_like", 5.2),
    ("aniline", 4.6),
]
_BASE_PATTERNS: dict[str, str] = {
    "guanidine_amidine": "[NX3;H2,H1][CX3](=[NX2])[NX3]",
    "aliph_amine": "[NX3;H2,H1,H0;!$(N[C,S]=O);!$(Nc);!$([n])]",
    "pyridine_like": "[nX2r6]",
    "aniline": "[NX3;H2,H1][c]",
}

SHAPE_3D_NAMES = [
    "pbf", "npr1", "npr2", "pmi1_norm", "pmi2_norm", "pmi3_norm",
    "asphericity", "eccentricity", "inertial_shape_factor",
    "spherocity_index", "radius_of_gyration",
]

_LARGEST_FRAG = rdMolStandardize.LargestFragmentChooser()
_PAINS_CAT = None
_COMPILED_ALERTS = None
_COMPILED_ACIDS = None
_COMPILED_BASES = None


def _get_pains():
    global _PAINS_CAT
    if _PAINS_CAT is None:
        params = FilterCatalogParams()
        for name in ("PAINS_A", "PAINS_B", "PAINS_C"):
            params.AddCatalog(getattr(FilterCatalogParams.FilterCatalogs, name))
        _PAINS_CAT = FilterCatalog(params)
    return _PAINS_CAT


def _get_compiled_smarts():
    global _COMPILED_ALERTS, _COMPILED_ACIDS, _COMPILED_BASES
    if _COMPILED_ALERTS is None:
        _COMPILED_ALERTS = {k: Chem.MolFromSmarts(v) for k, v in NEPHRO_SMARTS.items()}
        _COMPILED_ACIDS = [(k, Chem.MolFromSmarts(_ACID_PATTERNS[k]), pka)
                           for k, pka in _ACID_SMARTS]
        _COMPILED_BASES = [(k, Chem.MolFromSmarts(_BASE_PATTERNS[k]), pka)
                           for k, pka in _BASE_SMARTS]
    return _COMPILED_ALERTS, _COMPILED_ACIDS, _COMPILED_BASES


def standardize_mol(smiles: str | None) -> Chem.Mol | None:
    """Parse SMILES and retain the parent organic fragment (desalted)."""
    if not isinstance(smiles, str) or not smiles.strip():
        return None
    mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None:
        return None
    try:
        mol = _LARGEST_FRAG.choose(mol)
        Chem.SanitizeMol(mol)
        return mol
    except Exception:
        return mol


def compute_ion_trapping_features(mol: Chem.Mol) -> dict[str, float]:
    """Estimate physiological (pH 7.4) vs acidified tubular lumen (pH 6.0)
    ionization & Henderson-Hasselbalch neutral fraction shift."""
    _, acids, bases = _get_compiled_smarts()
    formal_q = float(Chem.GetFormalCharge(mol))

    def state_at_ph(ph: float) -> tuple[float, float]:
        q = formal_q
        log_neutral = 0.0
        for _, pat, pka in acids:
            n = len(mol.GetSubstructMatches(pat)) if pat is not None else 0
            if n > 0:
                frac_ionized = 1.0 / (1.0 + 10.0 ** (pka - ph))
                q -= n * frac_ionized
                log_neutral += n * math.log(max(1.0 - frac_ionized, 1e-8))
        for _, pat, pka in bases:
            n = len(mol.GetSubstructMatches(pat)) if pat is not None else 0
            if n > 0:
                frac_ionized = 1.0 / (1.0 + 10.0 ** (ph - pka))
                q += n * frac_ionized
                log_neutral += n * math.log(max(1.0 - frac_ionized, 1e-8))
        return q, math.exp(log_neutral)

    q74, f_neut74 = state_at_ph(7.4)
    q60, f_neut60 = state_at_ph(6.0)
    return {
        "ph74_net_charge": float(q74),
        "ph60_net_charge": float(q60),
        "dq_74_to_60": float(q60 - q74),
        "ph74_neutral_frac": float(f_neut74),
        "ph60_neutral_frac": float(f_neut60),
        "df_neutral_74_to_60": float(f_neut74 - f_neut60),
        "is_anionic_ph74": float(q74 <= -0.5),
        "is_cationic_ph74": float(q74 >= 0.5),
    }


def generate_boltzmann_conformers(
    mol: Chem.Mol,
    num_confs: int = 10,
    seed: int = RANDOM_SEED,
) -> tuple[Chem.Mol | None, np.ndarray, np.ndarray]:
    """Generate K ETKDGv3 conformers, optimize with MMFF94s (UFF fallback),
    and return (mol_h, valid_conf_ids, boltzmann_weights)."""
    if mol is None or mol.GetNumHeavyAtoms() == 0:
        return None, np.array([], dtype=int), np.array([], dtype=np.float64)

    n_heavy = mol.GetNumHeavyAtoms()
    if n_heavy > 100:
        return None, np.array([], dtype=int), np.array([], dtype=np.float64)
    mol_h = Chem.AddHs(Chem.Mol(mol))
    has_macro = any(len(r) >= 12 for r in mol.GetRingInfo().AtomRings())

    # Bound conformer count, DG iterations, and FF steps to prevent tail stalls on giant/strained molecules
    if n_heavy > 90:
        k_target = 1
        ff_iters = 0
    elif n_heavy > 55:
        k_target = min(num_confs, 2)
        ff_iters = 50
    elif n_heavy > 45:
        k_target = min(num_confs, 3)
        ff_iters = 60
    else:
        k_target = num_confs
        ff_iters = 60

    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.numThreads = 1
    params.pruneRmsThresh = 0.5
    params.maxIterations = 60
    params.useSmallRingTorsions = True
    params.useMacrocycleTorsions = has_macro and (n_heavy <= 65)
    params.enforceChirality = True
    if n_heavy > 60:
        params.useRandomCoords = True

    cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=k_target, params=params))
    if not cids:
        params.useRandomCoords = True
        params.maxIterations = 40
        cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=max(1, k_target // 2), params=params))
    if not cids:
        return mol_h, np.array([], dtype=int), np.array([], dtype=np.float64)

    if ff_iters <= 0:
        return mol_h, np.asarray(cids, dtype=int), np.full(len(cids), 1.0 / len(cids))

    energies: list[float] = []
    valid_cids: list[int] = []
    used_mmff = False
    try:
        if n_heavy <= 75 and AllChem.MMFFHasAllMoleculeParams(mol_h):
            res = AllChem.MMFFOptimizeMoleculeConfs(mol_h, maxIters=ff_iters, numThreads=1)
            for cid, (not_conv, e) in zip(cids, res):
                if np.isfinite(e):
                    valid_cids.append(cid)
                    energies.append(float(e))
            used_mmff = len(valid_cids) > 0
    except Exception:
        used_mmff = False

    if not used_mmff:
        try:
            res = AllChem.UFFOptimizeMoleculeConfs(mol_h, maxIters=ff_iters, numThreads=1)
            valid_cids, energies = [], []
            for cid, (_, e) in zip(cids, res):
                if np.isfinite(e):
                    valid_cids.append(cid)
                    energies.append(float(e))
        except Exception:
            valid_cids = list(cids)
            energies = [0.0] * len(cids)

    if not valid_cids:
        valid_cids = list(cids)
        energies = [0.0] * len(cids)

    e_arr = np.asarray(energies, dtype=np.float64)
    de = np.clip(e_arr - np.min(e_arr), 0.0, 50.0)
    raw_w = np.exp(-de / RT_KCAL_MOL)
    w_sum = float(np.sum(raw_w))
    weights = raw_w / w_sum if w_sum > 0 else np.full(len(de), 1.0 / len(de))
    return mol_h, np.asarray(valid_cids, dtype=int), weights


def _polar_folding_and_dipole(
    mol_h: Chem.Mol,
    cids: np.ndarray,
    weights: np.ndarray,
) -> dict[str, float]:
    """Compute 3D Gasteiger charge stats, Boltzmann dipole moment, max span,
    and intramolecular polar H-bond folding ratio."""
    try:
        AllChem.ComputeGasteigerCharges(mol_h)
        charges = np.array(
            [float(a.GetDoubleProp("_GasteigerCharge")) if a.HasProp("_GasteigerCharge") else 0.0
             for a in mol_h.GetAtoms()],
            dtype=np.float64,
        )
        charges = np.nan_to_num(charges, nan=0.0, posinf=0.0, neginf=0.0)
    except Exception:
        charges = np.zeros(mol_h.GetNumAtoms(), dtype=np.float64)

    q_max = float(np.max(charges)) if len(charges) else 0.0
    q_min = float(np.min(charges)) if len(charges) else 0.0
    q_abs = float(np.mean(np.abs(charges))) if len(charges) else 0.0
    q_pos = float(np.sum(charges[charges > 0])) if len(charges) else 0.0
    q_neg = float(np.sum(charges[charges < 0])) if len(charges) else 0.0

    # Identify heavy polar N/O atoms separated by >=4 topological bonds for intra-HB detection
    polar_idx = [a.GetIdx() for a in mol_h.GetAtoms() if a.GetAtomicNum() in (7, 8)]
    polar_pairs: list[tuple[int, int]] = []
    if len(polar_idx) >= 2:
        dmat_topo = Chem.GetDistanceMatrix(mol_h)
        for ii in range(len(polar_idx)):
            for jj in range(ii + 1, len(polar_idx)):
                ai, aj = polar_idx[ii], polar_idx[jj]
                if dmat_topo[ai, aj] >= 4:
                    polar_pairs.append((ai, aj))

    heavy_idx = [a.GetIdx() for a in mol_h.GetAtoms() if a.GetAtomicNum() > 1]
    n_hbd_hba = max(
        rdMolDescriptors.CalcNumHBD(mol_h) + rdMolDescriptors.CalcNumHBA(mol_h),
        1,
    )
    rgyr_list, dip_list, span_list, ihb_list = [], [], [], []
    for cid in cids:
        coords = mol_h.GetConformer(int(cid)).GetPositions()
        com = np.mean(coords, axis=0)
        dip = np.linalg.norm(np.sum(charges[:, None] * (coords - com), axis=0)) * 4.8032  # Debye
        dip_list.append(float(dip))
        if len(heavy_idx) >= 2:
            hcoords = coords[heavy_idx]
            diff = hcoords[:, None, :] - hcoords[None, :, :]
            d_euclid = np.sqrt(np.sum(diff * diff, axis=-1))
            span = float(np.max(d_euclid))
        else:
            span = 0.0
        span_list.append(span)
        ihb = 0
        for ai, aj in polar_pairs:
            if np.linalg.norm(coords[ai] - coords[aj]) <= 3.2:
                ihb += 1
        ihb_list.append(float(ihb))
        rgyr_list.append(float(Descriptors3D.RadiusOfGyration(mol_h, confId=int(cid))))

    dip_arr = np.asarray(dip_list, dtype=np.float64)
    span_arr = np.asarray(span_list, dtype=np.float64)
    ihb_arr = np.asarray(ihb_list, dtype=np.float64)
    rgyr_arr = np.asarray(rgyr_list, dtype=np.float64)

    dip_mean = float(np.sum(weights * dip_arr))
    dip_std = float(np.sqrt(np.sum(weights * (dip_arr - dip_mean) ** 2)))
    span_mean = float(np.sum(weights * span_arr))
    ihb_mean = float(np.sum(weights * ihb_arr))
    rgyr_mean = float(np.sum(weights * rgyr_arr))

    return {
        "q_gast_max": q_max,
        "q_gast_min": q_min,
        "q_gast_span": q_max - q_min,
        "q_gast_abs_mean": q_abs,
        "q_gast_pos_sum": q_pos,
        "q_gast_neg_sum": q_neg,
        "dipole_3d_mean": dip_mean,
        "dipole_3d_std": dip_std,
        "span_3d_max_mean": span_mean,
        "aspect_ratio_3d": float(span_mean / (2.0 * rgyr_mean + 1e-6)),
        "intra_hb_pairs_mean": ihb_mean,
        "polar_folding_ratio": float(ihb_mean / n_hbd_hba),
    }


def extract_3d_physical_features(
    smiles: str | None,
    num_confs: int = 10,
    seed: int = RANDOM_SEED,
    return_confs: bool = False,
) -> tuple[dict[str, float], dict | None]:
    """Compute Boltzmann-weighted 3D physical geometry, USRCAT, electrostatics,
    and dual-pH tubular ion-trapping features for one SMILES."""
    feat_names = get_3d_feature_names()
    mol = standardize_mol(smiles)
    if mol is None:
        return {k: 0.0 for k in feat_names}, None

    ion_feats = compute_ion_trapping_features(mol)
    mol_h, cids, weights = generate_boltzmann_conformers(mol, num_confs=num_confs, seed=seed)
    if mol_h is None or len(cids) == 0:
        out = {k: 0.0 for k in feat_names}
        out.update(ion_feats)
        return out, None

    mw = max(float(Descriptors.MolWt(mol)), 1.0)
    shape_mat = np.zeros((len(cids), len(SHAPE_3D_NAMES)), dtype=np.float64)
    usrcat_mat = np.zeros((len(cids), 60), dtype=np.float64)

    for idx, cid in enumerate(cids):
        cid_i = int(cid)
        try:
            shape_mat[idx, 0] = Descriptors3D.PBF(mol_h, confId=cid_i)
            shape_mat[idx, 1] = Descriptors3D.NPR1(mol_h, confId=cid_i)
            shape_mat[idx, 2] = Descriptors3D.NPR2(mol_h, confId=cid_i)
            shape_mat[idx, 3] = math.log1p(max(Descriptors3D.PMI1(mol_h, confId=cid_i) / mw, 0.0))
            shape_mat[idx, 4] = math.log1p(max(Descriptors3D.PMI2(mol_h, confId=cid_i) / mw, 0.0))
            shape_mat[idx, 5] = math.log1p(max(Descriptors3D.PMI3(mol_h, confId=cid_i) / mw, 0.0))
            shape_mat[idx, 6] = Descriptors3D.Asphericity(mol_h, confId=cid_i)
            shape_mat[idx, 7] = Descriptors3D.Eccentricity(mol_h, confId=cid_i)
            shape_mat[idx, 8] = Descriptors3D.InertialShapeFactor(mol_h, confId=cid_i)
            shape_mat[idx, 9] = Descriptors3D.SpherocityIndex(mol_h, confId=cid_i)
            shape_mat[idx, 10] = Descriptors3D.RadiusOfGyration(mol_h, confId=cid_i)
        except Exception:
            pass
        try:
            u = rdMolDescriptors.GetUSRCAT(mol_h, confId=cid_i)
            if len(u) == 60:
                usrcat_mat[idx] = np.nan_to_num(np.asarray(u, dtype=np.float64), nan=0.0)
        except Exception:
            pass

    shape_mat = np.nan_to_num(shape_mat, nan=0.0, posinf=0.0, neginf=0.0)
    shape_mean = np.sum(weights[:, None] * shape_mat, axis=0)
    shape_std = np.sqrt(np.sum(weights[:, None] * (shape_mat - shape_mean[None, :]) ** 2, axis=0))
    usrcat_mean = np.sum(weights[:, None] * usrcat_mat, axis=0)

    out: dict[str, float] = {}
    for i, name in enumerate(SHAPE_3D_NAMES):
        out[f"d3d_{name}_mean"] = float(shape_mean[i])
        out[f"d3d_{name}_std"] = float(shape_std[i])
    for i in range(60):
        out[f"usrcat_{i}"] = float(usrcat_mean[i])

    out.update(_polar_folding_and_dipole(mol_h, cids, weights))
    out.update(ion_feats)

    conf_entropy = float(-np.sum(weights * np.log(np.clip(weights, 1e-12, 1.0))))
    out["n_confs_valid"] = float(len(cids))
    out["conf_entropy"] = conf_entropy
    out["conf_embed_ok"] = 1.0

    conf_payload = None
    if return_confs:
        atoms = [a.GetSymbol() for a in mol_h.GetAtoms()]
        coords_list = [mol_h.GetConformer(int(cid)).GetPositions().astype(np.float32) for cid in cids]
        conf_payload = {"atoms": atoms, "coords_list": coords_list, "weights": weights.astype(np.float32)}
    return out, conf_payload


def get_3d_feature_names() -> list[str]:
    names = []
    for s in SHAPE_3D_NAMES:
        names.extend([f"d3d_{s}_mean", f"d3d_{s}_std"])
    names.extend([f"usrcat_{i}" for i in range(60)])
    names.extend([
        "q_gast_max", "q_gast_min", "q_gast_span", "q_gast_abs_mean",
        "q_gast_pos_sum", "q_gast_neg_sum", "dipole_3d_mean", "dipole_3d_std",
        "span_3d_max_mean", "aspect_ratio_3d", "intra_hb_pairs_mean", "polar_folding_ratio",
        "ph74_net_charge", "ph60_net_charge", "dq_74_to_60",
        "ph74_neutral_frac", "ph60_neutral_frac", "df_neutral_74_to_60",
        "is_anionic_ph74", "is_cationic_ph74",
        "n_confs_valid", "conf_entropy", "conf_embed_ok",
    ])
    return names


def get_compact_3d_feature_names() -> list[str]:
    """34 high-SNR interpretable 3D physical features (excludes raw USRCAT & conformer stds)."""
    return [
        c for c in get_3d_feature_names()
        if not c.startswith("usrcat_") and not c.endswith("_std")
    ]


def extract_2d_and_alerts(smiles: str | None, compute_fp: bool = True) -> tuple[dict[str, float], np.ndarray, np.ndarray]:
    """Extract 2D descriptors, nephrotoxicity SMARTS alerts, MACCS (167), and ECFP4 (2048)."""
    pains = _get_pains()
    alerts, _, _ = _get_compiled_smarts()
    fpgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048) if compute_fp else None

    mol = standardize_mol(smiles)
    desc = {k: 0.0 for k in STRUCT_2D_DESCRIPTORS}
    alert_feats = {k: 0.0 for k in NEPHRO_SMARTS}
    alert_feats["nephro_alert_total"] = 0.0
    maccs = np.zeros(167, dtype=np.uint8)
    ecfp = np.zeros(2048, dtype=np.uint8)

    if mol is None:
        desc.update(alert_feats)
        return desc, maccs, ecfp

    mw = float(Descriptors.MolWt(mol))
    logp = float(Crippen.MolLogP(mol))
    hbd = float(rdMolDescriptors.CalcNumHBD(mol))
    hba = float(rdMolDescriptors.CalcNumHBA(mol))
    desc.update({
        "mw": mw,
        "logp": logp,
        "tpsa": float(rdMolDescriptors.CalcTPSA(mol)),
        "hbd": hbd,
        "hba": hba,
        "rotb": float(rdMolDescriptors.CalcNumRotatableBonds(mol)),
        "qed": float(QED.qed(mol)),
        "lipinski_violations": float(int(mw > 500) + int(logp > 5) + int(hbd > 5) + int(hba > 10)),
        "fraction_csp3": float(rdMolDescriptors.CalcFractionCSP3(mol)),
        "ring_count": float(rdMolDescriptors.CalcNumRings(mol)),
        "num_aromatic_rings": float(rdMolDescriptors.CalcNumAromaticRings(mol)),
        "heavy_atom_count": float(mol.GetNumHeavyAtoms()),
        "formal_charge": float(Chem.GetFormalCharge(mol)),
        "mol_mr": float(Descriptors.MolMR(mol)),
        "pains_count": float(len(pains.GetMatches(mol))),
    })
    total_alerts = 0
    for name, pat in alerts.items():
        cnt = len(mol.GetSubstructMatches(pat)) if pat is not None else 0
        alert_feats[name] = float(cnt > 0)
        total_alerts += int(cnt > 0)
    alert_feats["nephro_alert_total"] = float(total_alerts)
    desc.update(alert_feats)

    maccs = np.frombuffer(MACCSkeys.GenMACCSKeys(mol).ToBitString().encode(), dtype=np.uint8) - ord("0")
    if compute_fp and fpgen is not None:
        ecfp = np.frombuffer(fpgen.GetFingerprint(mol).ToBitString().encode(), dtype=np.uint8) - ord("0")
    return desc, maccs, ecfp


def _worker_3d(args: tuple[str, str | None, int, bool]):
    key, smi, num_confs, return_confs = args
    feats, conf = extract_3d_physical_features(smi, num_confs=num_confs, return_confs=return_confs)
    return key, feats, conf


def compute_batch_3d_features(
    keys: Sequence[str],
    smiles_list: Sequence[str | None],
    num_confs: int = 10,
    n_jobs: int = 1,
    enable_unimol: bool = False,
    unimol_batch_size: int = 32,
) -> pd.DataFrame:
    """Batch-compute 3D physical features (and optional frozen Uni-Mol embeddings)
    indexed in the exact order of `keys`."""
    tasks = [(str(k), s, num_confs, enable_unimol) for k, s in zip(keys, smiles_list)]
    if n_jobs > 1 and len(tasks) > 16:
        ctx = mp.get_context("spawn")
        with ctx.Pool(processes=min(n_jobs, os.cpu_count() or 4)) as pool:
            results = pool.map(_worker_3d, tasks, chunksize=4)
    else:
        results = [_worker_3d(t) for t in tasks]

    feat_rows = [r[1] for r in results]
    df = pd.DataFrame(feat_rows)
    df.insert(0, "mol_key", [r[0] for r in results])

    if enable_unimol:
        uni_df = extract_unimol_ensemble_embeddings(
            [r[0] for r in results],
            [r[2] for r in results],
            batch_size=unimol_batch_size,
        )
        df = pd.concat([df, uni_df.drop(columns=["mol_key"])], axis=1)
    return df


def extract_unimol_ensemble_embeddings(
    keys: Sequence[str],
    conf_payloads: Sequence[dict | None],
    batch_size: int = 32,
) -> pd.DataFrame:
    """Run frozen Uni-Mol SE(3) encoder over pre-generated Boltzmann conformers."""
    from unimol_tools import UniMolRepr

    clf = UniMolRepr(data_type="molecule", remove_hs=False, use_cuda=False, batch_size=batch_size)
    flat_atoms, flat_coords, owner_idx, owner_weights = [], [], [], []
    for i, payload in enumerate(conf_payloads):
        if payload is None or not payload["coords_list"]:
            continue
        for c, w in zip(payload["coords_list"], payload["weights"]):
            flat_atoms.append(payload["atoms"])
            flat_coords.append(c)
            owner_idx.append(i)
            owner_weights.append(float(w))

    n = len(keys)
    emb_dim = 512
    pooled = np.zeros((n, emb_dim), dtype=np.float32)
    disp = np.zeros(n, dtype=np.float32)
    ok = np.zeros(n, dtype=np.float32)

    if flat_atoms:
        all_vecs = []
        chunk_sz = max(batch_size * 8, 512)
        for start in range(0, len(flat_atoms), chunk_sz):
            end = min(start + chunk_sz, len(flat_atoms))
            res = clf.get_repr(
                {"atoms": flat_atoms[start:end], "coordinates": flat_coords[start:end]},
                return_atomic_reprs=False,
            )
            raw_cls = res["cls_repr"] if isinstance(res, dict) else res
            cls_vecs = np.asarray(raw_cls, dtype=np.float32)
            all_vecs.append(cls_vecs)
        vec_mat = np.vstack(all_vecs)
        emb_dim = vec_mat.shape[1]
        if pooled.shape[1] != emb_dim:
            pooled = np.zeros((n, emb_dim), dtype=np.float32)

        by_mol: dict[int, list[tuple[np.ndarray, float]]] = {}
        for row_i, (m_i, w) in enumerate(zip(owner_idx, owner_weights)):
            by_mol.setdefault(m_i, []).append((vec_mat[row_i], w))

        for m_i, items in by_mol.items():
            ws = np.array([x[1] for x in items], dtype=np.float64)
            ws = ws / max(ws.sum(), 1e-12)
            vs = np.vstack([x[0] for x in items]).astype(np.float64)
            mean_v = np.sum(ws[:, None] * vs, axis=0)
            var_v = float(np.sqrt(np.sum(ws[:, None] * (vs - mean_v[None, :]) ** 2)))
            pooled[m_i] = mean_v.astype(np.float32)
            disp[m_i] = var_v
            ok[m_i] = 1.0

    cols = {f"unimol_{j}": pooled[:, j] for j in range(emb_dim)}
    cols["unimol_conf_disp"] = disp
    cols["unimol_ok"] = ok
    out = pd.DataFrame(cols)
    out.insert(0, "mol_key", [str(k) for k in keys])
    return out


def compute_2d_frame(keys: Sequence[str], smiles_list: Sequence[str | None]) -> pd.DataFrame:
    """Build 2D descriptors + SMARTS alerts + MACCS + ECFP4 DataFrame aligned to keys."""
    desc_rows = []
    n = len(keys)
    maccs = np.zeros((n, 167), dtype=np.uint8)
    ecfp = np.zeros((n, 2048), dtype=np.uint8)
    for i, smi in enumerate(smiles_list):
        d, m_bits, e_bits = extract_2d_and_alerts(smi)
        desc_rows.append(d)
        maccs[i] = m_bits
        ecfp[i] = e_bits
    df = pd.concat([
        pd.DataFrame({"mol_key": [str(k) for k in keys]}),
        pd.DataFrame(desc_rows).reset_index(drop=True),
        pd.DataFrame(maccs, columns=[f"maccs_{j}" for j in range(167)]),
        pd.DataFrame(ecfp, columns=[f"fp_{j}" for j in range(2048)]),
    ], axis=1)
    return df


def compute_cached_3d_by_smiles(
    smiles_list: Sequence[str | None],
    cache_path,
    num_confs: int = 6,
    n_jobs: int = 16,
) -> pd.DataFrame:
    """Compute 3D physical features deduplicated by canonical SMILES with persistent Parquet cache."""
    from pathlib import Path

    cache_p = Path(cache_path)
    norm_smis = []
    for s in smiles_list:
        if isinstance(s, str) and s.strip() and s.strip().lower() != "restricted":
            norm_smis.append(s.strip())
        else:
            norm_smis.append("")

    unique_smis = sorted({s for s in norm_smis if s})
    cached_df = pd.DataFrame()
    cached_set: set[str] = set()
    if cache_p.exists():
        cached_df = pd.read_parquet(cache_p)
        if "smiles_key" in cached_df.columns:
            cached_df = cached_df.drop_duplicates("smiles_key")
            cached_set = set(cached_df["smiles_key"].astype(str))

    missing = [s for s in unique_smis if s not in cached_set]
    if missing:
        print(f"[3d-cache] computing {len(missing)} new unique SMILES "
              f"(cache hit={len(unique_smis) - len(missing)}, n_jobs={n_jobs}, num_confs={num_confs})...",
              flush=True)
        cache_p.parent.mkdir(parents=True, exist_ok=True)
        chunk_sz = 1000
        for start in range(0, len(missing), chunk_sz):
            sub = missing[start:start + chunk_sz]
            new_df = compute_batch_3d_features(
                sub, sub, num_confs=num_confs, n_jobs=n_jobs, enable_unimol=False
            ).rename(columns={"mol_key": "smiles_key"})
            if not cached_df.empty:
                cached_df = pd.concat([cached_df, new_df], ignore_index=True).drop_duplicates("smiles_key")
            else:
                cached_df = new_df
            cached_df.to_parquet(cache_p, index=False)
            print(f"  [3d-cache] saved {min(start + chunk_sz, len(missing))}/{len(missing)}", flush=True)

    feat_cols = get_3d_feature_names()
    if cached_df.empty:
        return pd.DataFrame(0.0, index=range(len(norm_smis)), columns=feat_cols, dtype=np.float32)

    lookup = cached_df.set_index("smiles_key")[feat_cols]
    out = lookup.reindex(norm_smis).fillna(0.0).reset_index(drop=True)
    return out.astype(np.float32)


from sklearn.base import BaseEstimator, ClassifierMixin
from sklearn.ensemble import ExtraTreesClassifier
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler


def make_et_estimator():
    return ExtraTreesClassifier(
        n_estimators=400, max_depth=8, min_samples_leaf=3,
        class_weight="balanced", random_state=0, n_jobs=4,
    )


def make_enet_estimator():
    return Pipeline([
        ("scale", StandardScaler()),
        ("select", SelectKBest(f_classif, k=200)),
        ("clf", LogisticRegression(
            penalty="elasticnet", solver="saga", l1_ratio=0.5, C=0.1,
            class_weight="balanced", max_iter=5000, random_state=0,
        )),
    ])


class WeightedBlendClassifier(ClassifierMixin, BaseEstimator):
    """Sklearn-compatible soft blend of two classifiers with combined feature importances."""

    _estimator_type = "classifier"

    def __init__(self, est_a_factory=make_et_estimator, est_b_factory=make_enet_estimator, w_a: float = 0.6):
        self.est_a_factory = est_a_factory
        self.est_b_factory = est_b_factory
        self.w_a = w_a

    def fit(self, X, y, sample_weight=None):
        w_a = float(self.w_a)
        self.est_a = _fit_any(self.est_a_factory(), X, y, sample_weight)
        self.est_b = _fit_any(self.est_b_factory(), X, y, sample_weight)
        self.classes_ = np.unique(y)
        imp_a = _extract_importance(self.est_a, X.shape[1])
        imp_b = _extract_importance(self.est_b, X.shape[1])
        self.feature_importances_ = w_a * imp_a + (1.0 - w_a) * imp_b
        return self

    def predict_proba(self, X):
        w_a = float(self.w_a)
        pa = self.est_a.predict_proba(X)
        pb = self.est_b.predict_proba(X)
        return w_a * pa + (1.0 - w_a) * pb

    def predict(self, X):
        return (self.predict_proba(X)[:, 1] >= 0.5).astype(int)


def _fit_any(m, X, y, w=None):
    if w is None:
        m.fit(X, y)
        return m
    try:
        m.fit(X, y, sample_weight=w)
    except (TypeError, ValueError) as exc:
        if "sample_weight" not in str(exc):
            raise
        if hasattr(m, "steps"):
            last = m.steps[-1][0]
            m.fit(X, y, **{f"{last}__sample_weight": w})
        else:
            m.fit(X, y)
    return m


def _extract_importance(est, n_features: int) -> np.ndarray:
    if hasattr(est, "feature_importances_"):
        v = np.asarray(est.feature_importances_, dtype=np.float64)
        return v / max(v.sum(), 1e-12)
    if hasattr(est, "named_steps") and "clf" in est.named_steps:
        clf = est.named_steps["clf"]
        if hasattr(clf, "coef_"):
            full = np.zeros(n_features, dtype=np.float64)
            coef = np.abs(clf.coef_[0])
            if "select" in est.named_steps and hasattr(est.named_steps["select"], "get_support"):
                sel = est.named_steps["select"].get_support()
                full[sel] = coef
            else:
                full = coef
            return full / max(full.sum(), 1e-12)
    return np.full(n_features, 1.0 / max(n_features, 1), dtype=np.float64)


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()
