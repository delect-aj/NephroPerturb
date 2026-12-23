#!/public/home/dongb/miniforge3/envs/nephro_cadd/bin/python
"""Deterministic data export for RenalKB Drug Activity & Medicinal Chemistry Evaluation.

Generates clean, publication-ready CSVs and RDKit 2D structure PNGs under
`/public/home/dongb/agent/renalkb/results/drug_activity/data/` for:
  - Fig_DrugActivity_Main1 (Panels A-E): Mechanism directionality, 27-char stereochemistry,
    LoF/GoF bidirectional alignment, Route A/B 3D structure gating, active-vs-decoy LE,
    RTPS-3D orthogonality & gnomAD LOEUF safety ceiling.
  - Fig_DrugActivity_Main2 (Panels A-E): RTPS-bridged 7-stage closed-loop screening across
    4 flagship renal targets (TGFBR1, NR3C2, PPARA, JAK2), Safety-First Lexicographic tiers,
    41-endpoint ADMET-AI + physchem comparison, pocket residue contact fingerprints, and
    novel Murcko scaffold Me-better leads.
  - Fig_DrugActivity_Supp_S1 (Panels A-D): Chemical space vs ChEMBL clinical drugs,
    coarse-vs-refined Vina convergence & steric clash audit, AlphaFold pLDDT/PAE + metal
    gate, and paired stereoisomer divergence ECDFs.
  - Fig_DrugActivity_Supp_S2 (Panels A-D): 41-endpoint ADMET-AI percentile atlas,
    RTPS/CG-MetaFormer showcase leads systemic ADMET audit, cross-cohort RTPS-LE
    orthogonality matrix, and multi-target screening summary.
"""
from __future__ import annotations

import json
import os
import sys
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import Crippen, Descriptors, rdFingerprintGenerator
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy.stats import mannwhitneyu, pearsonr, spearmanr
from sklearn.metrics import roc_auc_score, roc_curve

warnings.filterwarnings("ignore")

ROOT = Path("/public/home/dongb/agent/renalkb")
OUT_DIR = ROOT / "results" / "drug_activity"
DATA_DIR = OUT_DIR / "data"
STRUCT_DIR = DATA_DIR / "structures"
CACHE_DIR = OUT_DIR / "cache"
RUNS_DIR = OUT_DIR / "runs"
for d in (DATA_DIR, STRUCT_DIR, CACHE_DIR, RUNS_DIR):
    d.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(ROOT / "backend"))
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts" / "etl"))

from app.core.store import get_store  # noqa: E402
from app.engine.admet import compute_physchem_and_alerts, score_admet_batch  # noqa: E402
from app.engine.compare import compare_screening_candidates  # noqa: E402
from app.engine.lookup import (  # noqa: E402
    get_target_mechanism_edges,
    get_target_therapeutic_direction,
    summarize_compound_target_direction,
)
from app.engine.screening import ingest_and_standardize_library  # noqa: E402
from app.engine.structure import (  # noqa: E402
    analyze_pose_contacts_and_clashes,
    dock_library_to_pocket,
    fetch_alphafold_structure,
    fetch_rcsb_pdb,
    inspect_and_prepare_receptor,
    validate_route_a_redocking,
)
from app.engine.tdiki import score_external_compounds  # noqa: E402

import app.engine.structure as _st_mod
from Bio.PDB import PDBParser as _PDBParser
_orig_analyze_contacts = _st_mod.analyze_pose_contacts_and_clashes

def _safe_analyze_contacts(clean_pdb, pose_mol, known_site_residues=None):
    try:
        return _orig_analyze_contacts(clean_pdb, pose_mol, known_site_residues)
    except Exception:
        # Self-contained heavy-atom contact & clash audit when obabel pdbqt->sdf leaves unsanitized N+ valence
        conf = pose_mol.GetConformer()
        pts = conf.GetPositions()
        heavy = [(i, a.GetSymbol().upper(), pts[i]) for i, a in enumerate(pose_mol.GetAtoms()) if a.GetAtomicNum() != 1]
        if not heavy:
            return {"min_heavy_atom_dist": None, "has_steric_clash": False, "predicted_contacts": [], "known_site_overlap_residues": [], "evidence_status": "computational_contact_hypothesis"}
        lig_coords = np.asarray([h[2] for h in heavy], dtype=np.float32)
        struct = _PDBParser(QUIET=True).get_structure("rec", str(clean_pdb))
        rec_coords, rec_meta = [], []
        for res in struct[0].get_residues():
            rname = res.get_resname().strip().upper()
            rseq = int(res.id[1])
            ch = res.get_parent().id
            for a in res.get_atoms():
                el = (a.element or a.get_name()[0]).strip().upper()
                if el == "H":
                    continue
                rec_coords.append(a.get_coord())
                rec_meta.append((ch, rname, rseq, a.get_name().strip(), el))
        rec_arr = np.asarray(rec_coords, dtype=np.float32)
        dists = np.linalg.norm(lig_coords[:, None, :] - rec_arr[None, :, :], axis=-1)
        min_dist = float(np.min(dists))
        has_clash = min_dist < 2.0
        contacts = {}
        for i, (_, l_el, _) in enumerate(heavy):
            for j in np.where(dists[i] <= 4.2)[0]:
                d = float(dists[i, j])
                ch, rname, rseq, _, r_el = rec_meta[int(j)]
                rkey = f"{ch}:{rname}{rseq}"
                ent = contacts.setdefault(rkey, {"residue": rkey, "resseq": rseq, "min_dist": d, "interaction_types": set()})
                if d < ent["min_dist"]:
                    ent["min_dist"] = d
                if l_el in {"N", "O", "F", "S"} and r_el in {"N", "O", "S"} and d <= 3.5:
                    ent["interaction_types"].add("hbond_or_polar")
                elif l_el == "C" and r_el == "C" and d <= 4.0:
                    ent["interaction_types"].add("hydrophobic")
                else:
                    ent["interaction_types"].add("vdw_contact")
        clist = sorted([{"residue": v["residue"], "resseq": v["resseq"], "min_dist": round(float(v["min_dist"]), 2), "interaction_types": sorted(v["interaction_types"])} for v in contacts.values()], key=lambda x: x["min_dist"])[:15]
        return {"min_heavy_atom_dist": round(min_dist, 3), "has_steric_clash": has_clash, "predicted_contacts": clist, "known_site_overlap_residues": [], "evidence_status": "computational_contact_hypothesis"}

_st_mod.analyze_pose_contacts_and_clashes = _safe_analyze_contacts
_orig_run_vina = _st_mod.run_vina_docking_single

def _safe_run_vina(*args, **kwargs):
    try:
        return _orig_run_vina(*args, **kwargs)
    except Exception as exc:
        return {"ok": False, "affinity_kcal_mol": None, "error": f"vina_exception:{exc}"}

_st_mod.run_vina_docking_single = _safe_run_vina

SEED = 20261119
WORKERS = 24


def sanitize_mol_smiles(smi: str | None) -> Chem.Mol | None:
    if not isinstance(smi, str) or not smi.strip():
        return None
    mol = Chem.MolFromSmiles(smi.strip())
    return mol


def morgan_fp(mol: Chem.Mol):
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    return gen.GetFingerprint(mol)


def render_2d_mol_png(
    smiles: str,
    out_png: Path,
    highlight_murcko: bool = True,
    width: int = 560,
    height: int = 380,
) -> bool:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return False
    Chem.rdDepictor.Compute2DCoords(mol)
    hl_atoms: list[int] = []
    hl_bonds: list[int] = []
    atom_cols: dict[int, tuple[float, float, float]] = {}
    bond_cols: dict[int, tuple[float, float, float]] = {}
    if highlight_murcko:
        try:
            scaf = MurckoScaffold.GetScaffoldForMol(mol)
            if scaf is not None and scaf.GetNumAtoms() >= 3:
                match = mol.GetSubstructMatch(scaf)
                if match:
                    hl_atoms = list(match)
                    mset = set(hl_atoms)
                    for a in hl_atoms:
                        atom_cols[a] = (0.05, 0.58, 0.53)  # teal highlight
                    for b in mol.GetBonds():
                        if b.GetBeginAtomIdx() in mset and b.GetEndAtomIdx() in mset:
                            hl_bonds.append(b.GetIdx())
                            bond_cols[b.GetIdx()] = (0.05, 0.58, 0.53)
        except Exception:
            pass

    drawer = rdMolDraw2D.MolDraw2DCairo(width, height)
    opts = drawer.drawOptions()
    opts.clearBackground = True
    opts.bondLineWidth = 2.2
    opts.padding = 0.08
    drawer.DrawMolecule(
        mol,
        highlightAtoms=hl_atoms,
        highlightAtomColors=atom_cols,
        highlightBonds=hl_bonds,
        highlightBondColors=bond_cols,
    )
    drawer.FinishDrawing()
    out_png.write_bytes(drawer.GetDrawingText())
    return True


def is_topical_series(df: pd.DataFrame) -> np.ndarray:
    da = df["disease_area"].fillna("").astype(str).str.lower()
    ind = df["indication"].fillna("").astype(str).str.lower()
    nm = df["pert_iname"].fillna("").astype(str).str.lower()
    return (
        da.str.contains("dermatol|dental|ophthalm", regex=True).to_numpy()
        | ind.str.contains("disinfectant|antiseptic|topical|scabi|bacteriostat", regex=True).to_numpy()
        | nm.str.contains("chlorophene|triclosan|chlorhexidine|benzethonium|cetylpyridinium", regex=True).to_numpy()
    )


# =============================================================================
# 1. MAIN1 PANEL A & SUPP S1-D: Edges Taxonomy & 27-char Stereochemistry Audit
# =============================================================================
def export_panel_m1_a(store) -> tuple[pd.DataFrame, pd.DataFrame]:
    print("[M1-A] Computing target mechanism edges taxonomy & 27-char stereoisomer divergence...")
    comp = store.compounds.reset_index(drop=True)
    edges = pd.read_parquet(ROOT / "store" / "annotations" / "target_mechanism_edges.parquet")
    rtps_all = pd.read_parquet(CACHE_DIR / "rtps_cohort_scores.parquet")
    df_dkd = rtps_all[rtps_all["cohort"] == "DKD_tub"]
    rtps_map = dict(zip(df_dkd["pert_id"], df_dkd["rtps"].astype(float)))

    comp_iks = set(comp["inchikey"].dropna().str.upper())
    comp_ik14s = set(comp["inchikey14"].dropna().str.upper())
    e_ik = edges["inchikey"].fillna("").str.upper()
    e_ik14 = edges["inchikey14"].fillna("").str.upper()
    edges["match_type"] = np.where(
        e_ik.isin(comp_iks),
        "Exact 27-char InChIKey",
        np.where(e_ik14.isin(comp_ik14s), "InChIKey-14 mismatch (blocked)", "External / non-LINCS"),
    )

    tax_df = (
        edges.groupby(["direction_class", "match_type"], as_index=False)
        .agg(n_edges=("chembl_id", "count"), n_targets=("hgnc_symbol", "nunique"))
    )
    tax_df.to_csv(DATA_DIR / "main1_panel_a_edges_taxonomy.csv", index=False)

    # Stereoisomer pair divergence on LINCS compounds with renal signatures
    pan = np.asarray(store.matrix("pan"), dtype=np.float32)
    pan_norm = pan / (np.linalg.norm(pan, axis=1, keepdims=True) + 1e-9)

    renal_sigs_map = store.cp_index.set_index("pert_id")["n_renal_sigs"].to_dict()
    comp["n_renal_sigs"] = comp["pert_id"].map(renal_sigs_map).fillna(0).astype(int)
    sub_c = comp[(comp["n_renal_sigs"] > 0) & comp["inchikey"].notna() & comp["inchikey14"].notna()].copy()
    sub_c["ik_u"] = sub_c["inchikey"].str.upper()
    sub_c["ik14_u"] = sub_c["inchikey14"].str.upper()
    # One representative per unique 27-char InChIKey (highest n_sigs)
    sub_c = sub_c.sort_values("n_sigs", ascending=False).drop_duplicates("ik_u")

    pair_rows = []
    for ik14, grp in sub_c.groupby("ik14_u"):
        if len(grp) < 2:
            continue
        recs = grp.to_dict("records")
        for i in range(len(recs)):
            for j in range(i + 1, len(recs)):
                a, b = recs[i], recs[j]
                if a["ik_u"] == b["ik_u"]:
                    continue
                va = pan_norm[int(a["matrix_row_idx"])]
                vb = pan_norm[int(b["matrix_row_idx"])]
                cos_ab = float(np.dot(va, vb))
                cos_dist = float(1.0 - cos_ab)
                td_a = float(a.get("tdiki_prob") or 0.5)
                td_b = float(b.get("tdiki_prob") or 0.5)
                ra = float(rtps_map.get(a["pert_id"], 0.0))
                rb = float(rtps_map.get(b["pert_id"], 0.0))
                na = str(a.get("pert_iname") or a["pert_id"])
                nb = str(b.get("pert_iname") or b["pert_id"])
                is_named = (not na.startswith(("BRD-", "SA-"))) and (not nb.startswith(("BRD-", "SA-"))) and (na.lower() != nb.lower())
                pair_rows.append({
                    "inchikey14": ik14,
                    "pert_id_a": a["pert_id"],
                    "pert_id_b": b["pert_id"],
                    "name_a": na,
                    "name_b": nb,
                    "pair_label": f"{na} vs {nb}",
                    "is_named_clinical_pair": bool(is_named),
                    "pan_cosine": round(cos_ab, 4),
                    "tx_cosine_dist": round(cos_dist, 4),
                    "abs_delta_tdiki": round(abs(td_a - td_b), 4),
                    "abs_delta_rtps": round(abs(ra - rb), 3),
                })

    pair_df = pd.DataFrame(pair_rows)
    pair_df.to_csv(DATA_DIR / "main1_panel_a_stereo_divergence.csv", index=False)
    print(f"   -> tax_rows={len(tax_df)}, stereo_pairs={len(pair_df)} (named clinical={pair_df['is_named_clinical_pair'].sum()})")
    return tax_df, pair_df


# =============================================================================
# 2. MAIN1 PANEL B: Bidirectional LoF vs GoF Alignment Across 439 Human Targets
# =============================================================================
def export_panel_m1_b(store) -> tuple[pd.DataFrame, pd.DataFrame]:
    print("[M1-B] Computing bidirectional LoF vs GoF cosine alignment across human targets...")
    comp = store.compounds.reset_index(drop=True)
    comp["ik_u"] = comp["inchikey"].fillna("").str.upper()
    ik_to_row = comp.dropna(subset=["ik_u"]).drop_duplicates("ik_u").set_index("ik_u").to_dict("index")

    edges = pd.read_parquet(ROOT / "store" / "annotations" / "target_mechanism_edges.parquet")
    edges = edges[edges["direction_class"].isin(["inhibitor", "activator"])].copy()
    edges["ik_u"] = edges["inchikey"].fillna("").str.upper()
    edges["sym_u"] = edges["hgnc_symbol"].fillna("").str.upper()
    edges = edges[edges["ik_u"].isin(ik_to_row)].drop_duplicates(["sym_u", "ik_u", "direction_class"])

    gidx = store.genetic_index_map()
    gidx["sym_u"] = gidx["pert_iname"].fillna("").str.upper()
    lof_sub = gidx[gidx["pert_type"].isin(["trt_xpr", "trt_sh", "trt_sh.cgs", "trt_sh.css"])]
    gof_sub = gidx[gidx["pert_type"].isin(["trt_oe", "trt_lig"])]
    lof_map = lof_sub.groupby("sym_u")["matrix_row_idx"].apply(lambda s: s.astype(int).tolist()[:5]).to_dict()
    gof_map = gof_sub.groupby("sym_u")["matrix_row_idx"].apply(lambda s: s.astype(int).tolist()[:5]).to_dict()

    both_targets = set(lof_map.keys()) & set(gof_map.keys()) & set(edges["sym_u"].unique())
    gen_mat = np.load(store.store / "matrices" / "genetic_consensus.npy", mmap_mode="r")
    pan_mat = np.asarray(store.matrix("pan"), dtype=np.float32)

    def _cos(a: np.ndarray, b: np.ndarray) -> float:
        return float(np.dot(a, b) / ((np.linalg.norm(a) * np.linalg.norm(b)) + 1e-9))

    # Precompute target LoF & GoF centroids
    t_vecs: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for sym in sorted(both_targets):
        lv = np.mean([np.asarray(gen_mat[r], dtype=np.float32) for r in lof_map[sym]], axis=0)
        gv = np.mean([np.asarray(gen_mat[r], dtype=np.float32) for r in gof_map[sym]], axis=0)
        t_vecs[sym] = (lv, gv)

    rows = []
    for rec in edges[edges["sym_u"].isin(both_targets)].itertuples(index=False):
        cinfo = ik_to_row[rec.ik_u]
        cvec = pan_mat[int(cinfo["matrix_row_idx"])]
        lv, gv = t_vecs[rec.sym_u]
        clof = _cos(cvec, lv)
        cgof = _cos(cvec, gv)
        rows.append({
            "hgnc_symbol": rec.hgnc_symbol,
            "pert_id": cinfo["pert_id"],
            "compound_name": cinfo.get("pert_iname") or rec.compound_name,
            "direction_class": rec.direction_class,
            "cos_lof": round(clof, 5),
            "cos_gof": round(cgof, 5),
            "delta_cos_lof_minus_gof": round(clof - cgof, 5),
            "n_sigs": int(cinfo.get("n_sigs") or 0),
        })

    df_b = pd.DataFrame(rows)
    inh_v = df_b.loc[df_b["direction_class"] == "inhibitor", "delta_cos_lof_minus_gof"].to_numpy()
    act_v = df_b.loc[df_b["direction_class"] == "activator", "delta_cos_lof_minus_gof"].to_numpy()
    _, mw_p = mannwhitneyu(inh_v, act_v, alternative="greater")
    y_bin = (df_b["direction_class"] == "inhibitor").astype(int).to_numpy()
    auroc_dir = float(roc_auc_score(y_bin, df_b["delta_cos_lof_minus_gof"].to_numpy()))

    stats_df = pd.DataFrame([{
        "n_targets_bidirectional": int(df_b["hgnc_symbol"].nunique()),
        "n_inhibitor_pairs": int(len(inh_v)),
        "n_activator_pairs": int(len(act_v)),
        "median_delta_inh": round(float(np.median(inh_v)), 5),
        "median_delta_act": round(float(np.median(act_v)), 5),
        "mean_delta_inh": round(float(np.mean(inh_v)), 5),
        "mean_delta_act": round(float(np.mean(act_v)), 5),
        "mw_p_value": float(mw_p),
        "auroc_direction": round(auroc_dir, 4),
    }])
    df_b.to_csv(DATA_DIR / "main1_panel_b_lof_gof_pairs.csv", index=False)
    stats_df.to_csv(DATA_DIR / "main1_panel_b_stats.csv", index=False)
    print(f"   -> pairs={len(df_b)} across {df_b['hgnc_symbol'].nunique()} targets | inh_med={np.median(inh_v):.4f} vs act_med={np.median(act_v):.4f} | p={mw_p:.2e}, AUROC={auroc_dir:.3f}")
    return df_b, stats_df


# =============================================================================
# 3. MAIN1 PANEL C & SUPP S1-C: Route A Redocking & Route B AlphaFold Quality Gate
# =============================================================================
def export_panel_m1_c() -> tuple[pd.DataFrame, pd.DataFrame]:
    print("[M1-C] Compiling Route A co-crystal redocking & Route B AlphaFold PAE pocket gate...")
    cache_file = CACHE_DIR / "redock_full.json"
    pdb_cache = CACHE_DIR / "pdbs"
    pdb_cache.mkdir(parents=True, exist_ok=True)

    route_a_specs = [
        ("NR3C2",  "2AA2", "A", "Aldosterone/MR (DKD)"),
        ("BRD4",   "3MXF", "A", "BET Bromodomain (Inflammation)"),
        ("PDE5A",  "2H42", "A", "cGMP PDE5 (Glomerular Hemodyn.)"),
        ("ROCK2",  "4WOT", "A", "Rho-Kinase (Podocyte/Fibrosis)"),
        ("PPARA",  "2P54", "A", "PPAR-alpha (Tubular FAO)"),
        ("PPARG",  "3G9E", "A", "PPAR-gamma (Insulin/Podocyte)"),
        ("NR3C2",  "5MWP", "A", "MR Non-Steroidal (Finerenone-site)"),
        ("TGFBR1", "3TZM", "A", "ALK5 Kinase (Renal Fibrosis)"),
        ("MAPK14", "3FLY", "A", "p38alpha MAPK (Glomerulonephritis)"),
        ("JAK2",   "3KRR", "A", "JAK2 Kinase (DKD/LN)"),
        ("SLC5A2", "7VSI", "A", "SGLT2 Co-transporter (DKD)"),
        ("PPARG",  "2PRG", "A", "PPAR-gamma (Flex-Loop Blocked)"),
        ("JAK2",   "4BBE", "A", "JAK2 (DFG-Out Blocked)"),
        ("TYK2",   "4GIH", "A", "TYK2 (Subsite Shift Blocked)"),
        ("GSK3B",  "1Q5K", "A", "GSK3B (Solvent-Exposed Blocked)"),
        ("ACE",    "1O86", "A", "ACE (Active-Site Zn2+ Metal Gate)"),
    ]

    if cache_file.exists():
        redock_rows = json.loads(cache_file.read_text())
    else:
        redock_rows = []
        for sym, pdb_id, ch, bio in route_a_specs:
            p = fetch_rcsb_pdb(pdb_id, pdb_cache, allow_network=True)
            rec = inspect_and_prepare_receptor(p, pdb_cache / f"rec_{pdb_id}", chain_id=ch, allow_cofactor_strip=False)
            if rec["status"] != "ready":
                redock_rows.append({
                    "symbol": sym,
                    "pdb_id": pdb_id,
                    "label": f"{sym} ({pdb_id})",
                    "biology": bio,
                    "gate_status": "blocked_metal_cofactor",
                    "passed": False,
                    "cocrystal_resname": "LPR/ZN",
                    "rmsd_angstrom": np.nan,
                    "redock_affinity_kcal_mol": np.nan,
                    "reason": rec.get("reason"),
                })
            else:
                rg = validate_route_a_redocking(p, rec, pdb_cache / f"redock_{pdb_id}", rmsd_threshold=2.5, seed=SEED)
                redock_rows.append({
                    "symbol": sym,
                    "pdb_id": pdb_id,
                    "label": f"{sym} ({pdb_id})",
                    "biology": bio,
                    "gate_status": "passed" if rg.get("passed") else "blocked_rmsd",
                    "passed": bool(rg.get("passed")),
                    "cocrystal_resname": rg.get("cocrystal_resname"),
                    "rmsd_angstrom": rg.get("rmsd_angstrom"),
                    "redock_affinity_kcal_mol": rg.get("redock_affinity_kcal_mol"),
                    "reason": rg.get("reason") or "passed",
                })
        cache_file.write_text(json.dumps(redock_rows, indent=2))

    redock_df = pd.DataFrame(redock_rows)
    redock_df.to_csv(DATA_DIR / "main1_panel_c_redock_benchmark.csv", index=False)

    # Route B AlphaFold pockets from probe + add NPHS1/MUC1 if already cached
    af_cache = CACHE_DIR / "af_pockets_full.json"
    if af_cache.exists():
        af_rows = json.loads(af_cache.read_text())
    else:
        from app.engine.structure import detect_pockets_fpocket
        af_dir = CACHE_DIR / "alphafold"
        af_targets = [
            ("APOL1",   "O14791"),
            ("DPEP1",   "P16444"),
            ("CTSS",    "P25774"),
            ("ANGPTL3", "Q9Y5C1"),
            ("UMOD",    "P07911"),
            ("KDM1A",   "O60341"),
            ("PLA2G4A", "P47712"),
            ("ATP1B3",  "P54709"),
            ("NPHS1",   "O60500"),
            ("MUC1",    "P15941"),
        ]
        af_rows = []
        for sym, uid in af_targets:
            pdb_p, pae_p = fetch_alphafold_structure(uid, af_dir, allow_network=True)
            rec = inspect_and_prepare_receptor(pdb_p, af_dir / f"rec_{sym}", is_alphafold=True, pae_path=pae_p)
            pks = detect_pockets_fpocket(rec, af_dir / f"fp_{sym}", max_pockets=6) if rec["status"] == "ready" else []
            for pk in pks:
                lq = pk["local_quality"]
                af_rows.append({
                    "symbol": sym,
                    "uniprot_id": uid,
                    "pocket_id": pk["pocket_id"],
                    "rank": pk["rank"],
                    "fpocket_druggability_score": pk.get("fpocket_druggability_score"),
                    "volume": pk.get("volume"),
                    "mean_plddt": lq.get("mean_plddt"),
                    "min_plddt": lq.get("min_plddt"),
                    "frac_plddt_lt70": lq.get("frac_plddt_lt70"),
                    "max_cross_pae": lq.get("max_cross_pae"),
                    "quality_status": lq.get("quality_status"),
                    "druggability_hypothesis": pk.get("druggability_hypothesis"),
                })
        af_cache.write_text(json.dumps(af_rows, indent=2))

    af_df = pd.DataFrame(af_rows)
    af_df.to_csv(DATA_DIR / "main1_panel_c_af_pockets.csv", index=False)
    print(f"   -> redock={len(redock_df)} (passed={redock_df['passed'].sum()}), af_pockets={len(af_df)}")
    return redock_df, af_df


# =============================================================================
# 4. MAIN1 PANEL D: Curated Active Ligands vs MW/LogP-Matched Library Decoys
# =============================================================================
def export_panel_m1_d(store) -> tuple[pd.DataFrame, pd.DataFrame]:
    print("[M1-D] Running active-vs-decoy AutoDock Vina benchmark across 7 Route A targets...")
    cache_file = CACHE_DIR / "active_decoy_docking.json"
    if cache_file.exists():
        all_rows = json.loads(cache_file.read_text())
    else:
        edges = pd.read_parquet(ROOT / "store" / "annotations" / "target_mechanism_edges.parquet")
        cref = pd.read_parquet(ROOT / "store" / "annotations" / "clinical_reference_drugs.parquet")
        comp = store.compounds.reset_index(drop=True)
        comp_clean = comp[
            comp["canonical_smiles"].notna()
            & comp["mw"].between(160, 600)
            & comp["logp"].between(-2.5, 6.5)
            & (comp["rotb"].fillna(0) <= 11)
            & (comp["pains_alerts"].fillna(0) == 0)
        ].drop_duplicates("inchikey14").copy()

        target_pdbs = [
            ("NR3C2",  "2AA2", "A"),
            ("PPARA",  "2P54", "A"),
            ("PPARG",  "3G9E", "A"),
            ("JAK2",   "3KRR", "A"),
            ("PDE5A",  "2H42", "A"),
            ("ROCK2",  "4WOT", "A"),
            ("SLC5A2", "7VSI", "A"),
        ]
        pdb_cache = CACHE_DIR / "pdbs"
        rng = np.random.default_rng(SEED)
        all_rows = []

        for sym, pdb_id, ch in target_pdbs:
            t_cache = CACHE_DIR / "bench_dock" / f"{sym}_rows.json"
            if t_cache.exists():
                t_rows = json.loads(t_cache.read_text())
                all_rows.extend(t_rows)
                print(f"   -> cached {sym}: n={len(t_rows)}")
                continue
            # Gather curated active SMILES for this target
            sub_e = edges[(edges["hgnc_symbol"].str.upper() == sym) & edges["canonical_smiles"].notna()].copy()
            sub_e["ik14"] = sub_e["inchikey14"].fillna("")
            sub_e = sub_e.drop_duplicates("ik14")
            actives = []
            seen_ik = set()
            for r in sub_e.itertuples(index=False):
                mol = Chem.MolFromSmiles(str(r.canonical_smiles))
                if mol is None:
                    continue
                mw = float(Descriptors.MolWt(mol))
                if mw > 750 or mol.GetNumHeavyAtoms() < 8:
                    continue
                can = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
                ik = Chem.MolToInchiKey(mol).strip().upper()
                if ik in seen_ik:
                    continue
                seen_ik.add(ik)
                actives.append({
                    "compound_id": f"{sym}_ACT_{len(actives)+1}_{str(r.compound_name or r.chembl_id)[:18]}",
                    "compound_name": str(r.compound_name or r.chembl_id),
                    "smiles": can,
                    "canonical_smiles": can,
                    "inchikey": ik,
                    "mw": mw,
                    "logp": float(Crippen.MolLogP(mol)),
                    "n_heavy": int(mol.GetNumHeavyAtoms()),
                    "group": "Curated Active",
                    "is_reference_drug": False,
                })
                if len(actives) >= 20:
                    break

            # MW/LogP matched background decoys (25 per target, excluding active ik14)
            act_ik14s = {a["inchikey"][:14] for a in actives}
            mw_lo = max(160.0, float(np.quantile([a["mw"] for a in actives], 0.10)) - 40.0)
            mw_hi = min(720.0, float(np.quantile([a["mw"] for a in actives], 0.90)) + 40.0)
            lp_lo = float(np.quantile([a["logp"] for a in actives], 0.10)) - 1.0
            lp_hi = float(np.quantile([a["logp"] for a in actives], 0.90)) + 1.0
            pool = comp_clean[
                (~comp_clean["inchikey14"].isin(act_ik14s))
                & comp_clean["mw"].between(mw_lo, mw_hi)
                & comp_clean["logp"].between(lp_lo, lp_hi)
            ]
            if len(pool) < 25:
                pool = comp_clean[~comp_clean["inchikey14"].isin(act_ik14s)]
            pick_idx = rng.choice(len(pool), size=min(25, len(pool)), replace=False)
            decoys = []
            for row in pool.iloc[pick_idx].itertuples(index=False):
                mol = Chem.MolFromSmiles(str(row.canonical_smiles))
                if mol is None or mol.GetNumHeavyAtoms() < 8:
                    continue
                can = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
                ik = Chem.MolToInchiKey(mol).strip().upper()
                if ik in seen_ik:
                    continue
                seen_ik.add(ik)
                decoys.append({
                    "compound_id": f"{sym}_DEC_{row.pert_id}",
                    "compound_name": str(row.pert_iname or row.pert_id),
                    "smiles": can,
                    "canonical_smiles": can,
                    "inchikey": ik,
                    "mw": float(Descriptors.MolWt(mol)),
                    "logp": float(Crippen.MolLogP(mol)),
                    "n_heavy": int(mol.GetNumHeavyAtoms()),
                    "group": "Matched Decoy",
                    "is_reference_drug": False,
                })

            p_pdb = pdb_cache / f"{pdb_id}.pdb"
            rec = inspect_and_prepare_receptor(p_pdb, pdb_cache / f"rec_{pdb_id}", chain_id=ch, allow_cofactor_strip=False)
            rg = validate_route_a_redocking(p_pdb, rec, pdb_cache / f"redock_{pdb_id}", rmsd_threshold=2.5, seed=SEED)
            pk = {
                "pocket_id": f"ORTHO_{rg['cocrystal_resname']}",
                "center": rg["pocket_center"],
                "box_size": [20.0, 20.0, 20.0],
            }
            mols = actives + decoys
            dres = dock_library_to_pocket(
                mols, rec, pk, CACHE_DIR / "bench_dock" / sym,
                coarse_exhaustiveness=4, refine_exhaustiveness=8,
                refine_top_k=len(mols), workers=WORKERS, seed=SEED,
            )
            by_id = dres["results_by_id"]
            for m in mols:
                di = by_id.get(m["compound_id"], {})
                aff = di.get("vina_affinity_kcal_mol")
                le = di.get("ligand_efficiency")
                if aff is None or le is None:
                    continue
                all_rows.append({
                    "symbol": sym,
                    "pdb_id": pdb_id,
                    "compound_id": m["compound_id"],
                    "compound_name": m["compound_name"],
                    "group": m["group"],
                    "mw": round(m["mw"], 2),
                    "logp": round(m["logp"], 2),
                    "n_heavy": m["n_heavy"],
                    "vina_affinity_kcal_mol": float(aff),
                    "neg_vina": float(-aff),
                    "ligand_efficiency": float(le),
                    "has_steric_clash": di.get("has_steric_clash"),
                })
            t_rows = [r for r in all_rows if r["symbol"] == sym]
            t_cache.parent.mkdir(parents=True, exist_ok=True)
            t_cache.write_text(json.dumps(t_rows, indent=2))
            print(f"   -> docked {sym} ({pdb_id}): n={len(t_rows)}")
        cache_file.write_text(json.dumps(all_rows, indent=2))

    df_d = pd.DataFrame(all_rows)
    df_d.to_csv(DATA_DIR / "main1_panel_d_active_decoy_docking.csv", index=False)

    # Pooled & per-target enrichment ROC
    y_all = (df_d["group"] == "Curated Active").astype(int).to_numpy()
    roc_rows = []
    for metric_col, m_lbl in (("ligand_efficiency", "Ligand Efficiency (LE)"), ("neg_vina", "Raw -Vina Affinity")):
        scores = df_d[metric_col].to_numpy()
        auc_v = float(roc_auc_score(y_all, scores))
        _, p_mw = mannwhitneyu(scores[y_all == 1], scores[y_all == 0], alternative="greater")
        # EF@10%
        n_top10 = max(1, int(0.10 * len(scores)))
        ord_idx = np.argsort(-scores)
        ef10 = float(y_all[ord_idx[:n_top10]].mean() / max(y_all.mean(), 1e-9))
        fpr, tpr, _ = roc_curve(y_all, scores)
        for f_v, t_v in zip(fpr, tpr):
            roc_rows.append({
                "metric": m_lbl,
                "fpr": round(float(f_v), 5),
                "tpr": round(float(t_v), 5),
                "auroc": round(auc_v, 4),
                "ef10": round(ef10, 2),
                "mw_p": float(p_mw),
            })
    roc_df = pd.DataFrame(roc_rows)
    roc_df.to_csv(DATA_DIR / "main1_panel_d_enrichment_roc.csv", index=False)
    print(f"   -> pooled Active vs Decoy: LE AUROC={roc_df[roc_df['metric']=='Ligand Efficiency (LE)']['auroc'].iloc[0]:.3f}, EF10={roc_df[roc_df['metric']=='Ligand Efficiency (LE)']['ef10'].iloc[0]:.2f}x")
    return df_d, roc_df


# =============================================================================
# 5. MAIN1 PANEL E (Part 2): gnomAD LOEUF Safety Ceiling Across 19,528 Genes
# =============================================================================
def export_panel_m1_e_loeuf() -> pd.DataFrame:
    print("[M1-E] Exporting gnomAD LOEUF human genetic constraint across 19,528 targets...")
    tgen = pd.read_parquet(ROOT / "store" / "annotations" / "target_genetics_human.parquet")
    sub = tgen[tgen["gnomad_loeuf"].notna()].copy()
    sub["tier_short"] = sub["scorecard_tier"].fillna("Unranked / Baseline").replace({
        "Tier 1 - Convergent Causal": "Tier 1 (Causal)",
        "Tier 2 - High Confidence": "Tier 2 (High Conf.)",
        "Tier 3 - Moderate Genetic": "Tier 3 (Moderate)",
    })
    sub["risk_dir_lbl"] = sub["consensus_risk_dir"].map({1: "Risk (+1, Inhibit)", -1: "Protective (-1, Enhance)", 0: "Mixed / Neutral"})
    callouts = {"TGFBR1", "NR3C2", "PPARA", "JAK2", "TYK2", "BRD4", "MTOR", "JAK1", "ROCK1", "ROCK2", "SLC5A2", "PDE5A", "AGTR1", "PSMD12", "HMGCR"}
    sub["is_callout"] = sub["hgnc_symbol"].isin(callouts)
    cols = ["hgnc_symbol", "entrez_id", "tier_short", "scorecard_score", "consensus_risk_dir", "risk_dir_lbl", "gnomad_loeuf", "has_human_kidney_pqtl", "max_renal_coloc_h4", "is_callout"]
    out = sub[cols].copy()
    out.to_csv(DATA_DIR / "main1_panel_e_loeuf_targets.csv", index=False)
    print(f"   -> LOEUF targets={len(out)}, callouts={out['is_callout'].sum()}")
    return out


# =============================================================================
# 6. MAIN2 & SUPP: Full 7-Stage Closed-Loop Screening on 4 Flagship Renal Targets
# =============================================================================
def build_flagship_libraries(store) -> dict[str, dict[str, Any]]:
    """Build deterministic RTPS-bridged + curated mechanism libraries for 4 flagship targets."""
    comp = store.compounds.reset_index(drop=True)
    comp_valid = comp[
        comp["canonical_smiles"].notna()
        & comp["inchikey"].notna()
        & comp["mw"].between(140, 780)
    ].copy()
    comp_valid["name_lower"] = comp_valid["pert_iname"].fillna("").str.lower().str.strip()
    comp_valid["is_topical"] = is_topical_series(comp_valid)
    clin_phase = comp_valid["clinical_phase"].fillna("").str.lower()
    comp_valid["is_clin"] = clin_phase.apply(lambda s: any(k in s for k in ("launched", "approved", "phase")))

    edges = pd.read_parquet(ROOT / "store" / "annotations" / "target_mechanism_edges.parquet")
    cref = pd.read_parquet(ROOT / "store" / "annotations" / "clinical_reference_drugs.parquet")
    rtps_all = pd.read_parquet(CACHE_DIR / "rtps_cohort_scores.parquet")

    showcase_names = [
        "vorinostat", "romidepsin", "bardoxolone-methyl", "pirfenidone", "metformin",
        "triptolide", "homoharringtonine", "ganetespib", "tamoxifen", "budesonide",
        "noscapine", "galantamine", "levalbuterol", "tamsulosin", "fenofibrate",
    ]
    name_to_row = {}
    for nm in showcase_names:
        m = comp_valid[comp_valid["name_lower"] == nm].sort_values("n_sigs", ascending=False)
        if not m.empty:
            name_to_row[nm] = m.iloc[0]

    # Target specs: cohort for RTPS bridge, held-out reference drug names, therapeutic direction
    target_configs = {
        "TGFBR1": {
            "pdb_id": "3TZM",
            "chain": "A",
            "cohort": "Human_KPMP_MYOF_FIB",
            "disease": "DKD",
            "compartment": "tubule",
            "therapeutic_direction": "inhibit",
            "ref_names": ["GALUNISERTIB", "VACTOSERTIB"],
            "extra_curated_names": ["sb-431542", "repsox", "ly364947", "sd-208", "gw-788388", "pirfenidone"],
        },
        "NR3C2": {
            "pdb_id": "2AA2",
            "chain": "A",
            "cohort": "DKD_tub",
            "disease": "DKD",
            "compartment": "tubule",
            "therapeutic_direction": "inhibit",
            "ref_names": ["EPLERENONE", "SPIRONOLACTONE", "FINERENONE"],
            "extra_curated_names": [],
        },
        "PPARA": {
            "pdb_id": "2P54",
            "chain": "A",
            "cohort": "Human_KPMP_DKD_PT",
            "disease": "DKD",
            "compartment": "tubule",
            "therapeutic_direction": "enhance",
            "ref_names": ["FENOFIBRATE", "GEMFIBROZIL", "PEMAFIBRATE"],
            "extra_curated_names": [],
        },
        "JAK2": {
            "pdb_id": "3KRR",
            "chain": "A",
            "cohort": "ERCB_LN_glom",
            "disease": "LN",
            "compartment": "glomerulus",
            "therapeutic_direction": "inhibit",
            "ref_names": ["RUXOLITINIB", "TOFACITINIB", "BARICITINIB"],
            "extra_curated_names": [],
        },
    }

    out = {}
    for sym, cfg in target_configs.items():
        df_rtps = rtps_all[rtps_all["cohort"] == cfg["cohort"]].copy()
        td_map = comp.set_index("pert_id")["tdiki_prob"].to_dict()
        df_rtps["tdiki_prob"] = df_rtps["pert_id"].map(td_map).fillna(0.5)

        # Merge with valid SMILES
        merged_r = df_rtps.merge(
            comp_valid[["pert_id", "pert_iname", "name_lower", "canonical_smiles", "inchikey", "inchikey14", "moa", "clinical_phase", "is_topical", "is_clin", "mw"]],
            on="pert_id", how="inner",
        )
        rtps_lookup = merged_r.set_index("pert_id")["rtps"].to_dict()
        rc_lookup = merged_r.set_index("pert_id")["renalconn"].to_dict()

        # 1. Separate held-out clinical reference drugs
        refs = []
        ref_ik14s = set()
        ref_names_u = [x.upper() for x in cfg["ref_names"]]
        sub_cr = cref[cref["drug_name"].str.upper().isin(ref_names_u) & cref["canonical_smiles"].notna()]
        sub_ed = edges[(edges["hgnc_symbol"].str.upper() == sym) & edges["compound_name"].str.upper().isin(ref_names_u) & edges["canonical_smiles"].notna()]
        ref_pool = pd.concat([
            sub_cr[["chembl_id", "drug_name", "canonical_smiles", "inchikey", "max_clinical_phase", "is_approved"]].rename(columns={"chembl_id": "compound_id", "drug_name": "compound_name"}),
            sub_ed[["chembl_id", "compound_name", "canonical_smiles", "inchikey", "max_clinical_stage"]].assign(max_clinical_phase=3, is_approved=0),
        ], ignore_index=True)
        for nm_u in ref_names_u:
            cand_r = ref_pool[ref_pool["compound_name"].str.upper() == nm_u]
            if cand_r.empty:
                # Fallback to compounds.parquet
                c_fb = comp_valid[comp_valid["name_lower"] == nm_u.lower()]
                if c_fb.empty:
                    continue
                row0 = c_fb.iloc[0]
                smi = str(row0["canonical_smiles"])
                cid = str(row0["pert_id"])
            else:
                row0 = cand_r.iloc[0]
                smi = str(row0["canonical_smiles"])
                cid = str(row0["compound_id"])
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                continue
            can = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
            ik = Chem.MolToInchiKey(mol).strip().upper()
            if ik[:14] in ref_ik14s:
                continue
            ref_ik14s.add(ik[:14])
            refs.append({
                "compound_id": cid,
                "compound_name": nm_u.title(),
                "smiles": can,
                "canonical_smiles": can,
                "inchikey": ik,
                "inchikey14": ik[:14],
                "is_reference_drug": True,
                "library_origin": "clinical_reference_drugs",
            })

        # 2. User screening library (excluding held-out reference ik14s)
        lib_rows = []
        seen_ik = set()

        def _add_candidate(cid: str, cname: str, smi: str, origin: str, pid: str | None = None, moa_str: str = ""):
            mol = Chem.MolFromSmiles(smi)
            if mol is None or mol.GetNumHeavyAtoms() < 7 or Descriptors.MolWt(mol) > 780:
                return
            can = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
            ik = Chem.MolToInchiKey(mol).strip().upper()
            if ik[:14] in ref_ik14s or ik in seen_ik:
                return
            seen_ik.add(ik)
            lib_rows.append({
                "compound_id": cid,
                "compound_name": cname,
                "smiles": can,
                "canonical_smiles": can,
                "inchikey": ik,
                "inchikey14": ik[:14],
                "pert_id": pid,
                "moa": moa_str,
                "rtps_cohort": float(rtps_lookup.get(pid, np.nan)) if pid else np.nan,
                "renalconn_cohort": float(rc_lookup.get(pid, np.nan)) if pid else np.nan,
                "is_reference_drug": False,
                "library_origin": origin,
            })

        # 2a. Curated mechanism-edge compounds for this target (including agonist/opposite traps!)
        cur_e = edges[(edges["hgnc_symbol"].str.upper() == sym) & edges["canonical_smiles"].notna()].copy()
        for r in cur_e.itertuples(index=False):
            nm = str(r.compound_name or r.chembl_id)
            _add_candidate(f"{sym}_{nm[:16]}", nm, str(r.canonical_smiles), f"curated_edge_{r.direction_class}")

        # 2b. Extra curated tool inhibitors/compounds in LINCS
        for nm in cfg["extra_curated_names"]:
            m = comp_valid[comp_valid["name_lower"] == nm.lower()]
            if not m.empty:
                r0 = m.iloc[0]
                _add_candidate(str(r0["pert_id"]), str(r0["pert_iname"]), str(r0["canonical_smiles"]), "lincs_target_tool", pid=str(r0["pert_id"]), moa_str=str(r0["moa"] or ""))

        # 2c. Showcase RTPS & CG-MetaFormer named leads/traps
        for nm, r0 in name_to_row.items():
            _add_candidate(str(r0["pert_id"]), str(r0["pert_iname"]), str(r0["canonical_smiles"]), "rtps_cgmeta_showcase", pid=str(r0["pert_id"]), moa_str=str(r0["moa"] or ""))

        # 2d. Top 50 non-topical clinical/diverse RTPS hits for this cohort
        top_rtps = merged_r[
            (~merged_r["is_topical"])
            & merged_r["is_clin"]
            & merged_r["canonical_smiles"].notna()
        ].sort_values("rtps", ascending=False).drop_duplicates("inchikey14")
        added_rtps = 0
        for r in top_rtps.itertuples(index=False):
            if added_rtps >= 52:
                break
            before = len(lib_rows)
            _add_candidate(str(r.pert_id), str(r.pert_iname or r.pert_id), str(r.canonical_smiles), f"rtps_top_{cfg['cohort']}", pid=str(r.pert_id), moa_str=str(r.moa or ""))
            if len(lib_rows) > before:
                added_rtps += 1

        # 2e. Also add 12 high-RenalConn / high-T-DIKI toxic traps from RTPS Panel D/E
        traps = merged_r[(~merged_r["is_topical"]) & (merged_r["tdiki_prob"] >= 0.66) & (merged_r["renalconn"] >= 65)].sort_values("renalconn", ascending=False).drop_duplicates("inchikey14").head(12)
        for r in traps.itertuples(index=False):
            _add_candidate(str(r.pert_id), str(r.pert_iname or r.pert_id), str(r.canonical_smiles), "rtps_high_tdiki_trap", pid=str(r.pert_id), moa_str=str(r.moa or ""))

        out[sym] = {
            **cfg,
            "symbol": sym,
            "references": refs,
            "library": lib_rows,
        }
        print(f"   Built library for {sym}: n_lib={len(lib_rows)}, n_refs={len(refs)} ({[r['compound_name'] for r in refs]})")
    return out


def extract_cocrystal_contacts(pdb_path: Path, resname: str, chain_id: str) -> list[dict[str, Any]]:
    """Extract real residue contacts of the native co-crystal ligand inside its PDB structure."""
    if not pdb_path.exists() or not resname:
        return []
    prot_atoms = []
    lig_atoms = []
    for ln in pdb_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        rec = ln[:6].strip()
        if rec == "ATOM":
            ch = ln[21].strip() or "A"
            if ch != chain_id:
                continue
            rname = ln[17:20].strip()
            rseq = int(ln[22:26].strip())
            el = (ln[76:78].strip() or ln[12:16].strip()[0]).upper()
            if el == "H":
                continue
            x, y, z = float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
            prot_atoms.append((ch, rname, rseq, el, (x, y, z)))
        elif rec == "HETATM" and ln[17:20].strip() == resname:
            ch = ln[21].strip() or "A"
            if ch != chain_id:
                continue
            el = (ln[76:78].strip() or ln[12:16].strip()[0]).upper()
            if el == "H":
                continue
            x, y, z = float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
            lig_atoms.append((el, (x, y, z)))
    if not prot_atoms or not lig_atoms:
        return []
    p_coords = np.array([a[4] for a in prot_atoms], dtype=np.float32)
    l_coords = np.array([a[1] for a in lig_atoms], dtype=np.float32)
    dists = np.linalg.norm(l_coords[:, None, :] - p_coords[None, :, :], axis=2)
    contacts = {}
    for i, (l_el, _) in enumerate(lig_atoms):
        for j in np.where(dists[i] <= 4.2)[0]:
            d = float(dists[i, j])
            ch, rname, rseq, r_el, _ = prot_atoms[int(j)]
            rkey = f"{ch}:{rname}{rseq}"
            ent = contacts.setdefault(rkey, {"residue": rkey, "resseq": rseq, "min_dist": d, "interaction_types": set()})
            if d < ent["min_dist"]:
                ent["min_dist"] = d
            if l_el in {"N", "O", "F", "S"} and r_el in {"N", "O", "S"} and d <= 3.5:
                ent["interaction_types"].add("hbond_or_polar")
            elif l_el == "C" and r_el == "C" and d <= 4.0:
                ent["interaction_types"].add("hydrophobic")
            else:
                ent["interaction_types"].add("vdw_contact")
    return sorted(
        [{"residue": v["residue"], "resseq": v["resseq"], "min_dist": round(v["min_dist"], 2), "interaction_types": sorted(v["interaction_types"])} for v in contacts.values()],
        key=lambda x: x["min_dist"],
    )[:18]


def run_flagship_screening(store, libs: dict[str, dict[str, Any]]) -> dict[str, Any]:
    print("[Main2] Running full 7-stage closed-loop screening (Vina + T-DIKI v3 + 41-ADMET-AI + Me-better)...")
    cache_file = CACHE_DIR / "flagship_screening_results.json"
    if cache_file.exists():
        return json.loads(cache_file.read_text())

    pdb_cache = CACHE_DIR / "pdbs"
    comp = store.compounds.reset_index(drop=True)
    ik_to_pid = dict(zip(comp["inchikey"].dropna().str.upper(), comp["pert_id"]))
    comp_rtps_cache: dict[str, pd.DataFrame] = {}

    results_all = {}
    for sym, cfg in libs.items():
        t_screen_cache = CACHE_DIR / f"flagship_{sym}.json"
        if t_screen_cache.exists():
            results_all[sym] = json.loads(t_screen_cache.read_text())
            print(f"   -> {sym} loaded from cache")
            continue
        rdir = RUNS_DIR / f"screen_{sym}"
        rdir.mkdir(parents=True, exist_ok=True)
        lib_csv = rdir / "input_library.csv"
        pd.DataFrame(cfg["library"])[["compound_id", "smiles"]].to_csv(lib_csv, index=False)

        ing = ingest_and_standardize_library(lib_csv, max_records=1000)
        # Attach metadata back to valid_unique
        meta_map = {r["compound_id"]: r for r in cfg["library"]}
        valid_unique = []
        for rec in ing["valid_unique"]:
            m = meta_map.get(rec["compound_id"], {})
            valid_unique.append({
                **rec,
                "compound_name": m.get("compound_name") or rec["compound_id"],
                "pert_id": m.get("pert_id") or ik_to_pid.get(rec["inchikey"]),
                "moa": m.get("moa") or "",
                "rtps_cohort": m.get("rtps_cohort"),
                "renalconn_cohort": m.get("renalconn_cohort"),
                "library_origin": m.get("library_origin"),
                "is_reference_drug": False,
            })

        # Also standardize reference drugs
        refs = []
        for r in cfg["references"]:
            refs.append({**r, "desalted": False, "stereo_specified": True})

        tdir_info = get_target_therapeutic_direction(sym)
        if cfg["therapeutic_direction"]:
            tdir_info["genetics_therapeutic_direction"] = tdir_info.get("disease_therapeutic_direction")
            tdir_info["disease_therapeutic_direction"] = cfg["therapeutic_direction"]
            tdir_info["direction_provenance"] = "user_specified_clinical"

        edge_info = get_target_mechanism_edges(sym)
        edges = list(edge_info.get("edges") or [])

        # Stage 3 & 4: Receptor + Redock Gate + Vina Docking
        p_pdb = pdb_cache / f"{cfg['pdb_id']}.pdb"
        rec = inspect_and_prepare_receptor(p_pdb, pdb_cache / f"rec_{cfg['pdb_id']}", chain_id=cfg["chain"], allow_cofactor_strip=False)
        rg = validate_route_a_redocking(p_pdb, rec, pdb_cache / f"redock_{cfg['pdb_id']}", rmsd_threshold=2.5, seed=SEED)
        pk = {
            "pocket_id": f"ORTHO_{rg['cocrystal_resname']}",
            "center": rg["pocket_center"],
            "box_size": [20.0, 20.0, 20.0],
        }
        all_mols = valid_unique + refs
        dres = dock_library_to_pocket(
            all_mols, rec, pk, rdir / "docking",
            coarse_exhaustiveness=4, refine_exhaustiveness=8,
            refine_top_k=55, workers=WORKERS, seed=SEED,
        )

        # Stage 5: Frozen T-DIKI v3
        td_list = score_external_compounds(all_mols, num_confs=6)
        td_map = {r["compound_id"]: r for r in td_list}

        # Stage 6: 41-endpoint ADMET-AI
        ad_res = score_admet_batch(all_mols, workers=4, timeout=600)
        ad_map = {r["compound_id"]: r for r in ad_res["records"]}

        def _assemble(lst):
            out_l = []
            for item in lst:
                cid = item["compound_id"]
                mech = summarize_compound_target_direction(edges, item.get("inchikey"), item.get("inchikey14"))
                out_l.append({
                    **item,
                    "mechanism_evidence": mech,
                    "docking": dres["results_by_id"].get(cid, {}),
                    "tdiki": td_map.get(cid, {}),
                    "admet": ad_map.get(cid, {}),
                })
            return out_l

        cand_ass = _assemble(valid_unique)
        ref_ass = _assemble(refs)
        comparison = compare_screening_candidates(tdir_info, cand_ass, ref_ass, route="known_target")

        # Re-attach name/rtps_cohort/origin onto hits & refs
        info_by_cid = {r["compound_id"]: r for r in valid_unique}
        for h in comparison["hits"]:
            inf = info_by_cid.get(h["compound_id"], {})
            h["compound_name"] = inf.get("compound_name") or h["compound_id"]
            h["rtps_cohort"] = inf.get("rtps_cohort")
            h["renalconn_cohort"] = inf.get("renalconn_cohort")
            h["library_origin"] = inf.get("library_origin")
            h["moa"] = inf.get("moa") or ""

        cocrystal_contacts = extract_cocrystal_contacts(p_pdb, rg.get("cocrystal_resname", ""), cfg["chain"])
        results_all[sym] = {
            "symbol": sym,
            "pdb_id": cfg["pdb_id"],
            "cohort": cfg["cohort"],
            "accounting": ing["accounting"],
            "target_context": tdir_info,
            "redock_gate": rg,
            "cocrystal_contacts": cocrystal_contacts,
            "comparison": comparison,
        }
        t_screen_cache.write_text(json.dumps(results_all[sym], indent=2, default=str))
        print(f"   -> {sym} done: hits={len(comparison['hits'])}, refs={len(comparison['reference_benchmarks'])}, admet_status={ad_res['status']}")

    cache_file.write_text(json.dumps(results_all, indent=2, default=str))
    return results_all


# =============================================================================
# 7. EXPORT ALL MAIN1, MAIN2 & SUPP S1/S2 TABLES
# =============================================================================
def export_screening_tables_and_structures(store, screen_res: dict[str, Any]) -> None:
    print("[Export] Building Main1-E, Main2 A-E, Supp S1 & Supp S2 CSVs + RDKit 2D PNGs...")

    # --- A. Main1 Panel E (RTPS vs LE orthogonality across docked bridged compounds) ---
    rtps_all = pd.read_parquet(CACHE_DIR / "rtps_cohort_scores.parquet")
    comp = store.compounds.reset_index(drop=True)
    cohort_rtps_maps = {
        cid: rtps_all[rtps_all["cohort"] == cid].set_index("pert_id")["rtps"].to_dict()
        for cid in ("DKD_tub", "Human_KPMP_MYOF_FIB", "Human_KPMP_DKD_PT", "ERCB_LN_glom")
    }

    rtps_le_rows = []
    for sym, res in screen_res.items():
        cmap = cohort_rtps_maps[res["cohort"]]
        for h in res["comparison"]["hits"]:
            dock = h.get("computational_binding_hypothesis") or {}
            le = dock.get("ligand_efficiency")
            aff = dock.get("vina_affinity_kcal_mol")
            rtps_v = h.get("rtps_cohort")
            if (rtps_v is None or pd.isna(rtps_v)) and h["compound_id"] in cmap:
                rtps_v = cmap[h["compound_id"]]
            if le is not None and aff is not None and rtps_v is not None and not pd.isna(rtps_v):
                rtps_le_rows.append({
                    "target": sym,
                    "cohort": res["cohort"],
                    "compound_id": h["compound_id"],
                    "compound_name": h["compound_name"],
                    "rtps": round(float(rtps_v), 3),
                    "vina_affinity_kcal_mol": float(aff),
                    "ligand_efficiency": float(le),
                    "evidence_tier_label": h["evidence_tier_label"],
                })
    df_rl = pd.DataFrame(rtps_le_rows)
    df_rl.to_csv(DATA_DIR / "main1_panel_e_rtps_vs_le.csv", index=False)

    # Cross-cohort orthogonality matrix (Supp S2-C)
    orth_rows = []
    for sym, res in screen_res.items():
        for cid, cmap in cohort_rtps_maps.items():
            xs, ys = [], []
            for h in res["comparison"]["hits"]:
                le = (h.get("computational_binding_hypothesis") or {}).get("ligand_efficiency")
                if le is not None and h["compound_id"] in cmap:
                    xs.append(cmap[h["compound_id"]])
                    ys.append(float(le))
            if len(xs) >= 10:
                rho, pv = spearmanr(xs, ys)
                orth_rows.append({"target": sym, "cohort": cid, "n": len(xs), "spearman_rho": round(float(rho), 4), "p_value": float(pv)})
    pd.DataFrame(orth_rows).to_csv(DATA_DIR / "supp_s2_cross_cohort_orthogonality.csv", index=False)

    # --- B. Main2 Panel A (7-Stage Funnel & Tier Breakdown) & Panel B (Decision Space) ---
    funnel_rows = []
    tier_rows = []
    space_rows = []

    def _sys_tox_mean(ad_eps: dict) -> float:
        vals = []
        for k in ("hERG", "DILI", "AMES", "ClinTox"):
            v = (ad_eps.get(k) or {}).get("value")
            if v is not None:
                vals.append(float(v))
        return float(np.mean(vals)) if vals else 0.5

    for sym, res in screen_res.items():
        hits = res["comparison"]["hits"]
        refs = res["comparison"]["reference_benchmarks"]
        n_total = len(hits)
        n_dir_ok = sum(1 for h in hits if h["direction_alignment"] not in {"opposite", "conflicting"})
        n_dock_ok = sum(
            1 for h in hits
            if h["direction_alignment"] not in {"opposite", "conflicting"}
            and (h["computational_binding_hypothesis"].get("vina_affinity_kcal_mol") or 0) <= -7.0
            and (h["computational_binding_hypothesis"].get("ligand_efficiency") or 0) >= 0.25
            and not bool(h["computational_binding_hypothesis"].get("has_steric_clash"))
        )
        n_tdiki_ok = sum(
            1 for h in hits
            if h["direction_alignment"] not in {"opposite", "conflicting"}
            and (h["computational_binding_hypothesis"].get("vina_affinity_kcal_mol") or 0) <= -7.0
            and (h["computational_binding_hypothesis"].get("ligand_efficiency") or 0) >= 0.25
            and not bool(h["computational_binding_hypothesis"].get("has_steric_clash"))
            and ((h["renal_safety_and_transporters"].get("renal_injury_prediction") or {}).get("tdiki_struct") or 1.0) < 0.66
            and bool((h["renal_safety_and_transporters"].get("applicability_domain") or {}).get("in_domain"))
        )
        n_final_ok = sum(
            1 for h in hits
            if h["direction_alignment"] not in {"opposite", "conflicting"}
            and (h["computational_binding_hypothesis"].get("vina_affinity_kcal_mol") or 0) <= -7.0
            and (h["computational_binding_hypothesis"].get("ligand_efficiency") or 0) >= 0.25
            and not bool(h["computational_binding_hypothesis"].get("has_steric_clash"))
            and ((h["renal_safety_and_transporters"].get("renal_injury_prediction") or {}).get("tdiki_struct") or 1.0) < 0.66
            and bool((h["renal_safety_and_transporters"].get("applicability_domain") or {}).get("in_domain"))
            and _sys_tox_mean((h.get("general_admet") or {}).get("endpoints") or {}) < 0.45
            and ((h.get("general_admet") or {}).get("physchem_alerts") or {}).get("pains_count", 0) == 0
        )
        for st_idx, st_lbl, cnt in (
            (1, "1. RTPS + Curated Pool", n_total),
            (2, "2. Direction Aligned/Neutral", n_dir_ok),
            (3, "3. Vina <= -7.0 & LE >= 0.25", n_dock_ok),
            (4, "4. T-DIKI Safe & In-Domain", n_tdiki_ok),
            (5, "5. Systemic ADMET & PAINS=0", n_final_ok),
        ):
            funnel_rows.append({"target": sym, "stage_idx": st_idx, "stage": st_lbl, "count": int(cnt), "retention_pct": round(100.0 * cnt / max(n_total, 1), 1)})

        for h in hits:
            tier_rows.append({
                "target": sym,
                "compound_id": h["compound_id"],
                "compound_name": h["compound_name"],
                "evidence_tier": h["evidence_tier"],
                "evidence_tier_label": h["evidence_tier_label"],
                "direction_alignment": h["direction_alignment"],
            })

            dock = h["computational_binding_hypothesis"] or {}
            td = h["renal_safety_and_transporters"] or {}
            tdp = td.get("renal_injury_prediction") or {}
            ad = h["general_admet"] or {}
            eps = ad.get("endpoints") or {}
            ps = ad.get("physchem_alerts") or {}
            sys_tox = _sys_tox_mean(eps)
            td_v = tdp.get("tdiki_struct")
            comb_risk = 0.5 * float(td_v if td_v is not None else 0.5) + 0.5 * sys_tox
            rc0 = (h.get("reference_comparisons") or [{}])[0]
            space_rows.append({
                "target": sym,
                "compound_id": h["compound_id"],
                "compound_name": h["compound_name"],
                "is_reference": False,
                "rank": h["rank"],
                "evidence_tier": h["evidence_tier"],
                "evidence_tier_label": h["evidence_tier_label"],
                "direction_alignment": h["direction_alignment"],
                "vina_affinity_kcal_mol": dock.get("vina_affinity_kcal_mol"),
                "ligand_efficiency": dock.get("ligand_efficiency"),
                "has_steric_clash": bool(dock.get("has_steric_clash")),
                "tdiki_struct": td_v,
                "tdiki_in_domain": (td.get("applicability_domain") or {}).get("in_domain"),
                "sys_tox_mean": round(sys_tox, 4),
                "combined_safety_risk": round(comb_risk, 4),
                "qed": ps.get("qed"),
                "sa_score": ps.get("sa_score"),
                "pains_count": ps.get("pains_count"),
                "rtps_cohort": h.get("rtps_cohort"),
                "me_better_verdict": h.get("me_better_verdict"),
                "ecfp4_tanimoto": rc0.get("ecfp4_tanimoto"),
                "novel_murcko_scaffold": rc0.get("novel_murcko_scaffold"),
            })

        for r in refs:
            dock = r.get("docking") or {}
            td = r.get("tdiki") or {}
            tdp = td.get("renal_injury_prediction") or {}
            ad = r.get("admet") or {}
            eps = ad.get("endpoints") or {}
            ps = ad.get("physchem_alerts") or {}
            sys_tox = _sys_tox_mean(eps)
            td_v = tdp.get("tdiki_struct")
            comb_risk = 0.5 * float(td_v if td_v is not None else 0.5) + 0.5 * sys_tox
            space_rows.append({
                "target": sym,
                "compound_id": r["compound_id"],
                "compound_name": r["compound_name"],
                "is_reference": True,
                "rank": 0,
                "evidence_tier": -1,
                "evidence_tier_label": "Clinical Reference Drug",
                "direction_alignment": "reference",
                "vina_affinity_kcal_mol": dock.get("vina_affinity_kcal_mol"),
                "ligand_efficiency": dock.get("ligand_efficiency"),
                "has_steric_clash": bool(dock.get("has_steric_clash")),
                "tdiki_struct": td_v,
                "tdiki_in_domain": (td.get("applicability_domain") or {}).get("in_domain"),
                "sys_tox_mean": round(sys_tox, 4),
                "combined_safety_risk": round(comb_risk, 4),
                "qed": ps.get("qed"),
                "sa_score": ps.get("sa_score"),
                "pains_count": ps.get("pains_count"),
                "rtps_cohort": np.nan,
                "me_better_verdict": "reference_benchmark",
                "ecfp4_tanimoto": 1.0,
                "novel_murcko_scaffold": False,
            })

    pd.DataFrame(funnel_rows).to_csv(DATA_DIR / "main2_panel_a_funnel.csv", index=False)
    pd.DataFrame(tier_rows).to_csv(DATA_DIR / "main2_panel_a_tiers.csv", index=False)
    df_space = pd.DataFrame(space_rows)
    df_space.to_csv(DATA_DIR / "main2_panel_b_decision_space.csv", index=False)

    # Callouts per target: primary ref + top 2 safe leads (Tier 1/2) + top toxic/opposite trap
    callout_rows = []
    for sym in screen_res.keys():
        sub_s = df_space[df_space["target"] == sym]
        refs_s = sub_s[sub_s["is_reference"]].head(2)
        leads_s = sub_s[(~sub_s["is_reference"]) & (sub_s["evidence_tier"].isin([0, 1])) & (sub_s["combined_safety_risk"] < 0.45)].sort_values(["evidence_tier", "combined_safety_risk", "ligand_efficiency"], ascending=[True, True, False]).head(3)
        traps_s = sub_s[(~sub_s["is_reference"]) & ((sub_s["evidence_tier"] == 3) | (sub_s["combined_safety_risk"] > 0.60))].sort_values("combined_safety_risk", ascending=False).head(2)
        callout_rows.append(pd.concat([refs_s, leads_s, traps_s], ignore_index=True))
    pd.concat(callout_rows, ignore_index=True).drop_duplicates(["target", "compound_id"]).to_csv(DATA_DIR / "main2_panel_b_callouts.csv", index=False)

    # --- C. Main2 Panel C (Multi-Parameter Matrix) & Supp S2-A (41-Endpoint ADMET Atlas) ---
    admet_spec = json.loads((ROOT / "config" / "admet_endpoints_frozen.json").read_text())
    ep_defs = admet_spec["admet_endpoints"]
    matrix_rows = []
    admet41_rows = []

    for sym, res in screen_res.items():
        refs = res["comparison"]["reference_benchmarks"]
        hits = res["comparison"]["hits"]
        # Pick primary clinical reference + top 3 safe novel/aligned leads + 1 trap per target
        sel_refs = [(True, r) for r in refs[:2]]
        safe_hits = [
            h for h in hits
            if h["evidence_tier"] in (0, 1)
            and not bool((h.get("computational_binding_hypothesis") or {}).get("has_steric_clash"))
            and ((h.get("computational_binding_hypothesis") or {}).get("vina_affinity_kcal_mol") or 0) <= -7.5
            and ((h.get("computational_binding_hypothesis") or {}).get("ligand_efficiency") or 0) >= 0.28
        ][:3]
        if len(safe_hits) < 3:
            safe_hits = [
                h for h in hits
                if h["evidence_tier"] in (0, 1)
                and not bool((h.get("computational_binding_hypothesis") or {}).get("has_steric_clash"))
            ][:3]
        trap_hits = [h for h in hits if h["evidence_tier"] == 3 or ((h.get("renal_safety_and_transporters") or {}).get("renal_injury_prediction") or {}).get("tdiki_struct", 0) >= 0.70][:1]
        selected = sel_refs + [(False, h) for h in safe_hits] + [(False, h) for h in trap_hits]

        for is_ref, rec in selected:
            dock = (rec.get("docking") if is_ref else rec.get("computational_binding_hypothesis")) or {}
            td = (rec.get("tdiki") if is_ref else rec.get("renal_safety_and_transporters")) or {}
            tdp = td.get("renal_injury_prediction") or {}
            ad = (rec.get("admet") if is_ref else rec.get("general_admet")) or {}
            eps = ad.get("endpoints") or {}
            ps = ad.get("physchem_alerts") or {}
            aff = dock.get("vina_affinity_kcal_mol")
            le = dock.get("ligand_efficiency")
            logp = ps.get("logp")
            lle = round(-float(aff) / 1.364 - float(logp), 2) if (aff is not None and logp is not None) else np.nan
            pt_acc = ((td.get("transporter_activity_clues") or {}).get("pt_accum_risk_clue"))

            cname = rec.get("compound_name") or rec.get("compound_id")
            rc0 = ({} if is_ref else (rec.get("reference_comparisons") or [{}])[0])
            role = "Clinical Reference" if is_ref else ("Tier-4 Trap" if rec.get("evidence_tier") == 3 or (tdp.get("tdiki_struct") or 0) >= 0.70 else "RTPS/Aligned Lead")
            matrix_rows.append({
                "target": sym,
                "compound_id": rec.get("compound_id"),
                "compound_name": cname,
                "role": role,
                "evidence_tier": -1 if is_ref else rec.get("evidence_tier"),
                "neg_vina": round(-float(aff), 2) if aff is not None else np.nan,
                "ligand_efficiency": le,
                "lle": lle,
                "tdiki_struct": tdp.get("tdiki_struct"),
                "pt_accum_risk": pt_acc,
                "hERG": (eps.get("hERG") or {}).get("value"),
                "DILI": (eps.get("DILI") or {}).get("value"),
                "AMES": (eps.get("AMES") or {}).get("value"),
                "ClinTox": (eps.get("ClinTox") or {}).get("value"),
                "CYP3A4": (eps.get("CYP3A4_Veith") or {}).get("value"),
                "Bioavailability": (eps.get("Bioavailability_Ma") or {}).get("value"),
                "Solubility": (eps.get("Solubility_AqSolDB") or {}).get("value"),
                "QED": ps.get("qed"),
                "SA_Score": ps.get("sa_score"),
                "Fsp3": ps.get("fraction_csp3"),
                "ecfp4_tanimoto": 1.0 if is_ref else rc0.get("ecfp4_tanimoto"),
                "me_better_verdict": "reference" if is_ref else rec.get("me_better_verdict"),
            })

            for ed in ep_defs:
                eid = ed["id"]
                eobj = eps.get(eid) or {}
                admet41_rows.append({
                    "target": sym,
                    "compound_name": cname,
                    "role": role,
                    "endpoint_id": eid,
                    "endpoint_name": ed["name"],
                    "category": ed["category"],
                    "favorable_direction": ed["favorable_direction"],
                    "value": eobj.get("value"),
                    "drugbank_pct": eobj.get("drugbank_approved_percentile"),
                })

    pd.DataFrame(matrix_rows).drop_duplicates(["target", "compound_name"]).to_csv(DATA_DIR / "main2_panel_c_multiparam_matrix.csv", index=False)
    pd.DataFrame(admet41_rows).drop_duplicates(["target", "compound_name", "endpoint_id"]).to_csv(DATA_DIR / "supp_s2_admet41_atlas.csv", index=False)

    # --- D. Main2 Panel D: Pocket Residue Contact Fingerprints (TGFBR1 3TZM & PPARA 2P54) ---
    contact_rows = []
    for sym in ("TGFBR1", "PPARA", "NR3C2", "JAK2"):
        res = screen_res[sym]
        # 1. Native co-crystal contacts
        for c in res.get("cocrystal_contacts") or []:
            contact_rows.append({
                "target": sym,
                "pdb_id": res["pdb_id"],
                "compound_name": f"CoCrystal ({res['redock_gate'].get('cocrystal_resname')})",
                "role": "Co-Crystal",
                "residue": c["residue"],
                "resseq": c["resseq"],
                "min_dist": c["min_dist"],
                "interaction_type": c["interaction_types"][0] if c["interaction_types"] else "vdw_contact",
            })
        # 2. Primary clinical reference drug
        for r in res["comparison"]["reference_benchmarks"][:1]:
            for c in (r.get("docking") or {}).get("predicted_contacts") or []:
                contact_rows.append({
                    "target": sym,
                    "pdb_id": res["pdb_id"],
                    "compound_name": f"{r['compound_name']} (Ref)",
                    "role": "Reference",
                    "residue": c["residue"],
                    "resseq": c["resseq"],
                    "min_dist": c["min_dist"],
                    "interaction_type": c["interaction_types"][0] if c["interaction_types"] else "vdw_contact",
                })
        # 3. Top 3 safe Tier 1/2 leads
        top_leads = [
            h for h in res["comparison"]["hits"]
            if h["evidence_tier"] in (0, 1)
            and not bool((h.get("computational_binding_hypothesis") or {}).get("has_steric_clash"))
            and ((h.get("computational_binding_hypothesis") or {}).get("vina_affinity_kcal_mol") or 0) <= -7.5
            and ((h.get("computational_binding_hypothesis") or {}).get("ligand_efficiency") or 0) >= 0.28
        ][:3]
        if len(top_leads) < 3:
            top_leads = [
                h for h in res["comparison"]["hits"]
                if h["evidence_tier"] in (0, 1) and not bool((h.get("computational_binding_hypothesis") or {}).get("has_steric_clash"))
            ][:3]
        for h in top_leads:
            for c in (h.get("computational_binding_hypothesis") or {}).get("predicted_contacts") or []:
                contact_rows.append({
                    "target": sym,
                    "pdb_id": res["pdb_id"],
                    "compound_name": h["compound_name"],
                    "role": "Lead",
                    "residue": c["residue"],
                    "resseq": c["resseq"],
                    "min_dist": c["min_dist"],
                    "interaction_type": c["interaction_types"][0] if c["interaction_types"] else "vdw_contact",
                })
    pd.DataFrame(contact_rows).to_csv(DATA_DIR / "main2_panel_d_pocket_contacts.csv", index=False)

    # --- E. Main2 Panel E: Novel Murcko Scaffold Me-Better Pairs + RDKit 2D PNGs ---
    mebetter_rows = []
    for sym, res in screen_res.items():
        refs = res["comparison"]["reference_benchmarks"]
        if not refs:
            continue
        r0 = refs[0]
        r_dock = r0.get("docking") or {}
        r_td = ((r0.get("tdiki") or {}).get("renal_injury_prediction") or {}).get("tdiki_struct")
        r_eps = ((r0.get("admet") or {}).get("endpoints") or {})
        r_ps = ((r0.get("admet") or {}).get("physchem_alerts") or {})

        # Find best novel-scaffold lead with lowest safety risk & strong LE
        cands = [
            h for h in res["comparison"]["hits"]
            if h["evidence_tier"] in (0, 1)
            and (h.get("reference_comparisons") or [{}])[0].get("novel_murcko_scaffold") is True
            and ((h.get("reference_comparisons") or [{}])[0].get("ecfp4_tanimoto") or 1.0) < 0.6
            and not bool((h.get("computational_binding_hypothesis") or {}).get("has_steric_clash"))
            and ((h.get("computational_binding_hypothesis") or {}).get("vina_affinity_kcal_mol") or 0) <= -8.0
            and ((h.get("computational_binding_hypothesis") or {}).get("ligand_efficiency") or 0) >= 0.30
        ]
        if not cands:
            cands = [
                h for h in res["comparison"]["hits"]
                if h["evidence_tier"] in (0, 1)
                and (h.get("reference_comparisons") or [{}])[0].get("novel_murcko_scaffold") is True
                and ((h.get("reference_comparisons") or [{}])[0].get("ecfp4_tanimoto") or 1.0) < 0.6
                and not bool((h.get("computational_binding_hypothesis") or {}).get("has_steric_clash"))
            ]
        if not cands:
            cands = [h for h in res["comparison"]["hits"] if h["evidence_tier"] in (0, 1)][:1]
        if not cands:
            continue
        lead = cands[0]
        l_dock = lead.get("computational_binding_hypothesis") or {}
        l_td = ((lead.get("renal_safety_and_transporters") or {}).get("renal_injury_prediction") or {}).get("tdiki_struct")
        l_eps = ((lead.get("general_admet") or {}).get("endpoints") or {})
        l_ps = ((lead.get("general_admet") or {}).get("physchem_alerts") or {})
        rc0 = (lead.get("reference_comparisons") or [{}])[0]

        lead_png = STRUCT_DIR / f"{sym}_lead.png"
        ref_png = STRUCT_DIR / f"{sym}_ref.png"
        render_2d_mol_png(lead["canonical_smiles"], lead_png, highlight_murcko=True)
        render_2d_mol_png(r0["canonical_smiles"], ref_png, highlight_murcko=True)

        def _epv(eps_d, k):
            return (eps_d.get(k) or {}).get("value")

        mebetter_rows.append({
            "target": sym,
            "pdb_id": res["pdb_id"],
            "lead_name": lead["compound_name"],
            "lead_id": lead["compound_id"],
            "lead_smiles": lead["canonical_smiles"],
            "lead_png": str(lead_png.relative_to(OUT_DIR)),
            "ref_name": r0["compound_name"],
            "ref_id": r0["compound_id"],
            "ref_smiles": r0["canonical_smiles"],
            "ref_png": str(ref_png.relative_to(OUT_DIR)),
            "ecfp4_tanimoto": rc0.get("ecfp4_tanimoto"),
            "verdict": lead["me_better_verdict"],
            "lead_vina": l_dock.get("vina_affinity_kcal_mol"),
            "ref_vina": r_dock.get("vina_affinity_kcal_mol"),
            "lead_le": l_dock.get("ligand_efficiency"),
            "ref_le": r_dock.get("ligand_efficiency"),
            "delta_le": round(float(l_dock.get("ligand_efficiency") or 0) - float(r_dock.get("ligand_efficiency") or 0), 4),
            "lead_tdiki": l_td,
            "ref_tdiki": r_td,
            "delta_tdiki_reduction": round(float(r_td or 0) - float(l_td or 0), 4),
            "delta_herg_reduction": round(float(_epv(r_eps, "hERG") or 0) - float(_epv(l_eps, "hERG") or 0), 4),
            "delta_dili_reduction": round(float(_epv(r_eps, "DILI") or 0) - float(_epv(l_eps, "DILI") or 0), 4),
            "delta_cyp3a4_reduction": round(float(_epv(r_eps, "CYP3A4_Veith") or 0) - float(_epv(l_eps, "CYP3A4_Veith") or 0), 4),
            "delta_solubility_gain": round(float(_epv(l_eps, "Solubility_AqSolDB") or 0) - float(_epv(r_eps, "Solubility_AqSolDB") or 0), 4),
            "lead_qed": l_ps.get("qed"),
            "ref_qed": r_ps.get("qed"),
            "lead_sa": l_ps.get("sa_score"),
            "ref_sa": r_ps.get("sa_score"),
            "lead_rtps": lead.get("rtps_cohort"),
        })
    pd.DataFrame(mebetter_rows).to_csv(DATA_DIR / "main2_panel_e_mebetter_deltas.csv", index=False)

    # --- F. Supp S1-A: Full Chemical Space Comparison (21,299 LINCS vs ChEMBL Clinical Drugs) ---
    cref = pd.read_parquet(ROOT / "store" / "annotations" / "clinical_reference_drugs.parquet")
    cref_sub = cref[cref["canonical_smiles"].notna() & cref["max_clinical_phase"].isin([1, 2, 3, 4])].drop_duplicates("inchikey14").sample(n=min(3000, len(cref)), random_state=SEED)
    lincs_sub = comp[comp["canonical_smiles"].notna()].drop_duplicates("inchikey14").sample(n=min(3000, len(comp)), random_state=SEED)
    chem_rows = []
    for grp_lbl, df_src in (("LINCS Perturbation Library", lincs_sub), ("ChEMBL Clinical Drugs", cref_sub)):
        for r in df_src.itertuples(index=False):
            ps = compute_physchem_and_alerts(str(r.canonical_smiles))
            if ps.get("status") != "ok":
                continue
            chem_rows.append({
                "cohort": grp_lbl,
                "mw": ps["mw"],
                "logp": ps["logp"],
                "tpsa": ps["tpsa"],
                "qed": ps["qed"],
                "fraction_csp3": ps["fraction_csp3"],
                "sa_score": ps["sa_score"],
                "lipinski_violations": ps["lipinski_violations"],
                "pains_count": ps["pains_count"],
            })
    pd.DataFrame(chem_rows).to_csv(DATA_DIR / "supp_s1_chem_space.csv", index=False)

    # --- G. Supp S1-B: Coarse vs Refined Vina Convergence & Steric Clash Audit ---
    cr_rows = []
    for sym, res in screen_res.items():
        # Read coarse pdbqt affinities directly from runs/screen_{sym}/docking/coarse vs refined
        ddir = RUNS_DIR / f"screen_{sym}" / "docking"
        # Map from comparison hits
        for h in res["comparison"]["hits"]:
            dock = h["computational_binding_hypothesis"] or {}
            ref_aff = dock.get("vina_affinity_kcal_mol")
            if ref_aff is None:
                continue
            # Also read coarse log/pdbqt if available
            cid_safe = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in h["compound_id"])
            cpq = ddir / "coarse" / f"{cid_safe}_out.pdbqt"
            coarse_aff = np.nan
            if cpq.exists():
                for ln in cpq.read_text(errors="ignore").splitlines():
                    if ln.startswith("REMARK VINA RESULT:"):
                        coarse_aff = float(ln.split()[3])
                        break
            cr_rows.append({
                "target": sym,
                "compound_id": h["compound_id"],
                "coarse_affinity": coarse_aff,
                "refined_affinity": float(ref_aff),
                "min_heavy_atom_dist": dock.get("min_heavy_atom_dist"),
                "has_steric_clash": bool(dock.get("has_steric_clash")),
            })
    pd.DataFrame(cr_rows).to_csv(DATA_DIR / "supp_s1_coarse_vs_refined.csv", index=False)

    # --- H. Supp S2-B: RTPS & CG-MetaFormer Showcase Leads Systemic ADMET Audit ---
    showcase_names = [
        "vorinostat", "romidepsin", "bardoxolone-methyl", "pirfenidone", "metformin",
        "triptolide", "homoharringtonine", "ganetespib", "tamoxifen", "budesonide",
        "noscapine", "galantamine", "levalbuterol", "tamsulosin", "fenofibrate",
        "tacrolimus", "cyclosporin-a", "sirolimus",
    ]
    comp_nl = comp.assign(nl=comp["pert_iname"].fillna("").str.lower().str.strip())
    sh_recs = []
    for nm in showcase_names:
        m = comp_nl[comp_nl["nl"] == nm].sort_values("n_sigs", ascending=False)
        if m.empty or pd.isna(m.iloc[0]["canonical_smiles"]):
            continue
        r0 = m.iloc[0]
        sh_recs.append({
            "compound_id": r0["pert_id"],
            "compound_name": r0["pert_iname"],
            "smiles": r0["canonical_smiles"],
            "canonical_smiles": r0["canonical_smiles"],
            "moa": r0["moa"],
            "clinical_phase": r0["clinical_phase"],
            "tdiki_prob": r0["tdiki_prob"],
            "tdiki_tier": r0["tdiki_tier"],
        })
    sh_ad = score_admet_batch(sh_recs, workers=4, timeout=300)
    sh_ad_map = {r["compound_id"]: r for r in sh_ad["records"]}
    sh_rows = []
    dkd_rtps = cohort_rtps_maps["DKD_tub"]
    for rec in sh_recs:
        cid = rec["compound_id"]
        ad = sh_ad_map.get(cid, {})
        eps = ad.get("endpoints") or {}
        ps = ad.get("physchem_alerts") or {}
        sh_rows.append({
            "compound_id": cid,
            "compound_name": rec["compound_name"],
            "moa": rec["moa"],
            "clinical_phase": rec["clinical_phase"],
            "rtps_dkd_tub": round(float(dkd_rtps.get(cid, np.nan)), 2),
            "tdiki_prob": round(float(rec["tdiki_prob"] or 0.5), 4),
            "tdiki_tier": rec["tdiki_tier"],
            "hERG": (eps.get("hERG") or {}).get("value"),
            "DILI": (eps.get("DILI") or {}).get("value"),
            "AMES": (eps.get("AMES") or {}).get("value"),
            "ClinTox": (eps.get("ClinTox") or {}).get("value"),
            "CYP3A4": (eps.get("CYP3A4_Veith") or {}).get("value"),
            "Bioavailability": (eps.get("Bioavailability_Ma") or {}).get("value"),
            "Solubility": (eps.get("Solubility_AqSolDB") or {}).get("value"),
            "QED": ps.get("qed"),
            "SA_Score": ps.get("sa_score"),
            "pains_count": ps.get("pains_count"),
        })
    pd.DataFrame(sh_rows).to_csv(DATA_DIR / "supp_s2_rtps_cgmeta_audit.csv", index=False)

    # --- I. Supp S2-D: Multi-Target Summary Table ---
    sum_rows = []
    for sym, res in screen_res.items():
        hits = res["comparison"]["hits"]
        refs = res["comparison"]["reference_benchmarks"]
        top0 = hits[0] if hits else {}
        d0 = top0.get("computational_binding_hypothesis") or {}
        t0 = ((top0.get("renal_safety_and_transporters") or {}).get("renal_injury_prediction") or {})
        sum_rows.append({
            "target": sym,
            "pdb_id": res["pdb_id"],
            "cohort": res["cohort"],
            "direction": res["target_context"].get("disease_therapeutic_direction"),
            "redock_rmsd": res["redock_gate"].get("rmsd_angstrom"),
            "n_screened": len(hits),
            "n_tier1": sum(1 for h in hits if h["evidence_tier"] == 0),
            "n_tier2": sum(1 for h in hits if h["evidence_tier"] == 1),
            "n_tier3": sum(1 for h in hits if h["evidence_tier"] == 2),
            "n_tier4_disqualified": sum(1 for h in hits if h["evidence_tier"] == 3),
            "n_references": len(refs),
            "top_lead": top0.get("compound_name"),
            "top_lead_vina": d0.get("vina_affinity_kcal_mol"),
            "top_lead_le": d0.get("ligand_efficiency"),
            "top_lead_tdiki": t0.get("tdiki_struct"),
            "top_lead_verdict": top0.get("me_better_verdict"),
        })
    pd.DataFrame(sum_rows).to_csv(DATA_DIR / "supp_s2_multitarget_summary.csv", index=False)
    print("=== ALL EXPORTS COMPLETE ===")


def main() -> None:
    store = get_store()
    export_panel_m1_a(store)
    export_panel_m1_b(store)
    export_panel_m1_c()
    export_panel_m1_d(store)
    export_panel_m1_e_loeuf()
    libs = build_flagship_libraries(store)
    screen_res = run_flagship_screening(store, libs)
    export_screening_tables_and_structures(store, screen_res)


if __name__ == "__main__":
    main()
