"""Protein structure preparation, AlphaFold pLDDT/PAE & metal gates, fpocket, and Vina docking."""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import urllib.request
from typing import Any

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign

ROOT = Path(__file__).resolve().parents[3]
CADD_BIN = Path(os.environ.get("NEPHRO_CADD_BIN", "/public/home/dongb/miniforge3/envs/nephro_cadd/bin"))

STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "HID", "HIE", "HIP", "CYX", "MSE",
}
SOLVENT_AND_BUFFERS = {
    "HOH", "WAT", "DOD", "SO4", "PO4", "GOL", "EDO", "PEG", "PGE", "MPD",
    "ACT", "ACE", "CL", "NA", "K", "BR", "IOD", "DMS", "FMT", "TRS", "MES",
    "HEPES", "CIT", "TAR", "NO3", "NH4", "BCT",
}
METALS_AND_COFACTORS = {
    "MG", "ZN", "FE", "FE2", "MN", "CA", "CU", "CO", "NI", "MO", "V",
    "HEM", "HEC", "FAD", "FMN", "NAD", "NAP", "NDP", "ATP", "ADP", "GTP",
    "GDP", "SAM", "SAH", "PLP", "TPP", "COA",
}


def _cadd_env() -> dict[str, str]:
    env = os.environ.copy()
    env["PATH"] = f"{CADD_BIN}:{env.get('PATH', '')}"
    return env


def _run_cmd(argv: list[str], cwd: Path | None = None, timeout: int = 120) -> subprocess.CompletedProcess:
    exe = argv[0]
    if not Path(exe).is_absolute() and (CADD_BIN / exe).exists():
        argv = [str(CADD_BIN / exe)] + list(argv[1:])
    return subprocess.run(
        argv,
        cwd=str(cwd) if cwd else None,
        env=_cadd_env(),
        capture_output=True,
        text=True,
        timeout=timeout,
        check=False,
    )


def get_cadd_tool_versions() -> dict[str, str]:
    versions: dict[str, str] = {}
    for tool, args in (
        ("vina", ["vina", "--version"]),
        ("fpocket", ["fpocket", "-h"]),
        ("obabel", ["obabel", "-V"]),
        ("mk_prepare_ligand", ["mk_prepare_ligand.py", "--help"]),
    ):
        try:
            cp = _run_cmd(args, timeout=15)
            out = (cp.stdout or cp.stderr or "").strip().splitlines()
            versions[tool] = out[0][:120] if out else f"rc={cp.returncode}"
        except Exception as exc:
            versions[tool] = f"missing:{exc}"
    return versions


def _http_get_text(url: str, timeout: int = 30) -> str:
    cp = subprocess.run(
        ["curl", "-4", "-fsSL", "--max-time", str(timeout), "-A", "RenalKB/2.0", url],
        capture_output=True, text=True, timeout=timeout + 5, check=False,
    )
    if cp.returncode == 0 and cp.stdout:
        return cp.stdout
    req = urllib.request.Request(url, headers={"User-Agent": "RenalKB/2.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def fetch_rcsb_pdb(pdb_id: str, out_dir: Path, allow_network: bool = False) -> Path:
    pid = pdb_id.strip().upper()
    out_path = out_dir / f"{pid}.pdb"
    if out_path.exists() and out_path.stat().st_size > 200:
        return out_path
    if not allow_network:
        raise PermissionError(f"PDB {pid} not cached locally and allow_network=False")
    url = f"https://files.rcsb.org/download/{pid}.pdb"
    out_dir.mkdir(parents=True, exist_ok=True)
    data = _http_get_text(url, timeout=30)
    if "ATOM" not in data:
        raise ValueError(f"Downloaded PDB {pid} contains no ATOM records")
    out_path.write_text(data, encoding="utf-8")
    return out_path


def fetch_alphafold_structure(uniprot_id: str, out_dir: Path, allow_network: bool = False) -> tuple[Path, Path | None]:
    uid = uniprot_id.strip().upper()
    pdb_path = out_dir / f"AF-{uid}.pdb"
    pae_path = out_dir / f"AF-{uid}_pae.json"
    if pdb_path.exists() and pdb_path.stat().st_size > 200:
        return pdb_path, (pae_path if pae_path.exists() else None)
    if not allow_network:
        raise PermissionError(f"AlphaFold model for {uid} not cached locally and allow_network=False")
    api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{uid}"
    out_dir.mkdir(parents=True, exist_ok=True)
    entries = json.loads(_http_get_text(api_url, timeout=30))
    if not entries:
        raise LookupError(f"No AlphaFold prediction found for UniProt {uid}")
    e0 = entries[0]
    pdb_url = e0.get("pdbUrl")
    pae_url = e0.get("paeDocUrl")
    if not pdb_url:
        raise LookupError(f"AlphaFold API returned no pdbUrl for {uid}")
    pdb_path.write_text(_http_get_text(pdb_url, timeout=45), encoding="utf-8")
    saved_pae = None
    if pae_url:
        try:
            pae_path.write_text(_http_get_text(pae_url, timeout=45), encoding="utf-8")
            saved_pae = pae_path
        except Exception:
            saved_pae = None
    return pdb_path, saved_pae


def _load_pae_matrix(pae_path: Path | None) -> np.ndarray | None:
    if not pae_path or not pae_path.exists():
        return None
    try:
        data = json.loads(pae_path.read_text(encoding="utf-8"))
        if isinstance(data, list) and data:
            data = data[0]
        if "predicted_aligned_error" in data:
            return np.asarray(data["predicted_aligned_error"], dtype=np.float32)
        if "pae" in data:
            return np.asarray(data["pae"], dtype=np.float32)
    except Exception:
        return None
    return None


def inspect_and_prepare_receptor(
    pdb_path: Path,
    work_dir: Path,
    chain_id: str | None = None,
    is_alphafold: bool = False,
    pae_path: Path | None = None,
    pocket_center: list[float] | None = None,
    allow_cofactor_strip: bool = False,
) -> dict[str, Any]:
    """Audit chain, missing backbone gaps, metals/cofactors, and prepare clean PDB + PDBQT."""
    if pdb_path.suffix.lower() in {".cif", ".mmcif"}:
        return {
            "status": "blocked",
            "reason": "mmcif_conversion_not_verified_use_pdb",
        }
    from Bio.PDB import PDBParser
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("rec", str(pdb_path))
    model = struct[0]
    chains = [c.id for c in model.get_chains()]
    if not chains:
        return {"status": "blocked", "reason": "empty_pdb_no_chains"}
    target_chain = chain_id if (chain_id and chain_id in chains) else chains[0]
    if chain_id and chain_id not in chains:
        return {"status": "blocked", "reason": f"requested_chain_missing:{chain_id}; available={chains}"}

    chain = model[target_chain]
    protein_residues = []
    het_ligands = []
    metals_cofactors = []

    for res in chain.get_residues():
        rname = res.get_resname().strip().upper()
        hetflag = res.id[0]
        if hetflag == " " and rname in STANDARD_AA:
            protein_residues.append(res)
        elif rname in SOLVENT_AND_BUFFERS:
            continue
        elif rname in METALS_AND_COFACTORS or (len(rname) <= 3 and hetflag.startswith("H_") and len(list(res.get_atoms())) <= 2):
            coords = np.mean([a.get_coord() for a in res.get_atoms()], axis=0)
            metals_cofactors.append({
                "resname": rname,
                "resseq": int(res.id[1]),
                "center": [round(float(x), 3) for x in coords],
                "n_atoms": len(list(res.get_atoms())),
            })
        elif hetflag.startswith("H_"):
            atoms = list(res.get_atoms())
            heavy = [a for a in atoms if a.element.strip().upper() != "H"]
            if len(heavy) >= 6:
                coords = np.mean([a.get_coord() for a in heavy], axis=0)
                het_ligands.append({
                    "resname": rname,
                    "resseq": int(res.id[1]),
                    "chain": target_chain,
                    "n_heavy": len(heavy),
                    "center": [round(float(x), 3) for x in coords],
                })

    if len(protein_residues) < 30:
        return {"status": "blocked", "reason": f"insufficient_protein_residues:{len(protein_residues)}"}

    # Check backbone breaks (CA-CA > 4.5 A)
    gaps = []
    prev_ca = None
    prev_seq = None
    for res in protein_residues:
        if "CA" not in res:
            continue
        ca = res["CA"].get_coord()
        seq = int(res.id[1])
        if prev_ca is not None and seq == prev_seq + 1:
            pass
        if prev_ca is not None and (seq > prev_seq + 1 or float(np.linalg.norm(ca - prev_ca)) > 4.5):
            gaps.append({
                "from_res": prev_seq,
                "to_res": seq,
                "mid_coord": [round(float(x), 3) for x in (0.5 * (ca + prev_ca))],
            })
        prev_ca = ca
        prev_seq = seq

    # Check metals/cofactors near pocket_center (or co-crystal ligand center)
    check_center = pocket_center or (het_ligands[0]["center"] if het_ligands else None)
    blocking_metals = []
    pocket_gaps = []
    if check_center is not None:
        cc = np.asarray(check_center, dtype=np.float32)
        for mc in metals_cofactors:
            dist = float(np.linalg.norm(np.asarray(mc["center"]) - cc))
            if dist <= 10.0:
                blocking_metals.append({**mc, "dist_to_pocket": round(dist, 2)})
        for gp in gaps:
            dist = float(np.linalg.norm(np.asarray(gp["mid_coord"]) - cc))
            if dist <= 10.0:
                pocket_gaps.append({**gp, "dist_to_pocket": round(dist, 2)})

    if blocking_metals and not allow_cofactor_strip:
        return {
            "status": "blocked",
            "reason": "receptor_requires_manual_prep:unparameterized_metal_or_cofactor_in_pocket",
            "blocking_metals": blocking_metals,
            "chains": chains,
            "selected_chain": target_chain,
        }

    # Write protein-only clean PDB (selected chain, standard AA only, altloc A/first)
    work_dir.mkdir(parents=True, exist_ok=True)
    clean_pdb = work_dir / "receptor_clean.pdb"
    clean_lines = []
    with open(pdb_path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("ATOM  "):
                ch = line[21].strip() or chains[0]
                rname = line[17:20].strip().upper()
                alt = line[16]
                if ch == target_chain and rname in STANDARD_AA and alt in (" ", "A", "1"):
                    if alt != " ":
                        line = line[:16] + " " + line[17:]
                    clean_lines.append(line)
            elif line.startswith("TER"):
                if clean_lines and not clean_lines[-1].startswith("TER"):
                    clean_lines.append("TER\n")
    clean_lines.append("END\n")
    clean_pdb.write_text("".join(clean_lines), encoding="utf-8")

    # Prepare receptor PDBQT via obabel (reliable on clean standard-AA PDB; fallback/verify)
    rec_pdbqt = work_dir / "receptor.pdbqt"
    cp_rec = _run_cmd(
        ["obabel", str(clean_pdb), "-O", str(rec_pdbqt), "-xr", "-p", "7.4"],
        cwd=work_dir,
        timeout=60,
    )
    if cp_rec.returncode != 0 or not rec_pdbqt.exists() or rec_pdbqt.stat().st_size < 100:
        return {
            "status": "blocked",
            "reason": f"receptor_pdbqt_prep_failed:{cp_rec.stderr[:240]}",
        }

    pae_mat = _load_pae_matrix(pae_path) if is_alphafold else None
    return {
        "status": "ready",
        "chains": chains,
        "selected_chain": target_chain,
        "n_protein_residues": len(protein_residues),
        "het_ligands": het_ligands,
        "metals_cofactors": metals_cofactors,
        "blocking_metals": blocking_metals,
        "backbone_gaps_total": len(gaps),
        "pocket_backbone_gaps": pocket_gaps,
        "is_alphafold": is_alphafold,
        "has_pae": pae_mat is not None,
        "clean_pdb": str(clean_pdb),
        "receptor_pdbqt": str(rec_pdbqt),
        "pae_path": str(pae_path) if pae_path else None,
    }


def _evaluate_pocket_local_quality(
    clean_pdb: Path,
    center: list[float],
    radius: float = 10.0,
    is_alphafold: bool = False,
    pae_mat: np.ndarray | None = None,
) -> dict[str, Any]:
    # Parse ATOM records directly so quality checks work in minimal API/test envs without biopython.
    res_atoms: dict[tuple[str, int, str], list[tuple[list[float], float]]] = {}
    with open(clean_pdb, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith("ATOM  ") or len(line) < 66:
                continue
            ch = line[21].strip() or "A"
            rname = line[17:20].strip()
            try:
                rseq = int(line[22:26].strip())
                xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
                bfac = float(line[60:66])
            except ValueError:
                continue
            res_atoms.setdefault((ch, rseq, rname), []).append((xyz, bfac))

    cc = np.asarray(center, dtype=np.float32)
    lining = []
    bfactors = []
    res_indices = []
    for (ch, rseq, rname), items in res_atoms.items():
        coords = np.array([x[0] for x in items], dtype=np.float32)
        if float(np.min(np.linalg.norm(coords - cc, axis=1))) <= radius:
            lining.append(f"{ch}:{rname}:{rseq}")
            bfactors.append(float(np.mean([x[1] for x in items])))
            res_indices.append(rseq - 1)

    out: dict[str, Any] = {
        "lining_residues": lining,
        "n_lining_residues": len(lining),
    }
    if not is_alphafold:
        out["quality_status"] = "experimental_or_user_structure"
        out["mean_plddt"] = None
        out["min_plddt"] = None
        out["max_cross_pae"] = None
        return out

    mean_p = float(np.mean(bfactors)) if bfactors else 0.0
    min_p = float(np.min(bfactors)) if bfactors else 0.0
    frac_low = float(np.mean([b < 70.0 for b in bfactors])) if bfactors else 1.0
    max_pae = None
    if pae_mat is not None and len(res_indices) >= 2:
        valid_idx = [idx for idx in res_indices if 0 <= idx < pae_mat.shape[0]]
        if len(valid_idx) >= 2:
            sub_pae = pae_mat[np.ix_(valid_idx, valid_idx)]
            max_pae = round(float(np.max(sub_pae)), 2)

    q_status = "trusted_local_alphafold"
    if mean_p < 70.0 or frac_low > 0.40:
        q_status = "low_confidence_local_plddt"
    elif max_pae is not None and max_pae > 12.0:
        q_status = "uncertain_cross_domain_pae"

    out.update({
        "mean_plddt": round(mean_p, 2),
        "min_plddt": round(min_p, 2),
        "frac_plddt_lt70": round(frac_low, 3),
        "max_cross_pae": max_pae,
        "quality_status": q_status,
    })
    return out


def detect_pockets_fpocket(
    receptor_info: dict[str, Any],
    work_dir: Path,
    max_pockets: int = 5,
) -> list[dict[str, Any]]:
    """Run fpocket on cleaned receptor and attach local quality & druggability hypothesis."""
    work_dir.mkdir(parents=True, exist_ok=True)
    clean_pdb = Path(receptor_info["clean_pdb"])
    fp_pdb = work_dir / "fpocket_in.pdb"
    fp_pdb.write_text(clean_pdb.read_text(encoding="utf-8"), encoding="utf-8")
    cp = _run_cmd(["fpocket", "-f", fp_pdb.name], cwd=work_dir, timeout=120)
    out_dir = work_dir / f"{fp_pdb.stem}_out"
    info_file = out_dir / f"{fp_pdb.stem}_info.txt"
    if cp.returncode != 0 or not info_file.exists():
        raise RuntimeError(f"fpocket failed (rc={cp.returncode}): {cp.stderr[:240]}")

    text = info_file.read_text(encoding="utf-8", errors="replace")
    blocks = re.split(r"Pocket\s+(\d+)\s*:", text)
    pae_mat = _load_pae_matrix(Path(receptor_info["pae_path"])) if receptor_info.get("pae_path") else None

    pockets: list[dict[str, Any]] = []
    for i in range(1, len(blocks), 2):
        pid = int(blocks[i])
        body = blocks[i + 1]
        metrics: dict[str, float] = {}
        for line in body.splitlines():
            if ":" in line:
                k, v = line.split(":", 1)
                try:
                    metrics[k.strip()] = float(v.strip())
                except ValueError:
                    pass
        atm_pdb = out_dir / "pockets" / f"pocket{pid}_atm.pdb"
        if not atm_pdb.exists():
            continue
        coords = []
        for ln in atm_pdb.read_text(encoding="utf-8", errors="replace").splitlines():
            if ln.startswith(("ATOM  ", "HETATM")):
                coords.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
        if not coords:
            continue
        arr = np.asarray(coords, dtype=np.float32)
        center = [round(float(x), 3) for x in np.mean(arr, axis=0)]
        span = np.max(arr, axis=0) - np.min(arr, axis=0)
        box = [round(float(min(30.0, max(20.0, s + 10.0))), 2) for s in span]

        lqual = _evaluate_pocket_local_quality(
            clean_pdb,
            center,
            radius=10.0,
            is_alphafold=bool(receptor_info.get("is_alphafold")),
            pae_mat=pae_mat,
        )
        drug_score = metrics.get("Druggability Score")
        fp_score = metrics.get("Score")
        vol = metrics.get("Volume")
        hydro = metrics.get("Hydrophobicity score")
        polar_sasa = metrics.get("Polar SASA")

        hyp = "undruggable_or_low_confidence"
        if lqual["quality_status"] in {"experimental_or_user_structure", "trusted_local_alphafold"}:
            if drug_score is not None and drug_score >= 0.5:
                hyp = "candidate_druggable_hypothesis"
            elif drug_score is not None and drug_score >= 0.25:
                hyp = "borderline_pocket_hypothesis"
            else:
                hyp = "low_druggability_score_cavity"

        pockets.append({
            "pocket_id": f"P{pid}",
            "rank": pid,
            "center": center,
            "box_size": box,
            "fpocket_raw_score": fp_score,
            "fpocket_druggability_score": drug_score,
            "volume": vol,
            "hydrophobicity_score": hydro,
            "polar_sasa": polar_sasa,
            "local_quality": lqual,
            "pocket_classification": "candidate_binding_pocket",
            "druggability_hypothesis": hyp,
        })

    # Prioritize trusted quality & druggability score
    pockets.sort(
        key=lambda p: (
            p["local_quality"]["quality_status"] in {"experimental_or_user_structure", "trusted_local_alphafold"},
            float(p.get("fpocket_druggability_score") or 0.0),
            float(p.get("fpocket_raw_score") or 0.0),
        ),
        reverse=True,
    )
    return pockets[:max_pockets]


def _protonate_ph74_deterministic(smiles: str, work_dir: Path) -> str:
    """Deterministic pH 7.4 dominant protonation via dimorphite_dl (with obabel fallback)."""
    try:
        from dimorphite_dl import protonate_smiles  # noqa: E402
        prots = protonate_smiles(smiles, ph_min=7.4, ph_max=7.4, precision=0.5, max_variants=4)
        if prots:
            # Prefer variant closest to neutral/expected formal charge deterministically (sorted)
            return sorted(prots, key=lambda s: (abs(Chem.GetFormalCharge(Chem.MolFromSmiles(s))) if Chem.MolFromSmiles(s) else 9, s))[0]
    except Exception:
        pass
    try:
        cp = _run_cmd(["obabel", f"-:{smiles}", "-osmi", "-p", "7.4"], cwd=work_dir, timeout=15)
        if cp.returncode == 0 and cp.stdout.strip():
            tok = cp.stdout.strip().splitlines()[0].split()[0]
            if Chem.MolFromSmiles(tok) is not None:
                return tok
    except Exception:
        pass
    return smiles


def prepare_ligand_pdbqt(
    smiles: str,
    lig_id: str,
    work_dir: Path,
    seed: int = 20261119,
    protonate_ph74: bool = True,
) -> tuple[Path | None, Chem.Mol | None, str | None]:
    """Generate 3D conformer and Meeko PDBQT (with obabel fallback)."""
    work_dir.mkdir(parents=True, exist_ok=True)
    prot_smi = _protonate_ph74_deterministic(smiles, work_dir) if protonate_ph74 else smiles
    mol = Chem.MolFromSmiles(prot_smi) or Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, None, "invalid_smiles"
    mol_h = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.enforceChirality = True
    cid = AllChem.EmbedMolecule(mol_h, params)
    if cid < 0:
        params.useRandomCoords = True
        cid = AllChem.EmbedMolecule(mol_h, params)
    if cid < 0:
        return None, None, "conformer_embed_failed"
    try:
        if AllChem.MMFFHasAllMoleculeParams(mol_h):
            AllChem.MMFFOptimizeMolecule(mol_h, maxIters=200)
        else:
            AllChem.UFFOptimizeMolecule(mol_h, maxIters=200)
    except Exception:
        pass

    sdf_path = work_dir / f"{lig_id}.sdf"
    pdbqt_path = work_dir / f"{lig_id}.pdbqt"
    w = Chem.SDWriter(str(sdf_path))
    mol_h.SetProp("_Name", lig_id)
    w.write(mol_h)
    w.close()

    cp = _run_cmd(["mk_prepare_ligand.py", "-i", str(sdf_path), "-o", str(pdbqt_path)], cwd=work_dir, timeout=30)
    if cp.returncode == 0 and pdbqt_path.exists() and pdbqt_path.stat().st_size > 20:
        return pdbqt_path, mol_h, None

    cp2 = _run_cmd(["obabel", str(sdf_path), "-O", str(pdbqt_path)], cwd=work_dir, timeout=30)
    if cp2.returncode == 0 and pdbqt_path.exists() and pdbqt_path.stat().st_size > 20:
        return pdbqt_path, mol_h, None
    return None, None, f"pdbqt_prep_failed:{cp.stderr[:160]}"


def _extract_cocrystal_ligand(pdb_path: Path, chain_id: str, resname: str, resseq: int, out_pdb: Path) -> Path:
    lines = []
    with open(pdb_path, encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("HETATM"):
                ch = ln[21].strip() or chain_id
                rn = ln[17:20].strip().upper()
                rs = int(ln[22:26].strip())
                alt = ln[16]
                if ch == chain_id and rn == resname.upper() and rs == resseq and alt in (" ", "A", "1"):
                    lines.append(ln)
    lines.append("END\n")
    out_pdb.write_text("".join(lines), encoding="utf-8")
    return out_pdb


def _pdbqt_to_sdf(pdbqt_path: Path, out_sdf: Path) -> Path | None:
    cp = _run_cmd(["obabel", str(pdbqt_path), "-O", str(out_sdf)], timeout=30)
    if cp.returncode == 0 and out_sdf.exists() and out_sdf.stat().st_size > 20:
        return out_sdf
    return None


def _parse_vina_scores(pdbqt_path: Path) -> list[float]:
    scores = []
    if not pdbqt_path.exists():
        return scores
    for ln in pdbqt_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if ln.startswith("REMARK VINA RESULT:"):
            parts = ln.split()
            if len(parts) >= 4:
                try:
                    scores.append(float(parts[3]))
                except ValueError:
                    pass
    return scores


def run_vina_docking_single(
    rec_pdbqt: Path,
    lig_pdbqt: Path,
    out_pdbqt: Path,
    center: list[float],
    box_size: list[float],
    exhaustiveness: int = 8,
    num_modes: int = 5,
    cpu: int = 1,
    seed: int = 20261119,
    timeout: int = 180,
) -> dict[str, Any]:
    cp = _run_cmd(
        [
            "vina",
            "--receptor", str(rec_pdbqt),
            "--ligand", str(lig_pdbqt),
            "--center_x", str(center[0]),
            "--center_y", str(center[1]),
            "--center_z", str(center[2]),
            "--size_x", str(box_size[0]),
            "--size_y", str(box_size[1]),
            "--size_z", str(box_size[2]),
            "--exhaustiveness", str(exhaustiveness),
            "--num_modes", str(num_modes),
            "--cpu", str(cpu),
            "--seed", str(seed),
            "--out", str(out_pdbqt),
        ],
        timeout=timeout,
    )
    scores = _parse_vina_scores(out_pdbqt)
    if cp.returncode != 0 or not scores:
        return {
            "ok": False,
            "affinity_kcal_mol": None,
            "error": (cp.stderr or cp.stdout or f"vina_rc_{cp.returncode}")[:240],
        }
    return {
        "ok": True,
        "affinity_kcal_mol": float(scores[0]),
        "all_mode_affinities": scores,
        "out_pdbqt": str(out_pdbqt),
    }


def validate_route_a_redocking(
    pdb_path: Path,
    receptor_info: dict[str, Any],
    work_dir: Path,
    rmsd_threshold: float = 2.5,
    seed: int = 20261119,
) -> dict[str, Any]:
    """Symmetry-aware co-crystal ligand redocking gate in fixed receptor frame."""
    hets = receptor_info.get("het_ligands") or []
    if not hets:
        return {"status": "skipped_no_cocrystal_ligand", "passed": True, "rmsd_angstrom": None}

    lig_meta = sorted(hets, key=lambda x: x["n_heavy"], reverse=True)[0]
    gate_dir = work_dir / "redock_gate"
    gate_dir.mkdir(parents=True, exist_ok=True)
    xtal_pdb = _extract_cocrystal_ligand(
        pdb_path, lig_meta["chain"], lig_meta["resname"], lig_meta["resseq"], gate_dir / "xtal_lig.pdb"
    )
    xtal_sdf = gate_dir / "xtal_lig.sdf"
    _run_cmd(["obabel", str(xtal_pdb), "-O", str(xtal_sdf)], timeout=20)
    xtal_mol = None
    if xtal_sdf.exists():
        sup = Chem.SDMolSupplier(str(xtal_sdf), removeHs=True)
        xtal_mol = sup[0] if len(sup) else None
    if xtal_mol is None:
        xtal_mol = Chem.MolFromPDBFile(str(xtal_pdb), removeHs=True, sanitize=True)
    if xtal_mol is None:
        return {"status": "blocked", "passed": False, "reason": "cocrystal_ligand_parse_failed"}

    smi = Chem.MolToSmiles(xtal_mol, isomericSmiles=True, canonical=True)
    lig_pdbqt, _, err = prepare_ligand_pdbqt(smi, "cocrystal", gate_dir, seed=seed, protonate_ph74=False)
    if lig_pdbqt is None:
        return {"status": "blocked", "passed": False, "reason": f"cocrystal_prep_failed:{err}"}

    out_pdbqt = gate_dir / "cocrystal_docked.pdbqt"
    dock = run_vina_docking_single(
        Path(receptor_info["receptor_pdbqt"]),
        lig_pdbqt,
        out_pdbqt,
        center=lig_meta["center"],
        box_size=[20.0, 20.0, 20.0],
        exhaustiveness=8,
        num_modes=5,
        cpu=2,
        seed=seed,
    )
    if not dock["ok"]:
        return {"status": "blocked", "passed": False, "reason": f"cocrystal_vina_failed:{dock.get('error')}"}

    dock_sdf = _pdbqt_to_sdf(out_pdbqt, gate_dir / "cocrystal_docked.sdf")
    if dock_sdf is None:
        return {"status": "blocked", "passed": False, "reason": "cocrystal_pose_sdf_failed"}
    dock_sup = Chem.SDMolSupplier(str(dock_sdf), removeHs=True, sanitize=False)
    dock_mol = dock_sup[0] if len(dock_sup) else None
    if dock_mol is None:
        return {"status": "blocked", "passed": False, "reason": "cocrystal_pose_read_failed"}
    try:
        Chem.SanitizeMol(dock_mol)
    except Exception:
        pass

    # Symmetry-aware heavy-atom RMSD via subgraph match in fixed receptor frame
    xtal_no_h = Chem.RemoveHs(xtal_mol)
    dock_no_h = Chem.RemoveHs(dock_mol)
    rmsd = None
    try:
        # Use bond-order-agnostic topological match if PDB bond perception differs slightly
        q_mol = Chem.Mol(xtal_no_h)
        matches = dock_no_h.GetSubstructMatches(q_mol, uniquify=False)
        if not matches and xtal_no_h.GetNumAtoms() == dock_no_h.GetNumAtoms():
            # Fallback: graph topology only (single bonds) to handle tautomer/aromatic perception diffs
            def _skel(m):
                em = Chem.RWMol(m)
                for b in em.GetBonds():
                    b.SetBondType(Chem.BondType.SINGLE)
                    b.SetIsAromatic(False)
                for a in em.GetAtoms():
                    a.SetIsAromatic(False)
                return em.GetMol()
            matches = _skel(dock_no_h).GetSubstructMatches(_skel(xtal_no_h), uniquify=False)
        if matches:
            xc = xtal_no_h.GetConformer().GetPositions()
            dc = dock_no_h.GetConformer().GetPositions()
            best_r = float("inf")
            for m in matches[:200]:
                diff = dc[list(m)] - xc
                r = float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))
                if r < best_r:
                    best_r = r
            rmsd = round(best_r, 3)
        else:
            rmsd = round(float(rdMolAlign.CalcRMS(dock_no_h, xtal_no_h)), 3)
    except Exception as exc:
        return {"status": "blocked", "passed": False, "reason": f"rmsd_calc_failed:{exc}"}

    passed = rmsd is not None and rmsd <= rmsd_threshold
    return {
        "status": "passed" if passed else "blocked",
        "passed": passed,
        "cocrystal_resname": lig_meta["resname"],
        "pocket_center": lig_meta["center"],
        "redock_affinity_kcal_mol": dock["affinity_kcal_mol"],
        "rmsd_angstrom": rmsd,
        "rmsd_threshold": rmsd_threshold,
        "reason": None if passed else f"redocking_rmsd_{rmsd}_exceeds_{rmsd_threshold}",
    }


def analyze_pose_contacts_and_clashes(
    clean_pdb: Path,
    pose_mol: Chem.Mol,
    known_site_residues: set[int] | None = None,
) -> dict[str, Any]:
    """Geometric steric clash audit & predicted residue contacts (computational hypothesis only)."""
    pose_no_h = Chem.RemoveHs(pose_mol)
    conf = pose_no_h.GetConformer()
    lig_coords = np.asarray(conf.GetPositions(), dtype=np.float32)
    lig_atoms = list(pose_no_h.GetAtoms())

    from Bio.PDB import PDBParser
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("rec", str(clean_pdb))
    rec_coords = []
    rec_meta = []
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
    # Pairwise distance matrix (n_lig, n_rec)
    dists = np.linalg.norm(lig_coords[:, None, :] - rec_arr[None, :, :], axis=-1)
    min_dist = float(np.min(dists))
    has_clash = min_dist < 2.0

    contacts: dict[str, dict[str, Any]] = {}
    for i, la in enumerate(lig_atoms):
        l_el = la.GetSymbol().upper()
        close_idx = np.where(dists[i] <= 4.2)[0]
        for j in close_idx:
            d = float(dists[i, j])
            ch, rname, rseq, aname, r_el = rec_meta[int(j)]
            rkey = f"{ch}:{rname}{rseq}"
            entry = contacts.setdefault(rkey, {
                "residue": rkey,
                "resseq": rseq,
                "min_dist": d,
                "interaction_types": set(),
            })
            if d < entry["min_dist"]:
                entry["min_dist"] = d
            if l_el in {"N", "O", "F", "S"} and r_el in {"N", "O", "S"} and d <= 3.5:
                entry["interaction_types"].add("hbond_or_polar")
            elif l_el == "C" and r_el == "C" and d <= 4.0:
                entry["interaction_types"].add("hydrophobic")
            else:
                entry["interaction_types"].add("vdw_contact")

    contact_list = sorted(
        [
            {
                "residue": v["residue"],
                "resseq": v["resseq"],
                "min_dist": round(float(v["min_dist"]), 2),
                "interaction_types": sorted(v["interaction_types"]),
            }
            for v in contacts.values()
        ],
        key=lambda x: x["min_dist"],
    )[:15]

    site_overlap = []
    if known_site_residues:
        site_overlap = [c["residue"] for c in contact_list if c["resseq"] in known_site_residues]

    return {
        "min_heavy_atom_dist": round(min_dist, 3),
        "has_steric_clash": has_clash,
        "predicted_contacts": contact_list,
        "known_site_overlap_residues": site_overlap,
        "evidence_status": "computational_contact_hypothesis",
    }


def dock_library_to_pocket(
    records: list[dict[str, Any]],
    receptor_info: dict[str, Any],
    pocket: dict[str, Any],
    work_dir: Path,
    coarse_exhaustiveness: int = 4,
    refine_exhaustiveness: int = 8,
    refine_top_k: int = 50,
    workers: int = 4,
    seed: int = 20261119,
) -> dict[str, Any]:
    """Dock 100% of valid input records in coarse pass, then refine top_k + all reference drugs."""
    workers = max(1, min(int(workers), 8))
    work_dir.mkdir(parents=True, exist_ok=True)
    rec_pdbqt = Path(receptor_info["receptor_pdbqt"])
    clean_pdb = Path(receptor_info["clean_pdb"])
    center = pocket["center"]
    box_size = pocket.get("box_size") or [22.0, 22.0, 22.0]

    # Step A: Prep ligands deterministically
    prep_map: dict[str, dict[str, Any]] = {}
    def _prep_one(rec):
        cid = rec["compound_id"]
        safe_name = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(cid))[:48]
        lig_dir = work_dir / "ligands"
        pq, mol_h, err = prepare_ligand_pdbqt(rec["canonical_smiles"], safe_name, lig_dir, seed=seed, protonate_ph74=True)
        return cid, {
            "pdbqt": pq,
            "n_heavy": mol_h.GetNumHeavyAtoms() if mol_h is not None else None,
            "prep_error": err,
        }

    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(_prep_one, r) for r in records]
        for f in as_completed(futs):
            cid, info = f.result()
            prep_map[cid] = info

    # Step B: Coarse docking pass on 100% of prepped molecules (preserves novel scaffolds!)
    coarse_dir = work_dir / "coarse"
    coarse_dir.mkdir(parents=True, exist_ok=True)
    coarse_res: dict[str, dict[str, Any]] = {}

    def _dock_coarse(rec):
        cid = rec["compound_id"]
        pinfo = prep_map[cid]
        if pinfo["pdbqt"] is None:
            return cid, {"ok": False, "affinity_kcal_mol": None, "error": pinfo["prep_error"]}
        safe_name = pinfo["pdbqt"].stem
        out_pq = coarse_dir / f"{safe_name}_out.pdbqt"
        res = run_vina_docking_single(
            rec_pdbqt, pinfo["pdbqt"], out_pq, center, box_size,
            exhaustiveness=coarse_exhaustiveness, num_modes=3, cpu=1, seed=seed,
        )
        return cid, res

    with ThreadPoolExecutor(max_workers=workers) as ex:
        for cid, res in ex.map(_dock_coarse, records):
            coarse_res[cid] = res

    # Select refine subset: top refine_top_k user compounds by coarse affinity + ALL reference drugs
    user_ranked = sorted(
        [r for r in records if not r.get("is_reference_drug") and coarse_res[r["compound_id"]]["ok"]],
        key=lambda r: coarse_res[r["compound_id"]]["affinity_kcal_mol"],
    )
    refine_ids = {r["compound_id"] for r in user_ranked[:refine_top_k]}
    refine_ids.update(r["compound_id"] for r in records if r.get("is_reference_drug") and coarse_res[r["compound_id"]]["ok"])

    refine_dir = work_dir / "refined"
    refine_dir.mkdir(parents=True, exist_ok=True)
    dock_outputs: dict[str, dict[str, Any]] = {}

    def _dock_refined(rec):
        cid = rec["compound_id"]
        pinfo = prep_map[cid]
        c_res = coarse_res[cid]
        if cid not in refine_ids:
            n_heavy = pinfo["n_heavy"]
            aff = c_res.get("affinity_kcal_mol")
            le = round(-aff / n_heavy, 4) if (aff is not None and n_heavy) else None
            return cid, {
                "pocket_id": pocket["pocket_id"],
                "docking_stage": "coarse_only" if c_res["ok"] else "failed",
                "vina_affinity_kcal_mol": aff,
                "ligand_efficiency": le,
                "has_steric_clash": None,
                "predicted_contacts": [],
                "pose_sdf": None,
                "error": c_res.get("error"),
                "evidence_status": "computational_binding_hypothesis",
            }
        safe_name = pinfo["pdbqt"].stem
        out_pq = refine_dir / f"{safe_name}_ref.pdbqt"
        r_res = run_vina_docking_single(
            rec_pdbqt, pinfo["pdbqt"], out_pq, center, box_size,
            exhaustiveness=refine_exhaustiveness, num_modes=5, cpu=1, seed=seed,
        )
        if not r_res["ok"]:
            return cid, {
                "pocket_id": pocket["pocket_id"],
                "docking_stage": "refined_failed",
                "vina_affinity_kcal_mol": c_res.get("affinity_kcal_mol"),
                "ligand_efficiency": None,
                "has_steric_clash": None,
                "predicted_contacts": [],
                "pose_sdf": None,
                "error": r_res.get("error"),
                "evidence_status": "computational_binding_hypothesis",
            }
        aff = float(r_res["affinity_kcal_mol"])
        n_heavy = pinfo["n_heavy"]
        le = round(-aff / n_heavy, 4) if n_heavy else None
        out_sdf = refine_dir / f"{safe_name}_ref.sdf"
        pose_sdf = _pdbqt_to_sdf(out_pq, out_sdf)
        contact_audit = {"has_steric_clash": None, "predicted_contacts": [], "min_heavy_atom_dist": None}
        if pose_sdf is not None:
            sup = Chem.SDMolSupplier(str(pose_sdf), removeHs=False, sanitize=False)
            if len(sup) and sup[0] is not None:
                contact_audit = analyze_pose_contacts_and_clashes(clean_pdb, sup[0])
        return cid, {
            "pocket_id": pocket["pocket_id"],
            "docking_stage": "refined",
            "vina_affinity_kcal_mol": round(aff, 3),
            "ligand_efficiency": le,
            "has_steric_clash": contact_audit["has_steric_clash"],
            "min_heavy_atom_dist": contact_audit.get("min_heavy_atom_dist"),
            "predicted_contacts": contact_audit["predicted_contacts"],
            "pose_sdf": str(pose_sdf) if pose_sdf else None,
            "error": None,
            "evidence_status": "computational_binding_hypothesis",
        }

    with ThreadPoolExecutor(max_workers=workers) as ex:
        for cid, out in ex.map(_dock_refined, records):
            dock_outputs[cid] = out

    n_prep_ok = sum(1 for v in prep_map.values() if v["pdbqt"] is not None)
    n_coarse_ok = sum(1 for v in coarse_res.values() if v["ok"])
    n_refined_ok = sum(1 for v in dock_outputs.values() if v["docking_stage"] == "refined")
    return {
        "pocket_id": pocket["pocket_id"],
        "coverage": {
            "n_total": len(records),
            "n_ligand_prepped": n_prep_ok,
            "n_coarse_docked": n_coarse_ok,
            "n_refined_docked": n_refined_ok,
            "coarse_exhaustiveness": coarse_exhaustiveness,
            "refine_exhaustiveness": refine_exhaustiveness,
        },
        "results_by_id": dock_outputs,
    }
