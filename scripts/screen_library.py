#!/public/home/dongb/miniforge3/envs/nephro_cadd/bin/python
"""Standalone resumable CLI for RenalKB mechanism-driven target-compound screening.

Must NEVER be executed inside FastAPI/uvicorn or lite service threads. Supports
bounded local execution (`--executor local --workers 1..8`) and authorized PBS
queue submission (`--executor pbs --queue debug|normal`).
"""
from __future__ import annotations

import argparse
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any

from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
BACKEND_DIR = str(ROOT / "backend")
SCRIPTS_DIR = str(ROOT / "scripts")
ETL_DIR = str(ROOT / "scripts" / "etl")
for d in (BACKEND_DIR, SCRIPTS_DIR, ETL_DIR):
    if d not in sys.path:
        sys.path.insert(0, d)

from app.core.store import get_store  # noqa: E402
from app.engine.admet import load_frozen_admet_spec, score_admet_batch  # noqa: E402
from app.engine.compare import compare_screening_candidates  # noqa: E402
from app.engine.lookup import (  # noqa: E402
    get_target_bidirectional_perturbation,
    get_target_genetics,
    get_target_mechanism_edges,
    get_target_therapeutic_direction,
    summarize_compound_target_direction,
)
from app.engine.screening import (  # noqa: E402
    MAX_LIBRARY_RECORDS,
    build_library_from_pert_ids,
    atomic_write_json,
    atomic_write_text,
    compute_model_hashes,
    finalize_manifest_status,
    get_run_dir,
    ingest_and_standardize_library,
    init_or_validate_manifest,
    run_file_lock,
    sha256_file,
    update_manifest_stage,
    utc_now_iso,
    validate_safe_id,
)
from app.engine.structure import (  # noqa: E402
    detect_pockets_fpocket,
    dock_library_to_pocket,
    fetch_alphafold_structure,
    fetch_rcsb_pdb,
    get_cadd_tool_versions,
    inspect_and_prepare_receptor,
    validate_route_a_redocking,
)
from app.engine.tdiki import score_external_compounds  # noqa: E402


def run_preflight() -> dict[str, Any]:
    tools = get_cadd_tool_versions()
    spec = load_frozen_admet_spec()
    admet_py = Path(os.environ.get("NEPHRO_ADMET_PYTHON", spec["python_bin"]))
    admet_ok = admet_py.exists()
    model_hashes = compute_model_hashes()
    models_ok = all(v != "missing" for k, v in model_hashes.items() if k.startswith("tdiki_"))
    tools_ok = all(not v.startswith("missing:") for v in tools.values())
    ok = bool(admet_ok and models_ok and tools_ok)
    return {
        "ok": ok,
        "cadd_tools": tools,
        "admet_tool": {"tool": spec["tool"], "version": spec["version"], "python_bin": str(admet_py), "exists": admet_ok, "n_endpoints": spec["n_admet_endpoints"]},
        "model_hashes": model_hashes,
        "pbs_available": shutil.which("qsub") is not None,
    }


def _stage_cache_path(run_dir: Path, stage: str) -> Path:
    return run_dir / "stage_cache" / f"{stage}.json"


def _load_stage_cache(manifest: dict[str, Any], run_dir: Path, stage: str, resume: bool) -> dict[str, Any] | None:
    if not resume:
        return None
    if manifest["stages"].get(stage, {}).get("status") != "completed":
        return None
    cp = _stage_cache_path(run_dir, stage)
    if cp.exists():
        return json.loads(cp.read_text(encoding="utf-8"))
    return None


def _save_stage_cache(run_dir: Path, stage: str, payload: dict[str, Any]) -> None:
    atomic_write_json(_stage_cache_path(run_dir, stage), payload)


def _resolve_reference_drugs(
    target_symbol: str,
    route: str,
    references_path: Path | None,
    max_auto_refs: int = 4,
) -> list[dict[str, Any]]:
    refs: list[dict[str, Any]] = []
    seen_ik: set[str] = set()

    if references_path and references_path.exists():
        ing = ingest_and_standardize_library(references_path, max_records=50)
        for r in ing["valid_unique"]:
            refs.append({
                **r,
                "compound_name": r["compound_id"],
                "is_reference_drug": True,
                "library_origin": "user_reference",
            })
        return refs

    if route != "known_target":
        return []

    crefs = []
    try:
        tg = get_target_genetics(target_symbol)
        eid = str((tg.get("gene") or {}).get("entrez_id") or "")
        store = get_store()
        con = store.db()
        try:
            if eid:
                import pandas as pd
                df_cr = pd.read_sql(
                    "SELECT chembl_id, drug_name, canonical_smiles, inchikey, max_clinical_phase, is_approved "
                    "FROM clinical_reference_drugs WHERE targets_entrez_json LIKE ?",
                    con, params=(f'%"{eid}"%',),
                )
                crefs = df_cr.to_dict("records")
        finally:
            con.close()
    except Exception:
        crefs = []

    crefs_sorted = sorted(
        crefs,
        key=lambda x: (int(x.get("is_approved") or 0), float(x.get("max_clinical_phase") or 0.0)),
        reverse=True,
    )
    for cr in crefs_sorted:
        smi = cr.get("canonical_smiles")
        if not smi:
            continue
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        can_smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
        ik = Chem.MolToInchiKey(mol).strip().upper()
        if ik in seen_ik:
            continue
        seen_ik.add(ik)
        refs.append({
            "compound_id": cr.get("chembl_id") or cr.get("drug_name"),
            "compound_name": cr.get("drug_name") or cr.get("chembl_id"),
            "canonical_smiles": can_smi,
            "smiles": can_smi,
            "inchikey": ik,
            "inchikey14": ik[:14],
            "is_reference_drug": True,
            "library_origin": "clinical_reference_drugs",
            "max_clinical_phase": cr.get("max_clinical_phase"),
            "is_approved": cr.get("is_approved"),
        })
        if len(refs) >= max_auto_refs:
            break
    return refs


def _write_combined_poses_sdf(hits: list[dict[str, Any]], refs: list[dict[str, Any]], out_sdf: Path) -> int:
    out_sdf.parent.mkdir(parents=True, exist_ok=True)
    writer = Chem.SDWriter(str(out_sdf))
    count = 0
    for is_ref, items in ((False, hits), (True, refs)):
        for rec in items:
            dock = rec.get("computational_binding_hypothesis") if not is_ref else rec.get("docking")
            dock = dock or {}
            p_path = dock.get("pose_sdf")
            if not p_path or not Path(p_path).exists():
                continue
            sup = Chem.SDMolSupplier(str(p_path), removeHs=False, sanitize=False)
            if not len(sup) or sup[0] is None:
                continue
            mol = Chem.Mol(sup[0])
            mol.SetProp("_Name", str(rec.get("compound_id") or "pose"))
            mol.SetProp("compound_id", str(rec.get("compound_id") or ""))
            mol.SetProp("pocket_id", str(dock.get("pocket_id") or ""))
            mol.SetProp("vina_affinity_kcal_mol", str(dock.get("vina_affinity_kcal_mol") or ""))
            mol.SetProp("ligand_efficiency", str(dock.get("ligand_efficiency") or ""))
            mol.SetProp("is_reference_drug", "1" if is_ref else "0")
            writer.write(mol)
            count += 1
    writer.close()
    return count


def _write_results_csv(hits: list[dict[str, Any]], out_csv: Path) -> None:
    cols = [
        "rank", "compound_id", "inchikey", "evidence_tier_label",
        "disease_therapeutic_direction", "compound_functional_direction", "direction_alignment",
        "pocket_id", "vina_affinity_kcal_mol", "ligand_efficiency", "has_steric_clash",
        "tdiki_struct", "tdiki_tier", "tdiki_in_domain", "tdiki_uncert",
        "hERG", "DILI", "AMES", "ClinTox", "CYP3A4_Veith", "Solubility_AqSolDB", "Bioavailability_Ma",
        "me_better_verdict", "advantages", "regressions",
    ]
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_csv, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for h in hits:
            dock = h.get("computational_binding_hypothesis") or {}
            td = h.get("renal_safety_and_transporters") or {}
            tdp = td.get("renal_injury_prediction") or {}
            ad_m = h.get("general_admet") or {}
            eps = ad_m.get("endpoints") or {}
            rc0 = (h.get("reference_comparisons") or [{}])[0]
            w.writerow({
                "rank": h.get("rank"),
                "compound_id": h.get("compound_id"),
                "inchikey": h.get("inchikey"),
                "evidence_tier_label": h.get("evidence_tier_label"),
                "disease_therapeutic_direction": h.get("disease_therapeutic_direction"),
                "compound_functional_direction": h.get("compound_functional_direction"),
                "direction_alignment": h.get("direction_alignment"),
                "pocket_id": dock.get("pocket_id"),
                "vina_affinity_kcal_mol": dock.get("vina_affinity_kcal_mol"),
                "ligand_efficiency": dock.get("ligand_efficiency"),
                "has_steric_clash": dock.get("has_steric_clash"),
                "tdiki_struct": tdp.get("tdiki_struct"),
                "tdiki_tier": tdp.get("tdiki_tier"),
                "tdiki_in_domain": (td.get("applicability_domain") or {}).get("in_domain"),
                "tdiki_uncert": (td.get("uncertainty") or {}).get("empirical_uncertainty"),
                "hERG": (eps.get("hERG") or {}).get("value"),
                "DILI": (eps.get("DILI") or {}).get("value"),
                "AMES": (eps.get("AMES") or {}).get("value"),
                "ClinTox": (eps.get("ClinTox") or {}).get("value"),
                "CYP3A4_Veith": (eps.get("CYP3A4_Veith") or {}).get("value"),
                "Solubility_AqSolDB": (eps.get("Solubility_AqSolDB") or {}).get("value"),
                "Bioavailability_Ma": (eps.get("Bioavailability_Ma") or {}).get("value"),
                "me_better_verdict": h.get("me_better_verdict"),
                "advantages": "; ".join(rc0.get("advantages") or []),
                "regressions": "; ".join(rc0.get("regressions") or []),
            })


def _render_report_md(manifest: dict[str, Any], payload: dict[str, Any]) -> str:
    tgt = payload["target_context"]
    acc = payload["accounting"]
    st = payload["structure_summary"]
    hits = payload["comparison"]["hits"]
    refs = payload["comparison"]["reference_benchmarks"]

    lines = [
        f"# RenalKB Target-Compound Screening Report (`{manifest['run_id']}`)",
        "",
        f"- **Route**: `{manifest['route']}`",
        f"- **Target**: `{tgt['symbol']}` (Entrez: `{tgt.get('entrez_id') or 'N/A'}`, Species: `{manifest['species']}`)",
        f"- **Overall Status**: `{manifest['overall_status']}`",
        "",
        "## 1. Library Accounting & Protocol Integrity",
        f"- Input records: `{acc.get('n_input', 0)}` | Valid unique (full stereochemistry): `{acc.get('n_unique_valid', 0)}` | Invalid SMILES: `{acc.get('n_invalid', 0)}` | Desalted: `{acc.get('n_desalted', 0)}` | Exact duplicates: `{acc.get('n_duplicate_exact', 0)}` | Unspecified stereocenters: `{acc.get('n_stereo_unspecified', 0)}` | Screened: `{acc.get('n_screened', 0)}` | Failed: `{acc.get('n_failed', 0)}`",
        "- Reference drugs are evaluated separately under the identical docking, frozen T-DIKI v3, and local ADMET protocol and NEVER injected into user-library hits.",
        "",
        "## 2. Separated Scientific Conclusions (Target & Structure Gates)",
        f"- **Disease Therapeutic Direction (Target Hypothesis)**: `{tgt.get('disease_therapeutic_direction', 'unknown')}` (provenance: `{tgt.get('direction_provenance', 'human_genetics')}`; rationale: {', '.join(tgt.get('rationale') or ['none'])})",
        f"- **Structure & Pocket Status**: `{st.get('status')}` (source: `{st.get('structure_source')}`)",
    ]
    if st.get("redock_gate"):
        rg = st["redock_gate"]
        lines.append(f"- **Co-Crystal Redocking Gate**: `{rg.get('status')}` (ligand `{rg.get('cocrystal_resname')}`, RMSD=`{rg.get('rmsd_angstrom')} Å`, threshold=`{rg.get('rmsd_threshold')} Å`, affinity=`{rg.get('redock_affinity_kcal_mol')} kcal/mol`)")
    if st.get("blocking_reason"):
        lines.append(f"- **Blocking Reason**: `{st['blocking_reason']}`")

    lines.extend(["", "## 3. Prioritized User-Library Candidates (Safety-First Within Evidence Tier)"])
    if not hits:
        lines.append("- No user-library hits available (blocked or zero valid compounds).")
    else:
        lines.append("| Rank | Compound | Evidence Tier | Compound Direction | Pocket / Vina (kcal/mol) | LE | T-DIKI Struct (In-Domain) | hERG / DILI | Me-better Verdict |")
        lines.append("|---|---|---|---|---|---|---|---|---|")
        for h in hits[:25]:
            dock = h.get("computational_binding_hypothesis") or {}
            td = h.get("renal_safety_and_transporters") or {}
            tdp = td.get("renal_injury_prediction") or {}
            in_dom = (td.get("applicability_domain") or {}).get("in_domain")
            eps = (h.get("general_admet") or {}).get("endpoints") or {}
            herg_v = (eps.get("hERG") or {}).get("value")
            dili_v = (eps.get("DILI") or {}).get("value")
            lines.append(
                f"| {h['rank']} | {h['compound_id']} | {h['evidence_tier_label']} | "
                f"{h['compound_functional_direction']} ({h['direction_alignment']}) | "
                f"{dock.get('pocket_id') or '-'} / {dock.get('vina_affinity_kcal_mol') if dock.get('vina_affinity_kcal_mol') is not None else '-'} | "
                f"{dock.get('ligand_efficiency') if dock.get('ligand_efficiency') is not None else '-'} | "
                f"{tdp.get('tdiki_struct') if tdp.get('tdiki_struct') is not None else td.get('status')} ({in_dom}) | "
                f"{herg_v if herg_v is not None else '-'} / {dili_v if dili_v is not None else '-'} | "
                f"{h['me_better_verdict']} |"
            )

        top0 = hits[0]
        lines.extend(["", f"### Top Candidate Detail (`{top0['compound_id']}`)"])
        contacts = (top0.get("computational_binding_hypothesis") or {}).get("predicted_contacts") or []
        lines.append("- **Predicted Contact Hypothesis**: " + (", ".join(f"{c['residue']} ({c['min_dist']} Å)" for c in contacts[:6]) or "None / structure blocked"))
        if top0.get("stereoisomer_warning"):
            lines.append(f"- **Stereochemistry Guard**: {top0['stereoisomer_warning']}")
        for rc in top0.get("reference_comparisons") or []:
            lines.append(f"- **Vs Reference `{rc['reference_name']}` (`{rc['verdict']}`)**:")
            lines.append(f"  - Advantages: {'; '.join(rc['advantages']) or 'None supported'}")
            lines.append(f"  - Regressions: {'; '.join(rc['regressions']) or 'None detected'}")
            lines.append(f"  - Unknowns: {'; '.join(rc['unknowns']) or 'None'}")
        lines.extend(["", "### Recommended Wet-Lab Validation Loop"])
        for step in top0.get("recommended_validation_loop") or []:
            lines.append(f"- **{step['title']}**: {step['assay']}")

    if refs:
        lines.extend(["", "## 4. Same-Protocol Reference Drug Benchmarks"])
        for r in refs:
            rd = r.get("docking") or {}
            rt = (r.get("tdiki") or {}).get("renal_injury_prediction") or {}
            lines.append(f"- `{r['compound_name']}` ({r['compound_id']}): Vina=`{rd.get('vina_affinity_kcal_mol')}`, T-DIKI_struct=`{rt.get('tdiki_struct')}`")
    return "\n".join(lines) + "\n"


def submit_pbs_job(args, run_dir: Path) -> str:
    pbs_script = run_dir / f"pbs_{args.run_id}.sh"
    py_exe = "/public/home/dongb/miniforge3/envs/nephro_cadd/bin/python"
    cmd_parts = [
        py_exe, str(ROOT / "scripts" / "screen_library.py"),
        "--run-id", args.run_id,
        "--target", args.target,
        "--route", args.route,
        "--library", str(Path(args.library).resolve()),
        "--executor", "local",
        "--workers", str(max(1, min(args.workers, 8))),
        "--resume",
    ]
    for flag, val in (
        ("--format", args.format),
        ("--therapeutic-direction", args.therapeutic_direction),
        ("--pdb", str(Path(args.pdb).resolve()) if args.pdb else None),
        ("--pdb-id", args.pdb_id),
        ("--uniprot-id", args.uniprot_id),
        ("--chain", args.chain),
        ("--pocket-center", args.pocket_center),
        ("--pocket-size", args.pocket_size),
        ("--references", str(Path(args.references).resolve()) if args.references else None),
        ("--activity-table", str(Path(args.activity_table).resolve()) if args.activity_table else None),
    ):
        if val:
            cmd_parts.extend([flag, val])
    if args.allow_network:
        cmd_parts.append("--allow-network")
    if args.allow_cofactor_strip:
        cmd_parts.append("--allow-cofactor-strip")
    cmd_parts.extend(["--refine-top-k", str(args.refine_top_k)])

    env_export = ""
    if os.environ.get("NEPHRO_RUNS_DIR"):
        env_export += f"export NEPHRO_RUNS_DIR={os.environ['NEPHRO_RUNS_DIR']}\n"
    if os.environ.get("NEPHRO_STORE"):
        env_export += f"export NEPHRO_STORE={os.environ['NEPHRO_STORE']}\n"

    quoted_cmd = " ".join(f'"{c}"' if " " in c else c for c in cmd_parts)
    pbs_script.write_text(
        f"#!/bin/bash\n#PBS -N rkb_{args.run_id[:10]}\n#PBS -q {args.queue}\n"
        f"#PBS -l nodes=1:ppn={max(1, min(args.workers, 8))},walltime=02:00:00\n"
        f"#PBS -j oe\n#PBS -o {run_dir / 'pbs.log'}\n"
        f"cd {ROOT}\n{env_export}{quoted_cmd}\n",
        encoding="utf-8",
    )
    cp = subprocess.run(["qsub", str(pbs_script)], capture_output=True, text=True, check=False, timeout=30)
    if cp.returncode != 0:
        raise RuntimeError(f"qsub failed (rc={cp.returncode}): {cp.stderr or cp.stdout}")
    return cp.stdout.strip()


def execute_screening_pipeline(args) -> dict[str, Any]:
    run_id = validate_safe_id(args.run_id, "run_id")
    run_dir = get_run_dir(run_id)
    lib_path = Path(args.library).resolve()
    input_sha = sha256_file(lib_path)

    pocket_center = [float(x) for x in args.pocket_center.split(",")] if args.pocket_center else None
    pocket_size = [float(x) for x in args.pocket_size.split(",")] if args.pocket_size else None

    params = {
        "target": args.target.strip(),
        "route": args.route,
        "species": "Homo sapiens",
        "isoform": args.isoform,
        "therapeutic_direction_override": args.therapeutic_direction,
        "pdb": str(Path(args.pdb).resolve()) if args.pdb else None,
        "pdb_id": args.pdb_id.upper() if args.pdb_id else None,
        "uniprot_id": args.uniprot_id.upper() if args.uniprot_id else None,
        "chain": args.chain,
        "pocket_center": pocket_center,
        "pocket_size": pocket_size,
        "references": str(Path(args.references).resolve()) if args.references else None,
        "activity_table": str(Path(args.activity_table).resolve()) if args.activity_table else None,
        "coarse_exhaustiveness": int(args.coarse_exhaustiveness),
        "refine_exhaustiveness": int(args.refine_exhaustiveness),
        "refine_top_k": int(args.refine_top_k),
        "max_pockets": int(args.max_pockets),
        "allow_cofactor_strip": bool(args.allow_cofactor_strip),
        "seed": int(args.seed),
    }

    model_hashes = compute_model_hashes()
    tool_versions = get_cadd_tool_versions()

    with run_file_lock(run_dir):
        manifest = init_or_validate_manifest(
            run_id=run_id,
            route=args.route,
            target_query=args.target.strip(),
            params=params,
            input_sha256=input_sha,
            model_hashes=model_hashes,
            tool_versions=tool_versions,
            resume=bool(args.resume),
        )

        # Stage 1: Ingest
        c1 = _load_stage_cache(manifest, run_dir, "01_ingest", args.resume)
        if c1 is None:
            update_manifest_stage(manifest, run_dir, "01_ingest", "running")
            c1 = ingest_and_standardize_library(lib_path, fmt=args.format, max_records=MAX_LIBRARY_RECORDS)
            _save_stage_cache(run_dir, "01_ingest", c1)
            update_manifest_stage(manifest, run_dir, "01_ingest", "completed", coverage=c1["accounting"])
        valid_unique = c1["valid_unique"]
        accounting = c1["accounting"]
        manifest["accounting"] = accounting

        # Stage 2: Target Evidence
        c2 = _load_stage_cache(manifest, run_dir, "02_target_evidence", args.resume)
        if c2 is None:
            update_manifest_stage(manifest, run_dir, "02_target_evidence", "running")
            store = get_store()
            hgene = store.resolve_human_gene(args.target)
            if hgene is None and not args.pdb and not args.pdb_id and not args.uniprot_id:
                update_manifest_stage(manifest, run_dir, "02_target_evidence", "blocked", message=f"Unresolved human target: {args.target}")
                manifest["blocking_reasons"].append(f"unresolved_human_target:{args.target}")
                finalize_manifest_status(manifest, run_dir)
                return manifest

            symbol = str(hgene["hgnc_symbol"]) if hgene is not None else args.target.strip().upper()
            if hgene is not None:
                tdir_info = get_target_therapeutic_direction(symbol)
                edge_info = get_target_mechanism_edges(symbol)
                edges = list(edge_info.get("edges") or [])
            else:
                tdir_info = {
                    "symbol": symbol, "entrez_id": None,
                    "disease_therapeutic_direction": "unknown", "rationale": ["custom_target_not_in_hgnc_store"],
                }
                edge_info = {"table_available": False, "edges": []}
                edges = []

            if args.activity_table and Path(args.activity_table).exists():
                from build_mechanism_edges import load_external_activity_table  # noqa: E402
                ext_df = load_external_activity_table(Path(args.activity_table))
                if not ext_df.empty:
                    sub_ext = ext_df[ext_df["hgnc_symbol"].str.upper() == symbol.upper()]
                    edges.extend(json.loads(sub_ext.to_json(orient="records")))

            if args.therapeutic_direction:
                tdir_info["genetics_therapeutic_direction"] = tdir_info.get("disease_therapeutic_direction")
                tdir_info["disease_therapeutic_direction"] = args.therapeutic_direction
                tdir_info["direction_provenance"] = "user_specified"
            else:
                tdir_info["direction_provenance"] = "human_genetics"

            ref_drugs = _resolve_reference_drugs(symbol, args.route, Path(args.references) if args.references else None)
            c2 = {
                "target_context": tdir_info,
                "edges_table_available": edge_info.get("table_available", False),
                "edges": edges,
                "reference_drugs": ref_drugs,
            }
            _save_stage_cache(run_dir, "02_target_evidence", c2)
            update_manifest_stage(manifest, run_dir, "02_target_evidence", "completed", coverage={"n_edges": len(edges), "n_references": len(ref_drugs)})
        target_ctx = c2["target_context"]
        edges = c2["edges"]
        ref_drugs = c2["reference_drugs"]

        # Stage 3: Structure & Pocket
        c3 = _load_stage_cache(manifest, run_dir, "03_structure_pocket", args.resume)
        if c3 is None:
            update_manifest_stage(manifest, run_dir, "03_structure_pocket", "running")
            sdir = run_dir / "structure"
            sdir.mkdir(parents=True, exist_ok=True)
            pdb_path = None
            pae_path = None
            is_af = False
            src_label = None
            block_reason = None
            try:
                if args.pdb:
                    pdb_path = Path(args.pdb).resolve()
                    src_label = f"user_pdb:{pdb_path.name}"
                    if args.pae_json and Path(args.pae_json).exists():
                        pae_path = Path(args.pae_json).resolve()
                        is_af = True
                elif args.pdb_id:
                    pdb_path = fetch_rcsb_pdb(args.pdb_id, sdir, allow_network=bool(args.allow_network))
                    src_label = f"rcsb:{args.pdb_id.upper()}"
                elif args.uniprot_id:
                    pdb_path, pae_path = fetch_alphafold_structure(args.uniprot_id, sdir, allow_network=bool(args.allow_network))
                    is_af = True
                    src_label = f"alphafold:{args.uniprot_id.upper()}"
                else:
                    block_reason = "no_structure_supplied_or_mapped"
            except Exception as exc:
                block_reason = f"structure_acquisition_failed:{exc}"

            if block_reason or pdb_path is None:
                c3 = {"status": "blocked", "structure_source": src_label, "blocking_reason": block_reason, "pockets": [], "redock_gate": None}
                _save_stage_cache(run_dir, "03_structure_pocket", c3)
                update_manifest_stage(manifest, run_dir, "03_structure_pocket", "blocked", message=block_reason)
                manifest["blocking_reasons"].append(block_reason or "no_structure")
            else:
                rec_info = inspect_and_prepare_receptor(
                    pdb_path, sdir / "receptor", chain_id=args.chain, is_alphafold=is_af,
                    pae_path=pae_path, pocket_center=pocket_center, allow_cofactor_strip=bool(args.allow_cofactor_strip),
                )
                if rec_info["status"] != "ready":
                    br = rec_info.get("reason") or "receptor_blocked"
                    c3 = {"status": "blocked", "structure_source": src_label, "blocking_reason": br, "receptor_info": rec_info, "pockets": [], "redock_gate": None}
                    _save_stage_cache(run_dir, "03_structure_pocket", c3)
                    update_manifest_stage(manifest, run_dir, "03_structure_pocket", "blocked", message=br)
                    manifest["blocking_reasons"].append(br)
                elif args.route == "known_target":
                    redock_gate = None
                    pockets = []
                    if pocket_center is not None:
                        pockets = [{
                            "pocket_id": "USER_POCKET",
                            "center": pocket_center,
                            "box_size": pocket_size or [20.0, 20.0, 20.0],
                            "pocket_classification": "user_specified_pocket",
                        }]
                    else:
                        redock_gate = validate_route_a_redocking(pdb_path, rec_info, sdir, rmsd_threshold=2.5, seed=int(args.seed))
                        if not redock_gate.get("passed"):
                            br = redock_gate.get("reason") or "redocking_gate_failed"
                            c3 = {"status": "blocked", "structure_source": src_label, "blocking_reason": br, "receptor_info": rec_info, "redock_gate": redock_gate, "pockets": []}
                            _save_stage_cache(run_dir, "03_structure_pocket", c3)
                            update_manifest_stage(manifest, run_dir, "03_structure_pocket", "blocked", message=br)
                            manifest["blocking_reasons"].append(br)
                        else:
                            pockets = [{
                                "pocket_id": f"ORTHO_{redock_gate['cocrystal_resname']}",
                                "center": redock_gate["pocket_center"],
                                "box_size": pocket_size or [20.0, 20.0, 20.0],
                                "pocket_classification": "cocrystal_orthosteric_pocket",
                            }]
                    if pockets:
                        c3 = {"status": "ready", "structure_source": src_label, "receptor_info": rec_info, "redock_gate": redock_gate, "pockets": pockets}
                        _save_stage_cache(run_dir, "03_structure_pocket", c3)
                        update_manifest_stage(manifest, run_dir, "03_structure_pocket", "completed", coverage={"n_pockets": len(pockets)})
                else:
                    # Route B: novel_target pocket detection + local quality gate
                    if pocket_center is not None:
                        pockets = [{
                            "pocket_id": "USER_POCKET",
                            "center": pocket_center,
                            "box_size": pocket_size or [22.0, 22.0, 22.0],
                            "pocket_classification": "user_specified_pocket",
                            "druggability_hypothesis": "user_specified",
                            "local_quality": {"quality_status": "user_specified"},
                        }]
                    else:
                        all_pockets = detect_pockets_fpocket(rec_info, sdir / "fpocket", max_pockets=6)
                        atomic_write_json(run_dir / "pockets.json", {"structure_source": src_label, "pockets": all_pockets})
                        trusted = [
                            p for p in all_pockets
                            if p["local_quality"]["quality_status"] in {"experimental_or_user_structure", "trusted_local_alphafold"}
                        ]
                        pockets = trusted[: int(args.max_pockets)]
                    if not pockets:
                        br = "no_confident_pocket_found_or_failed_local_quality"
                        c3 = {"status": "blocked", "structure_source": src_label, "blocking_reason": br, "receptor_info": rec_info, "pockets": [], "redock_gate": None}
                        _save_stage_cache(run_dir, "03_structure_pocket", c3)
                        update_manifest_stage(manifest, run_dir, "03_structure_pocket", "blocked", message=br)
                        manifest["blocking_reasons"].append(br)
                    else:
                        atomic_write_json(run_dir / "pockets.json", {"structure_source": src_label, "pockets": pockets})
                        c3 = {"status": "ready", "structure_source": src_label, "receptor_info": rec_info, "redock_gate": None, "pockets": pockets}
                        _save_stage_cache(run_dir, "03_structure_pocket", c3)
                        update_manifest_stage(manifest, run_dir, "03_structure_pocket", "completed", coverage={"n_pockets": len(pockets)})

        # Stage 4: Docking & Contacts
        c4 = _load_stage_cache(manifest, run_dir, "04_docking_contacts", args.resume)
        if c4 is None:
            if c3.get("status") != "ready":
                c4 = {"status": "blocked", "results_by_id": {}, "pockets_screened": []}
                _save_stage_cache(run_dir, "04_docking_contacts", c4)
                update_manifest_stage(manifest, run_dir, "04_docking_contacts", "blocked", message=c3.get("blocking_reason"))
            else:
                update_manifest_stage(manifest, run_dir, "04_docking_contacts", "running")
                all_mols = valid_unique + ref_drugs
                best_by_id: dict[str, dict[str, Any]] = {}
                pocket_covs = []
                for pk in c3["pockets"]:
                    dres = dock_library_to_pocket(
                        all_mols,
                        c3["receptor_info"],
                        pk,
                        run_dir / "docking" / pk["pocket_id"],
                        coarse_exhaustiveness=int(args.coarse_exhaustiveness),
                        refine_exhaustiveness=int(args.refine_exhaustiveness),
                        refine_top_k=int(args.refine_top_k),
                        workers=int(args.workers),
                        seed=int(args.seed),
                    )
                    pocket_covs.append({"pocket_id": pk["pocket_id"], **dres["coverage"]})
                    for cid, dinfo in dres["results_by_id"].items():
                        prev = best_by_id.get(cid)
                        cur_aff = dinfo.get("vina_affinity_kcal_mol")
                        prev_aff = prev.get("vina_affinity_kcal_mol") if prev else None
                        if prev is None or (cur_aff is not None and (prev_aff is None or cur_aff < prev_aff)):
                            best_by_id[cid] = dinfo
                c4 = {"status": "completed", "results_by_id": best_by_id, "pocket_coverages": pocket_covs}
                _save_stage_cache(run_dir, "04_docking_contacts", c4)
                update_manifest_stage(manifest, run_dir, "04_docking_contacts", "completed", coverage={"pockets": pocket_covs})

        # Stage 5: Frozen Read-only T-DIKI v3
        c5 = _load_stage_cache(manifest, run_dir, "05_tdiki_safety", args.resume)
        if c5 is None:
            update_manifest_stage(manifest, run_dir, "05_tdiki_safety", "running")
            all_mols = valid_unique + ref_drugs
            try:
                td_list = score_external_compounds(all_mols, num_confs=6)
                td_map = {r["compound_id"]: r for r in td_list}
                n_ok = sum(1 for r in td_list if r["status"] == "ok")
                st5 = "completed" if n_ok == len(td_list) else ("partial" if n_ok > 0 else "failed")
                c5 = {"status": st5, "by_id": td_map}
                _save_stage_cache(run_dir, "05_tdiki_safety", c5)
                update_manifest_stage(manifest, run_dir, "05_tdiki_safety", st5, coverage={"n_ok": n_ok, "n_total": len(td_list)})
            except Exception as exc:
                c5 = {"status": "failed", "error": str(exc), "by_id": {}}
                _save_stage_cache(run_dir, "05_tdiki_safety", c5)
                update_manifest_stage(manifest, run_dir, "05_tdiki_safety", "failed", message=str(exc))

        # Stage 6: Local CPU ADMET-AI
        c6 = _load_stage_cache(manifest, run_dir, "06_admet", args.resume)
        if c6 is None:
            update_manifest_stage(manifest, run_dir, "06_admet", "running")
            all_mols = valid_unique + ref_drugs
            ad_res = score_admet_batch(all_mols, workers=min(int(args.workers), 4))
            ad_map = {r["compound_id"]: r for r in ad_res["records"]}
            st6 = ad_res["status"]
            c6 = {"status": st6, "tool": ad_res["tool"], "version": ad_res["version"], "error": ad_res.get("error"), "by_id": ad_map}
            _save_stage_cache(run_dir, "06_admet", c6)
            update_manifest_stage(manifest, run_dir, "06_admet", st6, message=ad_res.get("error"), coverage={"n_succeeded": ad_res["n_succeeded"], "n_total": len(all_mols)})

        # Stage 7: Merge, Safety-First Compare & Report
        update_manifest_stage(manifest, run_dir, "07_compare_report", "running")
        store = get_store()
        ik_to_pid = {}
        if "inchikey" in store.compounds.columns:
            for row in store.compounds[["pert_id", "inchikey"]].dropna().itertuples(index=False):
                ik_to_pid[str(row.inchikey).strip().upper()] = str(row.pert_id)
        matched_pids = [ik_to_pid[r["inchikey"]] for r in (valid_unique + ref_drugs) if r.get("inchikey") in ik_to_pid]
        supp_pert = get_target_bidirectional_perturbation(target_ctx["symbol"], matched_pids) if matched_pids else {}

        def _assemble(rec_list):
            assembled = []
            for r in rec_list:
                cid = r["compound_id"]
                ik = r.get("inchikey")
                ik14 = r.get("inchikey14")
                mech = summarize_compound_target_direction(edges, ik, ik14)
                pid = ik_to_pid.get(ik) if ik else None
                assembled.append({
                    **r,
                    "mechanism_evidence": mech,
                    "supplemental_perturbation": supp_pert.get(pid) if pid else None,
                    "docking": (c4.get("results_by_id") or {}).get(cid, {}),
                    "tdiki": (c5.get("by_id") or {}).get(cid, {}),
                    "admet": (c6.get("by_id") or {}).get(cid, {}),
                })
            return assembled

        cand_assembled = _assemble(valid_unique)
        ref_assembled = _assemble(ref_drugs)
        comparison = compare_screening_candidates(target_ctx, cand_assembled, ref_assembled, route=args.route)

        accounting["n_screened"] = len(valid_unique)
        accounting["n_failed"] = accounting["n_invalid"] + sum(
            1 for h in comparison["hits"]
            if (h.get("general_admet") or {}).get("admet_status") == "failed"
            and (h.get("renal_safety_and_transporters") or {}).get("status") in {"invalid_smiles", "conformer_failed"}
        )
        manifest["accounting"] = accounting

        update_manifest_stage(manifest, run_dir, "07_compare_report", "completed", coverage={"n_hits": len(comparison["hits"]), "n_references": len(ref_assembled)})
        finalize_manifest_status(manifest, run_dir)

        n_poses = _write_combined_poses_sdf(comparison["hits"], ref_assembled, run_dir / "poses.sdf")
        _write_results_csv(comparison["hits"], run_dir / "results.csv")

        payload = {
            "run_id": run_id,
            "generated_at": utc_now_iso(),
            "overall_status": manifest["overall_status"],
            "blocking_reasons": manifest.get("blocking_reasons") or [],
            "accounting": accounting,
            "target_context": target_ctx,
            "edges_table_available": c2.get("edges_table_available", False),
            "structure_summary": {
                "status": c3.get("status"),
                "structure_source": c3.get("structure_source"),
                "blocking_reason": c3.get("blocking_reason"),
                "redock_gate": c3.get("redock_gate"),
                "pockets": c3.get("pockets") or [],
                "n_poses_written": n_poses,
            },
            "comparison": comparison,
        }
        atomic_write_json(run_dir / "results.json", payload)
        atomic_write_text(run_dir / "report.md", _render_report_md(manifest, payload))
        return payload


def main():
    ap = argparse.ArgumentParser(description="RenalKB standalone target-compound screening CLI")
    ap.add_argument("--preflight", action="store_true")
    ap.add_argument("--run-id", default=None)
    ap.add_argument("--target", default=None)
    ap.add_argument("--route", choices=("known_target", "novel_target"), default="known_target")
    ap.add_argument("--therapeutic-direction", choices=("enhance", "inhibit", "unknown"), default=None)
    ap.add_argument("--isoform", default=None)
    ap.add_argument("--library", default=None)
    ap.add_argument("--pert-ids", default=None, help="Comma-separated upstream pert_ids/compound names to resolve from RenalKB store")
    ap.add_argument("--pert-ids-file", default=None, help="File with one upstream pert_id per line")
    ap.add_argument("--format", default=None)
    ap.add_argument("--pdb", default=None)
    ap.add_argument("--pdb-id", default=None)
    ap.add_argument("--uniprot-id", default=None)
    ap.add_argument("--pae-json", default=None)
    ap.add_argument("--chain", default=None)
    ap.add_argument("--pocket-center", default=None, help="x,y,z")
    ap.add_argument("--pocket-size", default=None, help="sx,sy,sz")
    ap.add_argument("--max-pockets", type=int, default=1)
    ap.add_argument("--references", default=None)
    ap.add_argument("--activity-table", default=None)
    ap.add_argument("--allow-network", action="store_true")
    ap.add_argument("--allow-cofactor-strip", action="store_true")
    ap.add_argument("--coarse-exhaustiveness", type=int, default=4)
    ap.add_argument("--refine-exhaustiveness", type=int, default=8)
    ap.add_argument("--refine-top-k", type=int, default=50)
    ap.add_argument("--executor", choices=("local", "pbs"), default="local")
    ap.add_argument("--queue", default="debug")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--seed", type=int, default=20261119)
    ap.add_argument("--resume", action="store_true")
    args = ap.parse_args()

    if args.preflight:
        pf = run_preflight()
        print(json.dumps(pf, indent=2))
        sys.exit(0 if pf["ok"] else 2)

    if not args.run_id or not args.target or (not args.library and not args.pert_ids and not args.pert_ids_file):
        ap.error("--run-id, --target, and (--library or --pert-ids / --pert-ids-file) are required unless --preflight is specified")

    if not args.library:
        tokens = []
        if args.pert_ids:
            tokens.extend([x.strip() for x in args.pert_ids.split(",") if x.strip()])
        if args.pert_ids_file:
            tokens.extend([ln.strip() for ln in Path(args.pert_ids_file).read_text(encoding="utf-8").splitlines() if ln.strip()])
        bridged = build_library_from_pert_ids(
            tokens,
            store=get_store(),
            source_label="cli_pert_ids",
            library_id=f"lib_{validate_safe_id(args.run_id, 'run_id')}",
        )
        args.library = bridged["library_path"]
        args.format = "csv"

    if args.executor == "pbs":
        run_dir = get_run_dir(validate_safe_id(args.run_id, "run_id"))
        run_dir.mkdir(parents=True, exist_ok=True)
        job_id = submit_pbs_job(args, run_dir)
        print(json.dumps({"run_id": args.run_id, "executor": "pbs", "pbs_job_id": job_id, "status": "queued"}))
        return

    res = execute_screening_pipeline(args)
    print(json.dumps({
        "run_id": res.get("run_id"),
        "overall_status": res.get("overall_status"),
        "accounting": res.get("accounting"),
        "n_hits": len((res.get("comparison") or {}).get("hits") or []),
    }, indent=2))


if __name__ == "__main__":
    main()
