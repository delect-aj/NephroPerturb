"""Screening contracts, strict RDKit library ingestion, run isolation, and manifest state."""
from __future__ import annotations

from contextlib import contextmanager
import csv
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import sys
import uuid
from typing import Any

from rdkit import Chem

ROOT = Path(__file__).resolve().parents[3]
SCRIPTS_DIR = str(ROOT / "scripts")
if SCRIPTS_DIR not in sys.path:
    sys.path.insert(0, SCRIPTS_DIR)

MAX_LIBRARY_RECORDS = 10000
VALID_ROUTES = {"known_target", "novel_target"}
VALID_RUN_STATUSES = {"queued", "running", "partial", "blocked", "failed", "completed", "queued_manual_cli"}
ALLOWED_DOWNLOAD_ARTIFACTS = {
    "manifest.json",
    "results.json",
    "results.csv",
    "poses.sdf",
    "report.md",
    "pockets.json",
}
SAFE_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")

STAGE_ORDER = (
    "01_ingest",
    "02_target_evidence",
    "03_structure_pocket",
    "04_docking_contacts",
    "05_tdiki_safety",
    "06_admet",
    "07_compare_report",
)


class RunLockError(RuntimeError):
    """Raised when a run_id is already locked by an active worker."""


class ResumeMismatchError(ValueError):
    """Raised when --resume is requested but input, params, or model hashes changed."""


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def get_runs_root() -> Path:
    env = os.environ.get("NEPHRO_RUNS_DIR", "").strip()
    base = Path(env) if env else (ROOT / "var" / "runs")
    base.mkdir(parents=True, exist_ok=True)
    return base


def get_libraries_root() -> Path:
    env = os.environ.get("NEPHRO_LIBRARIES_DIR", "").strip()
    if env:
        base = Path(env)
    else:
        base = get_runs_root().parent / "libraries"
    base.mkdir(parents=True, exist_ok=True)
    return base


def validate_safe_id(value: str, label: str = "id") -> str:
    s = str(value or "").strip()
    if not SAFE_ID_RE.match(s) or ".." in s:
        raise ValueError(f"Invalid {label}: {value!r}")
    return s


def get_run_dir(run_id: str) -> Path:
    rid = validate_safe_id(run_id, "run_id")
    root = get_runs_root().resolve()
    rdir = (root / rid).resolve()
    if rdir.parent != root:
        raise PermissionError(f"Unsafe run path for {run_id!r}")
    return rdir


def resolve_run_artifact(run_id: str, filename: str) -> Path:
    if filename not in ALLOWED_DOWNLOAD_ARTIFACTS:
        raise PermissionError(f"Artifact {filename!r} is not in downloadable whitelist")
    rdir = get_run_dir(run_id).resolve()
    target = (rdir / filename).resolve()
    if target.parent != rdir or target.is_symlink():
        raise PermissionError(f"Unsafe artifact path: {filename!r}")
    if not target.exists():
        raise FileNotFoundError(f"Artifact {filename!r} not found for run {run_id}")
    return target


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_json(obj: Any) -> str:
    blob = json.dumps(obj, sort_keys=True, separators=(",", ":"), default=str).encode("utf-8")
    return hashlib.sha256(blob).hexdigest()


def compute_model_hashes(store_dir: Path | None = None) -> dict[str, str]:
    sdir = Path(store_dir) if store_dir else (ROOT / "store")
    targets = {
        "tdiki_v2_struct": sdir / "models" / "tdiki_v2_struct.joblib",
        "tdiki_v3_bundle": sdir / "models" / "tdiki_v3_bundle.joblib",
        "tdiki_v3_transporters": sdir / "models" / "tdiki_v3_transporters.joblib",
        "admet_endpoints_frozen": ROOT / "config" / "admet_endpoints_frozen.json",
    }
    hashes: dict[str, str] = {}
    for name, p in targets.items():
        if p.exists():
            hashes[name] = sha256_file(p)[:16]
        else:
            hashes[name] = "missing"
    return hashes


def atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def atomic_write_json(path: Path, obj: Any) -> None:
    atomic_write_text(path, json.dumps(obj, indent=2, default=str))


@contextmanager
def run_file_lock(run_dir: Path):
    run_dir.mkdir(parents=True, exist_ok=True)
    lock_path = run_dir / ".run.lock"
    fd = os.open(str(lock_path), os.O_CREAT | os.O_RDWR, 0o644)
    try:
        try:
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as exc:
            raise RunLockError(f"Run directory {run_dir.name} is currently locked by another process") from exc
        os.ftruncate(fd, 0)
        os.write(fd, f"{os.getpid()}\n".encode("utf-8"))
        yield
    finally:
        try:
            fcntl.flock(fd, fcntl.LOCK_UN)
        finally:
            os.close(fd)


def _check_stereo_specified(mol: Chem.Mol) -> bool:
    chiral = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
    if any(tag == "?" for _, tag in chiral):
        return False
    for bond in mol.GetBonds():
        if bond.GetBondType() == Chem.BondType.DOUBLE and bond.GetStereo() == Chem.BondStereo.STEREOANY:
            return False
    return True


def _iter_raw_library_rows(input_path: Path, fmt: str | None = None) -> list[dict[str, Any]]:
    ext = (fmt or input_path.suffix).lower().lstrip(".")
    rows: list[dict[str, Any]] = []
    if ext == "sdf":
        suppl = Chem.SDMolSupplier(str(input_path), removeHs=False, sanitize=False)
        for idx, mol in enumerate(suppl):
            raw_id = None
            raw_smi = None
            if mol is not None:
                raw_id = (mol.GetProp("_Name") if mol.HasProp("_Name") else "").strip() or None
                if not raw_id:
                    for prop in ("compound_id", "ID", "id", "Name", "name", "SMILES_ID"):
                        if mol.HasProp(prop):
                            raw_id = str(mol.GetProp(prop)).strip()
                            break
                try:
                    Chem.SanitizeMol(mol)
                    raw_smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=False)
                except Exception:
                    raw_smi = None
            rows.append({
                "raw_row_idx": idx,
                "raw_id": raw_id or f"SDF_{idx + 1}",
                "raw_smiles": raw_smi,
                "source_format": "sdf",
            })
        return rows

    if ext in {"smi", "smiles"}:
        with open(input_path, encoding="utf-8", errors="replace") as fh:
            for idx, line in enumerate(fh):
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                parts = s.split()
                if idx == 0 and parts[0].lower() in {"smiles", "canonical_smiles"}:
                    continue
                smi = parts[0]
                cid = parts[1] if len(parts) > 1 else f"SMI_{len(rows) + 1}"
                rows.append({
                    "raw_row_idx": len(rows),
                    "raw_id": cid,
                    "raw_smiles": smi,
                    "source_format": ext,
                })
        return rows

    delim = "\t" if ext in {"tsv", "txt"} else ","
    with open(input_path, encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delim)
        if not reader.fieldnames:
            raise ValueError(f"Empty or headerless table: {input_path}")
        cols_lower = {c.lower().strip(): c for c in reader.fieldnames}
        smi_col = None
        for cand in ("smiles", "canonical_smiles", "raw_smiles", "smi"):
            if cand in cols_lower:
                smi_col = cols_lower[cand]
                break
        if smi_col is None:
            raise ValueError(f"Input file {input_path.name} missing required 'smiles' column")
        id_col = None
        for cand in ("compound_id", "id", "name", "pert_iname", "molecule_id", "chembl_id"):
            if cand in cols_lower:
                id_col = cols_lower[cand]
                break
        for idx, rec in enumerate(reader):
            raw_smi = (rec.get(smi_col) or "").strip()
            raw_id = (rec.get(id_col) or "").strip() if id_col else ""
            rows.append({
                "raw_row_idx": idx,
                "raw_id": raw_id or f"ROW_{idx + 1}",
                "raw_smiles": raw_smi,
                "source_format": ext or "csv",
            })
    return rows


def ingest_and_standardize_library(
    input_path: Path | str,
    fmt: str | None = None,
    max_records: int = MAX_LIBRARY_RECORDS,
) -> dict[str, Any]:
    """Ingest CSV/TSV/SMI/SDF up to max_records, standardize via parent fragment, preserve full stereochemistry."""
    from chem_3d_features import standardize_mol  # noqa: E402

    p = Path(input_path)
    if not p.exists():
        raise FileNotFoundError(f"Library file not found: {p}")
    raw_rows = _iter_raw_library_rows(p, fmt=fmt)
    n_input = len(raw_rows)
    if n_input == 0:
        raise ValueError("Library contains 0 records")
    if n_input > max_records:
        raise ValueError(f"Library has {n_input} records, exceeding limit of {max_records}")

    seen_exact_ik: dict[str, str] = {}
    all_records: list[dict[str, Any]] = []
    valid_unique: list[dict[str, Any]] = []

    n_valid = 0
    n_invalid = 0
    n_desalted = 0
    n_dup = 0
    n_stereo_unspec = 0

    for row in raw_rows:
        raw_smi = row["raw_smiles"]
        raw_id = row["raw_id"]

        if not isinstance(raw_smi, str) or not raw_smi.strip():
            n_invalid += 1
            all_records.append({
                **row,
                "compound_id": raw_id,
                "status": "invalid_smiles",
                "error": "empty_or_unparseable_smiles",
                "canonical_smiles": None,
                "inchikey": None,
                "inchikey14": None,
                "desalted": False,
                "stereo_specified": None,
                "duplicate_of": None,
            })
            continue

        raw_mol = Chem.MolFromSmiles(raw_smi.strip())
        if raw_mol is None:
            n_invalid += 1
            all_records.append({
                **row,
                "compound_id": raw_id,
                "status": "invalid_smiles",
                "error": "rdkit_parse_failed",
                "canonical_smiles": None,
                "inchikey": None,
                "inchikey14": None,
                "desalted": False,
                "stereo_specified": None,
                "duplicate_of": None,
            })
            continue

        mol = standardize_mol(raw_smi)
        if mol is None or mol.GetNumHeavyAtoms() == 0:
            n_invalid += 1
            all_records.append({
                **row,
                "compound_id": raw_id,
                "status": "invalid_smiles",
                "error": "standardization_failed",
                "canonical_smiles": None,
                "inchikey": None,
                "inchikey14": None,
                "desalted": False,
                "stereo_specified": None,
                "duplicate_of": None,
            })
            continue

        desalted = ("." in raw_smi) or (mol.GetNumHeavyAtoms() != raw_mol.GetNumHeavyAtoms())
        if desalted:
            n_desalted += 1

        try:
            can_smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
            ik_full = Chem.MolToInchiKey(mol).strip().upper()
            ik14 = ik_full[:14]
        except Exception as exc:
            n_invalid += 1
            all_records.append({
                **row,
                "compound_id": raw_id,
                "status": "invalid_smiles",
                "error": f"canonicalization_failed:{exc}",
                "canonical_smiles": None,
                "inchikey": None,
                "inchikey14": None,
                "desalted": desalted,
                "stereo_specified": None,
                "duplicate_of": None,
            })
            continue

        stereo_ok = _check_stereo_specified(mol)
        if not stereo_ok:
            n_stereo_unspec += 1

        n_valid += 1
        dup_of = seen_exact_ik.get(ik_full)
        if dup_of is not None:
            n_dup += 1
            all_records.append({
                **row,
                "compound_id": raw_id,
                "status": "duplicate_exact",
                "error": None,
                "canonical_smiles": can_smi,
                "inchikey": ik_full,
                "inchikey14": ik14,
                "desalted": desalted,
                "stereo_specified": stereo_ok,
                "duplicate_of": dup_of,
            })
            continue

        seen_exact_ik[ik_full] = raw_id
        rec = {
            **row,
            "compound_id": raw_id,
            "status": "valid",
            "error": None,
            "canonical_smiles": can_smi,
            "smiles": can_smi,
            "inchikey": ik_full,
            "inchikey14": ik14,
            "desalted": desalted,
            "stereo_specified": stereo_ok,
            "duplicate_of": None,
            "is_reference_drug": False,
            "library_origin": "user_library",
        }
        all_records.append(rec)
        valid_unique.append(rec)

    accounting = {
        "n_input": n_input,
        "n_valid": n_valid,
        "n_unique_valid": len(valid_unique),
        "n_invalid": n_invalid,
        "n_desalted": n_desalted,
        "n_duplicate_exact": n_dup,
        "n_stereo_unspecified": n_stereo_unspec,
        "n_filtered": 0,
        "n_screened": 0,
        "n_failed": n_invalid,
    }
    return {
        "input_path": str(p),
        "input_sha256": sha256_file(p),
        "accounting": accounting,
        "all_records": all_records,
        "valid_unique": valid_unique,
    }


def init_or_validate_manifest(
    run_id: str,
    route: str,
    target_query: str,
    params: dict[str, Any],
    input_sha256: str,
    model_hashes: dict[str, str],
    tool_versions: dict[str, str],
    resume: bool = False,
) -> dict[str, Any]:
    if route not in VALID_ROUTES:
        raise ValueError(f"Invalid route {route!r}; expected one of {sorted(VALID_ROUTES)}")
    rdir = get_run_dir(run_id)
    rdir.mkdir(parents=True, exist_ok=True)
    mpath = rdir / "manifest.json"
    params_sha = sha256_json(params)

    if mpath.exists():
        existing = json.loads(mpath.read_text(encoding="utf-8"))
        if not resume:
            raise FileExistsError(f"Run {run_id!r} already exists; pass --resume to continue")
        if existing.get("input_sha256") != input_sha256:
            raise ResumeMismatchError("Input library SHA256 changed; refusing stale resume")
        if existing.get("params_sha256") != params_sha:
            raise ResumeMismatchError("Run parameters SHA256 changed; refusing stale resume")
        if existing.get("model_hashes") != model_hashes:
            raise ResumeMismatchError("Model/endpoint hashes changed; refusing stale resume")
        existing["updated_at"] = utc_now_iso()
        atomic_write_json(mpath, existing)
        return existing

    manifest = {
        "run_id": run_id,
        "route": route,
        "target_query": target_query,
        "species": params.get("species", "Homo sapiens"),
        "isoform": params.get("isoform"),
        "created_at": utc_now_iso(),
        "updated_at": utc_now_iso(),
        "input_sha256": input_sha256,
        "params_sha256": params_sha,
        "params": params,
        "model_hashes": model_hashes,
        "tool_versions": tool_versions,
        "seed": int(params.get("seed", 20261119)),
        "overall_status": "running",
        "blocking_reasons": [],
        "accounting": {},
        "stages": {
            st: {"status": "pending", "updated_at": None, "message": None, "coverage": None}
            for st in STAGE_ORDER
        },
    }
    atomic_write_json(mpath, manifest)
    return manifest


def update_manifest_stage(
    manifest: dict[str, Any],
    run_dir: Path,
    stage: str,
    status: str,
    message: str | None = None,
    coverage: dict[str, Any] | None = None,
) -> dict[str, Any]:
    manifest["stages"][stage] = {
        "status": status,
        "updated_at": utc_now_iso(),
        "message": message,
        "coverage": coverage,
    }
    manifest["updated_at"] = utc_now_iso()
    atomic_write_json(run_dir / "manifest.json", manifest)
    return manifest


def finalize_manifest_status(manifest: dict[str, Any], run_dir: Path) -> dict[str, Any]:
    statuses = [manifest["stages"][s]["status"] for s in STAGE_ORDER]
    if any(st == "failed" for st in statuses):
        overall = "failed"
    elif any(st == "blocked" for st in statuses):
        overall = "blocked"
    elif any(st in {"partial", "pending", "running", "skipped"} for st in statuses):
        overall = "partial"
    elif all(st == "completed" for st in statuses):
        overall = "completed"
    else:
        overall = "partial"
    manifest["overall_status"] = overall
    manifest["updated_at"] = utc_now_iso()
    atomic_write_json(run_dir / "manifest.json", manifest)
    return manifest


def build_library_from_pert_ids(
    tokens: list[str],
    store,
    source_label: str = "upstream_screened_hits",
    library_id: str | None = None,
) -> dict[str, Any]:
    # Bridge upstream screened hits (pert_id / compound name / InChIKey) into a standardized screening library.
    cleaned: list[str] = []
    seen_tok: set[str] = set()
    for raw in tokens or []:
        t = str(raw or "").strip()
        if not t or t in seen_tok:
            continue
        seen_tok.add(t)
        cleaned.append(t)

    if not cleaned:
        raise ValueError("pert_ids list is empty")
    if len(cleaned) > MAX_LIBRARY_RECORDS:
        raise ValueError(f"Requested {len(cleaned)} compounds exceeds batch limit {MAX_LIBRARY_RECORDS}")

    by_pid: dict[str, dict[str, Any]] = {}
    by_name: dict[str, dict[str, Any]] = {}
    by_ik: dict[str, dict[str, Any]] = {}
    cols = "pert_id, pert_iname, pert_iname_lower, canonical_smiles, input_smiles, inchikey, moa, clinical_phase"
    col_names = ["pert_id", "pert_iname", "pert_iname_lower", "canonical_smiles", "input_smiles", "inchikey", "moa", "clinical_phase"]

    con = store.db()
    try:
        for i in range(0, len(cleaned), 400):
            chunk = cleaned[i: i + 400]
            ph = ",".join("?" for _ in chunk)
            cur = con.execute(f"SELECT {cols} FROM compounds WHERE pert_id IN ({ph})", chunk)
            for row in cur.fetchall():
                d = dict(zip(col_names, row))
                by_pid[str(d["pert_id"])] = d

        remaining = [t for t in cleaned if t not in by_pid]
        if remaining:
            lowers = [t.lower() for t in remaining]
            for i in range(0, len(lowers), 400):
                chunk = lowers[i: i + 400]
                ph = ",".join("?" for _ in chunk)
                cur = con.execute(f"SELECT {cols} FROM compounds WHERE pert_iname_lower IN ({ph})", chunk)
                for row in cur.fetchall():
                    d = dict(zip(col_names, row))
                    by_name[str(d["pert_iname_lower"])] = d

        remaining2 = [t for t in remaining if t.lower() not in by_name]
        if remaining2:
            for i in range(0, len(remaining2), 400):
                chunk = remaining2[i: i + 400]
                ph = ",".join("?" for _ in chunk)
                cur = con.execute(f"SELECT {cols} FROM compounds WHERE inchikey IN ({ph})", chunk)
                for row in cur.fetchall():
                    d = dict(zip(col_names, row))
                    if d.get("inchikey"):
                        by_ik[str(d["inchikey"])] = d

        resolved_rows: list[dict[str, Any]] = []
        unresolved: list[str] = []
        missing_smiles: list[str] = []
        resolved_pids: list[str] = []
        for tok in cleaned:
            rec = by_pid.get(tok) or by_name.get(tok.lower()) or by_ik.get(tok)
            if rec is None:
                unresolved.append(tok)
                continue
            smi = str(rec.get("canonical_smiles") or rec.get("input_smiles") or "").strip()
            if not smi:
                missing_smiles.append(str(rec.get("pert_id") or tok))
                continue
            pid = str(rec["pert_id"])
            resolved_pids.append(pid)
            resolved_rows.append({
                "compound_id": pid,
                "compound_name": str(rec.get("pert_iname") or pid),
                "smiles": smi,
                "upstream_pert_id": pid,
                "upstream_moa": str(rec.get("moa") or ""),
                "upstream_clinical_phase": str(rec.get("clinical_phase") or ""),
            })

        target_counts: dict[str, int] = {}
        if resolved_pids:
            for i in range(0, len(resolved_pids), 400):
                chunk = resolved_pids[i: i + 400]
                ph = ",".join("?" for _ in chunk)
                for (sym,) in con.execute(
                    f"SELECT target_symbol FROM drug_targets WHERE pert_id IN ({ph}) AND target_symbol IS NOT NULL",
                    chunk,
                ).fetchall():
                    s = str(sym).strip().upper()
                    if s:
                        target_counts[s] = target_counts.get(s, 0) + 1
    finally:
        con.close()

    if not resolved_rows:
        raise ValueError(
            f"None of the {len(cleaned)} requested compounds resolved to valid SMILES "
            f"(unresolved={len(unresolved)}, missing_smiles={len(missing_smiles)})"
        )

    lib_id = validate_safe_id(library_id or f"lib_{uuid.uuid4().hex[:12]}", "library_id")
    lib_dir = get_libraries_root()
    dest = lib_dir / f"{lib_id}.csv"
    with open(dest, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["compound_id", "compound_name", "smiles", "upstream_pert_id", "upstream_moa", "upstream_clinical_phase"],
        )
        writer.writeheader()
        writer.writerows(resolved_rows)

    ing = ingest_and_standardize_library(dest, fmt="csv", max_records=MAX_LIBRARY_RECORDS)
    suggested_targets = [
        {"symbol": sym, "n_hits": cnt}
        for sym, cnt in sorted(target_counts.items(), key=lambda x: (-x[1], x[0]))[:15]
    ]
    return {
        "library_id": lib_id,
        "filename": dest.name,
        "format": "csv",
        "library_path": str(dest),
        "input_sha256": ing["input_sha256"],
        "accounting": ing["accounting"],
        "source_type": "upstream_screened_hits",
        "source_label": source_label,
        "n_requested": len(cleaned),
        "n_resolved": len(resolved_rows),
        "unresolved_pert_ids": unresolved[:50],
        "missing_smiles_pert_ids": missing_smiles[:50],
        "suggested_targets": suggested_targets,
    }
