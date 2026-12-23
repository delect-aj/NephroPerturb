"""Local CPU general ADMET inference (ADMET-AI) separated from physchem/structural alerts."""
from __future__ import annotations

import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from typing import Any

from rdkit import Chem, RDConfig
from rdkit.Chem import Crippen, Descriptors, Lipinski, QED, rdMolDescriptors
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

sys.path.append(os.path.join(RDConfig.RDContribDir, "SA_Score"))
try:
    import sascorer  # type: ignore
except Exception:
    sascorer = None

ROOT = Path(__file__).resolve().parents[3]
DEFAULT_FROZEN_SPEC = ROOT / "config" / "admet_endpoints_frozen.json"
DEFAULT_ADMET_PYTHON = "/public/home/dongb/miniforge3/envs/nephro_admet/bin/python"

_PAINS_CATALOG = None


def _get_pains():
    global _PAINS_CATALOG
    if _PAINS_CATALOG is None:
        params = FilterCatalogParams()
        for name in ("PAINS_A", "PAINS_B", "PAINS_C"):
            params.AddCatalog(getattr(FilterCatalogParams.FilterCatalogs, name))
        _PAINS_CATALOG = FilterCatalog(params)
    return _PAINS_CATALOG


def load_frozen_admet_spec(spec_path: Path | str | None = None) -> dict[str, Any]:
    p = Path(spec_path) if spec_path else DEFAULT_FROZEN_SPEC
    if not p.exists():
        raise FileNotFoundError(f"Frozen ADMET endpoint specification missing: {p}")
    return json.loads(p.read_text(encoding="utf-8"))


def compute_physchem_and_alerts(smiles: str | None) -> dict[str, Any]:
    """Compute physicochemical descriptors & structural alerts (NOT ADMET success metrics)."""
    if not isinstance(smiles, str) or not smiles.strip():
        return {"status": "invalid_smiles"}
    mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None:
        return {"status": "invalid_smiles"}
    mw = float(Descriptors.MolWt(mol))
    logp = float(Crippen.MolLogP(mol))
    hbd = int(Lipinski.NumHDonors(mol))
    hba = int(Lipinski.NumHAcceptors(mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    rotb = int(Lipinski.NumRotatableBonds(mol))
    qed_v = float(QED.qed(mol))
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
    lip_viol = int(mw > 500) + int(logp > 5) + int(hbd > 5) + int(hba > 10)
    pains_n = len(_get_pains().GetMatches(mol))
    sa = float(sascorer.calculateScore(mol)) if sascorer is not None else None
    return {
        "status": "ok",
        "mw": round(mw, 2),
        "logp": round(logp, 3),
        "tpsa": round(tpsa, 2),
        "hbd": hbd,
        "hba": hba,
        "rotb": rotb,
        "qed": round(qed_v, 3),
        "fraction_csp3": round(fsp3, 3),
        "lipinski_violations": lip_viol,
        "pains_count": int(pains_n),
        "sa_score": round(sa, 3) if sa is not None else None,
        "note": "Physicochemical properties and structural alerts only; not ADMET or clinical success rates",
    }


def _run_admet_ai_subprocess(
    valid_smiles: list[str],
    admet_python: str,
    workers: int = 2,
    timeout: int = 300,
) -> dict[str, Any]:
    if not Path(admet_python).exists():
        return {"ok": False, "error": f"ADMET python binary missing: {admet_python}"}
    if not valid_smiles:
        return {"ok": True, "rows": []}

    runner = (
        "import json, os, sys; "
        "os.environ['CUDA_VISIBLE_DEVICES']=''; "
        "from admet_ai import ADMETModel; "
        "in_p, out_p = sys.argv[1], sys.argv[2]; "
        "smis = json.loads(open(in_p).read()); "
        "m = ADMETModel(include_physchem=False, num_workers=0); "
        "df = m.predict(smiles=smis); "
        "open(out_p, 'w').write(json.dumps({'columns': list(df.columns), 'rows': df.to_dict('records')}))"
    )
    env = os.environ.copy()
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["OMP_NUM_THREADS"] = str(max(1, min(int(workers), 4)))
    env["MKL_NUM_THREADS"] = env["OMP_NUM_THREADS"]

    with tempfile.TemporaryDirectory() as td:
        in_p = Path(td) / "in_smiles.json"
        out_p = Path(td) / "out_admet.json"
        in_p.write_text(json.dumps(valid_smiles), encoding="utf-8")
        cp = subprocess.run(
            [admet_python, "-c", runner, str(in_p), str(out_p)],
            env=env,
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
        if cp.returncode != 0 or not out_p.exists():
            return {
                "ok": False,
                "error": (cp.stderr or cp.stdout or f"admet_ai_rc_{cp.returncode}")[-400:],
            }
        payload = json.loads(out_p.read_text(encoding="utf-8"))
        return {"ok": True, **payload}


def score_admet_batch(
    records: list[dict[str, Any]],
    spec_path: Path | str | None = None,
    admet_python: str | None = None,
    workers: int = 2,
    timeout: int = 300,
) -> dict[str, Any]:
    """Run local CPU ADMET-AI + separate RDKit physchem/SAscore across records."""
    spec = load_frozen_admet_spec(spec_path)
    py_bin = admet_python or os.environ.get("NEPHRO_ADMET_PYTHON", spec.get("python_bin") or DEFAULT_ADMET_PYTHON)

    physchem_list: list[dict[str, Any]] = []
    valid_indices: list[int] = []
    valid_smiles: list[str] = []

    for i, rec in enumerate(records):
        smi = rec.get("canonical_smiles") or rec.get("smiles")
        ps = compute_physchem_and_alerts(smi if isinstance(smi, str) else None)
        physchem_list.append(ps)
        if ps["status"] == "ok":
            valid_indices.append(i)
            valid_smiles.append(str(smi))

    raw_admet = _run_admet_ai_subprocess(valid_smiles, py_bin, workers=workers, timeout=timeout)
    endpoint_defs = spec["admet_endpoints"]
    ep_ids = [e["id"] for e in endpoint_defs]

    if not raw_admet.get("ok"):
        out_records = []
        for i, rec in enumerate(records):
            out_records.append({
                "compound_id": rec.get("compound_id") or f"row_{i}",
                "admet_status": "failed",
                "admet_error": raw_admet.get("error"),
                "evaluated_endpoint_count": 0,
                "endpoints": {eid: {"value": None, "status": "not_evaluated"} for eid in ep_ids},
                "physchem_alerts": physchem_list[i],
            })
        return {
            "status": "failed",
            "tool": spec["tool"],
            "version": spec["version"],
            "license": spec["license"],
            "error": raw_admet.get("error"),
            "n_total": len(records),
            "n_succeeded": 0,
            "records": out_records,
        }

    pred_by_idx: dict[int, dict[str, Any]] = {}
    for pos, orig_i in enumerate(valid_indices):
        pred_by_idx[orig_i] = raw_admet["rows"][pos]

    out_records = []
    n_succeeded = 0
    for i, rec in enumerate(records):
        cid = rec.get("compound_id") or f"row_{i}"
        row_pred = pred_by_idx.get(i)
        if row_pred is None:
            out_records.append({
                "compound_id": cid,
                "admet_status": "invalid_smiles",
                "evaluated_endpoint_count": 0,
                "endpoints": {eid: {"value": None, "status": "not_evaluated"} for eid in ep_ids},
                "physchem_alerts": physchem_list[i],
            })
            continue

        ep_out: dict[str, Any] = {}
        eval_cnt = 0
        for edef in endpoint_defs:
            eid = edef["id"]
            val = row_pred.get(eid)
            pct = row_pred.get(f"{eid}_drugbank_approved_percentile")
            if val is not None and val == val:  # not NaN
                eval_cnt += 1
                ep_out[eid] = {
                    "value": round(float(val), 4),
                    "units": edef["units"],
                    "category": edef["category"],
                    "favorable_direction": edef["favorable_direction"],
                    "drugbank_approved_percentile": round(float(pct), 1) if (pct is not None and pct == pct) else None,
                    "status": "evaluated",
                }
            else:
                ep_out[eid] = {"value": None, "units": edef["units"], "status": "not_evaluated"}

        if eval_cnt == 0:
            st = "failed"
        elif eval_cnt < len(ep_ids):
            st = "partial"
            n_succeeded += 1
        else:
            st = "ok"
            n_succeeded += 1

        out_records.append({
            "compound_id": cid,
            "admet_status": st,
            "evaluated_endpoint_count": eval_cnt,
            "endpoints": ep_out,
            "physchem_alerts": physchem_list[i],
        })

    overall = "completed" if (valid_indices and n_succeeded == len(valid_indices)) else ("partial" if n_succeeded > 0 else "failed")
    return {
        "status": overall,
        "tool": spec["tool"],
        "version": spec["version"],
        "license": spec["license"],
        "n_total": len(records),
        "n_valid_input": len(valid_indices),
        "n_succeeded": n_succeeded,
        "records": out_records,
    }
