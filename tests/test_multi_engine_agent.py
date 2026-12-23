import uuid
import sys
from pathlib import Path

ROOT = Path("/public/home/dongb/agent/renalkb")
sys.path.insert(0, str(ROOT / "backend"))

from app.main import _AGENT_TOOLS  # noqa: E402
from app.react_agent import execute_agent_stream  # noqa: E402


def run_q(q, sid=None, att=None):
    ev = []
    res = execute_agent_stream(
        q,
        _AGENT_TOOLS,
        lambda e, d: ev.append((e, d)),
        session_id=sid,
        mode="fast",
        include_literature=False,
        attachments=att,
    )
    gates = [f"{d.get('gate')}:{d.get('status')}" for e, d in ev if e == "policy_gate"]
    sk = res["skill_id"]
    st = res["status"]
    ver = res.get("verification", {}).get("verified")
    nsteps = len(res.get("steps", []))
    print(f"Q={q[:52]}... -> skill={sk} status={st} verified={ver} gates={gates} steps={nsteps}")
    assert st == "ok" and ver is True, (res.get("summary"), res.get("verification"))
    return res


def main():
    sid = uuid.uuid4().hex[:10]
    r1 = run_q("Find reversal drugs for DKD_tub, rescue tubular FAO (M2), and audit 41-ADMET safety", sid=sid)
    assert r1.get("admet_audit") and r1["admet_audit"]["n_traps_flagged"] >= 1, r1.get("admet_audit")

    r2 = run_q("Assess metabolic risk for HG00403 germline DNA with age 65 and BMI 33")
    assert r2.get("metabolic_profile") and r2["metabolic_profile"]["scores"]["pure_genetic_or_tx_prob"] == 0.62026

    r3 = run_q("Evaluate ACE target pocket docking gate and stereochemistry")
    assert r3.get("target_gate")["pocket_qc"]["docking_gate"] == "BLOCKED"

    r4 = run_q("Evaluate PPARA target pocket quality, top leads vs fenofibrate Me-Better, and 41-ADMET")
    assert r4.get("me_better")["lead_name"] == "MK-0767"

    r5 = run_q("Evaluate SMILES COc1ccc(CC2OC(=O)NC2=O)cc1C(=O)NCc1ccc(C(F)(F)F)cc1 nephrotoxicity via T-DIKI v3 and 41-ADMET")
    assert r5.get("tdiki_detail")["renal_injury_prediction"]["tdiki_tier"] == "Moderate"

    # Multi-turn follow-up on r1's session
    r6 = run_q("Compare #1 and #2 head-to-head", sid=sid)
    assert r6.get("comparison") and len(r6["comparison"]["compounds"]) == 2

    print("ALL 6 MULTI-ENGINE AGENT SCENARIOS PASSED!")


if __name__ == "__main__":
    main()
