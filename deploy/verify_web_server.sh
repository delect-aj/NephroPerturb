#!/usr/bin/env bash
# Self-contained acceptance test for RenalKB–NephroAgent v2.0.0 (zero external dependencies beyond curl + python3 stdlib).
# Usage: bash deploy/verify_web_server.sh [BASE_URL]
# Example: bash deploy/verify_web_server.sh http://127.0.0.1:8091
set -euo pipefail

BASE="${1:-http://127.0.0.1:8091}"
BASE="${BASE%/}"

echo "=== RenalKB–NephroAgent v2.0.0 Web Acceptance Check: ${BASE} ==="

python3 - "$BASE" <<'PY'
import json
import sys
import urllib.error
import urllib.request

BASE = sys.argv[1]

def get_raw(path: str, timeout: int = 20):
    req = urllib.request.Request(f"{BASE}{path}", method="GET")
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.status, r.headers.get("Content-Type", ""), r.read()

def get_json(path: str, timeout: int = 20):
    st, _, body = get_raw(path, timeout=timeout)
    assert st == 200, (path, st)
    return json.loads(body.decode("utf-8"))

def post_json(path: str, payload: dict, timeout: int = 30):
    req = urllib.request.Request(
        f"{BASE}{path}",
        data=json.dumps(payload).encode("utf-8"),
        headers={"Content-Type": "application/json"},
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=timeout) as r:
        assert r.status == 200, (path, r.status)
        return json.loads(r.read().decode("utf-8"))

# 1. /health & status
h = get_json("/health")
assert h.get("status") == "ok" and h.get("version") == "2.0.0", h
print(f"[PASS] /health: version={h['version']}, mode={h.get('mode')}, llm={h.get('llm_configured')}, mcp={h.get('mcp_mounted')}, compounds={h.get('compounds')}")

st = get_json("/api/v1/agent/status")
assert st.get("version") == "2.0.0", st
sk = get_json("/api/v1/agent/skills")
assert len(sk.get("skills") or []) == 8, sk
print(f"[PASS] /api/v1/agent/skills: {len(sk['skills'])} skills active")

# 2. Static UI routes & structure PNGs
for route in ("/", "/metabolic-risk/", "/target-screening/", "/skills/", "/docs/", "/compound/", "/target/", "/cases/"):
    code, ctype, data = get_raw(route)
    assert code == 200 and len(data) > 500, (route, code, len(data))
code, ctype, img = get_raw("/api/v1/drug-activity/structures/PPARA_lead.png")
assert code == 200 and img.startswith(b"\x89PNG"), (code, ctype)
print("[PASS] Static UI routes (8 pages) & structure PNGs (HTTP 200)")

# 3. T-DIKI v3 compound explain
ex = get_json("/api/v1/compound/ibuprofen/explain")
assert "tdiki_tier" in ex and "contributions" in ex, ex
assert ex.get("tdiki_struct") is not None or ex.get("tdiki_prob") is not None, ex
print(f"[PASS] /api/v1/compound/ibuprofen/explain: tier={ex.get('tdiki_tier')}, 3d={ex.get('tdiki_3d')}, tr={ex.get('tdiki_transporter')}")

# 4. CG-MetaFormer Track-G invariance & Dual-Benefit Rescue
dna = post_json("/api/v1/glycolipid/predict-dna", {"sample_id": "HG00403", "ancestry": "EAS", "age": 68, "sex": "M", "bmi": 34})
assert dna["scores"]["pure_genetic_or_tx_prob"] == 0.62026, dna
assert dna["scores"]["calibrated_warning_prob"] == 0.92272, dna
resq = post_json("/api/v1/glycolipid/dual-rescue", {"focus_module": "M2", "top_k": 5})
assert len(resq.get("results") or []) == 5, resq
print(f"[PASS] CG-MetaFormer Track-G ({dna['runtime_backend']}) & Dual-Benefit Rescue (top 5)")

# 5. Target CADD Gate-4 Block (ACE) & Pass/Me-Better (PPARA) & Overview JSON
ace = get_json("/api/v1/drug-activity/target/ACE")
assert ace["pocket_qc"]["docking_gate"] == "BLOCKED", ace
ppara = get_json("/api/v1/drug-activity/target/PPARA")
assert ppara["pocket_qc"]["docking_gate"] == "PASS" and ppara["me_better"]["lead_name"] == "MK-0767", ppara
ov = get_json("/api/v1/drug-activity/overview")
assert len(ov.get("redock_benchmark") or []) >= 10, ov
print("[PASS] Target Screening Gate-4 (ACE=BLOCKED, PPARA=PASS/MK-0767) & Overview JSON")

# 6. 41-ADMET Audit
adm = post_json("/api/v1/admet/audit", {"compounds": ["metformin", "homoharringtonine"]})
assert adm["n_audited"] == 2 and adm["n_traps_flagged"] >= 1, adm
print(f"[PASS] 41-ADMET Audit: audited={adm['n_audited']}, traps_quarantined={adm['n_traps_flagged']}")

# 7. T-DIKI v3 SMILES (accept both Full 'ok' and 1-core Lite 'lite_proxy_only')
td = post_json("/api/v1/tdiki/score", {"smiles": ["COc1ccc(CC2OC(=O)NC2=O)cc1C(=O)NCc1ccc(C(F)(F)F)cc1"], "compound_ids": ["MK-0767"]})
rec0 = (td.get("results") or [{}])[0]
assert rec0.get("status") in ("ok", "ok_library_matched", "lite_proxy_only"), rec0
print(f"[PASS] /api/v1/tdiki/score (MK-0767 SMILES): status={rec0.get('status')}, tier={rec0.get('renal_injury_prediction', {}).get('tdiki_tier')}")

# 8. SSE Policy-Gate Stream (fast deterministic mode)
req = urllib.request.Request(
    f"{BASE}/api/v1/agent/stream",
    data=json.dumps({
        "text": "Inspect the target structure and pocket quality gate for ACE prior to virtual screening",
        "mode": "fast",
        "include_literature": False,
    }).encode("utf-8"),
    headers={"Content-Type": "application/json", "Accept": "text/event-stream"},
    method="POST",
)
events = []
done = {}
with urllib.request.urlopen(req, timeout=30) as resp:
    assert resp.status == 200 and "text/event-stream" in resp.headers.get("Content-Type", "")
    cur_ev = "message"
    cur_data = []
    for raw in resp:
        line = raw.decode("utf-8", errors="replace").rstrip("\r\n")
        if not line:
            if cur_data:
                pl = json.loads("\n".join(cur_data))
                events.append(cur_ev)
                if cur_ev == "done":
                    done = pl
                cur_ev = "message"
                cur_data = []
            continue
        if line.startswith("event:"):
            cur_ev = line[6:].strip()
        elif line.startswith("data:"):
            cur_data.append(line[5:].strip())
assert "policy_gate" in events and done.get("status") == "ok" and done.get("verification", {}).get("verified") is True, (events, done)
print(f"[PASS] /api/v1/agent/stream SSE: Gate-4 BLOCKED verified=True ({len(events)} events)")
PY

if command -v pgrep >/dev/null 2>&1; then
  PID=$(pgrep -f "python.*uvicorn app\\.main:app" | tail -n 1 || true)
  if [ -n "$PID" ] && [ -r "/proc/$PID/status" ]; then
    echo "=== Local uvicorn Resource Status (PID=$PID) ==="
    grep -E "VmRSS|VmHWM|Threads|Cpus_allowed_list" "/proc/$PID/status" || true
  fi
fi

echo "=== ALL WEB ACCEPTANCE CHECKS PASSED ==="
