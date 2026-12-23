#!/usr/bin/env bash
set -euo pipefail
api=${API_URL:-http://127.0.0.1:8091}
web=${WEB_URL:-$api}
curl -fsS "$api/health" > /dev/null && echo "api ok" || { echo "api DOWN"; exit 1; }
for route in "/" "/metabolic-risk/" "/target-screening/"; do
  curl -fsS -o /dev/null -w "web ${route} %{http_code}\n" "${web}${route}" || { echo "web DOWN on ${route}"; exit 1; }
done
