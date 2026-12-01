#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

OFFLINE_DEMO="true"
if [[ "${1:-}" == "--live" ]]; then
  OFFLINE_DEMO="false"
fi

export ENZYSTAB_OFFLINE_DEMO="$OFFLINE_DEMO"
export PYTHONUNBUFFERED=1

echo "[EnzyStab] Launching API (:8000), SQLite WAL Worker, and Next.js UI (:3000) | OFFLINE_DEMO=$OFFLINE_DEMO"

cleanup() {
  echo ""
  echo "[EnzyStab] Stopping services..."
  kill "${API_PID:-}" "${WORKER_PID:-}" "${FE_PID:-}" 2>/dev/null || true
}
trap cleanup EXIT INT TERM

python3 -m uvicorn backend.app.main:app --host 127.0.0.1 --port 8000 &
API_PID=$!

python3 -m backend.app.workers.scan_worker --poll-interval 1.0 &
WORKER_PID=$!

if [[ -d "frontend/.next" ]]; then
  npm --prefix frontend run start &
else
  npm --prefix frontend run dev &
fi
FE_PID=$!

echo "[EnzyStab] Ready at http://localhost:3000 (API: http://127.0.0.1:8000/docs)"
wait "$API_PID"
