#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

if ! command -v uv >/dev/null 2>&1; then
  echo "Error: uv is required. Install uv using its official instructions, then rerun this script." >&2
  exit 1
fi
if ! command -v python3 >/dev/null 2>&1; then
  echo "Error: Python 3.13 or newer is required." >&2
  exit 1
fi
python3 - <<'PY'
import sys
if sys.version_info < (3, 13):
    raise SystemExit("Error: Python 3.13 or newer is required.")
PY

uv sync --frozen
echo "Environment ready. Run bash scripts/download_data.sh, then bash scripts/run.sh."
