#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"
command -v uv >/dev/null 2>&1 || { echo "Error: uv is required; run bash scripts/setup.sh first." >&2; exit 1; }
uv run --frozen jupyter lab notebooks/pbmc3k_analysis.ipynb
