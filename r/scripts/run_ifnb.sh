#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

command -v Rscript >/dev/null 2>&1 || { echo "Error: Rscript is required." >&2; exit 1; }
[[ -f data/raw/ifnb/ye1.ctrl.8.10.sm.best ]] || {
  echo "Error: IFNB donor files are missing; run bash scripts/download_data.sh first." >&2
  exit 1
}
[[ -f data/raw/ifnb/ye2.stim.8.10.sm.best ]] || {
  echo "Error: IFNB donor files are missing; run bash scripts/download_data.sh first." >&2
  exit 1
}

Rscript --vanilla scripts/ifnb_analysis.R
