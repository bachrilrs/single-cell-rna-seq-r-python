#!/usr/bin/env bash
set -euo pipefail
ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"
command -v Rscript >/dev/null 2>&1 || { echo "Error: Rscript is required." >&2; exit 1; }
Rscript --vanilla scripts/pbmc3k_analysis.R
