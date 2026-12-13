#!/usr/bin/env bash
set -euo pipefail
ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"
command -v Rscript >/dev/null 2>&1 || { echo "Error: Rscript is required." >&2; exit 1; }
command -v curl >/dev/null 2>&1 || { echo "Error: curl is required to fetch donor assignments." >&2; exit 1; }
Rscript --vanilla scripts/download_data.R

RAW_DIR="$ROOT_DIR/data/raw/ifnb"
mkdir -p "$RAW_DIR"
SOURCE_COMMIT="ec493d3a4fdb78a1141588c196358dfab1030935"

download_checked() {
  local filename="$1" expected_sha256="$2" destination="$RAW_DIR/$1" temporary check_file actual
  temporary="$(mktemp)"
  if [[ -f "$destination" ]]; then
    check_file="$destination"
  else
    curl --fail --location --silent --show-error \
      "https://raw.githubusercontent.com/yelabucsf/demuxlet_paper_code/$SOURCE_COMMIT/fig3/$filename" \
      --output "$temporary"
    check_file="$temporary"
  fi

  if command -v shasum >/dev/null 2>&1; then
    actual="$(shasum -a 256 "$check_file" | awk '{print $1}')"
  elif command -v sha256sum >/dev/null 2>&1; then
    actual="$(sha256sum "$check_file" | awk '{print $1}')"
  else
    echo "Error: shasum or sha256sum is required to verify donor files." >&2
    rm -f "$temporary"
    return 1
  fi
  if [[ "$actual" != "$expected_sha256" ]]; then
    echo "Error: checksum mismatch for $filename; downloaded file was not accepted." >&2
    rm -f "$temporary"
    return 1
  fi
  if [[ "$check_file" == "$temporary" ]]; then
    mv "$temporary" "$destination"
  else
    rm -f "$temporary"
  fi
  echo "Verified $filename"
}

download_checked "ye1.ctrl.8.10.sm.best" "2eb8556fa52ed03b598463ac844af68e09492d963960e4c260503fad6b00c393"
download_checked "ye2.stim.8.10.sm.best" "dbed385727f880920a35acf82e3354161ca51a00bddeea4e7fac6fcdde73dfb5"
echo "IFNB data and donor-assignment files are available locally; none are tracked by Git."
