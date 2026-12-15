#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
# Create a separate environment; do not modify an existing analysis environment.
if command -v mamba >/dev/null; then mamba env create -f environment.yml; else conda env create -f environment.yml; fi
# After activation, inspect versions using scripts/check_environment.sh.
