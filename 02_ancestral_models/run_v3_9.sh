#!/bin/bash
# Workflow A v3.9 clean canonical runner (approval-ready; do NOT launch full release without PI approval).
# Drops v38_gzip.py, v38_memo.py, v38_paths.py, and cv6lib_cache.py theater.
# Usage: run_v3_9.sh --step6-dir DIR --step7-dir DIR --out RELEASE_DIR [--link-alignments] [--reuse-genespace DIR]
set -euo pipefail
B=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
PY="$B/tools/env/bin/python"
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1

exec "$PY" "$B/scripts/08_assemble_outputs_v3_9.py" "$@"
