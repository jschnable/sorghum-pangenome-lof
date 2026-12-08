#!/bin/bash
# Pull a completed genome run and regenerate local results. --force archives the previous results.
set -euo pipefail
FORCE=0
case "${1:-}" in
  --force) FORCE=1 ;;
  '') ;;
  *) echo "Usage: $0 [--force]" >&2; exit 2 ;;
esac

L=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
HPC_HOST="${SORGHUM_HPC_HOST:-swan}"
HPC_ROOT="${SORGHUM_HPC_DIR:?Set SORGHUM_HPC_DIR (see config.env.example)}"
H=${H:-${HPC_HOST}:${HPC_ROOT}/lof_census_v6B/work/genome_v6B}
E=${E:-"ssh -o BatchMode=yes"}
RUN=$L/work/genome_v6B
RES=$L/genome/results
if [[ -e $RES && $FORCE == 0 ]]; then
  echo "$RES exists. Use --force to archive it and install a fresh report." >&2
  exit 1
fi

mkdir -p "$RUN"
rsync -a --delete -e "$E" --include='stage_ok_*.txt' --include='TIMEOUTS_*.txt' \
  --include='B_ONLY' --include='retries.tsv' --exclude='*' "$H/" "$RUN/"
shopt -s nullglob
timeouts=("$RUN"/TIMEOUTS_*.txt)
if (( ${#timeouts[@]} )); then
  echo "Incomplete stages:" >&2
  cat "${timeouts[@]}" >&2
  exit 1
fi
stages=(miniprot db analyze plan calls panelchain design counts designcheck)
if [[ ! -f $RUN/B_ONLY ]]; then
  stages+=(pack coverage absence panel)
fi
for st in "${stages[@]}"; do
  [[ -s $RUN/stage_ok_$st.txt ]] || { echo "Stage $st has no clean-completion marker" >&2; exit 1; }
done

# Mirror into an empty input directory so old panel files cannot appear in a B-only report.
INPUT=$(mktemp -d "$RUN/finalize-input.XXXXXXXX")
STAGED=$(mktemp -d "$L/genome/.results.XXXXXXXX")
trap 'rm -rf -- "$INPUT" "$STAGED"' EXIT
mkdir "$INPUT/kmer"
rsync -a -e "$E" "$H/calls" "$H/templates" "$H/submissions.txt" "$INPUT/"
rsync -a -e "$E" "$H/kmer/design_summary.json" "$H/kmer/design_category_check.json" "$INPUT/kmer/"
if [[ ! -f $RUN/B_ONLY ]]; then
  rsync -a -e "$E" "$H/panel" "$INPUT/"
  rsync -a -e "$E" "$H/kmer/absence_c0.json" "$H/kmer/line_coverage.tsv" "$INPUT/kmer/"
fi
rsync -a -e "$E" "${HPC_HOST}:${HPC_ROOT}/v3_patch/lof_census/compute/v2/gather_r1/assembly_stats.tsv" "$INPUT/v4_assembly_stats.tsv"

cd "$L/scripts"
export PYTHONPATH="$L/vendor${PYTHONPATH:+:$PYTHONPATH}"
python3 b07_report.py "$INPUT" --out "$STAGED"
python3 b12_readme.py "$INPUT" "$STAGED" --run-label "$H"
guards=("$INPUT"/calls/runtime_guard.*.tsv)
if (( ${#guards[@]} )); then
  awk 'NR==1 || $1!="unit"' "${guards[@]}" > "$STAGED/runtime_guard_report.tsv"
fi

if [[ -e $RES ]]; then
  [[ $FORCE == 1 ]] || { echo "$RES appeared during finalization. Use --force to replace it." >&2; exit 1; }
  BACKUP=$(mktemp -d "$RUN/previous-results.XXXXXXXX")
  mv -- "$RES" "$BACKUP/results"
  if ! mv -T -- "$STAGED" "$RES"; then
    mv -T -- "$BACKUP/results" "$RES"
    exit 1
  fi
  echo "Previous results archived in $BACKUP/results"
else
  mv -T -- "$STAGED" "$RES"
fi
python3 b08_manifest.py
