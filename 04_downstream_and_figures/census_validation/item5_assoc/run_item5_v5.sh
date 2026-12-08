#!/usr/bin/env bash
# v5 (2026-11-14): local replacement for run_item5.sh. Prep = frozen v4 census products (copied) + item5_prep_pheno_v5.py;
# stage 1 = item5_panicle.py per trait (was HCC GEMMA array); stage 2 = item5_classify.py + item5_compare_AB.py; then
# item5_multiallele.py. All local, one process at a time.
set -euo pipefail
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
WP="${SORGHUM_DATA_DIR:-$(pwd)/data}"
HERE="$WP/v5_downstream/lof_census_results/item5_assoc"
OUT="${ITEM5_OUT:-$HERE/results_final_v39}"
S="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "$OUT/logs" "$OUT/stage1" "$OUT/classified/AB" "$OUT/multiallele"
cd "$HERE"
if [[ ${1:-all} == all || ${1:-} == stage1 ]]; then
  for T in $(grep -v '^#' $OUT/prep/traits.tsv | awk -F'\t' 'NR>1{print $1}'); do
    [[ -z ${FORCE:-} && -s $OUT/stage1/$T/$T.run.json ]] && continue
    python3 $S/item5_panicle.py --prep $OUT/prep --trait $T --out $OUT/stage1 > $OUT/logs/stage1_$T.log 2>&1
    tail -1 $OUT/logs/stage1_$T.log
  done
fi
if [[ ${1:-all} == all || ${1:-} == stage2 ]]; then
  python3 $S/item5_classify.py --prep $OUT/prep --stage1 $OUT/stage1 --out $OUT/classified --label FINAL > $OUT/logs/stage2_classify.log 2>&1
  python3 $S/item5_compare_AB.py --prep $OUT/prep --classified $OUT/classified --out $OUT/classified/AB --label FINAL > $OUT/logs/stage2_AB.log 2>&1
fi
if [[ ${1:-all} == all || ${1:-} == multi ]]; then
  python3 $S/item5_multiallele.py --prep $OUT/prep --out $OUT/multiallele > $OUT/logs/multiallele.log 2>&1
fi
echo done
