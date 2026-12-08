#!/bin/bash
# Submit the B panel chain for one run: design -> (calibrate, counts x108) -> lookup -> coverage -> absence x100 -> panel.
# Run from the gated panelchain job (b_panelchain.sbatch) or by hand; re-running it reuses stages already submitted. B-rev9: requeue-safe stages, time limits ~2-3x expected (design 6 h since B-results-106: every event + every absence-type unit), each stage
# with a b_gate.py gate (auto-retry, retries.tsv, TIMEOUTS_<stage>.txt); dependents use afterok on the gate.
set -euo pipefail
B="${SORGHUM_HPC_DIR:?Set SORGHUM_HPC_DIR (see config.env.example)}/lof_census_v6B"
R=$1
BONLY=${2:-}   # B-results-106: --b-only = the final Pipeline B run: design -> counts x108 -> designcheck, then stop (no C stages)
J=scripts/b_job.sbatch
G="python3 $B/scripts/b_gate.py submit --run $R"
chk() { [ -n "${2:-}" ] || { echo "submission of stage $1 failed"; exit 1; }; }
X="--sbatch-opt export=ALL --sbatch-opt partition=schnablelab,batch,guest"
cd $B
NABS=$(cd $B/scripts && python3 -c "import config; print(config.B_ABS_SHARDS)")   # B-rev10-11: absence shards from config
read d gd < <($G --stage design $X --sbatch-opt job-name=b6_design --sbatch-opt mem=48G --sbatch-opt time=6:00:00 -- $J b06_panel.py design $R) ; chk design $gd
if [ "$BONLY" = --b-only ]; then
  # ~95M keys (all events + every absence-type unit): genome counter ~4.3 GB (measured 4.0 GB at 100M keys), longer key load
  read k gk < <($G --stage counts --array 1-108 --dep afterok:$gd $X --sbatch-opt job-name=b6_counts --sbatch-opt mem=12G --sbatch-opt time=3:00:00 -- $J b06_panel.py counts $R --index {A}) ; chk counts $gk
  read dc gdc < <($G --stage designcheck --dep afterok:$gk $X --sbatch-opt job-name=b6_dcheck --sbatch-opt mem=32G --sbatch-opt time=2:00:00 -- $J b06_panel.py designcheck $R) ; chk designcheck $gdc
  echo "B-only: design=$d/$gd counts=$k/$gk designcheck=$dc/$gdc"; exit 0
fi
read c gc < <($G --stage calibrate --dep afterok:$gd $X --sbatch-opt job-name=b6_calib --sbatch-opt mem=4G --sbatch-opt time=0:30:00 -- $J b06_panel.py calibrate $R) ; chk calibrate $gc
read k gk < <($G --stage counts --array 1-108 --dep afterok:$gd $X --sbatch-opt job-name=b6_counts --sbatch-opt mem=8G --sbatch-opt time=1:00:00 -- $J b06_panel.py counts $R --index {A}) ; chk counts $gk
# B-results-100: design category gate after the genome counts (aborts the chain when an assay category has no specific ALT k-mers)
read dc gdc < <($G --stage designcheck --dep afterok:$gk $X --sbatch-opt job-name=b6_dcheck --sbatch-opt mem=32G --sbatch-opt time=2:00:00 -- $J b06_panel.py designcheck $R) ; chk designcheck $gdc
read x gx < <($G --stage kidx $X --sbatch-opt job-name=b6_kidx --sbatch-opt mem=4G --sbatch-opt time=4:00:00 -- $J b_lookup.py index) ; chk kidx $gx
read l gl < <($G --stage lookup --dep afterok:$gc:$gx $X --sbatch-opt job-name=b6_lookup --sbatch-opt mem=64G --sbatch-opt time=3:00:00 -- $J b_lookup.py lookup $R) ; chk lookup $gl
read v gv < <($G --stage coverage --dep afterok:$gk:$gl:$gdc $X --sbatch-opt job-name=b6_cov --sbatch-opt mem=8G --sbatch-opt time=1:00:00 -- $J b06_panel.py coverage $R) ; chk coverage $gv
read ab gab < <($G --stage absence --array 1-$NABS --dep afterok:$gv $X --sbatch-opt job-name=b6_absence --sbatch-opt mem=8G --sbatch-opt time=2:00:00 -- $J b06_panel.py absence $R --index {A}) ; chk absence $gab
read p gp < <($G --stage panel --dep afterok:$gab $X --sbatch-opt job-name=b6_panel --sbatch-opt mem=24G --sbatch-opt time=4:00:00 -- $J b06_panel.py panel $R) ; chk panel $gp
echo design=$d/$gd calibrate=$c/$gc counts=$k/$gk designcheck=$dc/$gdc kidx=$x/$gx lookup=$l/$gl coverage=$v/$gv absence=$ab/$gab panel=$p/$gp
