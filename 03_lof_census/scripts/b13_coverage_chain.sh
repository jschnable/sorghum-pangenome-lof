#!/bin/bash
# B-rev6-6 line-coverage calibration ONLY (James-approved): prep -> (counts x108, calibrate) -> lookup -> coverage. Login node (sbatch only).
set -euo pipefail
B="${SORGHUM_HPC_DIR:?Set SORGHUM_HPC_DIR (see config.env.example)}/lof_census_v6B"
R=$B/work/coverage_cal_v6B
cd $B
[ -e $R ] && { echo "refusing: $R exists"; exit 1; }
mkdir -p $R
p=$(sbatch --parsable --job-name=b6c_prep --mem=8G --time=1:00:00 --output=logs/covcal_prep_%j.out scripts/b_job.sbatch b13_coverage_cal.py prep $R)
k=$(sbatch --parsable --job-name=b6c_counts --array=1-108%54 --mem=2G --time=1:00:00 --dependency=afterok:$p --output=logs/covcal_counts_%A_%a.out scripts/b_job.sbatch b06_panel.py counts $R --index {A})
c=$(sbatch --parsable --job-name=b6c_calib --mem=4G --time=1:00:00 --dependency=afterok:$p --output=logs/covcal_calib_%j.out scripts/b_job.sbatch b06_panel.py calibrate $R)
l=$(sbatch --parsable --job-name=b6c_lookup --mem=4G --time=2:00:00 --dependency=afterok:$c --output=logs/covcal_lookup_%j.out scripts/b_job.sbatch b_lookup.py lookup $R)
v=$(sbatch --parsable --job-name=b6c_cov --mem=4G --time=1:00:00 --dependency=afterok:$k:$l --output=logs/covcal_coverage_%j.out scripts/b_job.sbatch b06_panel.py coverage $R)
echo prep=$p counts=$k calibrate=$c lookup=$l coverage=$v | tee $R/submissions.txt
