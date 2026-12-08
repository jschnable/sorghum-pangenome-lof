#!/bin/bash
# Generic B job wrapper: sbatch [opts] b_job.sbatch <script.py> [args...]; {A} in args = SLURM_ARRAY_TASK_ID, {A0} = task-1
# B-rev9-2: --requeue (guest preemption): every stage is idempotent (complete marker -> exit 0; own partial outputs redone).
# B-rev9-6: TMPDIR on node-local /scratch/$SLURM_JOB_ID (fallback $B/tmp/$SLURM_JOB_ID), created and removed by this job only.
#SBATCH --partition=schnablelab,batch,guest
#SBATCH --requeue
set -euo pipefail
module load python/3.12 diamond/2.1
export PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=${PYTHONHASHSEED:-0}
B="${SORGHUM_HPC_DIR:?Set SORGHUM_HPC_DIR (see config.env.example)}/lof_census_v6B"
JT=${SLURM_JOB_ID:-$$}
if [ -d /scratch ] && mkdir -p /scratch/$JT 2>/dev/null; then T=/scratch/$JT; else T=$B/tmp/$JT; mkdir -p $T; fi
export TMPDIR=$T
trap 'rm -rf "$T"' EXIT   # only this job's own temp directory
S=$1; shift
ARGS=()
for x in "$@"; do x=${x//\{A0\}/$((${SLURM_ARRAY_TASK_ID:-1}-1))}; x=${x//\{A\}/${SLURM_ARRAY_TASK_ID:-1}}; ARGS+=("$x"); done
cd $B/scripts
/usr/bin/time -v python3 -B $S "${ARGS[@]}"
