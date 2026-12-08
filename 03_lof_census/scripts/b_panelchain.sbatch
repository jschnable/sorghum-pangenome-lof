#!/bin/bash
# B-rev10: gated, requeue-safe job that submits the panel chain (b_panel_chain.sh); b_gate.py submit reuses existing stages,
# so a requeued or repeated run never submits a stage twice.
#SBATCH --partition=schnablelab,batch,guest
#SBATCH --requeue
set -euo pipefail
module load python/3.12
B="${SORGHUM_HPC_DIR:?Set SORGHUM_HPC_DIR (see config.env.example)}/lof_census_v6B"
bash $B/scripts/b_panel_chain.sh "$1" ${2:-} >> "$1/submissions.txt"   # B-results-106: optional --b-only
