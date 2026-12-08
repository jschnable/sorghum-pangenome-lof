#!/bin/bash
#SBATCH --job-name=r6_recount
#SBATCH --partition=schnablelab,batch,guest
#SBATCH --array=1-916%120
#SBATCH --cpus-per-task=12
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --output=logs/recount_%A_%a.log
# r6 whitelist recount, one array task per manifest row. Submit from the r6_recount run dir:
#   sbatch recount.sbatch MANIFEST KMERS OUTDIR [STAGE]
# Not to be submitted before James approves the r6 launch.
SCRIPT_DIR="${SORGHUM_R6_RECOUNT_DIR:-${SORGHUM_HPC_DIR:?Set SORGHUM_HPC_DIR (see config.env.example)}/lof_census_v6B/scripts/r6_recount}"
bash "${SCRIPT_DIR}/recount_line.sh" "$1" "$SLURM_ARRAY_TASK_ID" "$2" "$3" "${4:-}"
