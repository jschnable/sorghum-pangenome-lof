#!/bin/bash
#SBATCH --partition=schnablelab,batch,guest
#SBATCH --nodes=1
#SBATCH --cpus-per-task=32
#SBATCH --time=8:00:00
#SBATCH --mem=100G
#SBATCH --output=logs/map_kmers_%x.%j.out
#SBATCH --error=logs/map_kmers_%x.%j.err
# Map the v5 Lab k-mers and call peaks at the marker-Bonferroni reference (7.79e-9 = 0.05 / 6,422,916)
# after k-mer-level homopolymer filtering (max_hp < 9).
# Usage: sbatch --job-name=<trait> map_kmers_v5.sh <trait>
# Requires SORGHUM_HPC_DIR and SORGHUM_BTX623_BT2_DIR (see config.env.example).
set -euo pipefail
RUN=$1
HPC_ROOT="${SORGHUM_HPC_DIR:?Set SORGHUM_HPC_DIR (see config.env.example)}"
P5="${HPC_ROOT}/v5_patch/kmer_lab25"
P31="${HPC_ROOT}/v3_patch"
BT2_DIR="${SORGHUM_BTX623_BT2_DIR:?Set SORGHUM_BTX623_BT2_DIR (see config.env.example)}"
K="${P5}/gwas_v5/$RUN/kmers"
[[ -s $K/output/phenotype_value.assoc.txt.gz ]] || { echo "no k-mer GWAS output for $RUN" >&2; exit 1; }
mkdir -p "${P5}/pangenome/logs"
cd "${P5}/pangenome"
OUT=${RUN}_v5
mkdir -p "kmer_results_$OUT/btx623_bt2"
for f in "${BT2_DIR}"/btx623.*.bt2; do ln -sf "$f" "kmer_results_$OUT/btx623_bt2/"; done
bash "${P31}/pangenome/run_kmer_pipeline.sh" "$OUT" "$K/output/phenotype_value.assoc.txt.gz" 7.79e-9
# Apply k-mer-level homopolymer filtering (max_hp < 9) prior to peak calling at 7.79e-9
# and replace the upstream summary's Bowtie2/GAM overlap block with mutually exclusive counts.
: "${MAPPING_SCRIPT_DIR:=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
if [[ -n ${GIRAFFE_GAM:-} && -n ${SURJECTED_SAM:-} ]]; then
  OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python3 "$MAPPING_SCRIPT_DIR/summarize_mapping_v5.py" \
    "kmer_results_$OUT" --gam "$GIRAFFE_GAM" --sam "$SURJECTED_SAM" \
    --assoc "$K/output/phenotype_value.assoc.txt.gz"
elif [[ -n ${SLURM_JOB_ID:-} ]]; then
  OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 python3 "$MAPPING_SCRIPT_DIR/summarize_mapping_v5.py" \
    "kmer_results_$OUT" --log "${P5}/logs/map_kmers_${SLURM_JOB_NAME}.${SLURM_JOB_ID}.out" \
    --assoc "$K/output/phenotype_value.assoc.txt.gz"
fi
