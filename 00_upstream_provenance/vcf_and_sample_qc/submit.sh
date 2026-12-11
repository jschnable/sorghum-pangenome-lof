#!/bin/bash
# Submit a v4 build step. SLURM opens logs/ before the job script runs, so it must exist first.
#   ./submit.sh genotype   step 2: the 3 gVCF genotyping tasks
#   ./submit.sh build      step 3: the v4 VCF
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs
case "${1:-}" in
    genotype) sbatch --array=1-$(($(wc -l < v4_gvcf_samples.tsv) - 1)) genotype_gvcfs.slurm ;;
    build) sbatch build_v4_vcf.slurm ;;
    *) echo "usage: $0 genotype|build" >&2; exit 1 ;;
esac
