#!/bin/bash
#SBATCH --job-name=v4_lac_kmer
#SBATCH --partition=schnablelab,batch
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=${SORGHUM_HPC_DIR}/v4_patch/lof_calls/lac14/logs/lac_%j.out
#SBATCH --error=${SORGHUM_HPC_DIR}/v4_patch/lof_calls/lac14/logs/lac_%j.err

# Portable HPC environment defaults (override via config.env or environment)
: "${SORGHUM_HPC_ROOT:=data/hpc}"
: "${SORGHUM_HPC_DIR:=${SORGHUM_HPC_ROOT}/WaqarKmerGWAS}"
: "${SORGHUM_PANGENOME_DIR:=${SORGHUM_HPC_ROOT}/SorghumPanGenome}"
: "${SORGHUM_RNASEQ_QC_DIR:=${SORGHUM_HPC_ROOT}/Sorghum_RNAseq_QC}"
: "${SORGHUM_VCF_FILTER_DIR:=${SORGHUM_HPC_ROOT}/sorghum_vcf_filter}"
: "${SORGHUM_ULTIMA_DIR:=${SORGHUM_HPC_ROOT}/sorghum_ultima}"
: "${SORGHUM_EXPRESSION_DIR:=${SORGHUM_HPC_ROOT}/gene_expression}"
: "${SORGHUM_ARCHIVE_ROOT:=${SORGHUM_HPC_ROOT}/archive}"
: "${SORGHUM_COLLAB_HPC_ROOT:=${SORGHUM_HPC_ROOT}}"
: "${SORGHUM_KGWAS_DIR:=${SORGHUM_COLLAB_HPC_ROOT}/kgwas_sorghum_merged}"
: "${SORGHUM_KMER_COUNT_DIR:=${SORGHUM_COLLAB_HPC_ROOT}/kmer_counting_2026_reseq}"
: "${SORGHUM_CONDA_ENV:=${SORGHUM_COLLAB_HPC_ROOT}/shared_kgwas_conda}"
: "${SORGHUM_SNP_CALLING_DIR:=${SORGHUM_COLLAB_HPC_ROOT}/Sorghum_SNP_calling}"
: "${SORGHUM_KGWAS_PAPER_DIR:=${SORGHUM_COLLAB_HPC_ROOT}/sorghum_kgwas_paper}"
: "${SORGHUM_JOINTCALL_DIR:=${SORGHUM_HPC_ROOT}/jointcall}"
: "${CONDA_ROOT:=/opt/conda}"
: "${SORGHUM_DATA_DIR:=data}"
: "${SORGHUM_COMMON_DATA_DIR:=${SORGHUM_DATA_DIR}/Common_Data}"
: "${SORGHUM_KMERQC_DIR:=${SORGHUM_HPC_ROOT}/kmerqc}"

# SbLAC14 per-line typing on the v4 full table + v4 VCF: lesion junction k-mers and Q216* k-mer call (lac_typing.py,
# from lac_gwas.py), then the filled Q216* call (lac_fill_calls.py, part 1 of lac_fill.py).
set -euo pipefail
module load bcftools/1.21
D=${SORGHUM_HPC_DIR}/v4_patch/lof_calls/lac14
python3 -u $D/scripts/lac_typing.py $D/gwas
python3 -u $D/scripts/lac_fill_calls.py $D
