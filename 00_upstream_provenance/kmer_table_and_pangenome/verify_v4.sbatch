#!/bin/bash
#SBATCH --job-name=v4verify
#SBATCH --partition=schnablelab,batch,guest
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --output=${SORGHUM_HPC_DIR}/v4_patch/logs/verify_v4_%j.out
#SBATCH --error=${SORGHUM_HPC_DIR}/v4_patch/logs/verify_v4_%j.err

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

# Every v4 column against the v4 VCF (500 random common SNPs + the SbFT8 lead; vcheck_v4.py = v3.1's vcheck with
# v4 paths): minority-allele and dropout rate per sample, for the v3.1 table ("old") and the v4 table ("new").
set -euo pipefail
module load bcftools/1.21
P=${SORGHUM_HPC_DIR}/v4_patch
mkdir -p $P/verify_v4; cp $P/kmers_table_v4/column_provenance.tsv $P/verify_v4/
cd $P/scripts
python3 vcheck_v4.py select
python3 vcheck_v4.py tiles old
python3 vcheck_v4.py tiles new
python3 vcheck_v4.py aggregate
python3 check_verify_v4.py $P/verify_v4/per_sample_old_vs_new.tsv   # exits 1 on failure, which stops the pangenome filter
