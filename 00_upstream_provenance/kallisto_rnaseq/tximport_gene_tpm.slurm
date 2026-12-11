#!/bin/bash
#SBATCH --job-name=tximport
#SBATCH --partition=schnablelab,jclarke,batch,guest
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=logs/tximport_%j.out
#SBATCH --error=logs/tximport_%j.err
#SBATCH --mail-type=END,FAIL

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


# Aggregate kallisto transcript TPMs to gene-level using tximport
# Submit after kallisto_quant.slurm completes

set -euo pipefail

WORKDIR=/lustre${SORGHUM_RNASEQ_QC_DIR}/kallisto
TX2GENE=${SORGHUM_EXPRESSION_DIR}/tx2gene_sorghum.tsv

module load R 2>/dev/null || module load r 2>/dev/null || true

cd ${WORKDIR}

Rscript scripts/run_tximport_gene_tpm.R \
    ${WORKDIR}/samples.tsv \
    ${WORKDIR}/kallisto_quant \
    ${TX2GENE} \
    ${WORKDIR}/gene

# Build metadata from kallisto run_info.json files
python3 scripts/build_metadata.py

echo "Done."
echo "  TPM:      ${WORKDIR}/gene_tpm.csv.gz"
echo "  Counts:   ${WORKDIR}/gene_counts.csv.gz"
echo "  Metadata: ${WORKDIR}/sample_metadata.tsv"
