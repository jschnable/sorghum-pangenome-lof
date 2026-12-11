#!/bin/bash
#SBATCH --job-name=merge_vcf
#SBATCH --partition=schnablelab
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=merge_vcf_%j.out
#SBATCH --error=merge_vcf_%j.err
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


# ============================================================================
# Merge filtered SNP and Indel VCFs
# ============================================================================

set -e

module load bcftools/1.21
module load htslib/1.7

WORK_DIR="${SORGHUM_VCF_FILTER_DIR}"
SNP_VCF="${WORK_DIR}/SAP_filtered_GTonly_maf025.vcf.gz"
INDEL_VCF="${WORK_DIR}/SAP_filtered_indels_GTonly_maf025.vcf.gz"
OUTPUT_VCF="${WORK_DIR}/SAP_filtered_GTonly_maf025_merged.vcf.gz"

cd "${WORK_DIR}"

echo "Merge SNPs + Indels started: $(date)"
echo "SNP VCF:    ${SNP_VCF}"
echo "Indel VCF:  ${INDEL_VCF}"
echo "Output VCF: ${OUTPUT_VCF}"

# Concatenate and sort by position (--allow-overlaps handles interleaved coordinates)
bcftools concat \
    --allow-overlaps \
    --threads 4 \
    -Oz -o "${OUTPUT_VCF}" \
    "${SNP_VCF}" "${INDEL_VCF}"

echo "Indexing output VCF..."
tabix -p vcf "${OUTPUT_VCF}"

echo "Output file size: $(ls -lh "${OUTPUT_VCF}" | awk '{print $5}')"
echo "Total variants: $(bcftools view -H "${OUTPUT_VCF}" | wc -l)"
echo "Merge completed: $(date)"
