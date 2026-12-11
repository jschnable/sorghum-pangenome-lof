#!/bin/bash
#SBATCH --job-name=indel_filter
#SBATCH --partition=schnablelab
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=2-00:00:00
#SBATCH --output=indel_filter_%j.out
#SBATCH --error=indel_filter_%j.err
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
# Indel VCF Filtering Pipeline
# ============================================================================
# This script filters an indel VCF file to:
#   1. Keep only genotype (GT) calls, removing AD, DP, GQ, PL, FT fields
#   2. Retain only biallelic markers (remove multi-allelic sites)
#   3. Remove markers called in < 30% of samples
#   4. Remove markers with MAF < 0.025
#   5. Remove markers where het frequency > 50% of minor homozygote frequency
#      (catches likely paralogs/mapping artifacts)
# ============================================================================

# Exit on error
set -e

# Load required modules
module load bcftools/1.21
module load htslib/1.7

# Define paths
INPUT_VCF="${SORGHUM_JOINTCALL_DIR}/6.genomicsdb_5mb/genotype_vcfs/final_vcf/results/SAP_BQSR_filtered_indels.vcf.gz"
WORK_DIR="${SORGHUM_VCF_FILTER_DIR}"
SCRIPT_DIR="${SORGHUM_VCF_FILTER_DIR}"

# Create output directory
mkdir -p "${WORK_DIR}"
cd "${WORK_DIR}"

# Output files
OUTPUT_VCF="${WORK_DIR}/SAP_filtered_indels_GTonly_maf025.vcf.gz"
STATS_FILE="${WORK_DIR}/indel_filtering_stats.txt"
LOG_FILE="${WORK_DIR}/indel_filtering_log.txt"

# Filtering parameters
MAF_THRESHOLD=0.025
HET_RATIO=0.5
MIN_CALL_RATE=0.30

echo "============================================" | tee "${LOG_FILE}"
echo "Indel VCF Filtering Pipeline Started" | tee -a "${LOG_FILE}"
echo "Date: $(date)" | tee -a "${LOG_FILE}"
echo "============================================" | tee -a "${LOG_FILE}"
echo "" | tee -a "${LOG_FILE}"
echo "Input: ${INPUT_VCF}" | tee -a "${LOG_FILE}"
echo "Output: ${OUTPUT_VCF}" | tee -a "${LOG_FILE}"
echo "Min call rate: ${MIN_CALL_RATE}" | tee -a "${LOG_FILE}"
echo "MAF threshold: ${MAF_THRESHOLD}" | tee -a "${LOG_FILE}"
echo "Het ratio threshold: ${HET_RATIO}" | tee -a "${LOG_FILE}"
echo "" | tee -a "${LOG_FILE}"

# Check input file exists
if [[ ! -f "${INPUT_VCF}" ]]; then
    echo "ERROR: Input file not found: ${INPUT_VCF}" | tee -a "${LOG_FILE}"
    exit 1
fi

# Get input file stats
echo "Input file size: $(ls -lh "${INPUT_VCF}" | awk '{print $5}')" | tee -a "${LOG_FILE}"
echo "" | tee -a "${LOG_FILE}"

# Run the filtering
echo "Starting filtering at $(date)" | tee -a "${LOG_FILE}"

zcat "${INPUT_VCF}" | \
    python3 "${SCRIPT_DIR}/filter_indels.py" \
        --maf ${MAF_THRESHOLD} \
        --het-ratio ${HET_RATIO} \
        --min-call-rate ${MIN_CALL_RATE} \
        --stats "${STATS_FILE}" \
    2>> "${LOG_FILE}" | \
    bgzip -@ 4 > "${OUTPUT_VCF}"

echo "" | tee -a "${LOG_FILE}"
echo "Filtering completed at $(date)" | tee -a "${LOG_FILE}"

# Index the output VCF
echo "Indexing output VCF..." | tee -a "${LOG_FILE}"
tabix -p vcf "${OUTPUT_VCF}"

# Get output stats
echo "" | tee -a "${LOG_FILE}"
echo "============================================" | tee -a "${LOG_FILE}"
echo "Output Statistics" | tee -a "${LOG_FILE}"
echo "============================================" | tee -a "${LOG_FILE}"
echo "Output file size: $(ls -lh "${OUTPUT_VCF}" | awk '{print $5}')" | tee -a "${LOG_FILE}"
echo "" | tee -a "${LOG_FILE}"

# Count variants in output
OUTPUT_VARIANTS=$(zcat "${OUTPUT_VCF}" | grep -v "^#" | wc -l)
echo "Variants in output: ${OUTPUT_VARIANTS}" | tee -a "${LOG_FILE}"

# Display filtering stats
echo "" | tee -a "${LOG_FILE}"
echo "Filtering Statistics:" | tee -a "${LOG_FILE}"
cat "${STATS_FILE}" | tee -a "${LOG_FILE}"

echo "" | tee -a "${LOG_FILE}"
echo "============================================" | tee -a "${LOG_FILE}"
echo "Pipeline completed successfully!" | tee -a "${LOG_FILE}"
echo "============================================" | tee -a "${LOG_FILE}"
