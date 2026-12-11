#!/bin/bash
#SBATCH --job-name=kallisto_q
#SBATCH --partition=schnablelab,jclarke,batch,guest
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=08:00:00
#SBATCH --output=logs/kallisto_quant_%A_%a.out
#SBATCH --error=logs/kallisto_quant_%A_%a.err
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


# Quantify RNA-seq with kallisto, working on scratch.
# Each array task processes SAMPLES_PER_TASK samples.

set -uo pipefail

WORKDIR=/lustre${SORGHUM_RNASEQ_QC_DIR}/kallisto
KALLISTO_INDEX=${SORGHUM_EXPRESSION_DIR}/Sbicolor_730_v5.1.kallisto.idx
SAMPLES_TSV=${WORKDIR}/samples.tsv
OUT_ROOT=${WORKDIR}/kallisto_quant
SAMPLES_PER_TASK=46
FAILED=0

module load kallisto/0.46

mkdir -p ${OUT_ROOT} logs

N_SAMPLES=$(( $(wc -l < "${SAMPLES_TSV}") - 1 ))
TASK_ID=${SLURM_ARRAY_TASK_ID}
FIRST_IDX=$(( (TASK_ID - 1) * SAMPLES_PER_TASK + 1 ))
LAST_IDX=$(( FIRST_IDX + SAMPLES_PER_TASK - 1 ))
if (( FIRST_IDX > N_SAMPLES )); then
    echo "Task ${TASK_ID}: no samples to process; exiting."
    exit 0
fi
if (( LAST_IDX > N_SAMPLES )); then
    LAST_IDX=${N_SAMPLES}
fi

echo "Task ${TASK_ID}: samples ${FIRST_IDX}-${LAST_IDX} (of ${N_SAMPLES})"

# ---- Set up scratch ----
SCRATCH=/scratch/${USER}/${SLURM_JOB_ID}
mkdir -p ${SCRATCH}
cleanup() { rm -rf ${SCRATCH}; }
trap cleanup EXIT

# Copy index to scratch once
cp ${KALLISTO_INDEX} ${SCRATCH}/kallisto.idx

# ---- Read batch lines once ----
mapfile -t BATCH_LINES < <(awk -v first="${FIRST_IDX}" -v last="${LAST_IDX}" \
    'NR==1 {next} NR-1>=first && NR-1<=last {print}' "${SAMPLES_TSV}")

# ---- Process samples ----
for idx in "${!BATCH_LINES[@]}"; do
    LINE="${BATCH_LINES[$idx]}"
    SAMPLE_IDX=$(( FIRST_IDX + idx ))

    SAMPLE_ID=$(echo "$LINE" | cut -f3)
    FASTQ1=$(echo "$LINE" | cut -f5)
    FASTQ2=$(echo "$LINE" | cut -f6)

    FINAL_DIR="${OUT_ROOT}/${SAMPLE_ID}"

    # Skip if already done
    if [[ -f "${FINAL_DIR}/abundance.tsv" ]]; then
        echo "Already completed: ${SAMPLE_ID}"
        continue
    fi

    if [[ ! -f "${FASTQ1}" || ! -f "${FASTQ2}" ]]; then
        echo "ERROR: FASTQ not found for ${SAMPLE_ID}, skipping"
        FAILED=$((FAILED + 1))
        continue
    fi

    echo "Quantifying ${SAMPLE_ID} (${SAMPLE_IDX}/${N_SAMPLES})..."

    # Copy FASTQs to scratch
    cp "${FASTQ1}" ${SCRATCH}/r1.fastq.gz
    cp "${FASTQ2}" ${SCRATCH}/r2.fastq.gz

    SCRATCH_OUT=${SCRATCH}/${SAMPLE_ID}
    mkdir -p ${SCRATCH_OUT}

    if kallisto quant \
        -i ${SCRATCH}/kallisto.idx \
        -o ${SCRATCH_OUT} \
        -t ${SLURM_CPUS_PER_TASK} \
        ${SCRATCH}/r1.fastq.gz ${SCRATCH}/r2.fastq.gz; then

        # Copy results back
        mkdir -p "${FINAL_DIR}"
        cp ${SCRATCH_OUT}/abundance.tsv "${FINAL_DIR}/"
        cp ${SCRATCH_OUT}/run_info.json "${FINAL_DIR}/"
        echo "Done: ${SAMPLE_ID}"
    else
        echo "FAILED: ${SAMPLE_ID}"
        FAILED=$((FAILED + 1))
    fi

    # Clean up per-sample scratch
    rm -rf ${SCRATCH_OUT} ${SCRATCH}/r1.fastq.gz ${SCRATCH}/r2.fastq.gz
done

echo "Task ${TASK_ID} complete. Failures: ${FAILED}"
if [ ${FAILED} -gt 0 ]; then
    exit 1
fi
