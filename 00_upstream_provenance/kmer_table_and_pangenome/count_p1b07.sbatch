#!/bin/bash
#SBATCH --job-name=v4kmc
#SBATCH --partition=schnablelab,batch,guest
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --time=16:00:00
#SBATCH --output=${SORGHUM_HPC_DIR}/v4_patch/logs/count_p1b07_%j.out
#SBATCH --error=${SORGHUM_HPC_DIR}/v4_patch/logs/count_p1b07_%j.err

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

# k-mer count of P1B07 (2026 library of PI576335) with the commands of v3_patch/scripts/count_one.sh
# (cram -> samtools fastq -n -> fastp 0.23 defaults; KMC 3.2.1 k=31 canonical -ci2 and non-canonical -ci1 -b;
# kmers_add_strand_information), as used for the v3.1 recounts.
set -euo pipefail
P=${SORGHUM_HPC_DIR}/v4_patch
NAME=PI576335_P1B07
IN=${SORGHUM_ULTIMA_DIR}/444379-20260407_1538/444379-P1B07-Z0047-CTAGCAGCCAGCGAT.cram
O=$P/count/$NAME; mkdir -p "$O/tmp"; cd "$O"
[[ -f done ]] && { echo "already done $NAME"; exit 0; }
KMC=${SORGHUM_CONDA_ENV}/1df40d86737f414b1c00c714be4216eb_/bin/kmc
KG=${SORGHUM_KMER_COUNT_DIR}/scripts/external/kmers_gwas/bin
KGLIB=${SORGHUM_CONDA_ENV}/7ac3439d6108de8abf6b55e209fc8710_/lib
echo "$NAME $IN start $(date)"; md5sum "$IN"
module purge; module load samtools/1.17 fastp/0.23
samtools fastq -@ 8 -n -1 /dev/null -2 /dev/null -s /dev/null -0 "${NAME}_unpaired.fq" "$IN"
fastp --in1 "${NAME}_unpaired.fq" --out1 "${NAME}_fastp.fq" --thread 4 --html fastp.html --json fastp.json
rm -f "${NAME}_unpaired.fq"
FQ=$O/${NAME}_fastp.fq
[[ -s $FQ ]] || { echo "missing input $FQ" >&2; exit 1; }
echo "$FQ" > input_files.txt
$KMC -t16 -v -k31 -ci2 @input_files.txt output_kmc_canon tmp 1> kmc_canon.log 2> kmc_canon.err
$KMC -t16 -v -k31 -ci1 -b @input_files.txt output_kmc_all tmp 1> kmc_all.log 2> kmc_all.err
LD_LIBRARY_PATH=$KGLIB $KG/kmers_add_strand_information -c output_kmc_canon -n output_kmc_all -k 31 -o kmers_with_strand > add_strand.log
[[ -s kmers_with_strand ]] || { echo "no kmers_with_strand" >&2; exit 1; }
rm -f output_kmc_canon.kmc_* output_kmc_all.kmc_* "${NAME}_fastp.fq"
rmdir tmp 2>/dev/null || true
touch done
echo "$NAME end $(date)"
