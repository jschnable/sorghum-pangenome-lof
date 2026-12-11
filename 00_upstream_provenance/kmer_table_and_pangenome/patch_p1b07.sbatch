#!/bin/bash
#SBATCH --job-name=v4patch
#SBATCH --partition=schnablelab,batch
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=200G
#SBATCH --time=2-00:00:00
#SBATCH --output=${SORGHUM_HPC_DIR}/v4_patch/logs/patch_p1b07_%j.out
#SBATCH --error=${SORGHUM_HPC_DIR}/v4_patch/logs/patch_p1b07_%j.err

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

# One-sample table of P1B07 over the k-mer list of the 937-sample run (same rows, same order), as
# v3_patch/scripts/build_patch_v3_1.sh did for the 139 v3.1 recounts.
set -euo pipefail
P=${SORGHUM_HPC_DIR}/v4_patch
KG=${SORGHUM_KMER_COUNT_DIR}/scripts/external/kmers_gwas/bin
export LD_LIBRARY_PATH=${SORGHUM_CONDA_ENV}/7ac3439d6108de8abf6b55e209fc8710_/lib
LIST=${SORGHUM_KGWAS_DIR}/results/kmers_list/kmers_to_use
[[ -f $P/count/PI576335_P1B07/done ]] || { echo "P1B07 not counted" >&2; exit 1; }
mkdir -p $P/table; cd $P/table
[[ -f p1b07.done ]] && { echo "p1b07 table already built"; exit 0; }
printf "%s\t%s\n" "$P/count/PI576335_P1B07/kmers_with_strand" "PI576335_P1B07" > patch_list_paths.txt
$KG/build_kmers_table -l patch_list_paths.txt -k 31 -a $LIST -o p1b07 2> build_patch.log
[[ -s p1b07.table ]] || { echo "no p1b07.table" >&2; exit 1; }
touch p1b07.done; ls -la p1b07.*
