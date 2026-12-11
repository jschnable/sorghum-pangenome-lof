#!/bin/bash
#SBATCH --job-name=v4final
#SBATCH --partition=schnablelab,batch
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=1-00:00:00
#SBATCH --output=${SORGHUM_HPC_DIR}/v4_patch/logs/finalize_v4_%j.out
#SBATCH --error=${SORGHUM_HPC_DIR}/v4_patch/logs/finalize_v4_%j.err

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

# v4 GWAS table (pgfilt2 rows; aggregate_v4.py), its kinship (emma_kinship_kmers --maf 0.05, kmersGWAS_fast, as
# v3_patch/scripts/kinship_pg2.sh), then submits the PCA (pca_v4.sbatch).
set -euo pipefail
P=${SORGHUM_HPC_DIR}/v4_patch; O=$P/pgfilter_v4; S=$P/scripts
P31=${SORGHUM_HPC_DIR}/v3_patch
cd $O
python3 $S/aggregate_v4.py $O $P31/graph_coord/graph_only_coords.tsv
mkdir -p $P/kmers_table_v4_pgfilt2
$P31/scripts/subset_table $P/kmers_table_v4/kmers_table placed2_rows.u64 $P/kmers_table_v4_pgfilt2/kmers_table | tee -a REPORT.txt
cp $P/kmers_table_v4/kmers_table.names $P/kmers_table_v4_pgfilt2/
cp graph_only_coords.tsv graph_only_rows.u64 $P/kmers_table_v4_pgfilt2/
# graph_only_coords.tsv rows are rows of kmers_table_v4 (the full table), as in v3.1
cd $P/kmers_table_v4_pgfilt2
export OMP_NUM_THREADS=16
export LD_LIBRARY_PATH=${SORGHUM_CONDA_ENV}/7ac3439d6108de8abf6b55e209fc8710_/lib
date; $P31/kmersGWAS_fast/kmersGWAS/bin/emma_kinship_kmers -t kmers_table -k 31 --maf 0.05 > kmers_table.kinship.tmp 2> emma_kinship_kmers.log
mv kmers_table.kinship.tmp kmers_table.kinship; date; ls -la
sbatch $S/pca_v4.sbatch
