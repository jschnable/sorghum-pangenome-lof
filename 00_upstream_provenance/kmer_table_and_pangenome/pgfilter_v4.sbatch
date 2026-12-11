#!/bin/bash
#SBATCH --job-name=v4pgf
#SBATCH --partition=schnablelab,batch
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=120G
#SBATCH --time=1-00:00:00
#SBATCH --output=${SORGHUM_HPC_DIR}/v4_patch/logs/pgfilter_v4_%j.out
#SBATCH --error=${SORGHUM_HPC_DIR}/v4_patch/logs/pgfilter_v4_%j.err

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

# Pangenome pre-filter of the v4 table. Steps 0-1 as v3.1 (filter_step1: inclusion with the v4 trait masks; exact
# match to >= 1 of 108 assemblies); step 2 (placement) carried over from v3.1 by k-mer (carry_v4.py), and run
# only for k-mers v3.1 never placed (place_chunk_v4.sh array); then newcoords_v4.sbatch, which submits finalize_v4.sbatch.
set -euo pipefail
P=${SORGHUM_HPC_DIR}/v4_patch; O=$P/pgfilter_v4; S=$P/scripts
P31=${SORGHUM_HPC_DIR}/v3_patch; O31=$P31/pgfilter_v3_1
mkdir -p $O/chunks; cd $O
python3 $S/make_masks_v4.py $P/kmers_table_v4/kmers_table.names trait_masks.txt
$P31/scripts/filter_step1 $P/kmers_table_v4/kmers_table $P31/asm_kmers/union/all108.u64 trait_masks.txt chunks/v4 5000000 | tee step1_counts.tsv
# chunks/v4.chunk_*.fa (ids = v4 rows) are kept: the row -> sequence lookup used by v3.1's downstream scripts
gcc -O3 -o $S/keys_at_rows $S/keys_at_rows.c
keys() {  # keys of the rows in $2, written atomically and checked against the row count
  local out=$3
  if [[ -s $out && $(stat -c %s $out) -eq $(stat -c %s $2) ]]; then echo "reusing $out"; return; fi
  $S/keys_at_rows $1 $2 $out.tmp
  [[ $(stat -c %s $out.tmp) -eq $(stat -c %s $2) ]] || { echo "$out: wrong length" >&2; exit 1; }
  mv $out.tmp $out
}
keys $P31/kmers_table_v3_1/kmers_table $O31/chunks/v31.step1_pass.u64 v31_pass_keys.u64
keys $P31/kmers_table_v3_1/kmers_table $O31/chunks/v31.step1_fail.u64 v31_fail_keys.u64
rm -f v4_pass_keys.u64; keys $P/kmers_table_v4/kmers_table chunks/v4.step1_pass.u64 v4_pass_keys.u64
python3 $S/carry_v4.py $O31/chunks/v31.step1_pass.u64 v31_pass_keys.u64 v31_fail_keys.u64 \
    $O31/placed2_rows.u64 $O31/graph_only_rows.u64 chunks/v4.step1_pass.u64 v4_pass_keys.u64 .
N=$(awk -F'\t' '$1=="new_chunks"{print $2}' carry_counts.tsv)
if [[ $N -gt 0 ]]; then
  a=$(sbatch --parsable --array=1-$N%25 $S/place_chunk_v4.sh $O/new_chunks)
  f=$(sbatch --parsable --dependency=afterok:$a $S/newcoords_v4.sbatch)
else
  a=none; f=$(sbatch --parsable $S/newcoords_v4.sbatch)
fi
echo "placement array $a ($N chunks of new k-mers), new coordinates + finalize $f" | tee jobs.txt
