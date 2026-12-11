#!/bin/bash
#SBATCH --job-name=v4merge
#SBATCH --partition=schnablelab,batch
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=120G
#SBATCH --time=1-00:00:00
#SBATCH --output=${SORGHUM_HPC_DIR}/v4_patch/logs/merge_v4_%j.out
#SBATCH --error=${SORGHUM_HPC_DIR}/v4_patch/logs/merge_v4_%j.err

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

# 916-sample v4 table in v4 VCF order (make_v4_kmer_map.py): merge A (patch139 + P1B07 -> interm, MIN_COUNT 0,
# all rows kept), then merge B (937-sample table + interm -> v4, MIN_COUNT 5 = the --mac 5 rule, as v3.1).
set -euo pipefail
P=${SORGHUM_HPC_DIR}/v4_patch
P31=${SORGHUM_HPC_DIR}/v3_patch
OLD=${SORGHUM_KGWAS_DIR}/results/kmers_table/kmers_table
PATCH139=$P31/table_v3_1/patch139
MERGE=$P31/scripts/merge_tables
[[ -s $P/table/p1b07.table ]] || { echo "p1b07 table missing" >&2; exit 1; }
mkdir -p $P/kmers_table_v4; cd $P/kmers_table_v4
python3 $P/scripts/make_v4_kmer_map.py $P31/kmers_table_v3_1/column_provenance.tsv $OLD.names $PATCH139.names \
    $P/scripts/v4_samples.tsv .
[[ $(wc -l < mapA.txt) -eq 140 && $(wc -l < map_v4.txt) -eq 916 ]] || { echo "bad maps" >&2; exit 1; }
rows() {  # samples and rows of a table; fails unless the file is a whole number of records
  python3 -c "
import struct, os, sys
f = sys.argv[1]; m, n, k = struct.unpack('<IQI', open(f, 'rb').read(16)); rec = 8 * (1 + (n + 63) // 64)
size = os.path.getsize(f) - 16
assert size % rec == 0 and k == 31, (f, size % rec, k)
print(n, size // rec)" $1
}
LISTROWS=2435678536
for t in $OLD.table $PATCH139.table $P/table/p1b07.table; do
  read n r <<< "$(rows $t)"; echo "$t: $n samples, $r rows"
  [[ $r -eq $LISTROWS ]] || { echo "$t does not have the $LISTROWS list rows" >&2; exit 1; }
done
# a merge marker from an earlier run counts only if it was made with the same maps
cat mapA.txt map_v4.txt | md5sum | cut -d' ' -f1 > maps.md5
for d in $P/table/interm.done merge.done; do
  [[ ! -f $d ]] || cmp -s $d maps.md5 || { echo "$d is from different maps; remove it and its table" >&2; exit 1; }
done
if [[ ! -f $P/table/interm.done ]]; then
  OMP_NUM_THREADS=16 $MERGE $PATCH139.table $P/table/p1b07.table $P/table/interm.table mapA.txt 0 \
      > $P/table/interm_presence_counts.tsv 2> $P/table/interm_merge.log
  grep -q '^DONE' $P/table/interm_merge.log && cp maps.md5 $P/table/interm.done
fi
grep -q '^DONE' $P/table/interm_merge.log || { echo "merge A failed" >&2; exit 1; }
read n r <<< "$(rows $P/table/interm.table)"; [[ $n -eq 140 && $r -eq $LISTROWS ]] || { echo "interm: $n samples, $r rows" >&2; exit 1; }
if [[ ! -f merge.done ]]; then
  OMP_NUM_THREADS=16 $MERGE $OLD.table $P/table/interm.table kmers_table.table map_v4.txt 5 \
      > column_presence_counts.tsv 2> merge.log
  grep -q '^DONE' merge.log && cp maps.md5 merge.done
fi
grep -q '^DONE' merge.log || { echo "merge B failed" >&2; exit 1; }
tail -2 $P/table/interm_merge.log; tail -2 merge.log
read n r <<< "$(rows kmers_table.table)"
[[ $n -eq 916 && $(grep -c . kmers_table.names) -eq 916 ]] || { echo "v4 table has $n samples" >&2; exit 1; }
echo "v4 table: $n samples, $r rows"
ls -la
