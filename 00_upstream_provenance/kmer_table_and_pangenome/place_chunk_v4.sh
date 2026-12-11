#!/bin/bash
#SBATCH --job-name=place
#SBATCH --partition=schnablelab,batch,guest
#SBATCH --nodes=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=100G
#SBATCH --time=12:00:00
#SBATCH --output=${SORGHUM_HPC_DIR}/v4_patch/logs/place_%A_%a.out
#SBATCH --error=${SORGHUM_HPC_DIR}/v4_patch/logs/place_%A_%a.err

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

# v4 copy of v3_patch/scripts/place_chunk.sh (log path only). Pangenome placement of one FASTA chunk of k-mers with the paper's criteria, using the commands of
# pangenome/run_kmer_pipeline.sh (Bowtie2 --very-sensitive --end-to-end -k 10 vs BTx623; vg giraffe on the d2
# graph with the k15 minimizer index; vg surject) and the perfect-unique rule of
# perfect_unique_revision_20261018/scripts/filter_placements.py. A k-mer is placed if
#   bowtie2: NM:i:0 at exactly one position, on chr1-10; or
#   rescued: not placed by bowtie2, surjected MAPQ >= 30 on chr1-10, and its graph alignment is perfect
#            (31 bp, no edits), MAPQ >= 30 and has a single best-scoring candidate.
# Usage: sbatch --array=1-N place_chunk.sh <chunk dir>   (chunk dir holds chunk_<i>.fa, ids = table rows)
set -euo pipefail
D=$1; i=$SLURM_ARRAY_TASK_ID
FA=$D/chunk_$i.fa; OUT=$D/placed_$i
[[ -f $OUT.done ]] && exit 0
PG=${SORGHUM_ARCHIVE_ROOT}/reference_genomes/sorghum_pangenome_108
BT2=${SORGHUM_KGWAS_PAPER_DIR}/kmer_results_color_PC1/btx623_bt2
NCPU=${SLURM_CPUS_PER_TASK:-32}
S=/scratch/${SLURM_JOB_ID}_place_$i; mkdir -p $S; export TMPDIR=$S
trap 'rm -rf $S' EXIT
set +u; source ${CONDA_ROOT}/etc/profile.d/conda.sh; conda activate cactus-env
module load bowtie/2.5; export PATH="$CONDA_PREFIX/bin:$PATH"; set -u
cp $FA $S/kmers.fa
cp $BT2/btx623.*.bt2 $S/
bowtie2 --very-sensitive --end-to-end --no-unal -k 10 -f --threads $NCPU -x $S/btx623 -U $S/kmers.fa -S $S/bt2.sam 2> $OUT.bt2.log
cp $PG/sorghum_pangenome.d2.gbz $PG/sorghum_pangenome.d2.dist $PG/sorghum_pangenome.k15.min $PG/sorghum_pangenome.k15.zip $S/
vg giraffe -Z $S/sorghum_pangenome.d2.gbz -d $S/sorghum_pangenome.d2.dist -m $S/sorghum_pangenome.k15.min \
  -z $S/sorghum_pangenome.k15.zip -f $S/kmers.fa -o gam -t $NCPU -p > $S/kmers.gam 2> $OUT.giraffe.log
vg surject -x $S/sorghum_pangenome.d2.gbz -t $NCPU -s $S/kmers.gam > $S/surj.sam 2> $OUT.surject.log
vg view -aj $S/kmers.gam > $S/gam.json
python3 - $S $OUT <<'PYEOF'
import sys, json, collections
S, OUT = sys.argv[1], sys.argv[2]
CH = {str(c) for c in range(1, 11)}
ids = [l[1:].strip() for l in open(S + '/kmers.fa') if l[0] == '>']
# Bowtie2: perfect (NM:i:0) hits per k-mer; placed if exactly one, on chr1-10
hits = collections.defaultdict(list)
for l in open(S + '/bt2.sam'):
    if l[0] == '@': continue
    f = l.split('\t')
    if int(f[1]) & 4: continue
    if any(x.startswith('NM:i:0') for x in f[11:]): hits[f[0]].append(f[2])
bt2 = {k for k, v in hits.items() if len(v) == 1 and v[0] in CH}
bt2_any = {k for k, v in hits.items() if len(v) == 1}
bt2_multi = {k for k, v in hits.items() if len(v) > 1}
# surject: MAPQ >= 30 on chr1-10
surj = set(); surj_any = set()
for l in open(S + '/surj.sam'):
    if l[0] == '@': continue
    f = l.split('\t')
    if int(f[1]) & 4: continue
    surj_any.add(f[0])
    c = f[2].split('#')[-1]
    if int(f[4]) >= 30 and c in CH: surj.add(f[0])
# graph alignment categories (filter_placements.py)
cat = {}
for l in open(S + '/gam.json'):
    a = json.loads(l); kid = a['name']
    ed = [e for m in a.get('path', {}).get('mapping', []) for e in m.get('edit', [])]
    if not ed: cat[kid] = 'unaligned'; continue
    perfect = len(a.get('sequence', '')) == 31 and all(int(e.get('from_length', 0)) == int(e.get('to_length', 0)) and not e.get('sequence') for e in ed) \
              and sum(int(e.get('to_length', 0)) for e in ed) == 31
    ties = sum(float(s) >= float(a.get('score', 0)) for s in a.get('annotation', {}).get('secondary_scores', []))
    unique = int(a.get('mapping_quality', 0)) >= 30 and ties == 1
    cat[kid] = 'perfect_unique' if perfect and unique else 'perfect_ambiguous' if perfect else 'imperfect'
cnt = collections.Counter()
with open(OUT + '.tsv.tmp', 'w') as o:
    for k in ids:
        g = cat.get(k, 'unaligned')
        if k in bt2: st = 'bowtie2'
        elif k in surj and g == 'perfect_unique': st = 'rescued'
        elif g == 'perfect_unique' and k not in surj_any: st = 'fail_graph_perfect_unique_not_surjected'
        elif g == 'perfect_unique': st = 'fail_graph_perfect_unique_surject_lowmapq_or_offchrom'
        elif g == 'perfect_ambiguous': st = 'fail_graph_perfect_not_unique'
        elif g == 'imperfect': st = 'fail_graph_imperfect'
        else: st = 'fail_graph_unaligned'
        cnt[st] += 1
        if k in bt2_multi: cnt['note_bowtie2_perfect_multi'] += 1
        if k in bt2_any and k not in bt2: cnt['note_bowtie2_unique_offchrom'] += 1
        o.write('%s\t%s\n' % (k, st))
cnt['total'] = len(ids)
import os; os.rename(OUT + '.tsv.tmp', OUT + '.tsv')
json.dump(cnt, open(OUT + '.counts.json', 'w'), indent=1)
print(dict(cnt))
PYEOF
touch $OUT.done
