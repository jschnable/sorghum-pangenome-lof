#!/bin/bash
# B step 3: miniprot 0.18 of all template proteins against one whole assembly.
# Same binary, options and genome source rule as v4/v5 round 1 (02_miniprot.sbatch), plus --gff so
# that each alignment's GFF 'Identity' is available (alignment unchanged; PAF lines are kept as ##PAF).
# Usage: sbatch --array=1-108 b03_miniprot.sbatch <run_dir>
# B-rev9-2/4: requeue-safe (output written to .part, an existing complete output exits 0); 8 threads; memory = measured pilot
# peak 10.7 GB (16 threads, index-dominated) + margin; TMPDIR node-local and removed by the job.
#SBATCH --job-name=b6_miniprot
#SBATCH --partition=schnablelab,batch,guest
#SBATCH --cpus-per-task=8
#SBATCH --mem=14G
#SBATCH --time=1:00:00
#SBATCH --requeue
set -euo pipefail
RUN=$1
HPC_ROOT="${SORGHUM_HPC_DIR:?Set SORGHUM_HPC_DIR (see config.env.example)}"
B="${HPC_ROOT}/lof_census_v6B"
P="${SORGHUM_PANGENOME_DIR:?Set SORGHUM_PANGENOME_DIR (see config.env.example)}"
MP="${SORGHUM_MINIPROT:-miniprot}"
Q=$RUN/templates/templates.faa
O=$RUN/miniprot; mkdir -p $O
A=$(ls $P/output/mc_assemblies/chr1 | sed 's/\.fa$//' | LC_ALL=C sort | sed -n "${SLURM_ARRAY_TASK_ID}p")
F=$(awk -v a=$A '$2==a{print $1}' $P/keyfiles/assembly_keyfile.txt)
[ -s $O/$A.out.gz ] && gzip -t $O/$A.out.gz && { echo "complete $A"; exit 0; }   # B-rev9-2 / B-rev10: a finished, intact (gzip -t) output succeeds
JT=${SLURM_JOB_ID:-$$}
if [ -d /scratch ] && mkdir -p /scratch/$JT 2>/dev/null; then export TMPDIR=/scratch/$JT; else export TMPDIR=$B/tmp/$JT; mkdir -p $TMPDIR; fi
trap 'rm -rf "$TMPDIR"' EXIT
OPTS="-t 8 --outs=0.5 -p 0.5 -N 100 --gff"   # B-rev5-16: -N 100 (config.MINIPROT_N); v4/v5 used -N 20
if [ -n "$F" ] && [ -f "$F" ]; then
  echo "$A ref=$F opts=$OPTS"
  $MP $OPTS $F $Q 2> $O/$A.log | gzip > $O/$A.out.gz.part
else
  echo "$A ref=mc_assemblies chr1-10 opts=$OPTS"
  $MP $OPTS <(cat $P/output/mc_assemblies/chr{1..10}/$A.fa) $Q 2> $O/$A.log | gzip > $O/$A.out.gz.part
fi
gzip -t $O/$A.out.gz.part   # B-rev10: integrity before the done rename
mv $O/$A.out.gz.part $O/$A.out.gz
echo done $A
