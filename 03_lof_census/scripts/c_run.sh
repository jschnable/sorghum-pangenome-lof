#!/bin/bash
# Pipeline C launcher (BUILD_C_BRIEF, James 2026-10-27; logs/decisions.log C-1 ... C-n).
# C = everything after the counts: pack -> coverage -> absence x100 -> panel (HCC, gated), then finalize (local: b07 / b12 / b13).
# Inputs, read only: the frozen Pipeline B archive work/pipelineB_final and the r6 recount work/r6_recount_B_final. A NEW run
# directory work/C_<TAG> holds only symlinks to them plus C's own outputs (kmer/ is a real directory of symlinks to the archive's
# kmer files, so pack / coverage / absence write beside them, never into the archive). Nothing is copied into or written inside
# work/pipelineB_final or work/r6_recount_B_final. Each stage has a b_gate.py gate (retries, TIMEOUTS_<stage>.txt, stage_ok_<stage>.txt)
# on --partition=schnablelab,batch,guest; dependents use afterok on the gate.
#
# Modes (default --dry-run, which only prints):
#   --push      LOCAL: copy the HCC scripts to scripts/superseded_B-results/ on HCC (once), rsync the local scripts to HCC, md5 check.
#   --submit    HCC login node: create work/C_<TAG> (refuses if it exists), link the inputs, submit the gated chain.
#   --finalize  LOCAL, after stage_ok for every C stage and no TIMEOUTS: mirror work/C_<TAG> (panel/, kmer reports, markers) into an
#               EMPTY local work/C_<TAG> (calls/ and templates/ linked to the local archive copy lof_census_v6B/pipelineB_final),
#               then b07 / b12 / b13 into a NEW genome/results_C_<TAG> (refuses if it exists; genome/results and every r4
#               result are never moved or written).
set -euo pipefail
MODE=${1:---dry-run}
TAG=${TAG:?set TAG (C run tag, e.g. TAG=C1)}
HPC_ROOT="${SORGHUM_HPC_DIR:?Set SORGHUM_HPC_DIR (see config.env.example)}"
B="${HPC_ROOT}/lof_census_v6B"
A=${B_RUN:-$B/work/pipelineB_final}               # Pipeline B run/archive (read only)
RC=${RECOUNT:-$B/work/r6_recount_B_final}         # r6 recount: manifest.tsv + counts/ (read only)
R=$B/work/C_$TAG                        # the new C run directory
L="${SORGHUM_DATA_DIR:?Set SORGHUM_DATA_DIR (see config.env.example)}/lof_census_v6B"
LA=${LOCAL_B:-$L/pipelineB_final}                 # local B calls/templates copy (read only)
PY=${PY:-python3}
LR=$L/work/C_$TAG                        # local mirror of the C run
RES=$L/genome/results_C_$TAG             # C results (new directory)
CMP=$L/genome/results                    # r4 deliverables (compare_previous; read only)
CMPRUN=$L/work/genome_v6B_r4             # r4 local run copy (allele_not_evaluable_by_cause; read only)
H=${H:-${SORGHUM_HPC_HOST:-swan}}
E=${E:-"${SORGHUM_SSH_CMD:-ssh -o BatchMode=yes}"}
SSH=${SSH:-"$E $H"}
J=scripts/b_job.sbatch
X="--sbatch-opt export=ALL --sbatch-opt partition=schnablelab,batch,guest"
G="python3 $B/scripts/b_gate.py submit --run $R"
STAGES="pack coverage absence panel"
KFILES="design.tsv.gz assays.jsonl.gz kmers.txt kmers.txt.md5 kmers.npy absence_index.npy absence_index_offsets.json control_index.npy design_summary.json design_category_check.json genome_counts"
chk() { [ -n "${2:-}" ] || { echo "submission of stage $1 failed"; exit 1; }; }

case "$MODE" in
--dry-run)
  cat <<EOT
# DRY RUN (nothing is copied or submitted); TAG=$TAG
# 1. local:  TAG=$TAG bash scripts/c_run.sh --push
# 2. HCC:    TAG=$TAG bash scripts/c_run.sh --submit
#      refuse unless $A/MANIFEST_md5.txt, $RC/manifest.tsv and $RC/counts exist; refuse if $R exists
#      mkdir -p $R/kmer ; ln -s $A/calls $R/calls ; ln -s $A/templates $R/templates ; ln -s $RC $R/recount
#      for f in $KFILES: ln -s $A/kmer/\$f $R/kmer/\$f
#      md5sum scripts > $R/code_md5.txt ; $R/SOURCES.txt
#      pack      x1    b06_panel.py pack $R                16G 6:00:00
#      coverage  x1    b06_panel.py coverage $R            8G  1:00:00  afterok:gate_pack
#      absence   x100  b06_panel.py absence $R --index {A} 8G  8:00:00  afterok:gate_coverage (B-final: 7,040 absence assays, ~1.17 Gbp of intact alleles x 20,000 reps: locally 1.5-2.5 h per shard at 22 shards in parallel)
#      panel     x1    b06_panel.py panel $R               32G 6:00:00  afterok:gate_absence
# 3. local, after stage_ok for: $STAGES (and no TIMEOUTS_*):
#      TAG=$TAG bash scripts/c_run.sh --finalize
#      refuse if $RES exists; (old $LR.partial moved aside) rsync markers, panel/, kmer reports into an EMPTY $LR.partial, then mv to $LR
#      ln -s $LA/calls $LR/calls ; ln -s $LA/templates $LR/templates
#      b07_report.py $LR --out $RES --compare $CMP --compare-run $CMPRUN ; cp $LR/kmer/recount_readcheck.tsv $RES/
#      b12_readme.py $LR $RES ; b13_products.py $RES --run $LR
EOT
  ;;
--push)
  $SSH "mkdir -p $B/scripts/superseded_B-results && cp -pn $B/scripts/*.py $B/scripts/*.sh $B/scripts/*.sbatch $B/scripts/superseded_B-results/"
  rsync -a -e "$E" --exclude __pycache__ --exclude superseded_B-results --exclude test_b_final/out $L/scripts/ $H:$B/scripts/
  LOCAL_MD5=$(mktemp)
  trap 'rm -f "$LOCAL_MD5"' EXIT
  (cd "$L/scripts" && md5sum b*.py config.py *.sh *.sbatch v54_reused/*.py | sort -k2) > "$LOCAL_MD5"
  $SSH "cd $B/scripts && md5sum b*.py config.py *.sh *.sbatch v54_reused/*.py | sort -k2" | diff - "$LOCAL_MD5" && echo "scripts identical on HCC"
  rm -f "$LOCAL_MD5"
  ;;
--submit)
  ([ -s $A/MANIFEST_md5.txt ] || [ -s $A/stage_ok_designcheck.txt ]) && [ -s $RC/manifest.tsv ] && [ -d $RC/counts ] || { echo "refusing: B archive/designcheck or recount missing"; exit 1; }
  [ -e $R ] && { echo "refusing: $R exists (fresh run directory required)"; exit 1; }
  cd $B
  mkdir -p $R/kmer
  ln -s $A/calls $R/calls; ln -s $A/templates $R/templates; ln -s $RC $R/recount
  for f in $KFILES; do ln -s $A/kmer/$f $R/kmer/$f; done
  md5sum scripts/*.py scripts/*.sh scripts/*.sbatch scripts/v54_reused/*.py > $R/code_md5.txt
  printf 'Pipeline C run (BUILD_C_BRIEF): read-only symlinks to the B archive %s (calls, templates, kmer/*) and the r6 recount %s (recount)\n' $A $RC > $R/SOURCES.txt
  export PYTHONHASHSEED=0
  module load python/3.12
  NABS=$(cd $B/scripts && python3 -c "import config; print(config.B_ABS_SHARDS)")
  read pk gpk < <($G --stage pack $X --sbatch-opt job-name=c${TAG}_pack --sbatch-opt mem=32G --sbatch-opt time=2:30:00 -- $J b06_panel.py pack $R) ; chk pack $gpk
  read v gv < <($G --stage coverage --dep afterok:$gpk $X --sbatch-opt job-name=c${TAG}_cov --sbatch-opt mem=8G --sbatch-opt time=0:20:00 -- $J b06_panel.py coverage $R) ; chk coverage $gv
  read ab gab < <($G --stage absence --array 1-$NABS --dep afterok:$gv $X --sbatch-opt job-name=c${TAG}_absence --sbatch-opt mem=8G --sbatch-opt time=2:00:00 -- $J b06_panel.py absence $R --index {A}) ; chk absence $gab
  read p gp < <($G --stage panel --dep afterok:$gab $X --sbatch-opt job-name=c${TAG}_panel --sbatch-opt mem=48G --sbatch-opt time=5:30:00 -- $J b06_panel.py panel $R) ; chk panel $gp
  echo "pack=$pk/$gpk coverage=$v/$gv absence=$ab/$gab panel=$p/$gp   (stage job / gate job; inputs: SOURCES.txt)" > $R/submissions.txt
  cat $R/submissions.txt
  ;;
--finalize)
  [ -e $RES ] && { echo "refusing: $RES exists (nothing is overwritten)"; exit 1; }
  [ -e $LR.partial ] && mv $LR.partial $LR.partial.stale_$(date +%Y%m%d%H%M%S)   # never merged into, never deleted
  mkdir -p $LR.partial/kmer
  rsync -a -e "$E" --include='stage_ok_*.txt' --include='TIMEOUTS_*.txt' --include='retries.tsv' --include='submissions.txt' \
        --include='SOURCES.txt' --include='code_md5.txt' --exclude='*' $H:$R/ $LR.partial/
  if ls $LR.partial/TIMEOUTS_*.txt >/dev/null 2>&1; then echo "REFUSING: incomplete stages:"; cat $LR.partial/TIMEOUTS_*.txt; exit 1; fi
  for st in $STAGES; do
    [ -s $LR.partial/stage_ok_$st.txt ] || { echo "REFUSING: stage $st has no clean-completion marker"; exit 1; }
  done
  rsync -a -e "$E" $H:$R/panel $LR.partial/
  rsync -a -e "$E" $H:$R/kmer/recount_pack.json $H:$R/kmer/recount_readcheck.tsv $H:$R/kmer/absence_c0.json $H:$R/kmer/line_coverage.tsv \
        $H:$R/kmer/design_summary.json $H:$R/kmer/design_category_check.json $LR.partial/kmer/
  rsync -a -e "$E" "$H:${HPC_ROOT}/v3_patch/lof_census/compute/v2/gather_r1/assembly_stats.tsv" "$LR.partial/v4_assembly_stats.tsv"
  ln -s $LA/calls $LR.partial/calls; ln -s $LA/templates $LR.partial/templates
  [ -e $LR ] && mv $LR $LR.superseded_$(date +%Y%m%d%H%M%S)
  mv $LR.partial $LR
  mkdir $RES
  cd $L/scripts
  PYTHONPATH=$L/vendor $PY b07_report.py $LR --out $RES --compare $CMP --compare-run $CMPRUN
  cp -p $LR/kmer/recount_readcheck.tsv $RES/recount_readcheck.tsv   # C-6: report only
  $PY b12_readme.py $LR $RES
  PYTHONPATH=$L/vendor ${PY_B13:-$PY} b13_products.py $RES --run $LR
  ;;
*) echo "usage: TAG=.. $0 [--dry-run|--push|--submit|--finalize]"; exit 2;;
esac
