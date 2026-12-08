#!/bin/bash
# B-results-18 / B-results-47 (builder): targeted post-alignment rerun of Workflow B (run r3).
# A fresh HCC run directory work/genome_v6B_<TAG> reuses the 2026-10-25 run's templates, b04 loci (analyze output, opened
# read-only by b05) and the shard plan; it reruns b05 calls (all 192 shards) and the FULL panel chain (design, calibrate,
# counts x108, kidx (the cached v4-table index is reused by b_lookup itself), lookup, coverage, absence x100, panel), each with
# the existing b_gate.py gates / retries / partitions. No miniprot, no db, no b04, no plan. The old run dir is never written.
# Fresh gate specs and stage_ok files: the new run directory has none, so b_gate.py and b_stage guards cannot reuse old stages.
#
# Modes (default --dry-run, which only prints):
#   --push      LOCAL: copy the HCC scripts to scripts/superseded_B-results/ on HCC (once), then rsync the local scripts to HCC
#               and check that the md5 of every b*.py / config.py / *.sh / *.sbatch matches.
#   --submit    HCC login node: create work/genome_v6B_<TAG> (refuses if it exists), seed it, submit calls and the gated panel chain.
#   --submit-b  HCC login node (B-results-106, the FINAL Pipeline B run): as --submit, but the chain stops after
#               design -> counts x108 -> designcheck (no calibrate / kidx / lookup / coverage / absence / panel / b07); marks
#               the run B_ONLY so --finalize refuses it. genome/results is never touched by this run.
#   --archive   HCC (run inside a job: sbatch --wrap), after stage_ok_designcheck and design_category_check.json ok at both
#               stages: copy kmer/ (design, assays, keys, genome counts, absence / control index, checks), calls/, templates/,
#               plan, provenance and the b04 loci (dereferenced) to $B/work/pipelineB_final with an md5 manifest (refuses if it exists).
#   --archive-local  LOCAL: rsync the HCC archive into $L/pipelineB_final and verify every md5 (refuses if it exists).
#   --recount   HCC login node, after --archive: build the r6 manifest + staging lists and submit the r6 recount
#               (scripts/r6_recount/recount.sbatch) on the archived kmers.txt. Not to be run before James approves.
#   --finalize  LOCAL, after every stage has stage_ok (never for a B_ONLY run): move genome/results (previous) -> genome/results_<PREVTAG>, mirror the new
#               run into an EMPTY local mirror (rsync into an empty work/genome_v6B_<TAG> mirror), refuse unless every rerun stage
#               has stage_ok and no TIMEOUTS file, then b00 / b07 (--compare genome/results_<PREVTAG>, --compare-run the previous
#               local run copy) / b12 / runtime guard / b08 into a fresh genome/results.
set -euo pipefail
MODE=${1:---dry-run}
HPC_ROOT="${SORGHUM_HPC_DIR:?Set SORGHUM_HPC_DIR (see config.env.example)}"
B="${HPC_ROOT}/lof_census_v6B"
OLD=$B/work/genome_v6B                 # 2026-10-25 run: read only
TAG=${TAG:?set TAG (run tag, e.g. TAG=B_final)}; PREVTAG=${PREVTAG:?set PREVTAG (previous run tag)}   # B-results-106: required, no defaults
R=$B/work/genome_v6B_$TAG                # new run (never seeded from r2/r3 calls or panel)
L="${SORGHUM_DATA_DIR:?Set SORGHUM_DATA_DIR (see config.env.example)}/lof_census_v6B"
LOLD=$L/work/genome_v6B_$PREVTAG        # local mirror of the previous run (compare-run; never rewritten here)
LR=$L/work/genome_v6B_$TAG              # local mirror of the new run
PREV=$L/genome/results_$PREVTAG         # previous deliverables (moved here by --finalize; compared against)
H="${SORGHUM_HPC_HOST:-swan}"
E="${SORGHUM_SSH_CMD:-ssh -o BatchMode=yes}"
SSH="$E $H"
FEATURES=C,D12,D13,D14,ALLELE,DONORID,HITCHOICE
RERUN_STAGES="calls panelchain design calibrate counts designcheck kidx lookup coverage absence panel"   # B-results-100: + designcheck
J=scripts/b_job.sbatch
X="--sbatch-opt export=ALL --sbatch-opt partition=schnablelab,batch,guest"
G="python3 $B/scripts/b_gate.py submit --run $R"
CALLS_CMD="$G --stage calls --array 1-192 $X --sbatch-opt job-name=b6${TAG}_calls --sbatch-opt mem=4G --sbatch-opt time=3:00:00 -- $J b05_calls.py $R --shard {A0} --plan $R/plan192.json"
A=$B/work/pipelineB_final               # B-results-106: frozen Pipeline B archive on HCC
LA=$L/pipelineB_final                    # and its local copy
RC=$B/work/r6_recount_$TAG               # r6 recount working dir (manifest, staging lists, counts)
STAGE=${STAGE:-$B/work/r6_stage}         # Globus staging dir of the Illumina FASTQs (stage_lists.py writes <sample>/md5.tsv)
PCB_CMD="$G --stage panelchain --dep afterok:\$GATE_CALLS $X --sbatch-opt job-name=b6${TAG}_panelchain --sbatch-opt mem=1G --sbatch-opt time=0:30:00 -- scripts/b_panelchain.sbatch $R --b-only"
PC_CMD="$G --stage panelchain --dep afterok:\$GATE_CALLS $X --sbatch-opt job-name=b6${TAG}_panelchain --sbatch-opt mem=1G --sbatch-opt time=0:30:00 -- scripts/b_panelchain.sbatch $R"

case "$MODE" in
--dry-run)
  cat <<EOT
# DRY RUN (nothing is copied or submitted)
# 1. local:  bash scripts/b_rerun_post_align.sh --push
#      $SSH 'mkdir -p $B/scripts/superseded_B-results && cp -pn $B/scripts/*.py $B/scripts/*.sh $B/scripts/*.sbatch $B/scripts/superseded_B-results/'
#      rsync -a -e "$E" --exclude __pycache__ --exclude superseded_B-results $L/scripts/ $H:$B/scripts/   (then md5 check)
# 2. HCC:    bash scripts/b_rerun_post_align.sh --submit
#      refuse if $R exists; mkdir $R
#      cp -rp $OLD/templates $R/templates ; cp -p $OLD/plan192.json $R/ ; ln -s $OLD/loci $R/loci   (b05 opens loci read-only)
#      for s in miniprot db analyze plan: cp -p $OLD/stage_ok_\$s.txt $R/reused_stage_ok_\$s.txt  (provenance only; not stage_ok_*)
#      md5sum scripts/*.py scripts/*.sh scripts/*.sbatch > $R/code_md5.txt ; echo B_FEATURES=$FEATURES > $R/REUSED_FROM.txt
#      export B_FEATURES=$FEATURES PYTHONHASHSEED=0 ; module load python/3.12
#      read CALLS GATE_CALLS < <($CALLS_CMD)
#      read PC GATE_PC < <($PC_CMD)
#        -> b_panelchain.sbatch runs b_panel_chain.sh $R, which submits with $X (gated; afterok on each gate):
#           design    x1    b06_panel.py design $R              48G 6:00:00
#           calibrate x1    b06_panel.py calibrate $R           4G  0:30:00  afterok:gate_design
#           counts    x108  b06_panel.py counts $R --index {A}  8G  1:00:00  afterok:gate_design
#           kidx      x1    b_lookup.py index (cached index in ref/kmer_index reused: exits at once)  4G 4:00:00
#           lookup    x1    b_lookup.py lookup $R               64G 3:00:00  afterok:gate_calibrate:gate_kidx
#           coverage  x1    b06_panel.py coverage $R            8G  1:00:00  afterok:gate_counts:gate_lookup:gate_designcheck
#           absence   x100  b06_panel.py absence $R --index {A} 8G  2:00:00  afterok:gate_coverage
#           panel     x1    b06_panel.py panel $R               24G 4:00:00  afterok:gate_absence
#        (designcheck x1 b06_panel.py designcheck $R 32G 2:00:00 afterok:gate_counts; coverage also waits for it)
#
# FINAL PIPELINE B RUN (B-results-106; TAG and PREVTAG must be set, e.g. TAG=B_final PREVTAG=r4):
#   local:  TAG=B_final PREVTAG=r4 bash scripts/b_rerun_post_align.sh --push
#   HCC:    TAG=B_final PREVTAG=r4 bash scripts/b_rerun_post_align.sh --submit-b
#             = the --submit seeding, then calls x192 and the B-only chain: design (48G 6:00:00) -> counts x108 (12G 3:00:00)
#               -> designcheck (32G 2:00:00); STOP. No --finalize for this run.
#   HCC, after stage_ok_designcheck (the archive refuses unless design_category_check.json is ok at both stages):
#           cd $B && sbatch --partition=schnablelab,batch,guest --mem=8G --time=24:00:00 --export=ALL,TAG=B_final,PREVTAG=r4 --wrap "bash scripts/b_rerun_post_align.sh --archive"
#   local:  TAG=B_final PREVTAG=r4 bash scripts/b_rerun_post_align.sh --archive-local
#   HCC, only after James approves the recount (needs the archive; refuses unless designcheck passed):
#           TAG=B_final PREVTAG=r4 STAGE=<globus staging dir> bash scripts/b_rerun_post_align.sh --recount
#             = python3 scripts/r6_recount/build_manifest.py $RC ; python3 scripts/r6_recount/stage_lists.py $RC \$STAGE
#               (submit \$STAGE/globus_batch.txt with Globus and wait for it) ;
#               sbatch --chdir $RC scripts/r6_recount/recount.sbatch $RC/manifest.tsv $A/kmer/kmers.txt $RC/counts \$STAGE
# 3. local, after stage_ok for: $RERUN_STAGES
#      bash scripts/b_rerun_post_align.sh --finalize
#      mv $L/genome/results $PREV   (resumes if $PREV exists)
#      (old $LR.partial moved aside); rsync -a -e ssh $H:$R/{calls,templates,panel,submissions.txt,stage_ok_*,TIMEOUTS_*,retries.tsv,...} into an EMPTY $LR.partial, then mv to $LR
#        ($LR, if present, is moved to $LR.superseded_<time>, never merged)
#      check stage_ok_<s>.txt for every rerun stage, no TIMEOUTS_*.txt
#      b00_verify_A.py --full
#      b07_report.py $LR --out $L/genome/results --compare $PREV --compare-run $LOLD
#      b12_readme.py $LR $L/genome/results ; runtime_guard_report.tsv ; b08_manifest.py
EOT
  ;;
--push)
  $SSH "mkdir -p $B/scripts/superseded_B-results && cp -pn $B/scripts/*.py $B/scripts/*.sh $B/scripts/*.sbatch $B/scripts/superseded_B-results/"
  rsync -a -e "$E" --exclude __pycache__ --exclude superseded_B-results $L/scripts/ $H:$B/scripts/
  LOCAL_MD5=$(mktemp)
  trap 'rm -f "$LOCAL_MD5"' EXIT
  (cd "$L/scripts" && md5sum b*.py config.py *.sh *.sbatch v54_reused/*.py r6_recount/*.py r6_recount/*.sh r6_recount/*.sbatch r6_recount/*.cpp | sort -k2) > "$LOCAL_MD5"   # B-results-106: + v54_reused, r6_recount
  $SSH "cd $B/scripts && md5sum b*.py config.py *.sh *.sbatch v54_reused/*.py r6_recount/*.py r6_recount/*.sh r6_recount/*.sbatch r6_recount/*.cpp | sort -k2" | diff - "$LOCAL_MD5" && echo "scripts identical on HCC"
  rm -f "$LOCAL_MD5"
  ;;
--submit)
  [ -d $OLD/loci ] && [ -s $OLD/plan192.json ] && [ -s $OLD/templates/templates.json.gz ] || { echo "old run inputs missing"; exit 1; }
  [ -e $R ] && { echo "refusing: $R exists (fresh run directory required)"; exit 1; }
  cd $B
  mkdir -p $R
  cp -rp $OLD/templates $R/templates; cp -p $OLD/plan192.json $R/plan192.json; ln -s $OLD/loci $R/loci
  for s in miniprot db analyze plan; do cp -p $OLD/stage_ok_$s.txt $R/reused_stage_ok_$s.txt; done
  md5sum scripts/*.py scripts/*.sh scripts/*.sbatch > $R/code_md5.txt
  printf 'reused read-only from %s: templates (copy), plan192.json (copy), loci (symlink), stage_ok of miniprot db analyze plan (reused_stage_ok_*)\nB_FEATURES=%s\n' $OLD $FEATURES > $R/REUSED_FROM.txt
  export B_FEATURES=$FEATURES PYTHONHASHSEED=0
  module load python/3.12
  read CALLS GATE_CALLS < <(eval "$CALLS_CMD"); [ -n "${GATE_CALLS:-}" ] || { echo "calls submission failed"; exit 1; }
  read PC GATE_PC < <(eval "$PC_CMD"); [ -n "${GATE_PC:-}" ] || { echo "panelchain submission failed"; exit 1; }
  echo "calls=$CALLS/$GATE_CALLS panelchain=$PC/$GATE_PC features=$FEATURES   (stage job / gate job; reused: see REUSED_FROM.txt)" > $R/submissions.txt
  cat $R/submissions.txt
  ;;
--submit-b)
  # B-results-106: the final Pipeline B run (same seeding as --submit; the chain stops after designcheck)
  [ -d $OLD/loci ] && [ -s $OLD/plan192.json ] && [ -s $OLD/templates/templates.json.gz ] || { echo "old run inputs missing"; exit 1; }
  [ -e $R ] && { echo "refusing: $R exists (fresh run directory required)"; exit 1; }
  cd $B
  mkdir -p $R
  echo "final Pipeline B run (B-results-106): design -> counts -> designcheck only; never finalized" > $R/B_ONLY
  cp -rp $OLD/templates $R/templates; cp -p $OLD/plan192.json $R/plan192.json; ln -s $OLD/loci $R/loci
  for s in miniprot db analyze plan; do cp -p $OLD/stage_ok_$s.txt $R/reused_stage_ok_$s.txt; done
  md5sum scripts/*.py scripts/*.sh scripts/*.sbatch scripts/v54_reused/*.py scripts/r6_recount/*.py scripts/r6_recount/*.sh scripts/r6_recount/*.sbatch scripts/r6_recount/*.cpp > $R/code_md5.txt
  printf 'reused read-only from %s: templates (copy), plan192.json (copy), loci (symlink), stage_ok of miniprot db analyze plan (reused_stage_ok_*)\nB_FEATURES=%s\n' $OLD $FEATURES > $R/REUSED_FROM.txt
  export B_FEATURES=$FEATURES PYTHONHASHSEED=0
  module load python/3.12
  read CALLS GATE_CALLS < <(eval "$CALLS_CMD"); [ -n "${GATE_CALLS:-}" ] || { echo "calls submission failed"; exit 1; }
  read PC GATE_PC < <(eval "$PCB_CMD"); [ -n "${GATE_PC:-}" ] || { echo "panelchain submission failed"; exit 1; }
  echo "calls=$CALLS/$GATE_CALLS panelchain(B-only)=$PC/$GATE_PC features=$FEATURES   (stage job / gate job; reused: see REUSED_FROM.txt)" > $R/submissions.txt
  cat $R/submissions.txt
  ;;
--archive)
  # B-results-106: frozen copy of everything C needs from B, with an md5 manifest (run inside a job)
  [ -e $A ] && { echo "refusing: $A exists"; exit 1; }
  [ -s $R/stage_ok_designcheck.txt ] || { echo "refusing: no stage_ok_designcheck in $R"; exit 1; }
  ls $R/TIMEOUTS_*.txt >/dev/null 2>&1 && { echo "refusing: TIMEOUTS in $R"; exit 1; }
  module load python/3.12
  python3 -c "import json,sys; d=json.load(open('$R/kmer/design_category_check.json')); sys.exit(0 if all(d.get(s,{}).get('ok') for s in ('design','after_genome_counts')) else 1)" \
    || { echo "refusing: design_category_check.json not ok at both stages"; exit 1; }
  [ -e $A.partial ] && mv $A.partial $A.partial.stale_$(date +%Y%m%d%H%M%S)   # B-results-107: never copied into (no nested copies)
  mkdir -p $A.partial/kmer
  for f in design.tsv.gz assays.jsonl.gz kmers.txt kmers.npy absence_index.npy absence_index_offsets.json control_index.npy design_summary.json design_category_check.json; do
    cp -p $R/kmer/$f $A.partial/kmer/$f; done
  cp -rp $R/kmer/genome_counts $A.partial/kmer/genome_counts
  (cd $A.partial/kmer && md5sum kmers.txt > kmers.txt.md5)   # the whitelist id recorded by the recount (.done)
  cp -rp $R/calls $R/templates $A.partial/; cp -p $R/plan192.json $R/code_md5.txt $R/REUSED_FROM.txt $R/submissions.txt $R/B_ONLY $A.partial/
  cp -p $R/stage_ok_*.txt $R/reused_stage_ok_*.txt $A.partial/ 2>/dev/null || true
  cp -rpL $R/loci $A.partial/loci   # the b04 loci the calls were made from (symlink dereferenced)
  rsync -a --exclude __pycache__ --exclude superseded_B-results $B/scripts/ $A.partial/scripts/   # B-results-107: the code (config.py, r6_recount/)
  (cd $A.partial && find . -type f ! -name MANIFEST_md5.txt -print0 | sort -z | xargs -0 md5sum > MANIFEST_md5.txt)
  mv $A.partial $A
  echo "archived $R -> $A ($(wc -l < $A/MANIFEST_md5.txt) files)"
  ;;
--archive-local)
  [ -e $LA ] && { echo "refusing: $LA exists"; exit 1; }
  mkdir -p $LA.partial
  rsync -a -e "$E" $H:$A/ $LA.partial/
  (cd $LA.partial && md5sum -c --quiet MANIFEST_md5.txt) || { echo "md5 check FAILED in $LA.partial"; exit 1; }
  mv $LA.partial $LA; echo "local archive verified: $LA"
  ;;
--recount)
  # B-results-106: the r6 recount starts only from the archived, designcheck-passed whitelist
  [ -s $A/MANIFEST_md5.txt ] && [ -s $A/kmer/kmers.txt.md5 ] || { echo "refusing: no archive $A (run --archive first)"; exit 1; }
  module load python/3.12
  python3 -c "import json,sys; d=json.load(open('$A/kmer/design_category_check.json')); sys.exit(0 if all(d.get(s,{}).get('ok') for s in ('design','after_genome_counts')) else 1)" \
    || { echo "refusing: design_category_check.json not ok at both stages"; exit 1; }
  [ -e $RC/manifest.tsv ] || python3 $B/scripts/r6_recount/build_manifest.py $RC
  [ -s $STAGE/globus_batch.txt ] || python3 $B/scripts/r6_recount/stage_lists.py $RC $STAGE
  # rolling recount (James 2026-10-27): Ultima rows plus the Illumina rows already staged (STAGE/<sample>/READY) go now;
  # rerun --recount as further Illumina samples are staged; rows done for this whitelist or already queued are skipped
  mkdir -p $RC/logs
  ROWS=$(python3 $B/scripts/r6_recount/ready_rows.py $RC/manifest.tsv $STAGE $RC/counts $(cut -d' ' -f1 $A/kmer/kmers.txt.md5) $RC/logs)
  [ -n "$ROWS" ] || { echo "no rows ready to submit"; exit 0; }
  echo "submitting rows: $ROWS"
  sbatch --chdir $RC --array="$ROWS%120" $B/scripts/r6_recount/recount.sbatch $RC/manifest.tsv $A/kmer/kmers.txt $RC/counts $STAGE
  ;;
--finalize)
  [ -e $LR/B_ONLY ] && { echo "refusing: B-only run (B-results-106) is never finalized"; exit 1; }
  $SSH "test ! -e $R/B_ONLY" || { echo "refusing: $R is the B-only run (B-results-106); it is never finalized"; exit 1; }
  cd $L
  # B-results-64: resume after a failed copy / report step: if the r2 results were already archived, the move is skipped and
  # a partial genome/results from the failed attempt is moved aside (never deleted)
  RESUME=0
  if [ -e $PREV ]; then
    RESUME=1; echo "resuming: $PREV already holds the previous results"
  fi
  # B-results-56: stage markers and TIMEOUTS are checked BEFORE genome/results is moved
  [ -e $LR.partial ] && mv $LR.partial $LR.partial.stale_$(date +%Y%m%d%H%M%S)   # never merged into, never deleted
  mkdir -p $LR.partial
  rsync -a -e "$E" --include='stage_ok_*.txt' --include='TIMEOUTS_*.txt' --include='retries.tsv' --include='submissions.txt' \
        --include='REUSED_FROM.txt' --include='reused_stage_ok_*.txt' --include='code_md5.txt' --exclude='*' $H:$R/ $LR.partial/
  if ls $LR.partial/TIMEOUTS_*.txt >/dev/null 2>&1; then echo "REFUSING: incomplete stages:"; cat $LR.partial/TIMEOUTS_*.txt; exit 1; fi
  for st in $RERUN_STAGES; do
    [ -s $LR.partial/stage_ok_$st.txt ] || { echo "REFUSING: stage $st has no clean-completion marker in the new run"; exit 1; }
  done
  if [ $RESUME = 0 ]; then
    mv $L/genome/results $PREV          # only now: every rerun stage completed
  elif [ -e $L/genome/results ]; then
    mv $L/genome/results $L/genome/results.failed_attempt_$(date +%Y%m%d%H%M%S)
  fi
  [ -e $L/genome/results ] && { echo "refusing: genome/results exists (nothing is overwritten)"; exit 1; }
  rsync -a -e "$E" $H:$R/calls $H:$R/templates $H:$R/panel $LR.partial/
  rsync -a -e "$E" "$H:${HPC_ROOT}/v3_patch/lof_census/compute/v2/gather_r1/assembly_stats.tsv" "$LR.partial/v4_assembly_stats.tsv"
  rsync -a -e "$E" $H:$R/kmer/design_summary.json $H:$R/kmer/design_category_check.json $H:$R/kmer/table_calibration.json $H:$R/kmer/table_lookup_check.json $H:$R/kmer/absence_c0.json $H:$R/kmer/line_coverage.tsv $LR.partial/
  [ -e $LR ] && mv $LR $LR.superseded_$(date +%Y%m%d%H%M%S)
  mv $LR.partial $LR
  mkdir -p $L/genome/results
  cd $L/scripts
  python3 b00_verify_A.py --full
  PYTHONPATH=$L/vendor python3 b07_report.py $LR --out $L/genome/results --compare $PREV --compare-run $LOLD
  python3 b12_readme.py $LR $L/genome/results
  cat $LR/calls/runtime_guard.*.tsv | awk 'NR==1 || $1!="unit"' > $L/genome/results/runtime_guard_report.tsv
  python3 b08_manifest.py
  ;;
*) echo "usage: TAG=.. PREVTAG=.. $0 [--dry-run|--push|--submit|--submit-b|--archive|--archive-local|--recount|--finalize]"; exit 2;;
esac
