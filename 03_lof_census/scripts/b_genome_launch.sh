#!/bin/bash
# Workflow B genome-wide launch. The former multi-review launch gate was lifted 2026-12-02.
# Default is a dry run that prints the plan. Submit only with:  bash scripts/b_genome_launch.sh --submit
#
# Prerequisite (local, done): scripts/b01g_select_genome.py and scripts/b02_templates.py --genes genome/genome_genes.tsv
#   --out genome/templates (verifies the selected A manifest), then stage the templates on HCC.
# B-rev9 (James): every stage is requeue-safe (--requeue; complete markers exit 0). Each stage is submitted with a gate job
#   (b_gate.py): the gate retries TIMEOUT (2x time), OUT_OF_MEMORY (2x memory), PREEMPTED / NODE_FAIL (unchanged), at most 2
#   retries per task, logs every retry to $R/retries.tsv, and fails loudly with TIMEOUTS_<stage>.txt otherwise. The next
#   stage depends on the GATE (afterok), so it starts only when every task has COMPLETED. analyze task i depends on
#   miniprot task i (aftercorr); when miniprot task i is retried its gate re-chains analyze task i. miniprot 8 CPU / 14 GB, no
#   throttle; time limits ~2-3x expected. b11_finalize refuses unless every stage has stage_ok_<stage>.txt and no TIMEOUTS file.
set -euo pipefail
MODE=${1:---dry-run}
B="${SORGHUM_HPC_DIR:?Set SORGHUM_HPC_DIR (see config.env.example)}/lof_census_v6B"
R=${RUN:-$B/work/genome_v6B}   # BL-3: RUN overrides the run dir (btx623 baseline: work/BL_<TAG>)
TPL=${TEMPLATES:-$B/genome/templates}
FEATURES=${B_FEATURES:-C,D12,D13,D14,ALLELE,DONORID,HITCHOICE}
BONLY=${BONLY:-0}
# Resolve relative overrides from the same HCC base in both modes, without requiring it to exist locally.
[[ $R = /* ]] || R=$B/$R
[[ $TPL = /* ]] || TPL=$B/$TPL
R=$(realpath -m "$R")
TPL=$(realpath -m "$TPL")
PREV=$B/work/pilot06_merged/calls
export B_FEATURES=$FEATURES PYTHONHASHSEED=0
G="python3 $B/scripts/b_gate.py submit --run $R"
chk() { [ -n "${2:-}" ] || { echo "submission of stage $1 failed"; exit 1; }; }
J=scripts/b_job.sbatch
X="--sbatch-opt export=ALL --sbatch-opt partition=schnablelab,batch,guest"
if [ "$MODE" != --submit ]; then
  echo "# DRY RUN. Stages (each with a gate; next stage afterok on the gate):"
  printf 'RUN=%s\nTEMPLATES=%s\nBONLY=%s\nB_FEATURES=%s\n' "$R" "$TPL" "$BONLY" "$FEATURES"
  echo "miniprot   x108  b03_miniprot.sbatch          8 CPU 14G 1:00:00"
  echo "db         x1    b04_prep_db.py               4G 0:30:00"
  echo "analyze    x108  b04_analyze.py {A}           8 CPU 4G 4:00:00  aftercorr:miniprot, afterok:gate_db"
  echo "plan       x1    b05a_plan.py                 2G 0:30:00        afterok:gate_analyze"
  echo "calls      x192  b05_calls.py --shard {A0}    4G 3:00:00        afterok:gate_plan"
  if [[ $BONLY == 1 ]]; then
    echo "panelchain x1    b_panelchain.sbatch --b-only 1G 0:30:00      afterok:gate_calls  -> design -> counts -> designcheck"
  else
    echo "panelchain x1    b_panelchain.sbatch --b-only 1G 0:30:00      afterok:gate_calls  -> design -> counts -> designcheck"
    echo "Pipeline C follows after a recount of the selected design's whitelist (c_run.sh)."
  fi
  exit 0
fi
cd $B
[ -e $R ] && { echo "refusing: $R exists (fresh run directory required)"; exit 1; }
mkdir -p $R && cp -rp $TPL $R/templates
[ -s $R/templates/templates.json.gz ] || { echo "templates missing"; exit 1; }
echo "Pipeline B: design -> counts -> designcheck" > "$R/B_ONLY"
module load python/3.12
read m gm < <($G --stage miniprot --array 1-108 --sbatch-opt time=1:00:00 --sbatch-opt mem=14G --sbatch-opt cpus-per-task=8 -- scripts/b03_miniprot.sbatch $R) ; chk miniprot $gm
read db gdb < <($G --stage db $X --sbatch-opt job-name=b6g_db --sbatch-opt mem=4G --sbatch-opt time=0:30:00 -- $J b04_prep_db.py $R) ; chk db $gdb
read an gan < <($G --stage analyze --array 1-108 --corr-of miniprot --dep aftercorr:$m,afterok:$gdb $X --sbatch-opt job-name=b6g_an --sbatch-opt cpus-per-task=8 --sbatch-opt mem=4G --sbatch-opt time=4:00:00 -- $J b04_analyze.py $R {A}) ; chk analyze $gan
read pl gpl < <($G --stage plan --dep afterok:$gan $X --sbatch-opt job-name=b6g_plan --sbatch-opt mem=2G --sbatch-opt time=0:30:00 -- $J b05a_plan.py $R 192 $R/plan192.json $PREV) ; chk plan $gpl
read ca gca < <($G --stage calls --array 1-192 --dep afterok:$gpl $X --sbatch-opt job-name=b6g_calls --sbatch-opt mem=4G --sbatch-opt time=3:00:00 -- $J b05_calls.py $R --shard {A0} --plan $R/plan192.json) ; chk calls $gca
cat > $R/submissions.txt <<EOT
miniprot=$m/$gm db=$db/$gdb analyze=$an/$gan plan=$pl/$gpl calls=$ca/$gca features=$FEATURES   (stage job / gate job)
EOT
# B-rev10: the panel chain is itself a gated, requeue-safe stage; b_gate.py submit reuses already-submitted panel stages
read pc gpc < <($G --stage panelchain --dep afterok:$gca $X --sbatch-opt job-name=b6g_panelchain --sbatch-opt mem=1G --sbatch-opt time=0:30:00 -- scripts/b_panelchain.sbatch $R --b-only) ; chk panelchain $gpc
echo "panelchain=$pc/$gpc" >> $R/submissions.txt
cat $R/submissions.txt
