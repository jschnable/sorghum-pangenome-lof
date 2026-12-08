#!/bin/bash
# Rolling Globus staging of the Illumina FASTQs (run locally, where the Globus CLI is logged in).
#   submit: split STAGE/globus_batch.txt (from stage_lists.py, fetched from HCC) into batches of N samples, one Globus
#           task each (checksum-verified), and record task -> samples in TASKS.
#   mark:   for every SUCCEEDED task not yet marked, write STAGE/<sample>/READY on HCC (ready_rows.py then lets the
#           recount pick the sample up); prints task states.
# usage: globus_stage.sh submit BATCH_TXT TASKS [N]  |  globus_stage.sh mark TASKS STAGE
set -euo pipefail
ENA=47772002-3e5b-4fd3-b97c-18cee38d6df2      # EMBL-EBI Public Data
HCC=bf57b3a0-ba0f-11ec-ad98-5ddcb36bd5b8      # hcc#swan
H="${SORGHUM_HPC_HOST:-swan}"
E="${SORGHUM_SSH_CMD:-ssh -o BatchMode=yes}"
SSH="$E $H"
case $1 in
submit)
  BATCH=$2; TASKS=$3; N=${4:-25}; tmp=$(mktemp -d)
  # batch lines: "<ENA path without host> <STAGE>/<sample>/<file>"; group by sample
  awk '{n=split($2,p,"/"); print p[n-1]"\t"$0}' "$BATCH" | sort -k1,1 > "$tmp/all"
  cut -f1 "$tmp/all" | uniq | split -l "$N" - "$tmp/s."
  for f in "$tmp"/s.*; do
    awk -F'\t' 'NR==FNR{want[$1]=1; next} ($1 in want){print "/"$2}' "$f" "$tmp/all" | sed 's#^//#/#' > "$f.batch"
    id=$(globus transfer $ENA $HCC --batch "$f.batch" --verify-checksum --sync-level checksum \
           --label "r6 stage $(basename "$f")" --jmespath task_id -F unix)
    printf '%s\t%s\n' "$id" "$(paste -sd, "$f")" >> "$TASKS"
    echo "task $id: $(wc -l < "$f") samples, $(wc -l < "$f.batch") files"
  done ;;
mark)
  TASKS=$2; STAGE=$3
  while IFS=$'\t' read -r id samples; do
    st=$(globus task show "$id" --jmespath status -F unix)
    echo "$id $st"
    if [[ $st == SUCCEEDED && ! -e "$TASKS.marked.$id" ]]; then
      $SSH "for s in ${samples//,/ }; do touch $STAGE/\$s/READY; done" && touch "$TASKS.marked.$id"
    fi
  done < "$TASKS" ;;
*) echo "usage: globus_stage.sh submit BATCH_TXT TASKS [N] | mark TASKS STAGE" >&2; exit 1 ;;
esac
