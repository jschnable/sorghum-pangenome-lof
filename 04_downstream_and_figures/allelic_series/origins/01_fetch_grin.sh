#!/bin/bash
# Polite per-accession fetch of GRIN-Global public accession pages for panel PI lines.
# Usage: 01_fetch_grin.sh panel_list outdir
list=$1; out=$2; mkdir -p $out
grep '^PI' $list | while read L; do
  n=${L#PI}; f=$out/$L.html
  [ -s $f ] && continue
  curl -sL -m 60 -A "Mozilla/5.0 (research lookup; Schnable lab)" "https://npgsweb.ars-grin.gov/gringlobal/accessiondetail?accid=PI+$n" -o $f
  sleep 1
done
