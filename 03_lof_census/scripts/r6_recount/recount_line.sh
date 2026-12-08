#!/bin/bash
# r6 whitelist recount of one panel line (one manifest row), all heavy I/O on node-local /scratch.
# Ultima: copy the CRAM(s) to scratch (md5-checked against sorghum_ultima/md5/cram_md5.txt), samtools fastq -n (unpaired
#   stream) | fastp 0.23 defaults, as for the v4 table.
# Illumina: with STAGE, copy the files listed in STAGE/<sample>/md5.tsv (written by stage_lists.py; no ENA API call); without
#   STAGE, list the ENA files of every run (error if a run lists no FASTQ) and download them; md5-checked; counted raw as v4.
# B-results-105: <sample>.done records the whitelist md5; a line is skipped only when it matches (KMERS.md5 is read if present,
#   else computed); <sample>.readcheck.json = reads counted now vs v4 reads_counted (report only).
# usage: recount_line.sh MANIFEST ROW KMERS OUTDIR [STAGE]   (ROW = 1-based data row; KMERS = the frozen design's kmers.txt)
set -euo pipefail
MANIFEST=$1; ROW=$2; KMERS=$3; OUT=$4; STAGE=${5:-}
BIN=$(dirname "$(readlink -f "$0")")/count_kmers_fq
ULTIMA="${SORGHUM_ULTIMA_DIR:-${SORGHUM_HPC_DIR:?Set SORGHUM_HPC_DIR or SORGHUM_ULTIMA_DIR}/sorghum_ultima}"
IFS=$'\t' read -r COL SAMPLE PLATFORM KIND SOURCES V4READS < <(awk -v r="$ROW" 'NR==r+1' "$MANIFEST")
[[ -n ${SAMPLE:-} ]] || { echo "no manifest row $ROW" >&2; exit 1; }
WMD5=$( [[ -s $KMERS.md5 ]] && cut -d' ' -f1 "$KMERS.md5" || md5sum "$KMERS" | cut -d' ' -f1 )
if [[ -f $OUT/$SAMPLE.done ]]; then
  [[ $(cut -f5 "$OUT/$SAMPLE.done") == "$WMD5" ]] && { echo "$SAMPLE already done (whitelist $WMD5)"; exit 0; }
  echo "$SAMPLE: .done is for another whitelist; recounting (old outputs kept with suffix .old_whitelist)" >&2
  for x in bin json fastp.json readcheck.json done; do [[ -f $OUT/$SAMPLE.$x ]] && mv "$OUT/$SAMPLE.$x" "$OUT/$SAMPLE.$x.old_whitelist_$(date +%s)"; done
fi
S=$(mktemp -d ${SCRATCH_BASE:-/scratch}/r6_${SLURM_JOB_ID:-x}_${SLURM_ARRAY_TASK_ID:-$ROW}.XXXX); trap 'rm -rf "$S"' EXIT
cp "$KMERS" "$S/kmers.txt"
module purge; module load samtools/1.17 fastp/0.23
IFS=';' read -ra SRC <<< "$SOURCES"
if [[ $KIND == cram ]]; then
  for c in "${SRC[@]}"; do
    cp "$c" "$S/"
    # B-results-108: each md5sum line split into md5 and path; the path must equal the CRAM (absolute, relative to ULTIMA, or ./relative)
    want=$(awk -v a="$c" -v r="${c#$ULTIMA/}" '{m=$1; p=$0; sub(/^[^ \t]+[ \t]+\*?/, "", p); if (p==a || p==r || p=="./" r) print m}' "$ULTIMA/md5/cram_md5.txt")
    [[ $(printf '%s\n' "$want" | grep -cE '^[0-9a-f]{32}$') == 1 ]] || { echo "no unique md5 for $c in cram_md5.txt" >&2; exit 1; }
    [[ $(md5sum < "$S/$(basename "$c")" | cut -d' ' -f1) == "$want" ]] || { echo "md5 mismatch $c" >&2; exit 1; }
  done
  { for c in "${SRC[@]}"; do samtools fastq -@ 8 -n -1 /dev/null -2 /dev/null -s /dev/null -0 /dev/stdout "$S/$(basename "$c")"; done; } \
    | fastp --stdin --stdout --thread 4 --html "$S/fastp.html" --json "$S/fastp.json" \
    | "$BIN" "$S/kmers.txt" "$S/counts.bin" "$S/counts.json"
else
  if [[ -n $STAGE ]]; then
    [[ -s $STAGE/$SAMPLE/md5.tsv ]] || { echo "no staged md5 list $STAGE/$SAMPLE/md5.tsv" >&2; exit 1; }
    awk -F'\t' '{print $3"\t"$2}' "$STAGE/$SAMPLE/md5.tsv" > "$S/files.txt"
  else
    : > "$S/files.txt"
    for run in "${SRC[@]}"; do
      n0=$(wc -l < "$S/files.txt")
      curl -fsS --retry 5 "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$run&result=read_run&fields=fastq_ftp,fastq_md5&format=tsv" \
        | awk -F'\t' 'NR>1 && $2!=""{n=split($2,u,";");split($3,m,";");for(i=1;i<=n;i++)print u[i]"\t"m[i]}' >> "$S/files.txt"
      [[ $(wc -l < "$S/files.txt") -gt $n0 ]] || { echo "ENA run $run lists no FASTQ ($SAMPLE)" >&2; exit 1; }
    done
  fi
  [[ -s $S/files.txt ]] || { echo "no ENA files for $SAMPLE" >&2; exit 1; }
  while IFS=$'\t' read -r url md5; do
    f=$S/$(basename "$url")
    if [[ -n $STAGE ]]; then
      [[ -f $STAGE/$SAMPLE/$(basename "$url") ]] || { echo "staged file missing $STAGE/$SAMPLE/$(basename "$url")" >&2; exit 1; }
      cp "$STAGE/$SAMPLE/$(basename "$url")" "$f"
    else
      ok=0; for t in 1 2 3 4 5 6 7 8 9 10; do   # ENA drops long transfers: resume (-C -) until complete
        curl -fsS -C - -o "$f" "https://$url" && { ok=1; break; }; sleep 30; done
      [[ $ok == 1 ]] || { echo "download failed $url" >&2; exit 1; }
    fi
    [[ $(md5sum < "$f" | cut -d' ' -f1) == "$md5" ]] || { echo "md5 mismatch $url" >&2; exit 1; }
  done < "$S/files.txt"
  cut -f1 "$S/files.txt" | xargs -n1 basename | sed "s#^#$S/#" | xargs pigz -dc -p 8 | "$BIN" "$S/kmers.txt" "$S/counts.bin" "$S/counts.json"
fi
NREAD=$(grep -oE '"reads":[0-9]+' "$S/counts.json" | cut -d: -f2)
printf '{"sample":"%s","platform":"%s","reads_counted_r6":%s,"reads_counted_v4":%s,"ratio":%s}\n' "$SAMPLE" "$PLATFORM" "$NREAD" "${V4READS:-null}" \
  "$(awk -v a="$NREAD" -v b="${V4READS:-0}" 'BEGIN{ if (b>0) printf "%.4f", a/b; else printf "null" }')" > "$S/readcheck.json"
mkdir -p "$OUT"
cp "$S/counts.bin" "$OUT/$SAMPLE.bin.part"; cp "$S/counts.json" "$OUT/$SAMPLE.json.part"
[[ -f $S/fastp.json ]] && cp "$S/fastp.json" "$OUT/$SAMPLE.fastp.json"
cp "$S/readcheck.json" "$OUT/$SAMPLE.readcheck.json"
mv "$OUT/$SAMPLE.bin.part" "$OUT/$SAMPLE.bin"; mv "$OUT/$SAMPLE.json.part" "$OUT/$SAMPLE.json"
printf '%s\t%s\t%s\t%s\t%s\n' "$COL" "$SAMPLE" "$PLATFORM" "$SOURCES" "$WMD5" > "$OUT/$SAMPLE.done"
