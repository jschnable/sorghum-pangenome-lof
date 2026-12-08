#!/bin/bash
# r6 recount, one-off for Ultima CRAMs with a corrupt final container (PI533860, PI656104). PI533860: its delivered CRAM (md5 identical on the delivery drive and HCC) has a corrupt final
# container; samtools decodes 41,769,936 of the 41,771,530 reads the Ultima trimmer wrote (v4 counted the same truncated
# stream: 41,767,654 reads after fastp). Same pipeline as recount_line.sh except that the samtools error at the end is
# tolerated; the decoded read count must reach MINREADS. Outputs as recount_line.sh.
# PI656104: md5 identical on the delivery drive and HCC; 69,776,662 of the 69,778,170 trimmer reads decode.
# usage: sbatch ... cram_tail_line.sh COL SAMPLE CRAM KMERS OUTDIR MINREADS MD5 TOTALREADS
#SBATCH --partition=schnablelab,batch,guest
#SBATCH --cpus-per-task=12
#SBATCH --mem=24G
#SBATCH --time=08:00:00
set -eu
COL=$1; SAMPLE=$2; CRAM=$3; KMERS=$4; OUT=$5; MINREADS=$6; EXPMD5=$7; TOTAL=$8
BIN="${SORGHUM_COUNT_KMERS_FQ:-$(dirname "$(readlink -f "$0")")/count_kmers_fq}"
WMD5=$(cut -d' ' -f1 "$KMERS.md5")
S=$(mktemp -d /scratch/r6tail_${SLURM_JOB_ID:-x}.XXXX); trap 'rm -rf "$S"' EXIT
cp "$KMERS" "$S/kmers.txt"; cp "$CRAM" "$S/in.cram"
[[ $(md5sum < "$S/in.cram" | cut -d' ' -f1) == $EXPMD5 ]] || { echo "md5 mismatch" >&2; exit 1; }
module purge; module load samtools/1.17 fastp/0.23
{ samtools fastq -@ 8 -n -1 /dev/null -2 /dev/null -s /dev/null -0 /dev/stdout "$S/in.cram" || echo "samtools exit $? (expected: corrupt final container)" >&2; } \
  | fastp --stdin --stdout --thread 4 --html "$S/fastp.html" --json "$S/fastp.json" \
  | "$BIN" "$S/kmers.txt" "$S/counts.bin" "$S/counts.json"
n=$(python3 -c "import json;print(json.load(open('$S/fastp.json'))['summary']['before_filtering']['total_reads'])")
(( n >= MINREADS )) || { echo "only $n reads decoded (< $MINREADS)" >&2; exit 1; }
mkdir -p "$OUT"
cp "$S/counts.bin" "$OUT/$SAMPLE.bin.part"; cp "$S/counts.json" "$OUT/$SAMPLE.json.part"; cp "$S/fastp.json" "$OUT/$SAMPLE.fastp.json"
mv "$OUT/$SAMPLE.bin.part" "$OUT/$SAMPLE.bin"; mv "$OUT/$SAMPLE.json.part" "$OUT/$SAMPLE.json"
printf '%s\t%s\t%s\t%s\t%s\n' "$COL" "$SAMPLE" "Ultima" "$CRAM (corrupt final container; $n of $TOTAL reads decoded)" "$WMD5" > "$OUT/$SAMPLE.done"
