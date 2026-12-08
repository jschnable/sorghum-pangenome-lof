#!/bin/bash
# r6 recount for the 2 Illumina lines whose ENA runs list no FASTQ (PI554649 SRR34291423, PI595221 SRR34291463): reads from
# NCBI SRA (prefetch + fasterq-dump on node-local scratch), counted raw like the other Illumina lines; same outputs as recount_line.sh.
# usage: sbatch ... sra_line.sh COL SAMPLE SRR KMERS OUTDIR
#SBATCH --partition=schnablelab,batch,guest
#SBATCH --cpus-per-task=12
#SBATCH --mem=24G
#SBATCH --time=12:00:00
set -euo pipefail
COL=$1; SAMPLE=$2; SRR=$3; KMERS=$4; OUT=$5
BIN="${SORGHUM_COUNT_KMERS_FQ:-$(dirname "$(readlink -f "$0")")/count_kmers_fq}"
WMD5=$( [[ -s $KMERS.md5 ]] && cut -d' ' -f1 "$KMERS.md5" || md5sum "$KMERS" | cut -d' ' -f1 )
[[ -f $OUT/$SAMPLE.done && $(cut -f5 "$OUT/$SAMPLE.done") == "$WMD5" ]] && { echo "$SAMPLE already done"; exit 0; }
S=$(mktemp -d /scratch/r6sra_${SLURM_JOB_ID:-x}.XXXX); trap 'rm -rf "$S"' EXIT
cp "$KMERS" "$S/kmers.txt"
module purge; module load SRAtoolkit/2.11
# non-interactive toolkit config in scratch (no change to ~/.ncbi)
mkdir -p "$S/ncbi"; printf '/LIBS/GUID = "%s"\n/config/default = "false"\n/repository/user/main/public/root = "%s"\n' "$(cat /proc/sys/kernel/random/uuid)" "$S/ncbi/repo" > "$S/ncbi/user-settings.mkfg"
export NCBI_SETTINGS="$S/ncbi/user-settings.mkfg"
cd "$S"; prefetch --max-size 200G -O "$S" "$SRR"
SRA=$(find "$S" -name "$SRR.sra" -o -name "$SRR.sralite" | head -1); [[ -n $SRA ]] || { echo "prefetch output not found" >&2; exit 1; }
vdb-validate "$SRA"
fasterq-dump --split-3 -e 8 -t "$S/tmp" -O "$S/fq" "$SRA"
cat "$S"/fq/*.fastq | "$BIN" "$S/kmers.txt" "$S/counts.bin" "$S/counts.json"
mkdir -p "$OUT"
cp "$S/counts.bin" "$OUT/$SAMPLE.bin.part"; cp "$S/counts.json" "$OUT/$SAMPLE.json.part"
mv "$OUT/$SAMPLE.bin.part" "$OUT/$SAMPLE.bin"; mv "$OUT/$SAMPLE.json.part" "$OUT/$SAMPLE.json"
printf '%s\t%s\t%s\t%s\t%s\n' "$COL" "$SAMPLE" "Illumina" "NCBI SRA $SRR" "$WMD5" > "$OUT/$SAMPLE.done"
