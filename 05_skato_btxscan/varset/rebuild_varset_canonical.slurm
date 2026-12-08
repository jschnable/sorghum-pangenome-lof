#!/bin/bash
# Canonical chromosome-wide normalization + SnpEff 5.1 + hetsig (M2) + lofplat + lofset + varset rebuild.
#
# Fixes all upstream normalization & join bugs:
#   1. Verifies identical sample headers across chr1-10 before starting.
#   2. Runs `bcftools norm -m -any -f $REF --old-rec-tag ORIG_VAR` CHROMOSOME-WIDE
#      (default `--multi-overlaps 0`: ALT-vs-rest dosage semantics matching legacy
#      hetsig/lofset/varset, followed by dropping ALT="*", `bcftools sort`, and
#      `bcftools norm -d exact`), so ONE canonical `(CHROM, POS, REF, ALT)` stream feeds
#      SnpEff 5.1, hetsig, lofplat, lofset, and varset — eliminating all untrimmed
#      multiallelic indels and chunk-boundary left-alignment mismatches.
#   3. Uses `--regions-overlap 0` for exact non-overlapping 5 Mb chunking on the
#      already-normalized sorted BCF, asserting 1-to-1 key parity between GT and ANN.
#   4. Rejects all `&`-joined multi-gene fusion names in varset/lofset, enforces
#      full-diploid genotype calling (partial `0/.` treated as missing everywhere),
#      unrounded M2 >= 0.70, AF <= 0.10, MAC >= 3, and site call-rate >= 0.80.
#
# Writes to clean canonical directories (`snpeff_canonical/`, `hetsig_canonical/`,
# `lofplat_canonical/`, `lofset_canonical/`, `varset_canonical/`) without clobbering
# legacy outputs.
#
#SBATCH --job-name=rvj_canonical
#SBATCH --partition=schnablelab,batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=56
#SBATCH --mem=180G
#SBATCH --time=04:00:00
#SBATCH --output=logs/canonical_varset_%j.out
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORK=${RVJ_WORK:-${SORGHUM_HPC_DIR:?Set RVJ_WORK or SORGHUM_HPC_DIR (see config.env.example)}/rv_jointcall}
REF=${REF:-${SORGHUM_REF_FASTA:?Set REF or SORGHUM_REF_FASTA (see config.env.example)}}
HELPER=${HELPER:-${SCRIPT_DIR}/canonical_varset_helper.py}
SE_DIR=${SE_DIR:-$WORK/snpeff}
SE_OUT=${SE_OUT:-$WORK/snpeff_canonical/out}
SCR_BASE=${SCR_BASE:-/scratch}
SCR="$SCR_BASE/rvj_canonical_${SLURM_JOB_ID:-$$}"
CH=${CH:-5000000}
NP=${NP:-56}
NP_SNPEFF=${NP_SNPEFF:-32}
M2_MIN=${M2_MIN:-0.70}
AF_MAX=${AF_MAX:-0.10}
MAC_MIN=${MAC_MIN:-3}
CALLRATE_MIN=${CALLRATE_MIN:-0.80}

if [ "$CH" -le 0 ] || [ "$NP" -le 0 ] || [ "$NP_SNPEFF" -le 0 ]; then
  echo "ERROR: CH, NP, and NP_SNPEFF must be positive integers" >&2
  exit 1
fi

if command -v module >/dev/null 2>&1; then
  module load snpeff/5.1
  module load bcftools/1.21
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

mkdir -p "$WORK/logs" "$SE_OUT" "$SCR/norm" "$SCR/ann_chunks" "$SCR/ext_chunks"
trap 'rm -rf "$SCR"' EXIT
cd "$WORK"

t_start=$(date +%s)

# 0. Discover chr1-10 input VCFs and verify identical sample order across all 10 chromosomes.
CHRS=(1 2 3 4 5 6 7 8 9 10)
VCFS=()
for c in "${CHRS[@]}"; do
  matches=( "$WORK"/out_?/chr${c}.vcf.gz )
  if [ "${#matches[@]}" -ne 1 ] || [ ! -e "${matches[0]}" ]; then
    echo "ERROR: expected exactly one chr${c}.vcf.gz under $WORK/out_?/" >&2
    exit 1
  fi
  VCFS+=( "${matches[0]}" )
done

python3 "$HELPER" check-samples --out "$SCR/samples.txt" "${VCFS[@]}"
N_SAMPLES=$(wc -l < "$SCR/samples.txt")
echo "step0_samples n=$N_SAMPLES elapsed=$(( $(date +%s) - t_start ))s"

# Ensure SnpEff v5.1 database exists (reusing existing built database in $SE_DIR if present).
mkdir -p "$SE_DIR/data/Sbicolor_v5.1"
[ -e "$SE_DIR/data/Sbicolor_v5.1/sequences.fa" ] || ln -s "$REF" "$SE_DIR/data/Sbicolor_v5.1/sequences.fa"
printf 'data.dir = %s/data/\nSbicolor_v5.1.genome : Sorghum bicolor v5.1 (Phytozome)\n' "$SE_DIR" > "$SE_DIR/snpEff.config"
if [ ! -e "$SE_DIR/data/Sbicolor_v5.1/snpEffectPredictor.bin" ]; then
  snpEff -Xmx16g build -c "$SE_DIR/snpEff.config" -gff3 -noCheckCds -noCheckProtein -v Sbicolor_v5.1 > "$SE_DIR/logs_build.txt" 2>&1
fi

# 1. Chromosome-wide normalization: split multiallelics + left-align/trim against $REF + record ORIG_VAR + drop ALT="*" + sort + deduplicate exact.
cat > "$SCR/norm_chr.sh" <<'EOS'
#!/bin/bash
set -euo pipefail
c=$1
f=$2
out="$SCR/norm/chr${c}.norm.bcf"
mkdir -p "$SCR/sort_chr${c}"
bcftools annotate -x INFO,^FORMAT/GT,^FORMAT/AD "$f" -Ou \
  | bcftools norm -m -any -f "$REF" --old-rec-tag ORIG_VAR -Ou \
  | bcftools view -e 'ALT="*"' -Ou \
  | bcftools sort -T "$SCR/sort_chr${c}/tmp" -m 4G -Ou \
  | bcftools norm -d exact --threads 4 -Ob -o "${out}.tmp"
mv "${out}.tmp" "$out"
bcftools index -f "$out"
rm -rf "$SCR/sort_chr${c}"
echo "norm_chr${c} records=$(bcftools index -n "$out")"
EOS
chmod +x "$SCR/norm_chr.sh"
export SCR REF SE_DIR SE_OUT HELPER N_SAMPLES M2_MIN AF_MAX MAC_MIN CALLRATE_MIN

t1=$(date +%s)
: > "$SCR/norm_jobs.tsv"
for i in "${!CHRS[@]}"; do
  printf '%s\t%s\n' "${CHRS[$i]}" "${VCFS[$i]}" >> "$SCR/norm_jobs.tsv"
done
xargs -P 10 -L 1 "$SCR/norm_chr.sh" < "$SCR/norm_jobs.tsv"
echo "step1_norm_s $(( $(date +%s) - t1 ))"

# Build exact non-overlapping 5 Mb chunks for chr1-10.
awk -v w="$CH" '$1~/^([1-9]|10)$/{for(s=1;s<=$2;s+=w){e=s+w-1; if(e>$2)e=$2; printf "%s\t%d\t%d\n",$1,s,e}}' "$REF.fai" > "$SCR/chunks.tsv"
N_CHUNKS=$(wc -l < "$SCR/chunks.tsv")
echo "chunks=$N_CHUNKS"

# 2. SnpEff 5.1 annotation on sites-only chunks from the canonical normalized BCF (`--regions-overlap 0`).
cat > "$SCR/snpeff_chunk.sh" <<'EOS'
#!/bin/bash
set -euo pipefail
c=$1; s=$2; e=$3
in_bcf="$SCR/norm/chr${c}.norm.bcf"
out_vcf="$SCR/ann_chunks/${c}_$(printf %09d "$s").vcf.gz"
bcftools view -G -r "${c}:${s}-${e}" --regions-overlap 0 -Ov "$in_bcf" \
  | snpEff -Xmx3g -XX:ParallelGCThreads=2 -XX:CICompilerCount=2 ann -c "$SE_DIR/snpEff.config" -noStats -nodownload Sbicolor_v5.1 - \
  | bcftools view -Oz -o "${out_vcf}.tmp"
mv "${out_vcf}.tmp" "$out_vcf"
EOS
chmod +x "$SCR/snpeff_chunk.sh"

t2=$(date +%s)
xargs -P "$NP_SNPEFF" -L 1 "$SCR/snpeff_chunk.sh" < "$SCR/chunks.tsv"
echo "step2_snpeff_s $(( $(date +%s) - t2 ))"

# Concatenate per-chromosome SnpEff VCFs and verify exact record count parity with canonical BCF.
for c in "${CHRS[@]}"; do
  awk -v c="$c" -v scr="$SCR" '$1==c{printf "%s/ann_chunks/%s_%09d.vcf.gz\n", scr, $1, $2}' "$SCR/chunks.tsv" > "$SCR/cat_${c}.txt"
  bcftools concat -n -f "$SCR/cat_${c}.txt" -o "$SE_OUT/chr${c}.ann.vcf.gz"
  bcftools index -f -t "$SE_OUT/chr${c}.ann.vcf.gz"
  n_bcf=$(bcftools index -n "$SCR/norm/chr${c}.norm.bcf")
  n_ann=$(bcftools index -n "$SE_OUT/chr${c}.ann.vcf.gz")
  echo "chr${c} norm_bcf=${n_bcf} ann_vcf=${n_ann}"
  if [ "$n_bcf" -ne "$n_ann" ]; then
    echo "ERROR: record count mismatch on chr${c}: norm_bcf=${n_bcf} vs ann_vcf=${n_ann}" >&2
    exit 1
  fi
done

# 3. Unified single-pass chunk extraction: hetsig + lofplat + lofset + varset in lockstep.
cat > "$SCR/extract_chunk.sh" <<'EOS'
#!/bin/bash
set -euo pipefail
c=$1; s=$2; e=$3
cdir="$SCR/ext_chunks/c${c}_$(printf %09d "$s")"
python3 "$HELPER" chunk \
  --norm-bcf "$SCR/norm/chr${c}.norm.bcf" \
  --ann-vcf "$SE_OUT/chr${c}.ann.vcf.gz" \
  --region "${c}:${s}-${e}" \
  --out-dir "$cdir" \
  --n-samples "$N_SAMPLES" \
  --m2-min "$M2_MIN" \
  --af-max "$AF_MAX" \
  --mac-min "$MAC_MIN" \
  --callrate-min "$CALLRATE_MIN"
EOS
chmod +x "$SCR/extract_chunk.sh"

t3=$(date +%s)
xargs -P "$NP" -L 1 "$SCR/extract_chunk.sh" < "$SCR/chunks.tsv"
echo "step3_extract_s $(( $(date +%s) - t3 ))"

# 4. Merge chunk outputs into final canonical directories.
t4=$(date +%s)
python3 "$HELPER" merge \
  --chunks-tsv "$SCR/chunks.tsv" \
  --chunk-root "$SCR/ext_chunks" \
  --samples "$SCR/samples.txt" \
  --out-root "$WORK"
echo "step4_merge_s $(( $(date +%s) - t4 ))"

# 5. Extract GT-only per-chromosome lofset VCFs directly from canonical normalized BCFs.
t5=$(date +%s)
cat > "$SCR/lofset_chr.sh" <<'EOS'
#!/bin/bash
set -euo pipefail
c=$1
idfile="$WORK/lofset_canonical/chr${c}_ids.txt"
out="$WORK/lofset_canonical/chr${c}.vcf.gz"
if [ -s "$idfile" ]; then
  n_ids=$(sort -u "$idfile" | wc -l)
  bcftools annotate -x INFO,^FORMAT/GT --set-id '%CHROM:%POS:%REF:%ALT' "$SCR/norm/chr${c}.norm.bcf" -Ou \
    | bcftools view -i "ID=@${idfile}" -Oz -o "${out}.tmp"
  mv "${out}.tmp" "$out"
  bcftools index -f -t "$out"
  n_rec=$(bcftools index -n "$out")
  echo "lofset_chr${c} records=${n_rec} expected_ids=${n_ids}"
  if [ "$n_rec" -ne "$n_ids" ]; then
    echo "ERROR: lofset chr${c} record count (${n_rec}) != unique IDs (${n_ids})" >&2
    exit 1
  fi
else
  rm -f "$out" "${out}.tbi" "${out}.csi"
  echo "lofset_chr${c} records=0"
fi
EOS
chmod +x "$SCR/lofset_chr.sh"
export WORK
printf '%s\n' "${CHRS[@]}" | xargs -P 10 -L 1 "$SCR/lofset_chr.sh"
echo "step5_lofset_vcf_s $(( $(date +%s) - t5 ))"

echo "=== CANONICAL VARSET QC SUMMARY ==="
cat "$WORK/varset_canonical/qc_summary.json"
echo "total_elapsed_s $(( $(date +%s) - t_start ))"
