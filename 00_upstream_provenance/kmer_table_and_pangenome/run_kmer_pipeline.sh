#!/bin/bash
#SBATCH --partition=schnablelab,batch,guest
#SBATCH --nodes=1
#SBATCH --cpus-per-task=32
#SBATCH --time=8:00:00
#SBATCH --mem=100G
#SBATCH --output=logs/kmer_%x.%j.out
#SBATCH --error=logs/kmer_%x.%j.err

# Portable HPC environment defaults (override via config.env or environment)
: "${SORGHUM_HPC_ROOT:=data/hpc}"
: "${SORGHUM_HPC_DIR:=${SORGHUM_HPC_ROOT}/WaqarKmerGWAS}"
: "${SORGHUM_PANGENOME_DIR:=${SORGHUM_HPC_ROOT}/SorghumPanGenome}"
: "${SORGHUM_RNASEQ_QC_DIR:=${SORGHUM_HPC_ROOT}/Sorghum_RNAseq_QC}"
: "${SORGHUM_VCF_FILTER_DIR:=${SORGHUM_HPC_ROOT}/sorghum_vcf_filter}"
: "${SORGHUM_ULTIMA_DIR:=${SORGHUM_HPC_ROOT}/sorghum_ultima}"
: "${SORGHUM_EXPRESSION_DIR:=${SORGHUM_HPC_ROOT}/gene_expression}"
: "${SORGHUM_ARCHIVE_ROOT:=${SORGHUM_HPC_ROOT}/archive}"
: "${SORGHUM_COLLAB_HPC_ROOT:=${SORGHUM_HPC_ROOT}}"
: "${SORGHUM_KGWAS_DIR:=${SORGHUM_COLLAB_HPC_ROOT}/kgwas_sorghum_merged}"
: "${SORGHUM_KMER_COUNT_DIR:=${SORGHUM_COLLAB_HPC_ROOT}/kmer_counting_2026_reseq}"
: "${SORGHUM_CONDA_ENV:=${SORGHUM_COLLAB_HPC_ROOT}/shared_kgwas_conda}"
: "${SORGHUM_SNP_CALLING_DIR:=${SORGHUM_COLLAB_HPC_ROOT}/Sorghum_SNP_calling}"
: "${SORGHUM_KGWAS_PAPER_DIR:=${SORGHUM_COLLAB_HPC_ROOT}/sorghum_kgwas_paper}"
: "${SORGHUM_JOINTCALL_DIR:=${SORGHUM_HPC_ROOT}/jointcall}"
: "${CONDA_ROOT:=/opt/conda}"
: "${SORGHUM_DATA_DIR:=data}"
: "${SORGHUM_COMMON_DATA_DIR:=${SORGHUM_DATA_DIR}/Common_Data}"
: "${SORGHUM_KMERQC_DIR:=${SORGHUM_HPC_ROOT}/kmerqc}"

#
# K-mer GWAS Pangenome Mapping Pipeline for Sorghum
#
# Maps 31-bp k-mers from GEMMA association output to the sorghum pangenome
# graph (108 assemblies) and BTx623 reference, identifies pangenome-rescued
# k-mers, and reports peaks of significant association.
#
# Usage:
#   sbatch --job-name=<NAME> run_kmer_pipeline.sh <DATASET_NAME> <ASSOC_FILE> [P_THRESHOLD]
#
# Arguments:
#   DATASET_NAME  Short label (used in output filenames, e.g. "anthracnose_aug13")
#   ASSOC_FILE    Path to gzipped GEMMA association file (must have rs and p_lrt columns)
#   P_THRESHOLD   (optional) Significance threshold, default 1e-8
#
# Output: kmer_results_<DATASET_NAME>/ in current working directory
#
# Requirements:
#   - cactus-env conda environment (vg 1.70.0)
#   - bowtie/2.5 module
#   - Python 3.9+ with matplotlib

set -euo pipefail

DATASET="${1:?Usage: $0 DATASET_NAME ASSOC_FILE [P_THRESHOLD]}"
ASSOC_FILE="${2:?Usage: $0 DATASET_NAME ASSOC_FILE [P_THRESHOLD]}"
P_THRESHOLD="${3:-1e-8}"

# --- Configuration ---
PANGENOME_DIR="${SORGHUM_ARCHIVE_ROOT}/reference_genomes/sorghum_pangenome_108"
NCPU="${SLURM_CPUS_PER_TASK:-32}"
MIN_MAPQ=30
MERGE_DIST=1000000

# --- Resolve paths ---
ASSOC="$(realpath "${ASSOC_FILE}")"
LAUNCH_DIR="$(pwd)"
OUTDIR="${LAUNCH_DIR}/kmer_results_${DATASET}"

mkdir -p "${OUTDIR}" logs

echo "=================================================================="
echo "  K-mer Pangenome Pipeline: ${DATASET}"
echo "=================================================================="
echo "Association file: ${ASSOC}"
echo "Output directory: ${OUTDIR}"
echo "Significance threshold: ${P_THRESHOLD}"
echo "SLURM Job ID: ${SLURM_JOB_ID:-local}"
echo "Start: $(date)"
echo ""

# --- Verify pangenome files ---
GBZ="${PANGENOME_DIR}/sorghum_pangenome.d2.gbz"
DIST="${PANGENOME_DIR}/sorghum_pangenome.d2.dist"
K15_MIN="${PANGENOME_DIR}/sorghum_pangenome.k15.min"
K15_ZIP="${PANGENOME_DIR}/sorghum_pangenome.k15.zip"
REF_FA="${PANGENOME_DIR}/btx623_v5.fa"

for f in "${GBZ}" "${DIST}" "${K15_MIN}" "${K15_ZIP}" "${REF_FA}" "${ASSOC}"; do
    [[ -f "${f}" ]] || { echo "ERROR: missing ${f}" >&2; exit 1; }
done

# --- Setup scratch ---
SCRATCH="/scratch/${SLURM_JOB_ID:-$$}_kmer_${DATASET}"
mkdir -p "${SCRATCH}"
export TMPDIR="${SCRATCH}"
cleanup() {
    echo "Cleaning up scratch: ${SCRATCH}"
    rm -rf "${SCRATCH}" || true
}
trap cleanup EXIT

# --- Load software ---
source ~/miniconda3/etc/profile.d/conda.sh
conda activate cactus-env || { echo "ERROR: could not activate cactus-env" >&2; exit 1; }
module load bowtie/2.5

# =====================================================================
# STEP 1: Extract k-mers to FASTA
# =====================================================================
echo "=== Step 1: Extracting k-mers ==="
KMERS_FA="${OUTDIR}/kmers.fa"

python3 - "${ASSOC}" "${KMERS_FA}" <<'PYEOF'
import gzip, sys

assoc_path = sys.argv[1]
fa_path = sys.argv[2]

n = 0
with gzip.open(assoc_path, "rt") as fh, open(fa_path, "w") as out:
    header = fh.readline().strip().split("\t")
    rs_i = header.index("rs")
    for line in fh:
        kmer_id = line.strip().split("\t")[rs_i]
        seq = kmer_id.rsplit("_", 1)[0]
        out.write(f">{kmer_id}\n{seq}\n")
        n += 1

print(f"Extracted {n:,} k-mers to {fa_path}")
PYEOF
echo ""

# =====================================================================
# STEP 2: Bowtie2 alignment to BTx623 reference
# =====================================================================
echo "=== Step 2: Bowtie2 alignment ==="
echo "Params: --very-sensitive --end-to-end --no-unal -k 10"
echo "Filter: NM:i:0, unique hit only"
echo "Start: $(date)"

# Build bowtie2 index if not cached in output dir
BT2_IDX="${OUTDIR}/btx623_bt2/btx623"
if [[ ! -f "${BT2_IDX}.1.bt2" ]]; then
    mkdir -p "${OUTDIR}/btx623_bt2"
    bowtie2-build --threads "${NCPU}" "${REF_FA}" "${BT2_IDX}"
fi

# Copy index and kmers to scratch
cp "${OUTDIR}/btx623_bt2"/btx623.*.bt2 "${SCRATCH}/"
cp "${KMERS_FA}" "${SCRATCH}/"

bowtie2 --very-sensitive --end-to-end --no-unal \
    -k 10 \
    -f \
    --threads "${NCPU}" \
    -x "${SCRATCH}/btx623" \
    -U "${SCRATCH}/kmers.fa" \
    -S "${SCRATCH}/kmers_vs_ref.sam"

echo "Bowtie2 done: $(date)"

# Parse SAM: keep only perfect (NM:i:0) unique (exactly 1 alignment) k-mers
python3 - "${SCRATCH}" <<'PYEOF'
import os, sys
from collections import defaultdict

SCRATCH = sys.argv[1]
sam_path = os.path.join(SCRATCH, "kmers_vs_ref.sam")
out_path = os.path.join(SCRATCH, "kmer_bt2_positions.tsv")

kmer_hits = defaultdict(list)
n_total = 0
n_perfect = 0

with open(sam_path) as fh:
    for line in fh:
        if line.startswith("@"):
            continue
        fields = line.split("\t")
        qname = fields[0]
        flag = int(fields[1])
        if flag & 4:
            continue
        rname = fields[2]
        pos = int(fields[3])
        mapq = int(fields[4])
        n_total += 1

        nm = None
        for f in fields[11:]:
            f = f.strip()
            if f.startswith("NM:i:"):
                nm = int(f.split(":")[2])
                break

        if nm == 0:
            n_perfect += 1
            kmer_hits[qname].append((rname, pos, mapq))

n_unique = 0
n_multi = 0
with open(out_path, "w") as out:
    out.write("kmer_id\tref_chr\tref_pos\tmapq\n")
    for kmer_id, hits in kmer_hits.items():
        if len(hits) == 1:
            chrom, pos, mapq = hits[0]
            out.write(f"{kmer_id}\t{chrom}\t{pos}\t{mapq}\n")
            n_unique += 1
        else:
            n_multi += 1

print(f"Total alignments: {n_total:,}")
print(f"Perfect (NM=0): {n_perfect:,}")
print(f"Unique perfect: {n_unique:,}")
print(f"Multi-mapped (excluded): {n_multi:,}")
PYEOF
echo ""

# =====================================================================
# STEP 3: Giraffe alignment to pangenome
# =====================================================================
echo "=== Step 3: Giraffe alignment ==="
echo "Start: $(date)"

echo "Copying pangenome indexes to scratch..."
cp "${GBZ}" "${SCRATCH}/"
cp "${DIST}" "${SCRATCH}/"
cp "${K15_MIN}" "${SCRATCH}/"
cp "${K15_ZIP}" "${SCRATCH}/"
echo "Copy done: $(date)"

echo "Running vg giraffe..."
vg giraffe \
    -Z "${SCRATCH}/sorghum_pangenome.d2.gbz" \
    -d "${SCRATCH}/sorghum_pangenome.d2.dist" \
    -m "${SCRATCH}/sorghum_pangenome.k15.min" \
    -z "${SCRATCH}/sorghum_pangenome.k15.zip" \
    -f "${SCRATCH}/kmers.fa" \
    -o gam \
    -t "${NCPU}" \
    -p \
    > "${SCRATCH}/kmers.gam"
echo "Giraffe done: $(date)"

# Count GAM alignments
N_GAM_ALIGNED=$(vg stats -a "${SCRATCH}/kmers.gam" 2>&1 | grep "Total aligned" | awk '{print $3}')
echo "GAM aligned: ${N_GAM_ALIGNED}"

echo "Running vg surject..."
vg surject \
    -x "${SCRATCH}/sorghum_pangenome.d2.gbz" \
    -t "${NCPU}" \
    -s \
    "${SCRATCH}/kmers.gam" \
    > "${SCRATCH}/kmers_surjected.sam"
echo "Surject done: $(date)"

# Parse surjected SAM with MAPQ filter
python3 - "${SCRATCH}" "${MIN_MAPQ}" <<'PYEOF'
import os, sys

SCRATCH = sys.argv[1]
MIN_MAPQ = int(sys.argv[2])
sam_path = os.path.join(SCRATCH, "kmers_surjected.sam")
out_path = os.path.join(SCRATCH, "kmer_giraffe_positions.tsv")

n = 0
n_mapped = 0
n_pass = 0

with open(sam_path) as fh, open(out_path, "w") as out:
    out.write("kmer_id\tref_chr\tref_pos\tmapq\n")
    for line in fh:
        if line.startswith("@"):
            continue
        fields = line.split("\t")
        qname = fields[0]
        flag = int(fields[1])
        rname = fields[2]
        pos = int(fields[3])
        mapq = int(fields[4])
        n += 1
        if flag & 4:
            continue
        n_mapped += 1
        if mapq < MIN_MAPQ:
            continue
        n_pass += 1
        chrom = rname.split("#")[-1] if "#" in rname else rname
        out.write(f"{qname}\t{chrom}\t{pos}\t{mapq}\n")

n_not_surjected = n - n_mapped
n_low_mapq = n_mapped - n_pass
print(f"Total in SAM: {n:,}")
print(f"Not surjected (no ref anchor): {n_not_surjected:,}")
print(f"Surjected, MAPQ < {MIN_MAPQ}: {n_low_mapq:,}")
print(f"Surjected, MAPQ >= {MIN_MAPQ}: {n_pass:,}")
PYEOF
echo ""

# Save GAM for downstream analysis (e.g., tracing graph paths)
cp "${SCRATCH}/kmers.gam" "${OUTDIR}/${DATASET}_kmers.gam"

# =====================================================================
# STEP 4: Merge, classify, and generate all outputs
# =====================================================================
echo "=== Step 4: Classification, peaks, and plots ==="

python3 - "${SCRATCH}" "${ASSOC}" "${OUTDIR}" "${DATASET}" "${P_THRESHOLD}" "${MERGE_DIST}" "${N_GAM_ALIGNED}" <<'PYEOF'
import gzip, math, os, sys, csv

SCRATCH = sys.argv[1]
ASSOC = sys.argv[2]
OUTDIR = sys.argv[3]
DATASET = sys.argv[4]
P_THRESHOLD = float(sys.argv[5])
MERGE_DIST = int(sys.argv[6])
N_GAM_ALIGNED = int(sys.argv[7])

CHROMS = [str(c) for c in range(1, 11)]
CHROM_SET = set(CHROMS)
CHROM_SIZES = {
    "1": 85112863, "2": 79114963, "3": 80873341, "4": 71215609,
    "5": 77058072, "6": 62713908, "7": 68911884, "8": 65779274,
    "9": 63277606, "10": 62870657,
}

# ------------------------------------------------------------------
# Load p-values
# ------------------------------------------------------------------
pvals = {}
with gzip.open(ASSOC, "rt") as fh:
    header = fh.readline().strip().split("\t")
    rs_i = header.index("rs")
    p_i = header.index("p_lrt")
    for line in fh:
        fields = line.strip().split("\t")
        pvals[fields[rs_i]] = float(fields[p_i])

total_kmers = len(pvals)

# ------------------------------------------------------------------
# Load Bowtie2 positions
# ------------------------------------------------------------------
bt2 = {}
with open(os.path.join(SCRATCH, "kmer_bt2_positions.tsv")) as fh:
    fh.readline()
    for line in fh:
        f = line.strip().split("\t")
        bt2[f[0]] = (f[1], int(f[2]), int(f[3]))

# ------------------------------------------------------------------
# Load Giraffe positions (MAPQ >= 30 only)
# ------------------------------------------------------------------
gir = {}
with open(os.path.join(SCRATCH, "kmer_giraffe_positions.tsv")) as fh:
    fh.readline()
    for line in fh:
        f = line.strip().split("\t")
        gir[f[0]] = (f[1], int(f[2]), int(f[3]))

# ------------------------------------------------------------------
# Classify k-mers
# ------------------------------------------------------------------
bt2_chrom = {k: v for k, v in bt2.items() if v[0] in CHROM_SET}
gir_chrom = {k: v for k, v in gir.items() if v[0] in CHROM_SET}
rescued = set(gir_chrom.keys()) - set(bt2_chrom.keys())

# ------------------------------------------------------------------
# OUTPUT 1: All mapped k-mers
# ------------------------------------------------------------------
all_mapped_path = os.path.join(OUTDIR, f"{DATASET}_all_mapped_kmers.tsv")
with open(all_mapped_path, "w") as out:
    out.write("kmer_id\tp_value\tref_chr\tref_pos\tmapq\tmethod\n")
    # Bowtie2 hits
    for kid, (chrom, pos, mapq) in bt2_chrom.items():
        p = pvals.get(kid, 1.0)
        out.write(f"{kid}\t{p:.6e}\t{chrom}\t{pos}\t{mapq}\tbowtie2\n")
    # Rescued (giraffe-only, MAPQ >= 30)
    for kid in rescued:
        chrom, pos, mapq = gir_chrom[kid]
        p = pvals.get(kid, 1.0)
        out.write(f"{kid}\t{p:.6e}\t{chrom}\t{pos}\t{mapq}\trescued\n")
print(f"Saved: {all_mapped_path}")

# ------------------------------------------------------------------
# OUTPUT 2: Significant k-mers only
# ------------------------------------------------------------------
sig_path = os.path.join(OUTDIR, f"{DATASET}_significant_kmers.tsv")
n_sig_total = sum(1 for p in pvals.values() if p < P_THRESHOLD)
n_sig_bt2 = 0
n_sig_rescued = 0
n_sig_unmapped = 0

with open(sig_path, "w") as out:
    out.write("kmer_id\tp_value\tref_chr\tref_pos\tmapq\tmethod\tkmer_sequence\n")
    for kid, p in pvals.items():
        if p >= P_THRESHOLD:
            continue
        seq = kid.rsplit("_", 1)[0]
        if kid in bt2_chrom:
            chrom, pos, mapq = bt2_chrom[kid]
            out.write(f"{kid}\t{p:.6e}\t{chrom}\t{pos}\t{mapq}\tbowtie2\t{seq}\n")
            n_sig_bt2 += 1
        elif kid in gir_chrom:
            chrom, pos, mapq = gir_chrom[kid]
            out.write(f"{kid}\t{p:.6e}\t{chrom}\t{pos}\t{mapq}\trescued\t{seq}\n")
            n_sig_rescued += 1
        else:
            n_sig_unmapped += 1
print(f"Saved: {sig_path}")

# ------------------------------------------------------------------
# OUTPUT 4: Peaks
# ------------------------------------------------------------------
# Collect all significant mapped k-mers with positions
sig_hits = []
for kid, p in pvals.items():
    if p >= P_THRESHOLD:
        continue
    if kid in bt2_chrom:
        chrom, pos, _ = bt2_chrom[kid]
        sig_hits.append((chrom, pos, p, "bowtie2", kid))
    elif kid in gir_chrom:
        chrom, pos, _ = gir_chrom[kid]
        sig_hits.append((chrom, pos, p, "rescued", kid))

sig_hits.sort(key=lambda x: (int(x[0]), x[1]))

# Merge into peaks
peaks = []
current = None
for chrom, pos, p, method, kid in sig_hits:
    if current is None or chrom != current["chr"] or pos - current["end"] > MERGE_DIST:
        if current:
            peaks.append(current)
        current = {
            "chr": chrom, "start": pos, "end": pos,
            "hits": [(pos, p, method, kid)],
            "min_p": p, "best_pos": pos, "best_kid": kid, "best_method": method,
        }
    else:
        current["end"] = pos
        current["hits"].append((pos, p, method, kid))
        if p < current["min_p"]:
            current["min_p"] = p
            current["best_pos"] = pos
            current["best_kid"] = kid
            current["best_method"] = method
if current:
    peaks.append(current)

# Sort peaks by significance
peaks.sort(key=lambda pk: pk["min_p"])

peaks_path = os.path.join(OUTDIR, f"{DATASET}_peaks.csv")
with open(peaks_path, "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow([
        "peak_id", "chromosome", "start", "end",
        "most_significant_p", "most_significant_pos", "most_significant_kmer_sequence",
        "most_significant_is_rescued",
        "total_kmers_in_peak", "rescued_kmers_in_peak",
    ])
    for i, pk in enumerate(peaks):
        n_total = len(pk["hits"])
        n_rescued = sum(1 for _, _, m, _ in pk["hits"] if m == "rescued")
        best_seq = pk["best_kid"].rsplit("_", 1)[0]
        is_rescued = pk["best_method"] == "rescued"
        writer.writerow([
            i + 1, pk["chr"], pk["start"], pk["end"],
            f"{pk['min_p']:.6e}", pk["best_pos"], best_seq,
            is_rescued,
            n_total, n_rescued,
        ])
print(f"Saved: {peaks_path} ({len(peaks)} peaks)")

# ------------------------------------------------------------------
# OUTPUT 3: Manhattan plot
# ------------------------------------------------------------------
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COLORS_CHR = ["#4878CF", "#B0C4DE"]
RED = "#D62728"
THRESHOLD_LINE = -math.log10(P_THRESHOLD)

offsets = {}
cumulative = 0
for c in CHROMS:
    offsets[c] = cumulative
    cumulative += CHROM_SIZES[c]
centers = {c: offsets[c] + CHROM_SIZES[c] / 2 for c in CHROMS}

# All mapped k-mers (bt2 + giraffe)
all_x, all_y, all_c = [], [], []
for kid, (chrom, pos, _) in bt2_chrom.items():
    p = pvals.get(kid)
    if p is None or p <= 0:
        continue
    all_x.append(pos + offsets[chrom])
    all_y.append(-math.log10(p))
    all_c.append(COLORS_CHR[CHROMS.index(chrom) % 2])

for kid in rescued:
    chrom, pos, _ = gir_chrom[kid]
    p = pvals.get(kid)
    if p is None or p <= 0:
        continue
    all_x.append(pos + offsets[chrom])
    all_y.append(-math.log10(p))
    all_c.append(COLORS_CHR[CHROMS.index(chrom) % 2])

# Rescued significant only
resc_x, resc_y = [], []
for kid in rescued:
    p = pvals.get(kid, 1.0)
    if p >= P_THRESHOLD:
        continue
    chrom, pos, _ = gir_chrom[kid]
    resc_x.append(pos + offsets[chrom])
    resc_y.append(-math.log10(p))

ymax = max(all_y + resc_y) * 1.08 if (all_y or resc_y) else 15

fig, ax = plt.subplots(figsize=(16, 5))
ax.scatter(all_x, all_y, c=all_c, s=2, alpha=0.4,
           edgecolors="none", rasterized=True, zorder=1)
ax.scatter(resc_x, resc_y, c=RED, s=6, alpha=0.8,
           edgecolors="none", rasterized=True, zorder=2,
           label=f"Pangenome-rescued, significant ({len(resc_x):,})")
ax.axhline(y=THRESHOLD_LINE, color="grey", linestyle="--", linewidth=0.8,
           label=f"p = {P_THRESHOLD:.0e}", zorder=0)
ax.set_ylabel(r"$-\log_{10}(p)$", fontsize=12)
ax.set_title(f"K-mer GWAS: {DATASET} — Bowtie2+Giraffe (blue) + Rescued significant (red)",
             fontsize=13, fontweight="bold")
ax.set_ylim(0, ymax)
ax.set_xlim(0, cumulative)
ax.set_xticks([centers[c] for c in CHROMS])
ax.set_xticklabels(CHROMS)
ax.set_xlabel("Chromosome", fontsize=11)
ax.legend(loc="upper right", fontsize=9, framealpha=0.9)
plt.tight_layout()

png_path = os.path.join(OUTDIR, f"{DATASET}_manhattan.png")
pdf_path = os.path.join(OUTDIR, f"{DATASET}_manhattan.pdf")
fig.savefig(png_path, dpi=300)
fig.savefig(pdf_path)
plt.close()
print(f"Saved: {png_path}")
print(f"Saved: {pdf_path}")

# ------------------------------------------------------------------
# OUTPUT 5: Summary
# ------------------------------------------------------------------
n_bt2_total = len(bt2_chrom)
n_gir_total = len(gir_chrom)
n_rescued_total = len(rescued)
n_gir_not_surjected = N_GAM_ALIGNED - len(gir)  # aligned in graph but not surjected

summary_path = os.path.join(OUTDIR, f"{DATASET}_summary.txt")
with open(summary_path, "w") as f:
    f.write(f"K-mer Pangenome Mapping Summary: {DATASET}\n")
    f.write("=" * 60 + "\n\n")
    f.write(f"Association file: {ASSOC}\n")
    f.write(f"Significance threshold: {P_THRESHOLD:.2e}\n")
    f.write(f"Bowtie2 params: --very-sensitive --end-to-end --no-unal -k 10\n")
    f.write(f"Bowtie2 filter: NM:i:0 (perfect match), unique location only\n")
    f.write(f"Giraffe filter: MAPQ >= 30\n")
    f.write(f"Peak merge distance: {MERGE_DIST:,} bp\n\n")

    f.write(f"OVERALL MAPPING\n")
    f.write(f"-" * 40 + "\n")
    f.write(f"Total k-mers: {total_kmers:,}\n")
    f.write(f"Bowtie2 (perfect unique, chr 1-10): {n_bt2_total:,} ({100*n_bt2_total/total_kmers:.1f}%)\n")
    f.write(f"Giraffe additional (rescued, chr 1-10): {n_rescued_total:,} ({100*n_rescued_total/total_kmers:.1f}%)\n")
    f.write(f"Total mapped (either method): {n_bt2_total + n_rescued_total:,} ({100*(n_bt2_total + n_rescued_total)/total_kmers:.1f}%)\n")
    f.write(f"Aligned in graph but not surjected: {n_gir_not_surjected:,}\n")
    f.write(f"  (These k-mers aligned confidently to non-reference paths in the\n")
    f.write(f"   pangenome graph but could not be projected onto BTx623 coordinates.\n")
    f.write(f"   They are in sequence with no reference equivalent. The saved GAM\n")
    f.write(f"   file can be used to trace which graph paths they align to.)\n\n")

    f.write(f"SIGNIFICANT K-MERS (p < {P_THRESHOLD:.2e})\n")
    f.write(f"-" * 40 + "\n")
    f.write(f"Total significant: {n_sig_total:,} ({100*n_sig_total/total_kmers:.2f}%)\n")
    f.write(f"  Mapped by Bowtie2: {n_sig_bt2:,} ({100*n_sig_bt2/n_sig_total:.1f}%)\n" if n_sig_total > 0 else "")
    f.write(f"  Pangenome-rescued: {n_sig_rescued:,} ({100*n_sig_rescued/n_sig_total:.1f}%)\n" if n_sig_total > 0 else "")
    f.write(f"  Unmapped by either: {n_sig_unmapped:,} ({100*n_sig_unmapped/n_sig_total:.1f}%)\n" if n_sig_total > 0 else "")
    f.write(f"\n")

    f.write(f"PEAKS (merge distance: {MERGE_DIST/1e6:.0f} Mb)\n")
    f.write(f"-" * 40 + "\n")
    f.write(f"Number of peaks: {len(peaks)}\n")

print(f"Saved: {summary_path}")

# Print summary to stdout as well
with open(summary_path) as f:
    print(f.read())

PYEOF

echo ""
echo "=== Pipeline complete: ${DATASET} ==="
echo "Output directory: ${OUTDIR}"
echo "End: $(date)"
