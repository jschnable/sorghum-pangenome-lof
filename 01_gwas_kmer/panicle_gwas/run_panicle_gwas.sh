#!/usr/bin/env bash
# Run PANICLE 0.6.0 LOCO MLM GWAS for either the 6 CIELAB seed-color traits or the 37 SKAT-O traits.
# Usage: bash run_panicle_gwas.sh [lab6|traits37]
set -uo pipefail

MODE="${1:-lab6}"
DATA_DIR="${SORGHUM_DATA_DIR:-$(pwd)/data}"
COMMON_DIR="${SORGHUM_COMMON_DATA_DIR:-${DATA_DIR}/Common_Data}"
VCF="${SORGHUM_VCF:-${COMMON_DIR}/Markers/Sorghum/sorghum_916genotypes_filtered_v4.vcf.gz}"
NCPUS="${SORGHUM_NCPUS:-8}"

case "$MODE" in
  lab6)
    G="${DATA_DIR}/gwas_panicle_lab_v24_20261114"
    PHENO="pheno_lab6_v24.tsv"
    ;;
  traits37)
    G="${DATA_DIR}/gwas_panicle_v24_20261114"
    PHENO="pheno_37traits_v24.tsv"
    ;;
  *)
    echo "Usage: $0 [lab6|traits37]" >&2
    exit 1
    ;;
esac

mkdir -p "$G/logs" "$G/results"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
stamp() { echo "$(date '+%F %T') $*" >> "$G/logs/progress.txt"; }

cd "$G" || exit 1
stamp "start panicle ($MODE) $(python3 -c 'import panicle; print(panicle.__version__)')"
panicle-gwas -p "$PHENO" --phenotype-id-column genotype -g "$VCF" --format vcf \
  --methods MLM --mlm-mode loco --n-pcs 5 --ncpus "$NCPUS" --alpha 0.05 \
  --outputs all_marker_pvalues significant_marker_pvalues manhattan qq -o results > logs/gwas.log 2>&1
stamp "gwas exit $?"
stamp DONE
