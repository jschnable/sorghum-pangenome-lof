#!/usr/bin/env bash
# Regenerate all 5 Main Figures + key Supplementary Figures completely offline
# using the lightweight canonical tables tracked in data/.
#
# Usage:
#   ./figures/make_main_figures.sh                 # writes to figures/scratch/ (gitignored)
#   ./figures/make_main_figures.sh --rendered      # overwrites milestone figures/rendered/
#
# To also regenerate Supp Fig S17 (supp_manhattan_kmer_all.pdf, requires the 58 MB
# kmer_seed_*.tsv.gz dumps on HCC), point SORGHUM_DATA_DIR at the full workspace.
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/.." && pwd)"
SCRIPTS="$REPO/04_downstream_and_figures/manuscript_figures_tables"

if [ "${1:-}" = "--rendered" ]; then
  OUT_DIR="$HERE/rendered"
else
  OUT_DIR="$HERE/scratch"
fi
mkdir -p "$OUT_DIR"

export SORGHUM_FIGURES_DIR="$OUT_DIR"
# Default to repo's self-contained data/ unless caller set SORGHUM_DATA_DIR
export SORGHUM_DATA_DIR="${SORGHUM_DATA_DIR:-$REPO/data}"

echo "SORGHUM_DATA_DIR    = $SORGHUM_DATA_DIR"
echo "SORGHUM_FIGURES_DIR = $SORGHUM_FIGURES_DIR"

python3 "$SCRIPTS/plot_gwas_and_structure.py" manhattan
python3 "$SCRIPTS/plot_allelic_series.py" fig2 fig3
python3 "$SCRIPTS/plot_allele_origins.py"
python3 "$SCRIPTS/plot_multilocus_epistasis.py" C3 W1
python3 "$SCRIPTS/build_fig7_expr_and_skato.py"
python3 "$SCRIPTS/build_fig6_census_overview.py"

echo ""
echo "Done. Generated files in $OUT_DIR:"
ls -lh "$OUT_DIR"/*.pdf "$OUT_DIR"/*.png 2>/dev/null || true
