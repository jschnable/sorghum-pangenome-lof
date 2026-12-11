#!/usr/bin/env bash
# Copy milestone vector PDFs from figures/rendered/ into the sibling Overleaf manuscript repo.
#
# Usage:
#   ./figures/sync_to_overleaf.sh [/path/to/overleaf_draft]
#
# Default Overleaf path: $OVERLEAF_DIR or ../overleaf_draft (relative to this repo root).
# Does NOT auto-commit or push Overleaf; inspect `git status` and commit manually.
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/.." && pwd)"
OVERLEAF="${1:-${OVERLEAF_DIR:-$REPO/../overleaf_draft}}"

if [ ! -d "$OVERLEAF/.git" ]; then
  echo "ERROR: Overleaf checkout not found at: $OVERLEAF" >&2
  echo "Clone it as a sibling folder first:" >&2
  echo "  git clone https://git@git.overleaf.com/697cf82137b99ad96be5ab76 \"$OVERLEAF\"" >&2
  exit 1
fi

echo "Pulling latest Overleaf changes in $OVERLEAF..."
git -C "$OVERLEAF" pull --rebase

mkdir -p "$OVERLEAF/figures/v5"
copied=0
for pdf in \
  "$HERE"/rendered/fig1_manhattan_marker.pdf \
  "$HERE"/rendered/fig_allelic_series.pdf \
  "$HERE"/rendered/fig_allele_origins.pdf \
  "$HERE"/rendered/fig_pooled_vs_snp.pdf \
  "$HERE"/rendered/fig_lof_validation.pdf \
  "$HERE"/rendered/fig_census_gwas.pdf \
  "$HERE"/rendered/supp_manhattan_marker_remaining.pdf \
  "$HERE"/rendered/supp_manhattan_kmer_all.pdf \
  "$HERE"/rendered/fig_C3_Y1xLAC14.pdf \
  "$HERE"/rendered/fig_W1_decomposition.pdf; do
  [ -e "$pdf" ] || continue
  sz=$(stat -c%s "$pdf" 2>/dev/null || stat -f%z "$pdf")
  if [ "$sz" -gt 1048576 ]; then
    echo "WARNING: $(basename "$pdf") is $((sz / 1024)) KB (> 1 MB) — check rasterized=True on dense scatters" >&2
  fi
  cp "$pdf" "$OVERLEAF/figures/v5/"
  copied=$((copied + 1))
done

echo "Copied $copied vector PDFs -> $OVERLEAF/figures/v5/"
git -C "$OVERLEAF" status --short
echo "Review changes, then commit & push from $OVERLEAF when ready."
