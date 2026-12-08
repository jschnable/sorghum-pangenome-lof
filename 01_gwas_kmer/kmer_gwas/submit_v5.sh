#!/bin/bash
# v5 (2026-11-16): NE2025 L*a*b* k-mer GWAS rerun on the v2.4 phenotypes. Copy of v4_patch/scripts/run_seed_color_v4.sh
# restricted to the three NE2025 traits and without the marker GEMMA step (marker GWAS is now local PANICLE).
# Run on the HCC login node from v5_patch/kmer_lab25/scripts; it only submits jobs.
set -euo pipefail
S="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
P5="${SORGHUM_HPC_DIR:?Set SORGHUM_HPC_DIR (see config.env.example)}/v5_patch/kmer_lab25"
TRAITS_FILE="${1:-${P5}/scripts/traits_lab25_v5.txt}"
mkdir -p "${P5}/logs"
k=$(sbatch --parsable --array=1-3 --output="${P5}/logs/kgwas_v5_%A_%a.out" --error="${P5}/logs/kgwas_v5_%A_%a.err" "$S/kgwas_v5.sh" "$TRAITS_FILE")
maps=""
i=0
while read -r t; do
  [[ -n "$t" ]] || continue
  i=$((i+1))
  j=$(sbatch --parsable --job-name="$t" --output="${P5}/logs/map_kmers_%x.%j.out" --error="${P5}/logs/map_kmers_%x.%j.err" --dependency="afterok:${k}_${i}" "$S/map_kmers_v5.sh" "$t")
  maps="${maps}:${j}"
done < "$TRAITS_FILE"
g=$(sbatch --parsable --job-name=graph_only_v5 --partition=schnablelab,batch --cpus-per-task=2 --mem=120G --time=6:00:00 \
    --output="${P5}/logs/graph_only_v5_%j.out" --error="${P5}/logs/graph_only_v5_%j.err" --dependency="afterok:$k" \
    --wrap "python3 \"$S/graph_only_trait_v5.py\"")
echo "kGWAS $k  maps${maps}  graph-only $g" | tee -a "${P5}/jobs.txt"
