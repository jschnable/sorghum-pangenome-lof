#!/usr/bin/env python3
"""Relative allele age from the length of the carrier-consensus haplotype around each lesion
(results/carrier_haplotype_extent.tsv, main core cluster only).
Gamma-method logic (Gandolfo et al. 2014, star genealogy, independent sides): each side's extent ~ Exp(t * r_eff),
so t_hat = (2n - 2) / (r_eff * sum_i (l_i + r_i))  [the (2n-2) instead of 2n is their bias correction].
r_eff = r * (1 - F): effective recombination in a mostly selfing species. Absolute generations need a local cM/Mb and
an outcrossing rate, neither measured here; we report t_hat for r = 1.5 cM/Mb (rough sorghum genome-wide average)
and F = 0.9 (about 5% outcrossing), and a range for r 0.5-3 cM/Mb and F 0.8-0.97. Treat absolute numbers as
order-of-magnitude only; the ranking between alleles at the same locus is the robust output. Extents are truncated at
the +-2 Mb VCF window edges (makes old alleles look younger only for very long haplotypes)."""
import sys
from pathlib import Path
_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path  # noqa: E402
_ORIG_DIR = str(data_path("v4_downstream", "paper_figures", "section3", "origins"))
_S3_DIR = str(data_path("v4_downstream", "paper_figures", "section3"))
import os, numpy as np, pandas as pd
O = _ORIG_DIR
e = pd.read_csv(O + '/results/carrier_haplotype_extent.tsv', sep='\t')
e = e[e.in_main_cluster]
rows = []
for (g, a), d in e.groupby(['gene', 'allele'], sort=False):
    n = len(d); S = (d.left_Mb + d.right_Mb).sum()
    def t(r_cM, F): return (2 * n - 2) / ((r_cM / 100) * (1 - F) * S) if n > 1 else np.nan
    lo, hi = t(3, 0.8), t(0.5, 0.97)
    rows.append(dict(gene=g, allele=a, n_main_cluster=n, median_total_extent_Mb=round((d.left_Mb + d.right_Mb).median(), 3),
                     mean_total_extent_Mb=round(S / n, 3), relative_age_index=round((2 * n - 2) / S, 2) if n > 1 else np.nan,
                     gen_r1p5_F0p9=round(t(1.5, 0.9)), gen_range_low=round(lo), gen_range_high=round(hi)))
out = pd.DataFrame(rows); out.to_csv(O + '/results/allele_age.tsv', sep='\t', index=False); print(out.to_string())
