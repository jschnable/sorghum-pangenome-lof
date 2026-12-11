#!/usr/bin/env python3
"""Per-sample SNP missingness and heterozygosity vs sequencing depth, by platform.
Columns: depth of the reads behind the VCF calls (mean FORMAT/DP at ~1.16M thinned marker sites) and k-mer column depth.
Reads only ../data/depth_qc.tsv."""
import sys
from pathlib import Path
_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path, fig_path  # noqa: E402
_DATA_DIR = str(data_path("v4_downstream", "paper_figures", "section1", "data"))
_FIG_DIR = str(fig_path("section1_qc").parent)
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); N = 'depth_qc'
t = pd.read_csv(f'{_DATA_DIR}/{N}.tsv', sep='\t')
COL = {'Illumina': '#2a78d6', 'Ultima 2025': '#eb6834', 'Ultima 2026': '#1baf7a'}
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(2, 2, figsize=(7.2, 5.6), sharex='col', sharey='row')
for j, (dep, xl) in enumerate((('vcf_meanDP', 'mean DP of VCF calls (reads behind the calls)'), ('kmer_depth_x', 'k-mer column depth (x)'))):
    for i, (y, yl) in enumerate((('SNP_missing_rate', 'SNP missing rate'), ('SNP_het_rate', 'SNP heterozygosity'))):
        a = ax[i, j]
        d = t[t.SNP_het_rate > 0] if y == 'SNP_het_rate' else t   # het panels: 13 het-edited lines excluded (het = 0)
        for g, c in COL.items():
            s = d[d.platform_group == g]
            a.scatter(s[dep], s[y], s=7, color=c, alpha=0.7, lw=0, label=f'{g} (n={len(s)})')
        a.set_xscale('log')
        if y == 'SNP_het_rate':
            a.set_yscale('log')
            if j == 1: a.legend(frameon=False, fontsize=7, markerscale=1.8, loc='upper left',
                                title=f'n = {len(d)}; {len(t) - len(d)} lines with heterozygous blocks\nor seed-lot contamination excluded', title_fontsize=6.5)
        if i == 1: a.set_xlabel(xl)
        if j == 0: a.set_ylabel(yl)
for a in ax[1]:
    a.set_xticks([2, 5, 10, 20, 50, 100]); a.set_xticklabels(['2', '5', '10', '20', '50', '100'])
ax[0, 1].legend(frameon=False, fontsize=7, markerscale=1.8)
fig.tight_layout()
for e in ('png', 'pdf'): fig.savefig(f'{_FIG_DIR}/{N}.{e}', dpi=300)
