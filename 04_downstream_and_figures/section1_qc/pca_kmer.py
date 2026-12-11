#!/usr/bin/env python3
"""PC1 vs PC2 and PC3 vs PC4, coloured by sequencing platform of the reads behind each sample.
Reads only ../data/<N>.tsv and ../data/<N>.varexp.tsv (N = this script's name)."""
import sys
from pathlib import Path
_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path, fig_path  # noqa: E402
_DATA_DIR = str(data_path("v4_downstream", "paper_figures", "section1", "data"))
_FIG_DIR = str(fig_path("section1_qc").parent)
import os, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); N = os.path.splitext(os.path.basename(__file__))[0]
TITLE = {'pca_marker': 'Marker PCA (GEMMA covariate PCs; 1M random variants, MAF >= 0.05)',
         'pca_marker_ldpruned': 'Marker PCA (24,701 LD-pruned SNPs, MAF >= 0.05)',
         'pca_kmer': 'k-mer PCA (1M random k-mers from the pgfilt2 GWAS table)'}[N]
d = pd.read_csv(f'{_DATA_DIR}/{N}.tsv', sep='\t')
v = pd.read_csv(f'{_DATA_DIR}/{N}.varexp.tsv', sep='\t').set_index('PC').pct_var
COL = {'Illumina': '#2a78d6', 'Ultima 2025': '#eb6834', 'Ultima 2026': '#1baf7a'}
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6))
for ax, (a, b) in zip(axes, (('PC1', 'PC2'), ('PC3', 'PC4'))):
    for g, c in COL.items():
        s = d[d.platform_group == g]
        ax.scatter(s[a], s[b], s=10, color=c, alpha=0.75, linewidths=0.3, edgecolors='white', label=f'{g} (n={len(s)})')
    ax.set_xlabel(f'{a} ({v[a]:.1f}%)'); ax.set_ylabel(f'{b} ({v[b]:.1f}%)')
    ax.tick_params(labelsize=7)
axes[0].legend(frameon=False, fontsize=7, markerscale=1.5, loc='best')
fig.suptitle(TITLE, fontsize=9, x=0.01, ha='left')
fig.tight_layout()
for e in ('png', 'pdf'): fig.savefig(f'{_FIG_DIR}/{N}.{e}', dpi=300)
