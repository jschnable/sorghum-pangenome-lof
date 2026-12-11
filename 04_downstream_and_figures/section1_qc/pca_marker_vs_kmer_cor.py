#!/usr/bin/env python3
"""Pearson r between marker PCs (GEMMA covariate set) and k-mer PCs, PC1-10 each.
Reads only ../data/pca_marker_vs_kmer_cor.tsv. Diverging scale, grey midpoint at r = 0."""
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
from matplotlib.colors import LinearSegmentedColormap
H = os.path.dirname(os.path.abspath(__file__)); N = 'pca_marker_vs_kmer_cor'
t = pd.read_csv(f'{_DATA_DIR}/{N}.tsv', sep='\t')
order = [f'PC{i}' for i in range(1, 11)]
M = t.pivot(index='marker_pc', columns='kmer_pc', values='r').loc[order, order]
cmap = LinearSegmentedColormap.from_list('div', ['#2a78d6', '#e8e7e3', '#e34948'])
plt.rcParams.update({'font.size': 9})
fig, ax = plt.subplots(figsize=(4.6, 4.0))
im = ax.imshow(M.values, cmap=cmap, vmin=-1, vmax=1)
for i in range(10):
    for j in range(10):
        r = M.values[i, j]
        if abs(r) >= 0.3: ax.text(j, i, f'{r:.2f}', ha='center', va='center', fontsize=6, color='#0b0b0b')
ax.set_xticks(range(10)); ax.set_xticklabels(order, rotation=90, fontsize=7)
ax.set_yticks(range(10)); ax.set_yticklabels(order, fontsize=7)
ax.set_xlabel('k-mer PC'); ax.set_ylabel('marker PC')
cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04); cb.set_label('Pearson r'); cb.ax.tick_params(labelsize=7)
ax.set_title('Marker vs k-mer PCs (|r| >= 0.3 labelled)', fontsize=9, loc='left')
fig.tight_layout()
for e in ('png', 'pdf'): fig.savefig(f'{_FIG_DIR}/{N}.{e}', dpi=300)
