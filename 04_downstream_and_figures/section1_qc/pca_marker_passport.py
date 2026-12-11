#!/usr/bin/env python3
"""Marker PC1 vs PC2 and PC3 vs PC4, coloured by botanical race (top row) and region of origin (bottom row).
Reads only ../data/pca_marker_passport.tsv and ../data/pca_marker.varexp.tsv."""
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
H = os.path.dirname(os.path.abspath(__file__))
d = pd.read_csv(f'{_DATA_DIR}/pca_marker_passport.tsv', sep='\t')
v = pd.read_csv(f'{_DATA_DIR}/pca_marker.varexp.tsv', sep='\t').set_index('PC').pct_var
GREY = '#c8c8c8'
RACE = {'caudatum': '#2a78d6', 'durra': '#eb6834', 'guinea': '#1baf7a', 'kafir': '#9b59b6', 'bicolor': '#e6b800',
        'intermediate': '#7f8c8d', 'breeding line (no race recorded)': '#222222'}
REGION = {'Sudan / Ethiopia / Horn': '#eb6834', 'West Africa': '#1baf7a', 'East Africa (Uganda/Kenya/Tanzania)': '#9b59b6',
          'Southern Africa': '#e6b800', 'South Asia': '#2a78d6', 'East Asia': '#d6336c', 'Americas': '#222222'}
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False})
fig, axes = plt.subplots(2, 2, figsize=(7.2, 6.6))
for row, (col, pal, lab) in enumerate((('race_class', RACE, 'Race'), ('region', REGION, 'Region of origin'))):
    other = d[~d[col].isin(pal)]
    for j, (a, b) in enumerate((('PC1', 'PC2'), ('PC3', 'PC4'))):
        ax = axes[row, j]
        ax.scatter(other[a], other[b], s=7, color=GREY, alpha=0.6, linewidths=0, label=f'other / not recorded (n={len(other)})')
        for g, c in pal.items():
            s = d[d[col] == g]
            ax.scatter(s[a], s[b], s=9, color=c, alpha=0.8, linewidths=0.2, edgecolors='white', label=f'{g} (n={len(s)})')
        ax.set_xlabel(f'{a} ({v[a]:.1f}%)'); ax.set_ylabel(f'{b} ({v[b]:.1f}%)'); ax.tick_params(labelsize=7)
    axes[row, 1].legend(frameon=False, fontsize=6.5, markerscale=1.6, loc='center left', bbox_to_anchor=(1.0, 0.5), title=lab, title_fontsize=7)
fig.suptitle('Marker PCA coloured by passport data (race: GRIN where recorded, else SbDiv metadata file)', fontsize=8, x=0.01, ha='left')
fig.tight_layout()
for e in ('png', 'pdf'): fig.savefig(f'{_FIG_DIR}/pca_marker_passport.{e}', dpi=300, bbox_inches='tight')
