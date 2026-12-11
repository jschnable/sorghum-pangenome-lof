#!/usr/bin/env python3
"""Fate of the 608M included k-mers in the pangenome pre-filter. Reads ../data/kmer_placement.tsv only."""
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
H = os.path.dirname(os.path.abspath(__file__)); N = 'kmer_placement'
t = pd.read_csv(f'{_DATA_DIR}/{N}.tsv', sep='\t')
col = {'placed': '#2a78d6', 'graph-only': '#1baf7a', 'not placed': '#a3a29b', 'not in assemblies': '#6b6a64'}
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(figsize=(7.2, 3.2))
y = range(len(t))[::-1]
ax.barh(list(y), t.pct_of_included, color=[col[g] for g in t.group], height=0.7)
for yi, (p, n) in zip(y, zip(t.pct_of_included, t.n_kmers)):
    ax.text(p + 0.5, yi, f'{p:.1f}%  ({n/1e6:.1f}M)', va='center', fontsize=8, color='#52514e')
ax.set_yticks(list(y)); ax.set_yticklabels(t.category)
ax.set_xlabel('% of included k-mers (n = 610.5M)'); ax.set_xlim(0, 45)
kept = t[t.gwas_table == 'kept'].pct_of_included.sum()
ax.set_title(f'Kept in GWAS table (blue + green): {kept:.1f}%', fontsize=9, loc='right')
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=v, label=k) for k, v in col.items()], frameon=False, fontsize=8, loc='center right')
fig.tight_layout()
for e in ('png', 'pdf'): fig.savefig(f'{_FIG_DIR}/{N}.{e}', dpi=300)
