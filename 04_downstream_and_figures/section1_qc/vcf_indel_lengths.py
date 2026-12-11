#!/usr/bin/env python3
"""Indel length distribution, insertions vs deletions (log y). Lengths > MAXL pooled into the last bar.
Reads only ../data/vcf_indel_lengths.tsv."""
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
H = os.path.dirname(os.path.abspath(__file__)); N = 'vcf_indel_lengths'; MAXL = 30
t = pd.read_csv(f'{_DATA_DIR}/{N}.tsv', sep='\t')
t['L'] = t.length_bp.clip(upper=MAXL + 1)
g = t.groupby(['type', 'L']).n.sum().unstack(0).reindex(range(1, MAXL + 2)).fillna(0)
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(figsize=(5.6, 2.8))
x = np.arange(1, MAXL + 2); w = 0.4
for off, k, c in ((-w / 2, 'insertion', '#1baf7a'), (w / 2, 'deletion', '#eb6834')):
    if k in g: ax.bar(x + off, g[k], width=w, color=c, label=f'{k}s (n={int(t[t.type == k].n.sum()):,})')
ax.set_yscale('log'); ax.set_xlabel('indel length (bp)'); ax.set_ylabel('variants')
ax.set_xticks([1, 5, 10, 15, 20, 25, MAXL + 1]); ax.set_xticklabels(['1', '5', '10', '15', '20', '25', f'>{MAXL}'])
ax.legend(frameon=False, fontsize=8)
fig.tight_layout()
for e in ('png', 'pdf'): fig.savefig(f'{_FIG_DIR}/{N}.{e}', dpi=300)
