#!/usr/bin/env python3
"""Graph-only k-mers (34.3M): BTx623 bubble-anchor status and coordinate-interval span.
Reads ../data/kmer_graphonly_anchor.tsv only."""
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
H = os.path.dirname(os.path.abspath(__file__)); N = 'kmer_graphonly_anchor'
t = pd.read_csv(f'{_DATA_DIR}/{N}.tsv', sep='\t')
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 2.8), gridspec_kw={'width_ratios': [1, 1.2]})
s = t[t.kind == 'status'].copy(); s['value'] = s.value.astype(float); tot = s.value.sum()
s['pct'] = 100 * s.value / tot
a1.bar(s.key.str.replace('_', '\n'), s.pct, color='#1baf7a', width=0.6)
for i, p in enumerate(s.pct): a1.text(i, p + 1, f'{p:.2f}%', ha='center', fontsize=8, color='#52514e')
a1.set_ylabel(f'% of graph-only k-mers (n = {tot/1e6:.1f}M)'); a1.set_ylim(0, 108)
a1.set_title('Anchoring to flanking BTx623 nodes', fontsize=9, loc='left')
c = t[t.kind == 'span_cum_pct_le_bp']
x = c.key.astype(float); yv = c.value.astype(float)
a2.plot(x, yv, marker='o', color='#1baf7a', lw=2, ms=6)
for xi, yi in zip(x, yv): a2.text(xi * 1.15, yi - 8, f'{yi:.1f}%', ha='center', fontsize=8, color='#52514e')
a2.set_xscale('log'); a2.set_ylim(0, 100); a2.set_xlabel('BTx623 interval span (bp)')
a2.set_ylabel('cumulative % (anchored + partly)')
med = float(t[(t.kind == 'span_quantile_bp') & (t.key == 'median')].value.iloc[0])
a2.set_title(f'Coordinate interval span (median {med:,.0f} bp)', fontsize=9, loc='left')
fig.tight_layout()
for e in ('png', 'pdf'): fig.savefig(f'{_FIG_DIR}/{N}.{e}', dpi=300)
