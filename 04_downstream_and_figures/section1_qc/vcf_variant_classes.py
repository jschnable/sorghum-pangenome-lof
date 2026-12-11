#!/usr/bin/env python3
"""Variant counts by class in the v3 VCF. Reads only ../data/vcf_variant_classes.tsv."""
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
H = os.path.dirname(os.path.abspath(__file__)); N = 'vcf_variant_classes'
t = pd.read_csv(f'{_DATA_DIR}/{N}.tsv', sep='\t'); t = t[t.n > 0]
COL = {'SNP': '#2a78d6', 'insertion': '#1baf7a', 'deletion': '#eb6834', 'other': '#a3a29b', 'multiallelic': '#6b6a64'}
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(figsize=(4.2, 2.4))
y = list(range(len(t)))[::-1]
ax.barh(y, t.n / 1e6, color=[COL[c] for c in t['class']], height=0.65)
for yi, n, p in zip(y, t.n, t.pct): ax.text(n / 1e6 + 0.05, yi, f'{n:,} ({p:.1f}%)', va='center', fontsize=7.5, color='#52514e')
ax.set_yticks(y); ax.set_yticklabels(t['class'])
ax.set_xlabel('variants (millions)'); ax.set_xlim(0, t.n.max() / 1e6 * 1.45)
ax.set_title(f'v4 VCF: {t.n.sum():,} variants, 916 lines', fontsize=9, loc='left')
fig.tight_layout()
for e in ('png', 'pdf'): fig.savefig(f'{_FIG_DIR}/{N}.{e}', dpi=300)
