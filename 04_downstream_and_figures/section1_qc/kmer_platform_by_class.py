#!/usr/bin/env python3
"""Fraction of each k-mer's carriers that are Ultima-sequenced, by placement class (observed, filled) vs a null
where carriers are a random draw of the same size from the 916 columns (outline). Dashed line = panel Ultima
share 573/916. Reads only ../data/kmer_platform_by_class.tsv."""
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
H = os.path.dirname(os.path.abspath(__file__)); N = 'kmer_platform_by_class'
t = pd.read_csv(f'{_DATA_DIR}/{N}.tsv', sep='\t')
CL = [('bowtie2', 'Bowtie2-placed', '#2a78d6'), ('rescued', 'Graph-rescued', '#2a78d6'),
      ('graph_only', 'Graph-only (non-reference)', '#1baf7a'), ('unplaceable', 'In assemblies, unplaceable', '#a3a29b'),
      ('absent', 'Absent from all 108 assemblies', '#6b6a64')]
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False})
fig, axes = plt.subplots(len(CL), 1, figsize=(5.0, 6.2), sharex=True)
for ax, (c, lab, col) in zip(axes, CL):
    s = t[t['class'] == c]; x = s.ufrac_lo.astype(float) + 0.01
    o = 100 * s.n_kmers / s.n_kmers.sum(); nl = 100 * s.n_kmers_null / s.n_kmers_null.sum()
    ax.fill_between(x, o, step='mid', color=col, alpha=0.4, lw=0); ax.step(x, o, where='mid', color=col, lw=1.2, label='observed')
    ax.step(x, nl, where='mid', color='#0b0b0b', lw=0.8, label='random carriers (null)')
    ax.axvline(573 / 916, color='#52514e', lw=0.8, ls='--')
    m = (x * s.n_kmers).sum() / s.n_kmers.sum()
    ax.text(0.01, 0.85, lab, transform=ax.transAxes, ha='left', va='top', fontsize=7)
axes[0].legend(frameon=False, fontsize=7, loc='upper right')
axes[-1].set_xlabel('fraction of carriers sequenced on Ultima'); axes[-1].set_xlim(0, 1)
fig.supylabel('% of k-mers (0.02 bins)', fontsize=8)
fig.tight_layout(h_pad=0.3)
for e in ('png', 'pdf'): fig.savefig(f'{_FIG_DIR}/{N}.{e}', dpi=300)
