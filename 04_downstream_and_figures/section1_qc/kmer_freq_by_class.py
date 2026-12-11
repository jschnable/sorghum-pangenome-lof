#!/usr/bin/env python3
"""Number of carrier samples (of 916) per k-mer, by pangenome placement class (random <=1M k-mers per class).
Reads only ../data/kmer_freq_by_class.tsv. Plotted in 5-sample bins as % of each class's sample.
The inclusion filter (MAF >= 0.05 and MAC >= 5 within >= 1 trait's lines) truncates both tails."""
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
H = os.path.dirname(os.path.abspath(__file__)); N = 'kmer_freq_by_class'; BW = 5
t = pd.read_csv(f'{_DATA_DIR}/{N}.tsv', sep='\t')
CL = [('bowtie2', 'Bowtie2-placed', '#2a78d6'), ('rescued', 'Graph-rescued', '#2a78d6'),
      ('graph_only', 'Graph-only (non-reference)', '#1baf7a'), ('unplaceable', 'In assemblies, unplaceable', '#a3a29b'),
      ('absent', 'Absent from all 108 assemblies', '#6b6a64')]
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False})
fig, axes = plt.subplots(len(CL), 1, figsize=(5.6, 6.2), sharex=True, sharey=True)
for ax, (c, lab, col) in zip(axes, CL):
    s = t[t['class'] == c]; b = (s.n_carriers // BW) * BW
    h = s.groupby(b).n_kmers.sum().reindex(range(0, 926, BW), fill_value=0); p = 100 * h / h.sum()
    ax.fill_between(h.index + BW / 2, p.values, step='mid', color=col, alpha=0.35, lw=0)
    ax.step(h.index + BW / 2, p.values, where='mid', color=col, lw=1.2)
    med = np.repeat(s.n_carriers.values, s.n_kmers.values); med = np.median(med) if len(med) else np.nan
    ax.axvline(med, color='#0b0b0b', lw=0.8, ls=':')
    ax.text(0.99, 0.85, f'{lab}\nn = {h.sum():,}, median {med:.0f} carriers', transform=ax.transAxes, ha='right', va='top', fontsize=7)
axes[-1].set_xlabel('carrier samples (of 916)'); axes[-1].set_xlim(0, 916)
fig.supylabel(f'% of k-mers per {BW}-sample bin', fontsize=8)
fig.tight_layout(h_pad=0.3)
for e in ('png', 'pdf'): fig.savefig(f'{_FIG_DIR}/{N}.{e}', dpi=300)
