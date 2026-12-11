#!/usr/bin/env python3
"""Variants per 1-Mb window along each chromosome (SNPs and indels). Reads only ../data/vcf_density_per_chrom.tsv."""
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
H = os.path.dirname(os.path.abspath(__file__)); N = 'vcf_density_per_chrom'
t = pd.read_csv(f'{_DATA_DIR}/{N}.tsv', sep='\t')
chroms = sorted(t.chrom.unique(), key=lambda c: int(c) if str(c).isdigit() else 99)
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False})
fig, axes = plt.subplots(len(chroms), 1, figsize=(7.2, 0.75 * len(chroms) + 0.6), sharex=True, sharey=True)
ymax = t.n_snp.max() * 1.05
for ax, c in zip(axes, chroms):
    s = t[t.chrom == c]; x = s.bin_start_mb + 0.5
    ax.fill_between(x, s.n_snp, color='#2a78d6', alpha=0.35, lw=0); ax.plot(x, s.n_snp, color='#2a78d6', lw=1)
    ax.plot(x, s.n_indel, color='#eb6834', lw=1)
    ax.set_ylim(0, ymax); ax.text(1.0, 0.85, f'chr{c}', transform=ax.transAxes, ha='right', fontsize=8)
    ax.tick_params(labelsize=7)
axes[0].plot([], [], color='#2a78d6', label='SNPs'); axes[0].plot([], [], color='#eb6834', label='indels')
axes[0].legend(frameon=False, fontsize=7, ncol=2, loc='upper left', bbox_to_anchor=(0, 1.6))
axes[-1].set_xlabel('position (Mb, BTx623 v5)'); fig.supylabel('variants per Mb', fontsize=8)
fig.tight_layout(h_pad=0.2)
for e in ('png', 'pdf'): fig.savefig(f'{_FIG_DIR}/{N}.{e}', dpi=300)
