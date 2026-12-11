#!/usr/bin/env python3
"""Per-carrier length of the shared (carrier-consensus) haplotype around each lesion, as a proxy for relative allele
age (longer = younger). Reads data/plot_extent.tsv (gene, allele, line, in_main_cluster, total_Mb) and
data/plot_extent_baseline.tsv (median shared length of random non-carrier pairs). Both written by this script from
results/carrier_haplotype_extent.tsv and results/haplotype_summary.tsv if missing. Writes figures/haplotype_extent.png/.pdf."""
import sys
from pathlib import Path
_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path  # noqa: E402
_ORIG_DIR = str(data_path("v4_downstream", "paper_figures", "section3", "origins"))
_S3_DIR = str(data_path("v4_downstream", "paper_figures", "section3"))
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
O = _ORIG_DIR
pf, bf = O + '/data/plot_extent.tsv', O + '/data/plot_extent_baseline.tsv'
if not os.path.exists(pf):
    e = pd.read_csv(O + '/results/carrier_haplotype_extent.tsv', sep='\t'); e['total_Mb'] = (e.left_Mb + e.right_Mb).round(4)
    e[['gene', 'allele', 'line', 'in_main_cluster', 'total_Mb']].to_csv(pf, sep='\t', index=False)
    s = pd.read_csv(O + '/results/haplotype_summary.tsv', sep='\t')
    s[['gene', 'allele', 'noncarrier_pair_shared_Mb_median', 'carrier_pair_shared_Mb_median']].to_csv(bf, sep='\t', index=False)
d = pd.read_csv(pf, sep='\t'); b = pd.read_csv(bf, sep='\t')
order = list(dict.fromkeys(zip(d.gene, d.allele)))
plt.rcParams.update({'font.size': 8, 'axes.edgecolor': '#52514e', 'xtick.color': '#52514e', 'ytick.color': '#52514e'})
fig, ax = plt.subplots(figsize=(6.2, 4.8))
rng = np.random.default_rng(0)
for i, (g, a) in enumerate(order):
    x = d[(d.gene == g) & (d.allele == a)]
    y = i + rng.uniform(-0.25, 0.25, len(x))
    ax.scatter(np.clip(x.total_Mb, 0.0025, None), y, s=9, c=np.where(x.in_main_cluster, '#2a78d6', '#eb6834'),
               edgecolors='none', alpha=0.75, zorder=2)
    m = x.total_Mb.median(); ax.plot([m, m], [i - 0.35, i + 0.35], color='#0b0b0b', lw=2, zorder=3)
    bl = b[(b.gene == g) & (b.allele == a)].noncarrier_pair_shared_Mb_median.iloc[0]
    ax.plot([bl, bl], [i - 0.35, i + 0.35], color='#8a8984', lw=1.5, ls=':', zorder=3)
    ax.text(4.2, i, f'n={len(x)}', va='center', fontsize=7, color='#52514e')
ax.set_yticks(range(len(order))); ax.set_yticklabels([f'{g} {a}' for g, a in order])
ax.axhline(4.5, color='#d9d8d4', lw=0.8)
ax.set_xscale('log'); ax.set_xlim(0.002, 4); ax.set_ylim(len(order) - 0.5, -0.5)
ax.set_xlabel('length of carrier-consensus haplotype around the lesion (Mb, both sides)')
ax.grid(axis='x', color='#eeeeea', lw=0.6); ax.set_axisbelow(True)
for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], marker='o', ls='', color='#2a78d6', label='carrier, main core haplotype'),
                   Line2D([], [], marker='o', ls='', color='#eb6834', label='carrier, other core haplotype'),
                   Line2D([], [], color='#0b0b0b', lw=2, label='carrier median'),
                   Line2D([], [], color='#8a8984', lw=1.5, ls=':', label='random non-carrier pairs, median pairwise sharing')],
          fontsize=6.5, frameon=False, loc='lower center', bbox_to_anchor=(0.45, 1.0), ncol=2)
fig.tight_layout()
for ext in ('png', 'pdf'): fig.savefig(f'{O}/figures/haplotype_extent.{ext}', dpi=300)
