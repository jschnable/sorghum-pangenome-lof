#!/usr/bin/env python3
"""Per-sample SNP missingness and heterozygosity by sequencing platform (reads behind the v3 calls).
Het rate = het calls / called SNPs; missing rate = missing / all SNPs. Reads only ../data/vcf_sample_qc.tsv."""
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
H = os.path.dirname(os.path.abspath(__file__)); N = 'vcf_sample_qc'
t = pd.read_csv(f'{_DATA_DIR}/{N}.tsv', sep='\t')
COL = {'Illumina': '#2a78d6', 'Ultima 2025': '#eb6834', 'Ultima 2026': '#1baf7a'}
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(7.2, 2.9), gridspec_kw={'width_ratios': [1, 1, 1.5]})
rng = np.random.default_rng(1)
for ax, col, lab in ((a1, 'SNP_missing_rate', 'SNP missing rate'), (a2, 'SNP_het_rate', 'SNP heterozygosity')):
    for i, (g, c) in enumerate(COL.items()):
        v = t[t.platform_group == g][col]
        if col == 'SNP_het_rate': v = v[v > 0]   # 13 het-edited lines (het = 0 after editing) excluded
        ax.scatter(i + rng.uniform(-0.25, 0.25, len(v)), v, s=5, color=c, alpha=0.6, lw=0)
        ax.hlines(v.median(), i - 0.35, i + 0.35, color='#0b0b0b', lw=1.5)
    ax.set_xticks(range(3)); ax.set_xticklabels([g.replace(' ', '\n') for g in COL], fontsize=7)
    ax.set_ylabel(lab); ax.set_yscale('log' if col == 'SNP_het_rate' else 'linear')
for g, c in COL.items():
    s = t[(t.platform_group == g) & (t.SNP_het_rate > 0)]
    a3.scatter(s.SNP_missing_rate, s.SNP_het_rate, s=7, color=c, alpha=0.7, lw=0, label=f'{g} (n={len(s)})')
a3.set_yscale('log'); a3.set_xlabel('SNP missing rate'); a3.set_ylabel('SNP heterozygosity')
nx = int((t.SNP_het_rate <= 0).sum())
a3.legend(frameon=False, fontsize=7, markerscale=1.8, title=f'n = {len(t) - nx}; {nx} lines with heterozygous blocks\nor seed-lot contamination excluded', title_fontsize=6.5)
a2.set_title(f'n = {len(t) - nx}', fontsize=7)
fig.tight_layout()
for e in ('png', 'pdf'): fig.savefig(f'{_FIG_DIR}/{N}.{e}', dpi=300)
