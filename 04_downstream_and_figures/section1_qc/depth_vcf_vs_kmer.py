#!/usr/bin/env python3
"""VCF-call depth (mean FORMAT/DP) vs k-mer column depth per sample, by platform. Reads only ../data/depth_vcf_vs_kmer.tsv."""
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
H = os.path.dirname(os.path.abspath(__file__)); N = 'depth_vcf_vs_kmer'
t = pd.read_csv(f'{_DATA_DIR}/{N}.tsv', sep='\t')
COL = {'Illumina': '#2a78d6', 'Ultima 2025': '#eb6834', 'Ultima 2026': '#1baf7a'}
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
fig, a = plt.subplots(figsize=(3.8, 3.6))
for g, c in COL.items():
    s = t[t.platform_group == g]
    r = np.corrcoef(np.log(s.kmer_depth_x), np.log(s.vcf_meanDP))[0, 1]
    a.scatter(s.kmer_depth_x, s.vcf_meanDP, s=7, color=c, alpha=0.7, lw=0, label=f'{g} (r_log={r:.2f})')
lim = [2, 170]; a.plot(lim, lim, color='#a3a29b', lw=1, ls=':')
a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(lim); a.set_ylim(lim)
for f in (a.set_xticks, a.set_yticks): f([2, 5, 10, 20, 50, 100])
a.set_xticklabels(['2', '5', '10', '20', '50', '100']); a.set_yticklabels(['2', '5', '10', '20', '50', '100'])
a.set_xlabel('k-mer column depth (x)'); a.set_ylabel('mean DP of VCF calls')
a.legend(frameon=False, fontsize=7, markerscale=1.8, loc='upper left')
fig.tight_layout()
for e in ('png', 'pdf'): fig.savefig(f'{_FIG_DIR}/{N}.{e}', dpi=300)
