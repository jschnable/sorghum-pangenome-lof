#!/usr/bin/env python3
"""Minor-allele-frequency spectrum (0.01 bins), SNPs and indels, as proportion of each class.
Reads only ../data/vcf_maf_spectrum.tsv. Note: the marker set was filtered at MAF >= 0.025 in the 888-line v2 panel."""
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
H = os.path.dirname(os.path.abspath(__file__)); N = 'vcf_maf_spectrum'
t = pd.read_csv(f'{_DATA_DIR}/{N}.tsv', sep='\t')
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(figsize=(5.0, 2.8))
for k, c in (('SNP', '#2a78d6'), ('indel', '#eb6834')):
    s = t[t['class'] == k]
    ax.step(s.maf_lo.tolist() + [0.5], s.prop.tolist() + [s.prop.iloc[-1]], where='post', color=c, lw=2,
            label=f'{k}s (n={s.n.sum():,})')
ax.set_xlim(0, 0.5); ax.set_xlabel('minor allele frequency (916 lines)'); ax.set_ylabel('proportion of variants')
ax.axvline(0.05, color='#a3a29b', lw=1, ls=':'); ax.text(0.052, ax.get_ylim()[1] * 0.95, 'MAF 0.05 (GWAS cut-off)', fontsize=7, color='#52514e', va='top')
ax.legend(frameon=False, fontsize=8, loc='upper right')
fig.tight_layout()
for e in ('png', 'pdf'): fig.savefig(f'{_FIG_DIR}/{N}.{e}', dpi=300)
