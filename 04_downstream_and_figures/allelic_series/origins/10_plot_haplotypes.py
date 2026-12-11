#!/usr/bin/env python3
"""Haplotype panels around each LoF lesion. Reads only data/hapmatrix_<gene>_<allele>.tsv (written by
02_haplotypes.py: rows = carriers then 40 random non-carriers; columns = markers within +-1 Mb, MAF>=0.05, thinned to
<=500; cell = 1 if the line carries the carrier-consensus allele, 0 if the other allele, NA if missing/het) and
data/hapmarkers_<gene>_<allele>.tsv (panel ALT frequency, consensus allele per marker). Cells are drawn as
panel-minor vs panel-major allele, so a shared carrier haplotype shows as a block of identical columns.
Writes figures/haplotypes_<gene>.png/.pdf."""
import sys
from pathlib import Path
_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path  # noqa: E402
_ORIG_DIR = str(data_path("v4_downstream", "paper_figures", "section3", "origins"))
_S3_DIR = str(data_path("v4_downstream", "paper_figures", "section3"))
import glob, os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
O = _ORIG_DIR
LES = {'Y1': 72537400, 'SbLAC14': 60907582}
ORDER = {'Y1': ['y1ww', 'Copia', 'RTx430', 'acc41del', 'ins7759'],
         'SbLAC14': ['Q216stop', 'W102stop', 'A250fs', 'ins12kb', 'K514stop', 'Q459stop']}
LABEL = {'y1ww': 'y1-ww', 'Copia': 'Copia exon-3 insertion', 'RTx430': 'RTx430 haplotype', 'acc41del': 'acc41del',
         'ins7759': 'ins7759', 'Q216stop': 'Q216*', 'W102stop': 'W102*', 'A250fs': 'A250fs', 'ins12kb': '12-kb exon-2 insertion',
         'K514stop': 'K514*', 'Q459stop': 'Q459*'}
cmap = ListedColormap(['#e6e5e0', '#1c5cab']); cmap.set_bad('#ffffff')
plt.rcParams.update({'font.size': 8, 'axes.edgecolor': '#52514e', 'axes.labelcolor': '#0b0b0b',
                     'xtick.color': '#52514e', 'ytick.color': '#52514e'})
for gene, tags in ORDER.items():
    fig, axes = plt.subplots(len(tags), 1, figsize=(7.2, 1.15 * len(tags) + 1.6),
                             gridspec_kw={'height_ratios': [max(1.0, min(3.0, np.log10(1 + len(pd.read_csv(f'{O}/data/hapmatrix_{gene}_{t}.tsv', sep='\t', usecols=[1])))) ) for t in tags]})
    for ax, t in zip(np.atleast_1d(axes), tags):
        d = pd.read_csv(f'{O}/data/hapmatrix_{gene}_{t}.tsv', sep='\t')
        car = d[d.group == 'carrier'].copy()
        # main cluster first, then by consensus extent (longest at top)
        main = car.core_cluster.value_counts().index[0]
        car['_m'] = (car.core_cluster != main).astype(int)
        car = car.sort_values(['_m', 'core_cluster', 'consensus_extent_Mb'], ascending=[True, True, False])
        non = d[d.group != 'carrier']
        M = pd.concat([car, non])
        pos = np.array([int(c) for c in d.columns[4:]]); x = (pos - LES[gene]) / 1e6
        A = M.iloc[:, 4:].to_numpy(float) if '_m' not in M else M.drop(columns='_m').iloc[:, 4:].to_numpy(float)
        mk = pd.read_csv(f'{O}/data/hapmarkers_{gene}_{t}.tsv', sep='\t')
        cons_alt = mk.consensus_is_alt.to_numpy(float); alt_is_minor = (mk.panel_alt_freq.to_numpy() < 0.5).astype(float)
        is_alt = np.where(A == 1, cons_alt[None, :], 1 - cons_alt[None, :])
        A = np.where(np.isnan(A) | np.isnan(cons_alt)[None, :], np.nan, (is_alt == alt_is_minor[None, :]).astype(float))
        A = np.ma.masked_invalid(A)
        edges = np.concatenate([[x[0] - 0.002], (x[1:] + x[:-1]) / 2, [x[-1] + 0.002]])
        ax.pcolormesh(edges, np.arange(len(M) + 1), A, cmap=cmap, vmin=0, vmax=1, shading='flat', rasterized=True)
        ax.axhline(len(car), color='#0b0b0b', lw=1)
        ax.axvline(0, color='#e34948', lw=1)
        ax.set_ylim(len(M), 0); ax.set_xlim(-1, 1)
        ax.set_yticks([len(car) / 2, len(car) + len(non) / 2]); ax.set_yticklabels([f'carriers\n(n={len(car)})', f'random\nnon-carriers\n(n={len(non)})'], fontsize=6.5)
        ax.set_title(f'{gene} {LABEL[t]}', loc='left', fontsize=8.5, pad=2)
        if ax is not np.atleast_1d(axes)[-1]: ax.set_xticklabels([])
    np.atleast_1d(axes)[-1].set_xlabel(f'position relative to lesion (Mb; chr{"1" if gene=="Y1" else "4"}, BTx623 v5)')
    fig.text(0.01, 0.005, 'dark blue = panel-minor allele; light grey = panel-major allele; white = missing/het. Red line = lesion. Markers MAF >= 0.05, +-1 Mb, v4 VCF.',
             fontsize=6.5, color='#52514e')
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    for ext in ('png', 'pdf'): fig.savefig(f'{O}/figures/haplotypes_{gene}.{ext}', dpi=300)
    plt.close(fig)
