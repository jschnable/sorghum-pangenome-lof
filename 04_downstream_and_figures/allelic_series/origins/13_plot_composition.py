#!/usr/bin/env python3
"""Allele x race, allele x improvement status, allele x region: share of carriers in each category (cell colour =
% of the allele's carriers, text = count). Bottom row = whole panel as the background. Reads
data/plot_composition.tsv. Writes figures/composition_<facet>.png/.pdf."""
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
from matplotlib.colors import LinearSegmentedColormap
O = _ORIG_DIR
d = pd.read_csv(O + '/data/plot_composition.tsv', sep='\t')
cmap = LinearSegmentedColormap.from_list('b', ['#f7f9fd', '#cde2fb', '#86b6ef', '#3987e5', '#1c5cab', '#0d366b'])
ORD = {'race_class': ['bicolor', 'caudatum', 'durra', 'guinea', 'kafir', 'intermediate', 'other', 'conflicting records',
                      'breeding line (no race recorded)', 'not recorded'],
       'improvement_class': ['landrace / collected accession', 'SC conversion line (exotic converted by TAES/USDA)',
                             'breeding line / cultivar', 'not recorded (H has race/country only)', 'not recorded'],
       'region': ['West Africa', 'Central Africa', 'Sudan / Ethiopia / Horn', 'East Africa (Uganda/Kenya/Tanzania)', 'Southern Africa',
                  'North Africa / Middle East', 'South Asia', 'East Asia', 'Americas', 'Europe / Oceania', 'other', 'not recorded']}
SHORT = {'SC conversion line (exotic converted by TAES/USDA)': 'SC conversion line', 'not recorded (H has race/country only)': 'status not recorded*',
         'breeding line (no race recorded)': 'breeding line,\nno race', 'landrace / collected accession': 'landrace /\ncollected',
         'breeding line / cultivar': 'breeding line /\ncultivar', 'East Africa (Uganda/Kenya/Tanzania)': 'Uganda/Kenya/\nTanzania',
         'Sudan / Ethiopia / Horn': 'Sudan/Ethiopia/\nHorn', 'North Africa / Middle East': 'N Africa /\nMiddle East',
         'conflicting records': 'conflicting\nrecords', 'Europe / Oceania': 'Europe /\nOceania'}
plt.rcParams.update({'font.size': 7.5})
for facet, cats in ORD.items():
    x = d[d.facet == facet]
    cats = [c for c in cats if c in set(x.category)] + sorted(set(x.category) - set(cats))
    rows = list(dict.fromkeys(zip(x.gene, x.allele)))
    M = np.zeros((len(rows), len(cats))); N = np.zeros_like(M)
    for i, (g, a) in enumerate(rows):
        y = x[(x.gene == g) & (x.allele == a)].set_index('category')
        for j, c in enumerate(cats):
            if c in y.index: N[i, j] = y.loc[c, 'n']; M[i, j] = 100 * y.loc[c, 'n'] / y.n_allele.iloc[0]
    fig, ax = plt.subplots(figsize=(1.0 + 0.62 * len(cats) + 1.6, 0.32 * len(rows) + 1.4))
    ax.imshow(M, cmap=cmap, vmin=0, vmax=100, aspect='auto')
    for i in range(len(rows)):
        for j in range(len(cats)):
            if N[i, j]: ax.text(j, i, int(N[i, j]), ha='center', va='center', fontsize=6.5, color='#ffffff' if M[i, j] > 45 else '#0b0b0b')
    ax.set_xticks(range(len(cats))); ax.set_xticklabels([SHORT.get(c, c) for c in cats], rotation=40, ha='right', fontsize=6.5)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([f'{g} {a}' if g != 'panel' else a for g, a in rows])
    ax.set_xticks(np.arange(-.5, len(cats)), minor=True); ax.set_yticks(np.arange(-.5, len(rows)), minor=True)
    ax.grid(which='minor', color='#ffffff', lw=1.5); ax.tick_params(which='minor', length=0)
    for k, (g, _) in enumerate(rows[:-1]):
        if rows[k + 1][0] != g: ax.axhline(k + .5, color='#0b0b0b', lw=0.8)
    for s in ax.spines.values(): s.set_visible(False)
    cb = fig.colorbar(ax.images[0], ax=ax, fraction=0.025, pad=0.02); cb.set_label('% of carriers', fontsize=6.5); cb.ax.tick_params(labelsize=6)
    fig.tight_layout()
    for ext in ('png', 'pdf'): fig.savefig(f'{O}/figures/composition_{facet}.{ext}', dpi=300)
    plt.close(fig)
