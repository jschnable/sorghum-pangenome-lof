#!/usr/bin/env python3
"""Small-multiple maps: where carriers of each LoF allele come from (country of origin as recorded in GRIN / lab
metadata; US = developed/donated in the US). Reads data/plot_country_counts.tsv and the Natural Earth basemap.
Bubble area ~ carriers; light-grey countries = any panel line from there. Writes figures/maps_<gene>.png/.pdf."""
import sys
from pathlib import Path
_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path  # noqa: E402
_ORIG_DIR = str(data_path("v4_downstream", "paper_figures", "section3", "origins"))
_S3_DIR = str(data_path("v4_downstream", "paper_figures", "section3"))
import os, json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from matplotlib.collections import PatchCollection
O = _ORIG_DIR
cc = pd.read_csv(O + '/data/plot_country_counts.tsv', sep='\t')
gj = json.load(open(O + '/data/basemap/ne_110m_admin_0_countries.geojson'))
panel_ctry = set(cc[cc.n_panel_country > 0].country)
polys = []
for f in gj['features']:
    names = {f['properties'].get(k) for k in ('NAME', 'NAME_LONG', 'ADMIN')}
    geom = f['geometry']; parts = geom['coordinates'] if geom['type'] == 'MultiPolygon' else [geom['coordinates']]
    inpanel = bool(names & panel_ctry) or ('Dem. Rep. Congo' in names and 'Democratic Republic of the Congo' in panel_ctry)
    for part in parts: polys.append((np.array(part[0]), inpanel))
COL = {'Y1': '#2a78d6', 'SbLAC14': '#eb6834'}
plt.rcParams.update({'font.size': 7.5})
for gene in ('Y1', 'SbLAC14'):
    al = list(dict.fromkeys(cc[cc.gene == gene].allele))
    ncol = 2; nrow = int(np.ceil(len(al) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(7.2, 1.62 * nrow + 0.2))
    for ax, a in zip(axes.flat, al):
        ax.add_collection(PatchCollection([Polygon(p) for p, _ in polys], facecolor=['#e2e1dc' if i else '#f4f3ef' for _, i in polys],
                                          edgecolor='#ffffff', linewidth=0.3))
        d = cc[(cc.gene == gene) & (cc.allele == a) & cc.lon.notna()]
        ax.scatter(d.lon, d.lat, s=8 * d.n_carriers, c=COL[gene], alpha=0.8, edgecolors='#ffffff', linewidths=0.8, zorder=3)
        for _, r in d.sort_values('n_carriers', ascending=False).head(3).iterrows():
            ax.annotate(f'{r.country.replace("United States", "USA")} {r.n_carriers}', (r.lon, r.lat), xytext=(5, 4),
                        textcoords='offset points', fontsize=6, color='#0b0b0b', zorder=4)
        nr = cc[(cc.gene == gene) & (cc.allele == a) & (cc.country == '(not recorded)')].n_carriers.sum()
        tot = cc[(cc.gene == gene) & (cc.allele == a)].n_carriers.sum()
        ax.set_title(f'{gene} {a}  (n={tot}; origin not recorded: {nr})', loc='left', fontsize=7.5)
        ax.set_xlim(-110, 130); ax.set_ylim(-36, 50); ax.set_aspect('equal'); ax.axis('off')
    for ax in list(axes.flat)[len(al):]: ax.axis('off')
    fig.text(0.01, 0.005, 'Bubble area proportional to carriers per country (8 pt^2 per line) (country of collection; breeding lines: country where developed).\n'
             'Darker grey = countries with any panel line.', fontsize=6, color='#52514e')
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    for ext in ('png', 'pdf'): fig.savefig(f'{O}/figures/maps_{gene}.{ext}', dpi=300)
    plt.close(fig)
