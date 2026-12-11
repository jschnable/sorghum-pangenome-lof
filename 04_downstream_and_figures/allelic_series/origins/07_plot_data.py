#!/usr/bin/env python3
"""Small plot-data tables from results/carriers_passport.tsv and results/passport_916.tsv:
  data/plot_country_counts.tsv  gene, allele, country, region, n_carriers, n_panel_country, lon, lat
  data/plot_composition.tsv     gene, allele, facet (race_class | improvement_class | region), category, n, n_allele
  (allele 'whole panel (916)' = background)
Country centroids: label points / centroids of Natural Earth 110m admin-0 polygons (data/basemap/)."""
import sys
from pathlib import Path
_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path  # noqa: E402
_ORIG_DIR = str(data_path("v4_downstream", "paper_figures", "section3", "origins"))
_S3_DIR = str(data_path("v4_downstream", "paper_figures", "section3"))
import os, json, numpy as np, pandas as pd
O = _ORIG_DIR
c = pd.read_csv(O + '/results/carriers_passport.tsv', sep='\t', dtype=str).fillna('')
p = pd.read_csv(O + '/results/passport_916.tsv', sep='\t', dtype=str).fillna('')
gj = json.load(open(O + '/data/basemap/ne_110m_admin_0_countries.geojson'))
cent = {}
for f in gj['features']:
    pr = f['properties']; lon, lat = pr.get('LABEL_X'), pr.get('LABEL_Y')
    for k in ('NAME', 'NAME_LONG', 'ADMIN', 'NAME_EN', 'FORMAL_EN'):
        if pr.get(k): cent[pr[k]] = (lon, lat)
ALIAS = {'Democratic Republic of the Congo': 'Dem. Rep. Congo', 'Central African Republic': 'Central African Rep.',
         'Eswatini': 'eSwatini', "Cote d'Ivoire": "Côte d'Ivoire", 'South Korea': 'South Korea', 'Korea': 'South Korea',
         'French Equatorial Africa': 'Congo', 'Gambia': 'Gambia', 'Tanzania': 'Tanzania'}
def ll(ct):
    for k in (ct, ALIAS.get(ct, ''), 'The ' + ct, 'United Republic of ' + ct):
        if k in cent: return cent[k]
    return (np.nan, np.nan)
pc = p[p.country != ''].country.value_counts()
rows = []
for (g, a), d in c.groupby(['gene', 'allele'], sort=False):
    for ct, n in d[d.country != ''].country.value_counts().items():
        lon, lat = ll(ct)
        rows.append(dict(gene=g, allele=a, country=ct, region=d[d.country == ct].region.iloc[0], n_carriers=n,
                         n_panel_country=int(pc.get(ct, 0)), lon=lon, lat=lat))
    rows.append(dict(gene=g, allele=a, country='(not recorded)', region='', n_carriers=int((d.country == '').sum()),
                     n_panel_country=int((p.country == '').sum()), lon=np.nan, lat=np.nan))
cc = pd.DataFrame(rows); cc.to_csv(O + '/data/plot_country_counts.tsv', sep='\t', index=False)
miss = cc[cc.lon.isna() & (cc.country != '(not recorded)')].country.unique()
if len(miss): print('no centroid:', miss)
comp = []
for facet in ('race_class', 'improvement_class', 'region'):
    for (g, a), d in list(c.groupby(['gene', 'allele'], sort=False)) + [(('panel', 'whole panel (916)'), p)]:
        vc = d[facet].replace('', 'not recorded').value_counts()
        for k, n in vc.items(): comp.append(dict(gene=g, allele=a, facet=facet, category=k, n=n, n_allele=len(d)))
pd.DataFrame(comp).to_csv(O + '/data/plot_composition.tsv', sep='\t', index=False)
print(cc.groupby(['gene', 'allele'], sort=False).n_carriers.sum())
