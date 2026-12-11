#!/usr/bin/env python3
"""Is an allele concentrated in one race / region / improvement class more than the panel as a whole?
For each allele x category: carriers in category / carriers with a recorded value, vs non-carriers; Fisher exact
(two-sided), restricted to lines with a recorded value for that facet. Lines with 'not recorded' are dropped (so are
'breeding line (no race recorded)' for race). Reported raw p and BH-FDR within facet. Output results/enrichment.tsv."""
import sys
from pathlib import Path
_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path  # noqa: E402
_ORIG_DIR = str(data_path("v4_downstream", "paper_figures", "section3", "origins"))
_S3_DIR = str(data_path("v4_downstream", "paper_figures", "section3"))
import os, pandas as pd, numpy as np
from scipy.stats import fisher_exact
O = _ORIG_DIR
p = pd.read_csv(O + '/results/passport_916.tsv', sep='\t', dtype=str).fillna('')
c = pd.read_csv(O + '/results/carriers_passport.tsv', sep='\t', dtype=str).fillna('')
DROP = {'', 'not recorded', 'breeding line (no race recorded)', 'not recorded (H has race/country only)', 'conflicting records'}
out = []
for facet in ('race_class', 'region', 'improvement_class'):
    known = p[~p[facet].isin(DROP)]
    for (g, a), d in c.groupby(['gene', 'allele'], sort=False):
        car = set(d.line); k = known.assign(car=known.line.isin(car))
        nk = int(k.car.sum())
        for cat in sorted(k[facet].unique()):
            a11 = int((k.car & (k[facet] == cat)).sum()); a12 = nk - a11
            a21 = int((~k.car & (k[facet] == cat)).sum()); a22 = int((~k.car).sum()) - a21
            if a11 == 0: continue
            orr, pv = fisher_exact([[a11, a12], [a21, a22]])
            out.append(dict(facet=facet, gene=g, allele=a, category=cat, carriers_in_cat=a11, carriers_known=nk,
                            frac_carriers=round(a11 / nk, 3), frac_noncarriers=round(a21 / (a21 + a22), 3), odds_ratio=round(orr, 2), p=pv))
r = pd.DataFrame(out)
r['fdr_bh'] = np.nan
for f, idx in r.groupby('facet').groups.items():
    pv = r.loc[idx, 'p'].to_numpy(); o = np.argsort(pv); m = len(pv)
    q = np.minimum.accumulate((pv[o] * m / np.arange(1, m + 1))[::-1])[::-1]; qq = np.empty(m); qq[o] = np.minimum(q, 1)
    r.loc[idx, 'fdr_bh'] = qq
r['p'] = r.p.map(lambda x: f'{x:.2g}'); r['fdr_bh'] = r.fdr_bh.map(lambda x: f'{x:.2g}')
r.to_csv(O + '/results/enrichment.tsv', sep='\t', index=False)
print(r[(r.fdr_bh.astype(float) < 0.05) & (r.odds_ratio > 1)].to_string())
