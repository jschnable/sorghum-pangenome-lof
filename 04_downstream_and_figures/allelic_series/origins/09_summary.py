#!/usr/bin/env python3
"""One row per allele: carriers, passport composition (with missingness), core-haplotype structure and relative age.
Inputs: results/carriers_passport.tsv, results/haplotype_summary.tsv, results/allele_age.tsv,
results/core_cluster_differences.tsv. Output: results/allele_origin_summary.tsv"""
import sys
from pathlib import Path
_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path  # noqa: E402
_ORIG_DIR = str(data_path("v4_downstream", "paper_figures", "section3", "origins"))
_S3_DIR = str(data_path("v4_downstream", "paper_figures", "section3"))
import os, pandas as pd
O = _ORIG_DIR
c = pd.read_csv(O + '/results/carriers_passport.tsv', sep='\t', dtype=str).fillna('')
h = pd.read_csv(O + '/results/haplotype_summary.tsv', sep='\t').set_index(['gene', 'allele'])
a = pd.read_csv(O + '/results/allele_age.tsv', sep='\t').set_index(['gene', 'allele'])
ASM = {'y1-ww': 'BTx623 and other y1-ww assemblies', 'ins7759': 'PI329250 (ADAR, Ethiopia)', 'acc41del': 'none',
       'Q216*': 'PI154844 (Grassl, Uganda), PI154987 (S.A. 1, Eswatini), Grassl', 'W102*': 'PI297155 (IS 13633, Uganda; GRIN race kafir)',
       'A250fs': 'PI534133 (Ethiopia, SC 35)', 'ins12kb exon 2': 'Ji2731 (China)', 'K514*': 'PI329501 (IS 11257, Ethiopia)',
       'Q459*': "PI574398 ('PHA651', Pioneer, US)", 'Q199*': 'none'}
NOREC = {'not recorded', 'breeding line (no race recorded)'}
rows = []
for (g, al), d in c.groupby(['gene', 'allele'], sort=False):
    def top(col, drop):
        v = d[~d[col].isin(drop)][col].value_counts()
        return '; '.join(f'{k} {n}' for k, n in v.head(5).items())
    r = dict(gene=g, allele=al, n_carriers=len(d),
             countries=top('country', {''}), n_country_missing=int((d.country == '').sum()),
             regions=top('region', {'not recorded', ''}),
             races=top('race_class', NOREC), n_race_missing=int(d.race_class.isin(NOREC).sum()),
             improvement=top('improvement_class', {''}),
             named_breeding_lines='; '.join(d[d.improvement_class.str.startswith('breeding')].grin_top_name.str.strip("'").head(12)),
             source_assemblies=ASM.get(al, ''))
    if (g, al) in h.index:
        x = h.loc[(g, al)]
        r.update(core_clusters=int(x.n_core_clusters), main_core_frac=x.main_cluster_frac,
                 noncarriers_on_main_core=f'{int(x.noncarriers_matching_main_core_n)} ({x.noncarriers_matching_main_core_frac:.1%})',
                 carrier_pair_shared_Mb=x.carrier_pair_shared_Mb_median, noncarrier_pair_shared_Mb=x.noncarrier_pair_shared_Mb_median)
    if (g, al) in a.index:
        y = a.loc[(g, al)]
        r.update(median_haplotype_Mb=y.median_total_extent_Mb, relative_age_index=y.relative_age_index,
                 approx_generations=f'{y.gen_r1p5_F0p9:.0f} (range {y.gen_range_low:.0f}-{y.gen_range_high:.0f})')
    rows.append(r)
pd.DataFrame(rows).to_csv(O + '/results/allele_origin_summary.tsv', sep='\t', index=False)
print(pd.DataFrame(rows).drop(columns=['named_breeding_lines']).to_string())
