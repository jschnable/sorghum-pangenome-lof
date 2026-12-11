#!/usr/bin/env python3
"""Assemble one passport row per panel line (916) with the source of every field, then join allele calls.

Sources, in priority order (field-level; the *_source column says which one was used):
  G  = GRIN-Global public accession page of the line itself (grin_raw/<PI>.html, fetched 2026-10-23)
  Gp = GRIN page of the preconverted (exotic) accession listed on a conversion line's page ("PI xxx (preconverted)"),
       or, for panel lines named SC####, the GRIN accession carrying identifier "SC ####" (converted) or
       "Pre SC ####" (preconverted progenitor; Pre SC and SC numbers are the same series - checked on SC 0233:
       PI 533746 (SC 0233) lists PI 248266 as preconverted, and PI 248266 carries "Pre SC 0233")
  H  = $SBDIV_PASSPORT_CSV (Genotype, Race, Country,
       Regions; lab metadata from the SbDiv paper; its own upstream source is not documented in the file)
Race is never inferred from accession names. GRIN 'Working group (Murty & Govil)' is reported but not converted to a race.
Outputs: results/passport_916.tsv, results/carriers_passport.tsv."""
import sys
from pathlib import Path
_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path  # noqa: E402
_ORIG_DIR = str(data_path("v4_downstream", "paper_figures", "section3", "origins"))
_S3_DIR = str(data_path("v4_downstream", "paper_figures", "section3"))
import os, re, pandas as pd, numpy as np
O = _ORIG_DIR
S3 = _S3_DIR
ind = pd.read_csv(S3 + '/results_v4/allele_indicators_916.tsv', sep='\t')
g = pd.read_csv(O + '/data/grin_passport_parsed.tsv', sep='\t', dtype=str).fillna('').set_index('accession')
h = pd.read_csv(os.environ.get('SBDIV_PASSPORT_CSV', str(data_path('v4_downstream', 'paper_figures', 'section3', 'origins', 'data', 'sbdiv_passport.csv'))), dtype=str).fillna('')
h = h.drop_duplicates('Genotype').set_index('Genotype')
sc = {}
if os.path.exists(O + '/data/sc_to_grin.tsv'):
    for l in open(O + '/data/sc_to_grin.tsv'):
        x = l.rstrip('\n').split('\t')
        hits = [y for y in x[1].split(',') if y]
        conv = [y.split(':')[0] for y in hits if y.endswith(':SC')]; pre = [y.split(':')[0] for y in hits if y.endswith(':preSC')]
        sc[x[0]] = (conv[0] if conv else '', pre[0] if pre else '')
names = pd.read_csv(O + '/data/panel_names_synonyms.tsv', sep='\t').set_index('canonical').names_in_field_data

def norm_country(c):
    c = c.strip().rstrip('.')
    if not c: return ''
    if 'United States' in c or c in ('USA', 'U.S.A.'): return 'United States'
    if ',' in c: c = c.split(',')[-1].strip()  # 'Andhra Pradesh, India' -> 'India' (GRIN state/province prefix)
    return {'S.Africa': 'South Africa', 'Zaire': 'Democratic Republic of the Congo', 'Congo (Kinshasa)': 'Democratic Republic of the Congo',
            'BurkinaFaso': 'Burkina Faso', 'Upper Volta': 'Burkina Faso', 'Cent.Afr.Rep.': 'Central African Republic', 'Cent.Afr.Rep': 'Central African Republic',
            'Bechuanaland': 'Botswana', 'No.Kordofan,Sudan': 'Sudan', 'Sudan"': 'Sudan', 'Rhodesia': 'Zimbabwe',
            'Southern Rhodesia': 'Zimbabwe', 'Swaziland': 'Eswatini', 'FrenchEquatorial': 'French Equatorial Africa',
            'Tanganyika': 'Tanzania', 'Dahomey': 'Benin', 'Burma': 'Myanmar', 'Ivory Coast': "Cote d'Ivoire",
            'Breeding-line': '', 'Unknown': '', 'Africa': ''}.get(c, c)
REGION_LISTS = {
    'West Africa': ['Nigeria', 'Mali', 'Senegal', 'Niger', 'Burkina Faso', 'Ghana', 'Gambia', 'Togo', 'Benin', 'Guinea', 'Sierra Leone', "Cote d'Ivoire", 'Mauritania'],
    'Central Africa': ['Chad', 'Cameroon', 'Central African Republic', 'Democratic Republic of the Congo', 'French Equatorial Africa', 'Congo', 'Gabon'],
    'Sudan / Ethiopia / Horn': ['Sudan', 'Ethiopia', 'Eritrea', 'Somalia', 'Djibouti', 'South Sudan'],
    'East Africa (Uganda/Kenya/Tanzania)': ['Uganda', 'Kenya', 'Tanzania', 'Rwanda', 'Burundi'],
    'Southern Africa': ['South Africa', 'Zimbabwe', 'Zambia', 'Malawi', 'Mozambique', 'Botswana', 'Lesotho', 'Eswatini', 'Namibia', 'Angola', 'Madagascar'],
    'North Africa / Middle East': ['Egypt', 'Israel', 'Yemen', 'Saudi Arabia', 'Iraq', 'Iran', 'Syria', 'Turkey', 'Lebanon', 'Morocco', 'Algeria', 'Tunisia', 'Libya', 'Oman'],
    'South Asia': ['India', 'Pakistan', 'Sri Lanka', 'Bangladesh', 'Nepal', 'Afghanistan', 'Myanmar'],
    'East Asia': ['China', 'Japan', 'Korea', 'South Korea', 'North Korea', 'Taiwan', 'Mongolia', 'Thailand', 'Vietnam', 'Philippines', 'Indonesia'],
    'Americas': ['United States', 'Mexico', 'Brazil', 'Venezuela', 'Guatemala', 'Honduras', 'Argentina', 'Nicaragua', 'El Salvador', 'Colombia', 'Haiti', 'Puerto Rico', 'Cuba', 'Uruguay', 'Paraguay', 'Bolivia', 'Peru', 'Ecuador', 'Chile', 'Canada'],
    'Europe / Oceania': ['France', 'Italy', 'Spain', 'Hungary', 'Russia', 'Ukraine', 'Australia', 'Germany']}
REGION = {c: r for r, cs in REGION_LISTS.items() for c in cs}
def race_norm(v):
    """GRIN HdW value(s) like '03 - Caudatum | 04 - Kafir' -> (label, class)."""
    vals = [x.split(' - ', 1)[-1].strip() for x in v.split(' | ') if x.strip()]
    vals = [x for x in vals if x.lower() not in ('unknown', '')]
    if not vals: return '', ''
    if len(set(vals)) > 1: return ' | '.join(vals), 'conflicting records'
    v = vals[0].lower(); return v, ('intermediate' if ('-' in v or v == 'mixed') else v)

rows = []
for line in ind.line:
    r = dict(line=line, names=names.get(line, ''))
    own = line if line in g.index else ''
    if line.startswith('SC') and line in sc:
        conv, pre = sc[line]; own = conv if conv in g.index else ''
        r['sc_grin_converted'], r['sc_grin_preconverted'] = conv, pre
        prec = pre
    else:
        prec = g.loc[own, 'grin_preconverted'].split(';')[0].replace(' ', '') if own else ''
    r['grin_accession'] = own; r['grin_preconverted_accession'] = prec
    G = g.loc[own] if own else None
    P = g.loc[prec] if prec in g.index else None
    for k in ('grin_top_name', 'grin_origin_type', 'grin_improvement_status', 'grin_groups', 'grin_SAP', 'grin_SC', 'grin_IS',
              'grin_pedigree', 'grin_narrative', 'grin_working_group_MG', 'grin_pericarp_color', 'grin_source_history'):
        r[k] = G[k] if G is not None else ''
    # race
    race = cls = src = ''
    for S, tag in ((G, 'G'), (P, 'Gp')):
        if S is not None and S.grin_race_HdW:
            race, cls = race_norm(S.grin_race_HdW)
            if race: src = f'{tag}: GRIN Race (Harlan & de Wet 1972) = {S.grin_race_HdW}'; break
    r['race_H'] = h.loc[line, 'Race'] if line in h.index else ''
    if not race and r['race_H'] and r['race_H'] not in ('Race',):
        race = r['race_H'].lower(); src = 'H: SbDiv metadata file (upstream source undocumented)'
        cls = {'mixed': 'intermediate', 'others': 'other', 'breeding-lines': 'breeding line (no race recorded)'}.get(race, race)
    r['race'], r['race_class'], r['race_source'] = race, cls or 'not recorded', src
    # country
    ctry = csrc = ''
    for S, tag in ((G, 'G'), (P, 'Gp')):
        if S is None: continue
        conv_page = 'Conversion Program' in S.grin_source_history or 'SC Sorghum Conversion' in S.grin_names
        if conv_page and S.grin_origin_type != 'Collected':
            pass  # converted line whose GRIN origin is the converting program (Texas/Puerto Rico), not where the exotic came from
        elif S.grin_origin_type in ('Collected', 'Developed', 'Donated') and S.grin_origin_country:
            ctry = norm_country(S.grin_origin_country); csrc = f'{tag}: GRIN Origin ({S.grin_origin_type}) = {S.grin_origin_country}'
        if not ctry and S.grin_collected_country_in_history:
            ctry = norm_country(S.grin_collected_country_in_history); csrc = f'{tag}: GRIN source history "Collected {S.grin_collected_country_in_history}"'
        if ctry: break
    r['country_H'] = h.loc[line, 'Country'] if line in h.index else ''
    if not ctry and norm_country(r['country_H']):
        ctry = norm_country(r['country_H']); csrc = 'H: SbDiv metadata file'
    r['country'], r['country_source'] = ctry, csrc
    r['region'] = REGION.get(ctry, 'not recorded' if not ctry else 'other')
    # status / program
    text = ' '.join(str(r[k]) for k in ('grin_groups', 'grin_pedigree', 'grin_narrative', 'grin_source_history', 'grin_SC'))
    conv = bool(re.search(r'Conversion Program|Martin B line|R ?TX 412|SC Sorghum Conversion', text)) or bool(r.get('grin_SC')) and 'C' in str(r.get('grin_IS'))
    if line.startswith('SC') and not own: conv = True  # panel SC#### = Sorghum Conversion line by name series
    otype = r['grin_origin_type']
    if conv: st, ssrc = 'SC conversion line (exotic converted by TAES/USDA)', 'G' if own else ('SC series name; progenitor Gp' if prec else 'SC series name only')
    elif otype == 'Developed' or r['grin_improvement_status'] in ('Cultivar', 'Breeding material') or r['race_H'] == 'Breeding-lines':
        st, ssrc = 'breeding line / cultivar', 'G' if own else 'H'
    elif own and (otype == 'Collected' or 'Landrace' in r['grin_improvement_status']):
        st, ssrc = 'landrace / collected accession', 'G'
    elif r['race_H'] or r['country_H']:
        st, ssrc = 'not recorded (H has race/country only)', 'H'
    else: st, ssrc = 'not recorded', ''
    r['improvement_class'], r['improvement_source'] = st, ssrc
    r['developed_in_US'] = 'United States' in (G.grin_origin_country if G is not None else '') and otype in ('Developed', 'Donated')
    rows.append(r)
p = pd.DataFrame(rows)
p = p.merge(ind, on='line')
p.to_csv(O + '/results/passport_916.tsv', sep='\t', index=False)
# long carrier table
AL = [('Y1', 'y1-ww', p.y1_class_v2 == 'y1ww'), ('Y1', 'Copia exon-3 ins', p.y1_class_v2 == 'copia'),
      ('Y1', 'RTx430 haplotype', p.y1_class_v2 == 'rtx430'), ('Y1', 'acc41del', p.y1_class_v2 == 'acc41del'),
      ('Y1', 'ins7759', p.y1_class_v2 == 'ins7759'), ('SbLAC14', 'Q216*', p.lac14_Q216 == 1), ('SbLAC14', 'Q199*', p.lac14_Q199 == 1),
      ('SbLAC14', 'W102*', p.lac14_W102 == 1), ('SbLAC14', 'A250fs', p.lac14_A250fs == 1),
      ('SbLAC14', 'ins12kb exon 2', p.lac14_ins12kb == 1), ('SbLAC14', 'K514*', p.lac14_K514 == 1), ('SbLAC14', 'Q459*', p.lac14_Q459 == 1)]
c = []
for gname, a, m in AL:
    x = p[m].copy(); x.insert(0, 'allele', a); x.insert(0, 'gene', gname); c.append(x)
c = pd.concat(c)
c[['gene', 'allele', 'line', 'names', 'grin_accession', 'grin_preconverted_accession', 'grin_top_name', 'country', 'country_source', 'region',
   'race', 'race_class', 'race_source', 'improvement_class', 'improvement_source', 'grin_pedigree', 'grin_working_group_MG',
   'grin_pericarp_color', 'race_H', 'country_H']].to_csv(O + '/results/carriers_passport.tsv', sep='\t', index=False)
print(p.race_class.value_counts().to_string()); print(p.improvement_class.value_counts().to_string()); print((p.country == '').sum(), 'no country')
