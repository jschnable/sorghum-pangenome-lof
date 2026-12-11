#!/usr/bin/env python3
"""Parse cached GRIN-Global public accession pages (grin_raw/PI*.html; fetched by 01_fetch_grin.sh / 01b_resolve_sc.py,
2026-10-23) into one row per accession: data/grin_passport_parsed.tsv. All fields are copied verbatim from GRIN; no
inference. Race = GRIN observation descriptor 'Race (Harlan & de Wet, 1972)'; working group = 'Working group (Murty &
Govil)'. Multiple distinct observed values are joined with ' | '."""
import sys
from pathlib import Path
_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path  # noqa: E402
_ORIG_DIR = str(data_path("v4_downstream", "paper_figures", "section3", "origins"))
_S3_DIR = str(data_path("v4_downstream", "paper_figures", "section3"))
import re, html, glob, os, pandas as pd
O = _ORIG_DIR
def clean(s):
    s = re.sub(r'<script.*?</script>', ' ', s, flags=re.S); s = re.sub(r'<style.*?</style>', ' ', s, flags=re.S)
    s = re.sub(r'<[^>]+>', ' ', s); return html.unescape(re.sub(r'\s+', ' ', s)).strip()
def g(p, t):
    m = re.search(p, t); return m.group(1).strip() if m else ''
rows = []
for f in sorted(glob.glob(O + '/grin_raw/PI*.html')):
    raw = open(f, errors='replace').read()
    if 'Details for:' not in raw: continue
    t = clean(raw)
    core = t[t.find('Core Passport Data'):]
    obs = {}
    for r in re.findall(r'<tr.*?</tr>', raw, flags=re.S):
        c = [clean(x) for x in re.findall(r'<td.*?</td>', r, flags=re.S)]
        if len(c) >= 4 and c[0] in ('TAXONOMIC', 'MORPHOLOGY'):
            key = c[1].split('">')[-1]
            obs.setdefault(key, [])
            if c[3] not in obs[key]: obs[key].append(c[3])
    ped = ''
    i = raw.find('id="pedigree"')
    if i >= 0:
        p = clean(raw[i:i + 20000]); p = re.split(r'Material Transfer Agreement|Intellectual Property Rights', p)[0]
        ped = p.replace('id="pedigree">', '').replace('Pedigree', '', 1).strip()
    ipr = g(r'(U\.S\. Plant Variety Protection PVP \d+.*?Applicant: .*?) Date filed', t)
    names = g(r'Accession Names and Identifiers (.*?) Narrative', core) or g(r'Accession Names and Identifiers (.*?) Sorghum bicolor \(L\.\) Moench subspp', core)
    acc = os.path.basename(f)[:-5]
    rows.append(dict(
        accession=acc,
        grin_top_name=g(r'(?:Top Name|Cultivar): (.*?) Origin:', core),
        grin_taxon=g(r'Taxonomy: (.*?) (?:Top Name|Cultivar)', core),
        grin_origin_type=g(r'Origin: (\w+)', core),
        grin_origin_country=g(r'Origin: \w+ – (.*?) Maintained:', core),
        grin_improvement_status=g(r'Improvement Status: (.*?) Form Received', core),
        grin_received=g(r'Received by NPGS: (\d+ \w+ \d{4})', core),
        grin_source_history=g(r'Source History (.*?) (?:Accession Group|Accession Names)', core)[:600],
        grin_collected_country_in_history=g(r'Collected (?:[^.]*?\d{4}\. )?([A-Z][A-Za-z ,\'-]+?)(?: Locality| Collector| Developed| Donated| Donor|\.|$)', g(r'Source History (.*?) (?:Accession Group|Accession Names)', core)),
        grin_groups=';'.join(sorted(set(re.findall(r'Group name: (.*?) Note:', core)))),
        grin_names=names[:600],
        grin_SC=';'.join(sorted(set(re.findall(r'\bSC \d{3,4}\b(?= Type)', names)))),
        grin_IS=';'.join(sorted(set(re.findall(r'\bIS \d+C?\b', names)))),
        grin_SAP=';'.join(sorted(set(re.findall(r'\bSAP-\d+\b', names)))),
        grin_preconverted=';'.join(sorted(set(re.findall(r'(PI \d+) \(preconverted\)', names)))),
        grin_narrative=g(r'Narrative (.*?) Sorghum bicolor \(L\.\) Moench subspp', core)[:600],
        grin_pedigree=ped[:600], grin_PVP=ipr[:300],
        grin_race_HdW=' | '.join(obs.get('Race', [])),
        grin_working_group_MG=' | '.join(obs.get('Working Group', [])),
        grin_pericarp_color=' | '.join(obs.get('Pericarp Color', [])),
        grin_kernel_color=' | '.join(obs.get('Kernel Color', [])),
        grin_testa=' | '.join(obs.get('Testa', []))))
pd.DataFrame(rows).to_csv(O + '/data/grin_passport_parsed.tsv', sep='\t', index=False)
print(len(rows))
