#!/usr/bin/env python3
"""Resolve panel SC#### lines to GRIN accessions. For each SC line: GRIN simple search for "SC 0NNN" (public
search form), fetch up to 6 candidate accession pages (cached in grin_raw/), and accept a candidate only if its
page lists the exact identifier "SC 0NNN" (or "SC NNN") in Group "SC Sorghum Conversion Master List".
Query is the quoted phrase; only Sorghum hits; top 3 candidates checked.
Output: data/sc_to_grin.tsv (sc_line, matched accession(s), candidate list)."""
import sys
from pathlib import Path
_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path  # noqa: E402
_ORIG_DIR = str(data_path("v4_downstream", "paper_figures", "section3", "origins"))
_S3_DIR = str(data_path("v4_downstream", "paper_figures", "section3"))
import re, sys, os, time, html, subprocess
sys.path.insert(0, os.path.dirname(__file__))
from grin_search import search
O = _ORIG_DIR
lines = [l.strip() for l in open(O + '/data/panel_925.txt') if l.startswith('SC')]
out = open(O + '/data/sc_to_grin.tsv', 'a')
done = set(l.split('\t')[0] for l in open(O + '/data/sc_to_grin.tsv')) if os.path.getsize(O + '/data/sc_to_grin.tsv') else set()
for sc in lines:
    if sc in done: continue
    n = int(sc[2:]); q = f'"SC {n:04d}"'
    try: r = search(q)
    except Exception as e: print(sc, 'ERR', e); continue
    cands = []
    for row in re.findall(r'<tr.*?</tr>', r, flags=re.S):
        c = [html.unescape(re.sub(r'<[^>]+>', '', x)).strip() for x in re.findall(r'<td.*?</td>', row, flags=re.S)]
        if len(c) > 3 and re.match(r'^PI \d+', c[1]) and 'Sorghum' in c[3]: cands.append(c[1].replace(' ', ''))
    hits = []
    for pi in cands[:3]:
        f = f'{O}/grin_raw/{pi}.html'
        if not os.path.exists(f) or os.path.getsize(f) == 0:
            subprocess.run(['curl', '-sL', '-m', '60', '-A', 'Mozilla/5.0 (research lookup; Schnable lab)',
                            f'https://npgsweb.ars-grin.gov/gringlobal/accessiondetail?accid=PI+{pi[2:]}', '-o', f]); time.sleep(1)
        t = re.sub(r'<[^>]+>', ' ', open(f).read()); t = html.unescape(re.sub(r'\s+', ' ', t))
        m = re.search(rf'\bSC 0*{n}(?:-\d+)? Type: [^.]{{0,60}}?Group: (SC Sorghum Conversion|Pre SC)', t)
        if m: hits.append(pi + (':preSC' if m.group(1) == 'Pre SC' else ':SC'))
    out.write(f'{sc}\t{",".join(hits)}\t{",".join(cands)}\n'); out.flush()
    print(sc, hits, flush=True); time.sleep(1)
