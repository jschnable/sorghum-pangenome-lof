#!/usr/bin/env python3
"""B-rev9-UTR: add the annotated BTx623 v5.1 primary-transcript span (UTR exons and UTR introns included) to every
BTx623-gene template unit, as u['btx623_tx'] = dict(chr, start0, end0, strand, cds_start0, cds_end0) (0-based, half-open,
forward strand), from comparative_v6 Sbicolor.models.tsv. Used only to extend the absence-genotyping marker region.
Usage: b02b_tx_span.py <templates_dir>   (rewrites templates.json.gz; the previous file is kept as templates.json.gz.pre_rev9)"""
import csv, gzip, json, os, sys
from pathlib import Path
import config as C

def main(d):
    d = Path(d); p = d / 'templates.json.gz'
    J = json.load(gzip.open(p))
    M = {r['gene']: r for r in csv.DictReader(open(C.A_DATA_LOCAL / 'Sbicolor.models.tsv'), delimiter='\t')}
    n = 0
    for u in J['units']:
        m = M.get(u['gene']) if u.get('gene_kind') == 'btx623_gene' else None
        if not m:
            continue
        ex = [tuple(map(int, x.split('-'))) for x in m['exons'].split(',')]
        cx = [tuple(map(int, x.split('-'))) for x in m['cds_exons'].split(',')]
        u['btx623_tx'] = dict(chr=m['chr'], start0=min(a for a, b in ex) - 1, end0=max(b for a, b in ex), strand=m['strand'],
                              cds_start0=min(a for a, b in cx) - 1, cds_end0=max(b for a, b in cx), transcript=m['transcript'])
        n += 1
    bak = d / 'templates.json.gz.pre_rev9'
    if not bak.exists():
        os.replace(p, bak)
    with gzip.open(str(p) + '.part', 'wt') as f:
        json.dump(J, f)
    os.replace(str(p) + '.part', p)
    print(n, 'units with a BTx623 transcript span of', len(J['units']))

if __name__ == '__main__':
    main(sys.argv[1])
