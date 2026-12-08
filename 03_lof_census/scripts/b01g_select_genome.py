#!/usr/bin/env python3
"""Genome-wide unit list per SPEC_B (Revisions 1-4): every A row with an ancestral model (matches, disrupted,
model_uncertain) and every outgroup_anchored_missing_in_btx623 row except no_projected_interval. Benchmark genes are
marked (same list as the pilot) so the benchmark report can be generated from the genome-wide outputs.
Writes genome/genome_genes.tsv in the pilot_genes.tsv format (id, kind, a_status, stratum, benchmark).
"""
import argparse
import csv
import collections
from pathlib import Path
import config as C
from common import write_tsv

BENCH = {
    'Sobic.001G398100': 'Y1', 'Sobic.004G280800': 'Tan1', 'Sobic.002G076600': 'Tan2',
    'Sobic.004G236000': 'SbLAC14', 'Sobic.004G200744': 'F3H_array', 'Sobic.004G200833': 'F3H_array',
    'Sobic.004G200788': 'F3H_array', 'Sobic.004G200900': 'F3H_array', 'Sobic.004G201100': 'F3H_array',
    'Sobic.002G190200': 'chr2_190200', 'Sobic.002G190400': 'chr2_190400'}

def main(out_path=None, a_dir=None):
    A = Path(a_dir).resolve() if a_dir else C.A_LOCAL
    a = list(csv.DictReader(open(A / 'ancestral_structure.tsv'), delimiter='\t'))
    truth = {r['gene_id'] for r in csv.DictReader(open(C.V5_LOCAL / 'benchmark/truth_alleles.tsv'), delimiter='\t')}
    bench = dict(BENCH); [bench.setdefault(g, 'truth_set') for g in truth]
    rows = []
    for r in sorted(a, key=lambda r: r['gene']):
        rows.append(dict(id=r['gene'], kind='btx623_gene', a_status=r['btx623_model_status'], stratum='genome_' + r['btx623_model_status'], benchmark=bench.get(r['gene'], '')))
    seen = {r['gene'] for r in a}
    for g, why in sorted(bench.items()):
        if g not in seen:
            rows.append(dict(id=g, kind='not_in_A', a_status='no_A_row', stratum='benchmark_not_testable', benchmark=why))
    for r in sorted(csv.DictReader(open(A / 'outgroup_anchored_missing_in_btx623.tsv'), delimiter='\t'), key=lambda r: r['model_id']):
        if r['category'] == 'no_projected_interval':
            continue
        rows.append(dict(id=r['model_id'], kind='missing_in_btx623', a_status=r['category'], stratum='genome_missing:' + r['category'].split('(')[0], benchmark=''))
    out = C.output(out_path) if out_path else C.output(C.ROOT / 'genome' / 'genome_genes.tsv')
    out.parent.mkdir(parents=True, exist_ok=True)
    write_tsv(out, rows, ['id', 'kind', 'a_status', 'stratum', 'benchmark'])
    print(len(rows), collections.Counter(r['stratum'] for r in rows))

def baseline(a_dir=None):
    # BL-1 (James 2026-10-28): every BTx623 v5.1 gene (gene_support.tsv), judged against its own BTx623 model by b02
    A = Path(a_dir).resolve() if a_dir else C.A_LOCAL
    rows = [dict(id=r['gene'], kind='btx623_baseline', a_status='btx623_baseline', stratum='btx623_baseline:' + r['tier'], benchmark='')
            for r in sorted(csv.DictReader(open(A / 'gene_support.tsv'), delimiter='\t'), key=lambda r: r['gene'])]
    out = C.output(C.ROOT / 'genome'); out.mkdir(exist_ok=True)
    write_tsv(out / 'btx623_baseline_genes.tsv', rows, ['id', 'kind', 'a_status', 'stratum', 'benchmark'])
    print(len(rows), collections.Counter(r['stratum'] for r in rows))

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--btx623-baseline', action='store_true')
    ap.add_argument('--out')
    ap.add_argument('--a-dir', help='Optional Workflow A release directory (defaults to config.A_LOCAL)')
    x = ap.parse_args()
    if x.btx623_baseline:
        baseline(x.a_dir)
    else:
        main(x.out, x.a_dir)
