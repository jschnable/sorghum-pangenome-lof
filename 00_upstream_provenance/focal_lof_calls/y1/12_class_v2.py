#!/usr/bin/env python3
"""Refined Y1 classes (class_v2) and extra indicators from the per-line k-mer typing tables.

v3 had NO script for this step: results/y1_allele_calls_v2_925.tsv and data/extra_indicators.tsv were written ad hoc
(see y1_fourth_allele/README.md section 1). The rules below were reconstructed from the README and from the v3 tables, and
reproduce both v3 files byte-for-byte from the v3 inputs (checked with --suffix 925 on the v3 data, 2026-10-24):
  acc41del : acceptor_del junction_frac >= 0.5           (v3: carriers all 1.00; every other line <= 0.04)
  ins7759  : ins7759_left >= 0.5 and ins7759_right >= 0.5 (v3: carriers 1.00/1.00; every other line left 0.00)
  y1ww_like: class 'ambiguous', J_btx >= 0.5 and A < 0.5  (BTx623 y1-ww junction present, Y1-rr 1279-4500 mostly absent;
             v3: merged lines A <= 0.36; the two unmerged ambiguous J_btx = 1 lines have A = 0.90)
  precedence: acc41del, then ins7759, then y1ww_like, else the 01_alleles.py class.
Usage: 12_class_v2.py datadir resultsdir suffix   (reads datadir/{y1_alleles,acceptor_del,ins7759}_<suffix>.tsv)"""
import sys, pandas as pd
D, R, S = sys.argv[1], sys.argv[2], sys.argv[3]
a = pd.read_csv(f'{D}/y1_alleles_{S}.tsv', sep='\t', dtype=str)
acc = pd.read_csv(f'{D}/acceptor_del_{S}.tsv', sep='\t', dtype=str)
ins = pd.read_csv(f'{D}/ins7759_{S}.tsv', sep='\t', dtype=str)
assert list(a.line) == list(acc.line) == list(ins.line)
m = a.merge(acc[['line', 'junction_frac']], on='line').merge(ins[['line', 'ins7759_left', 'ins7759_right']], on='line')
f = lambda c: m[c].astype(float)
is_acc = f('junction_frac') >= 0.5
is_ins = (f('ins7759_left') >= 0.5) & (f('ins7759_right') >= 0.5)
is_like = (m['class'] == 'ambiguous') & (f('J_btx') >= 0.5) & (f('A') < 0.5)
v2 = m['class'].copy()
v2[is_like] = 'y1ww'; v2[is_ins] = 'ins7759'; v2[is_acc] = 'acc41del'
m['class_v2'] = v2
cols = ['line', 'class', 'class_v2', 'structure', 'copia', 'A', 'B', 'C', 'J_btx', 'junction_frac', 'ins7759_left', 'ins7759_right', 'rtx_d157']
m[cols].to_csv(f'{R}/y1_allele_calls_v2_{S}.tsv', sep='\t', index=False)
ex = pd.DataFrame({'line': m.line, 'acc41del': is_acc.astype(int), 'ins7759': is_ins.astype(int),
                   'y1ww_like': (is_like & ~is_acc & ~is_ins).astype(int)})
ex.to_csv(f'{D}/extra_indicators_{S}.tsv', sep='\t', index=False)
print(pd.crosstab(m['class'], m['class_v2']))
print('acc41del', int(is_acc.sum()), 'ins7759', int(is_ins.sum()), 'y1ww_like', int(ex.y1ww_like.sum()))
