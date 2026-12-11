#!/usr/bin/env python3
"""Per-line Y1 / SbLAC14 allele indicator table (allele_indicators_<n>.tsv).
The "allele calls" block below is copied verbatim from paper_figures/section3/scripts/pooled_lof_gemma.py (which wrote
results/allele_indicators_925.tsv before running GEMMA); only the input/output paths are arguments here. GEMMA parts not copied.
Note the curated fill kept from v3: lac14_Q199 = PI656086 only (private Q199*, k-mer gap + 1 RNA read; lac_fill.py / README).
Usage: build_indicators.py y1_allele_calls_v2.tsv q216_filled_calls.tsv lesion_kmer_typing.tsv out.tsv"""
import sys, numpy as np
Y1CALLS, LACQ, LACLES, OUTF = sys.argv[1:5]

# ---------------- allele calls ----------------
y1 = [l.rstrip('\n').split('\t') for l in open(Y1CALLS)]
h = y1[0]; y1 = [dict(zip(h, r)) for r in y1[1:]]
LINES = [r['line'] for r in y1]
IDX = {s: i for i, s in enumerate(LINES)}
Y1CLS = np.array([r['class_v2'] for r in y1])
Y1LIKE = np.array([r['class'] == 'ambiguous' and r['class_v2'] == 'y1ww' for r in y1])
Y1LOF = ['y1ww', 'copia', 'rtx430', 'acc41del', 'ins7759']        # cumulative order requested
Y1LAB = {'y1ww': 'y1-ww', 'copia': 'Copia', 'rtx430': 'RTx430', 'acc41del': 'acc41del', 'ins7759': 'ins7759'}

lq = [l.rstrip('\n').split('\t') for l in open(LACQ)]
hq = lq[0]; lq = {r[0]: dict(zip(hq, r)) for r in lq[1:]}
assert set(lq) == set(LINES)
LAC = {k: np.zeros(len(LINES), bool) for k in ['Q216', 'W102', 'Q459', 'A250fs', 'K514', 'ins12kb', 'Q199']}
for s, r in lq.items():
    if r['filled'] == '2.0': LAC['Q216'][IDX[s]] = True
LAC['Q199'][IDX['PI656086']] = True
LESMAP = {'PI297155_W102*': 'W102', 'PI574398_Q459*': 'Q459', 'PI534133_del1@cds748': 'A250fs',
          'PI329501_K514*': 'K514', 'Ji2731_ins12043@cds1431': 'ins12kb'}
for l in list(open(LACLES))[1:]:
    t = l.rstrip('\n').split('\t')
    for key, nm in LESMAP.items():
        if t[0] == 'K:G236000_' + key:
            for s in t[5].split(','):
                if s in IDX: LAC[nm][IDX[s]] = True
LACORD = ['Q216', 'W102', 'Q459', 'A250fs', 'K514', 'ins12kb', 'Q199']   # by carrier count; Q199 (post hoc, 1 line) last
LACLAB = {'Q216': 'Q216*', 'W102': 'W102*', 'Q459': 'Q459*', 'A250fs': 'A250fs', 'K514': 'K514*', 'ins12kb': '12-kb ins', 'Q199': 'Q199*'}
LACANY = np.any([LAC[k] for k in LACORD], axis=0)

# per-line allele table (for figures / provenance)
with open(OUTF, 'w') as g:
    g.write('line\ty1_class_v2\ty1ww_like\ty1_anyLoF\t' + '\t'.join('lac14_' + k for k in LACORD) + '\tlac14_anyLoF\n')
    for i, s in enumerate(LINES):
        g.write(f"{s}\t{Y1CLS[i]}\t{int(Y1LIKE[i])}\t{int(Y1CLS[i] in Y1LOF)}\t" + '\t'.join(str(int(LAC[k][i])) for k in LACORD) + f"\t{int(LACANY[i])}\n")

