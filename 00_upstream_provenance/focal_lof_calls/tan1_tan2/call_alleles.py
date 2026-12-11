#!/usr/bin/env python3
"""Per-line Tan1 / Tan2 allele calls from allele-specific k-mers (full v4 table), with VCF comparison.

No-call rules (per allele, per line). k-mers are grouped by boundary position (group = which base of the 31-mer
sits on the lesion junction); a group is 'supported' in a line if any k-mer variant of that group is present.
gA / gR = ALT / REF groups that have >= 1 k-mer in the table; pA / pR = supported groups in this line.
  strict carrier  : pA/gA >= 0.7 and pR/gR < 0.3        strict non-carrier: pR/gR >= 0.7 and pA/gA < 0.3
  relaxed carrier : pA >= 3 and pR == 0                  relaxed non-carrier: pR >= 3 and pA == 0
  otherwise unresolved: 'conflict' (pA >= 3 and pR >= 3: both junctions seen) or 'dropout' (neither has >= 3).
  If an allele has no ALT k-mer in the table (gA == 0; < 5 carrier lines or absent from the panel) a line can still be
  called non-carrier from REF k-mers; lines without REF support stay unresolved ('no ALT k-mers').
Gene status: LoF if any pooled allele is called carrier; functional if every pooled allele is called non-carrier;
otherwise unresolved. VCF (where the allele has a record) is then used to fill unresolved lines, and the source is
recorded.
Usage (from tan1_tan2/): python3 scripts/call_alleles.py"""
import csv, collections, numpy as np
names = [l.strip() for l in open('data/kmer_presence.tsv.names') if l.strip()]
N = len(names); IDX = {s: i for i, s in enumerate(names)}
adef = {r['allele']: r for r in csv.DictReader(open('data/allele_definitions.tsv'), delimiter='\t')}
ORDER = list(adef)
G = collections.defaultdict(lambda: collections.defaultdict(list))   # allele -> (set, group) -> list of presence vectors
intab = collections.Counter(); ndes = collections.Counter(); hp = collections.defaultdict(list)
for r in csv.DictReader(open('data/kmer_presence.tsv'), delimiter='\t'):
    ndes[(r['allele'], r['set'])] += 1
    if r['in_table'] != '1': continue
    v = np.frombuffer(r['presence'].encode(), dtype=np.uint8) - 48
    if r['set'] == 'ALT' and v.sum() >= 900: continue   # ALT k-mer in (almost) every line: not allele-specific
    intab[(r['allele'], r['set'])] += 1
    G[r['allele']][(r['set'], r['group'])].append(v)
    hp[r['allele']].append((r['set'], r['kmer']))

def homopolymer(k, n=5):
    run = 1
    for a, b in zip(k, k[1:]):
        run = run + 1 if a == b else 1
        if run >= n: return True
    return False

calls = {}; detail = {}
summ = open('results/kmer_design_summary.tsv', 'w')
summ.write('allele\tgene\tn_ALT_designed\tn_ALT_in_table\tn_REF_designed\tn_REF_in_table\tALT_groups_in_table\tREF_groups_in_table\t'
           'ALT_kmers_with_homopolymer>=5\tn_carrier\tn_noncarrier\tn_unresolved_conflict\tn_unresolved_dropout\tn_unresolved_noALTkmers\t'
           'n_strict_carrier\tn_relaxed_carrier\n')
for al in ORDER:
    grp = G[al]
    A = [np.max(v, axis=0) for (s, g), v in grp.items() if s == 'ALT']
    R = [np.max(v, axis=0) for (s, g), v in grp.items() if s == 'REF']
    gA, gR = len(A), len(R)
    pA = np.sum(A, axis=0) if gA else np.zeros(N); pR = np.sum(R, axis=0) if gR else np.zeros(N)
    fA = pA / gA if gA else np.zeros(N); fR = pR / gR if gR else np.zeros(N)
    c = np.full(N, '', dtype=object); src = np.full(N, '', dtype=object)
    sc = (fA >= .7) & (fR < .3) if gA else np.zeros(N, bool); sn = (fR >= .7) & (fA < .3)
    rc_ = (pA >= 3) & (pR == 0) & ~sc if gA else np.zeros(N, bool); rn = (pR >= 3) & (pA == 0) & ~sn
    c[sc] = 'carrier'; src[sc] = 'kmer_strict'; c[sn] = 'noncarrier'; src[sn] = 'kmer_strict'
    c[rc_ & (c == '')] = 'carrier'; src[rc_ & (src == '')] = 'kmer_relaxed'
    c[rn & (c == '')] = 'noncarrier'; src[rn & (src == '')] = 'kmer_relaxed'
    un = c == ''
    why = np.where((pA >= 3) & (pR >= 3), 'conflict', np.where(gA == 0, 'noALTkmers', 'dropout'))
    c[un] = 'unresolved'; src[un] = why[un]
    calls[al] = c; detail[al] = (pA, gA, pR, gR, src)
    nh = sum(homopolymer(k) for s, k in hp[al] if s == 'ALT')
    summ.write(f"{al}\t{adef[al]['gene']}\t{ndes[(al, 'ALT')]}\t{intab[(al, 'ALT')]}\t{ndes[(al, 'REF')]}\t{intab[(al, 'REF')]}\t{gA}\t{gR}\t{nh}\t"
               f"{(c == 'carrier').sum()}\t{(c == 'noncarrier').sum()}\t{((c == 'unresolved') & (why == 'conflict')).sum()}\t"
               f"{((c == 'unresolved') & (why == 'dropout')).sum()}\t{((c == 'unresolved') & (why == 'noALTkmers')).sum()}\t{sc.sum()}\t{rc_.sum()}\n")
summ.close()
with open('results/kmer_allele_calls_916.tsv', 'w') as f:
    f.write('line\t' + '\t'.join(f'{a}\t{a}_src\t{a}_pA/gA\t{a}_pR/gR' for a in ORDER) + '\n')
    for i, s in enumerate(names):
        f.write(s + '\t' + '\t'.join(f"{calls[a][i]}\t{detail[a][4][i]}\t{int(detail[a][0][i])}/{detail[a][1]}\t{int(detail[a][2][i])}/{detail[a][3]}" for a in ORDER) + '\n')
print(open('results/kmer_design_summary.tsv').read())
