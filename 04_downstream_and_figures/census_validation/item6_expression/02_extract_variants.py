#!/usr/bin/env python3
"""Extract v4 VCF variants in census gene spans +-10 kb (BTx623 v5.1) for the 659 expression lines and annotate each
variant's relation to the gene(s) it overlaps: intronic / utr / synonymous / missense / other_coding / flank.
Kept: biallelic, called in >= 50% of the 659 lines, minor homozygous-line count >= 3 (hets = 0.5 dosage, as in the
paper pipeline).
Stores unique variants once in compact int8 encoding (0=0.0, 1=0.5, 2=1.0, -1=missing) with per-gene index mapping
(var_idx, gene, cls) -> ~15x smaller uncompressed RAM than duplicated float32 rows."""
import bisect
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
import pandas as pd

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import VCF_916, data_path

O = str(data_path('v5_downstream', 'lof_census_results', 'item6_expression'))
VCF = str(VCF_916)
MOD = str(data_path('comparative_v6', 'data', 'std'))

lines = list(np.load(f'{O}/data/expr.npz', allow_pickle=True)['lines'].astype(str))
rg = pd.read_csv(f'{O}/data/regions.tsv', sep='\t')
mods = pd.read_csv(f'{MOD}/Sbicolor.models.tsv', sep='\t').set_index('gene').loc[rg.gene]


def fasta(f):
    d = {}
    k = None
    with open(f) as fh:
        for line in fh:
            if line[0] == '>':
                k = line[1:].split()[0]
                d[k] = []
            else:
                d[k].append(line.strip())
    return {k: ''.join(v) for k, v in d.items()}


cds = fasta(f'{MOD}/Sbicolor.cds.fa')
CODE = dict(zip([a + b + c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'],
                'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRRRVVVVAAAADDEEGGGG'))
COMP = str.maketrans('ACGT', 'TGCA')

# per gene: exon intervals, cds intervals in transcript order with cumulative offsets
GI = {}
for g, r in mods.iterrows():
    ex = sorted(tuple(map(int, e.split('-'))) for e in r.exons.split(','))
    cx = sorted(tuple(map(int, e.split('-'))) for e in str(r.cds_exons).split(',')) if isinstance(r.cds_exons, str) else []
    cxo = cx[::-1] if r.strand == '-' else cx
    off = []
    acc = 0
    for a, b in cxo:
        off.append(acc)
        acc += b - a + 1
    GI[g] = (str(r.chr), int(r.gene_start), int(r.gene_end), r.strand, ex, cxo, off)


def classify(g, pos, ref, alt):
    c, gs, ge, st, ex, cxo, off = GI[g]
    if pos < gs or pos > ge:
        return 'flank'
    if not any(a <= pos <= b for a, b in ex):
        return 'intronic'
    for (a, b), o in zip(cxo, off):
        if a <= pos <= b:
            if len(ref) != 1 or len(alt) != 1:
                return 'other_coding'
            co = o + (pos - a if st == '+' else b - pos)
            s = cds.get(g)
            if s is None or co >= len(s):
                return 'other_coding'
            rb = ref if st == '+' else ref.translate(COMP)
            ab = alt if st == '+' else alt.translate(COMP)
            if s[co] != rb:
                return 'other_coding'
            k = co - co % 3
            codon = s[k:k + 3]
            if len(codon) < 3:
                return 'other_coding'
            mc = codon[:co % 3] + ab + codon[co % 3 + 1:]
            a1, a2 = CODE.get(codon, 'X'), CODE.get(mc, 'X')
            if a1 == 'X' or a2 == 'X':
                return 'other_coding'
            if a1 == a2:
                return 'synonymous'
            return 'stop_gained_snp' if a2 == '*' else ('stop_lost_snp' if a1 == '*' else 'missense')
    return 'utr'


bed = f'{O}/data/regions.bed'
rg[['chr', 'start', 'end']].assign(start=lambda d: d.start - 1).sort_values(['chr', 'start']).to_csv(
    bed, sep='\t', header=False, index=False
)
with open(f'{O}/data/expr_lines.txt', 'w') as fh:
    fh.write('\n'.join(lines) + '\n')

# Verify exact sample order from bcftools -S before extracting
hdr_proc = subprocess.run(
    ['bash', '-euo', 'pipefail', '-c', f'bcftools view -h -S {O}/data/expr_lines.txt {VCF} | tail -n 1'],
    capture_output=True, text=True, check=True,
)
hdr = hdr_proc.stdout.rstrip('\n').split('\t')[9:]
assert hdr == lines, 'bcftools -S sample order mismatch'
n_lines = len(lines)

# Per-chromosome sorted gene intervals + prefix max-end for fast lookup
byc = {}
for _, r in rg.iterrows():
    byc.setdefault(str(r.chr), []).append((int(r.start), int(r.end), r.gene))
byc_starts = {}
byc_maxend = {}
for ch, lst in byc.items():
    lst.sort()
    byc_starts[ch] = [x[0] for x in lst]
    me = []
    cur = -1
    for _, e, _ in lst:
        if e > cur:
            cur = e
        me.append(cur)
    byc_maxend[ch] = me

gmap = {'0/0': 0, '0|0': 0, '0/1': 1, '0|1': 1, '1|0': 1, '1/1': 2, '1|1': 2}
cmd = (
    f"set -o pipefail; bcftools view -R {bed} -S {O}/data/expr_lines.txt --force-samples -m2 -M2 {VCF} -Ou "
    f"| bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT[\\t%GT]\\n'"
)
proc = subprocess.Popen(['bash', '-c', cmd], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, bufsize=1 << 20)

G_uniq = []
ids_uniq = []
seen = set()
var_idx = []
vg = []
vc = []
n_rec = 0
min_called = 0.5 * n_lines

for line in proc.stdout:
    f = line.rstrip('\n').split('\t')
    n_rec += 1
    if len(f) != 4 + n_lines:
        raise ValueError(f'Expected {4 + n_lines} fields, got {len(f)} at record {n_rec}')
    vid = f'{f[0]}:{f[1]}:{f[2]}:{f[3]}'
    if vid in seen:
        continue
    seen.add(vid)
    row = [gmap.get(x, -1) for x in f[4:]]
    n_miss = row.count(-1)
    if (n_lines - n_miss) < min_called:
        continue
    n_ref = row.count(0)
    n_alt = row.count(2)
    if n_ref < 3 or n_alt < 3:
        continue
    ch = f[0]
    lst = byc.get(ch)
    if not lst:
        continue
    pos = int(f[1])
    hi = bisect.bisect_right(byc_starts[ch], pos)
    if hi == 0:
        continue
    me = byc_maxend[ch]
    matched = []
    for i in range(hi - 1, -1, -1):
        if me[i] < pos:
            break
        a, b, g = lst[i]
        if a <= pos <= b:
            matched.append(g)
    if not matched:
        continue
    ui = len(G_uniq)
    G_uniq.append(row)
    ids_uniq.append(vid)
    for g in matched:
        var_idx.append(ui)
        vg.append(g)
        vc.append(classify(g, pos, f[2], f[3]))

stderr_out = proc.stderr.read()
ret = proc.wait()
if ret != 0:
    raise RuntimeError(f'bcftools extraction failed (exit {ret}): {stderr_out.strip()}')

G_arr = np.array(G_uniq, dtype=np.int8) if G_uniq else np.empty((0, n_lines), dtype=np.int8)
out_path = f'{O}/data/variants.npz'
with tempfile.NamedTemporaryFile(dir=f'{O}/data', suffix='.npz', delete=False) as tf:
    tmp = tf.name
try:
    np.savez_compressed(
        tmp,
        G_int8=G_arr,
        ids_uniq=np.array(ids_uniq, dtype=object),
        var_idx=np.array(var_idx, dtype=np.int32),
        gene=np.array(vg),
        cls=np.array(vc),
        lines=np.array(lines),
        encoding=np.array('int8_compact_v2'),
    )
    os.replace(tmp, out_path)
finally:
    if os.path.exists(tmp):
        os.unlink(tmp)

print(f'records read {n_rec}, unique variants kept {len(ids_uniq)}, variant-gene rows {len(var_idx)}')
print(pd.Series(vc).value_counts().to_string())
