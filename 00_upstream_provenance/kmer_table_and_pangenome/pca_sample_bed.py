#!/usr/bin/env python3
"""Random sample of k-mers passing the MAF filter, written as PLINK BED for the k-mer PCA.

Replaces `kmers_table_to_bed --maf 0.05 --mac 5 -b 650000000` (all passing k-mers in one BED,
~140 GB) followed by `plink --thin-count 1000000`: k-mers with ceil(n*maf) <= presence <= n -
ceil(n*maf) are kept with probability P (Bernoulli, fixed seed) so that slightly more than the
target remain; plink --thin-count then takes exactly 1,000,000 of them. Encoding as in
kmers_table_to_bed: present = 11 (hom A2), absent = 00 (hom A1), SNP-major.
Usage: pca_sample_bed.py <table prefix> <out prefix> <keep probability> <seed>"""
import sys, math
import numpy as np
prefix, out, prob, seed = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
names = [l.strip() for l in open(prefix + '.names') if l.strip()]
n = len(names); mc = math.ceil(n * 0.05)
rng = np.random.default_rng(seed)
with open(prefix + '.table', 'rb') as f, open(out + '.bed', 'wb') as bed, open(out + '.bim', 'w') as bim:
    f.read(4); assert int(np.frombuffer(f.read(8), '<u8')[0]) == n; f.read(4)
    W = (n + 63) // 64; REC = 1 + W
    bed.write(bytes([0x6c, 0x1b, 0x01]))
    nb = (n + 3) // 4; kept = 0; passing = 0; row = 0
    while True:
        buf = np.fromfile(f, dtype='<u8', count=(1 << 20) * REC)
        if buf.size == 0: break
        rec = buf.reshape(-1, REC)
        bits = np.unpackbits(np.ascontiguousarray(rec[:, 1:]).view(np.uint8), axis=1, bitorder='little')[:, :n]
        pc = bits.sum(1)
        ok = (pc >= mc) & (pc <= n - mc); passing += int(ok.sum())
        sel = np.where(ok & (rng.random(len(rec)) < prob))[0]
        if len(sel):
            g = np.zeros((len(sel), nb * 4), np.uint8)
            g[:, :n] = bits[sel] * 3                      # 2-bit code 11 = present, 00 = absent
            g = g.reshape(len(sel), nb, 4)
            packed = (g[:, :, 0] | (g[:, :, 1] << 2) | (g[:, :, 2] << 4) | (g[:, :, 3] << 6)).astype(np.uint8)
            bed.write(packed.tobytes())
            for j, i in enumerate(sel):   # bp = sampled rank: table rows exceed plink's 2^31 bp limit
                bim.write('0\tk%d\t0\t%d\tA\tT\n' % (row + i, kept + j + 1))
            kept += len(sel)
        row += len(rec)
with open(out + '.fam', 'w') as fam:
    for s in names: fam.write('%s %s 0 0 0 -9\n' % (s, s))
print('rows %d, passing MAF %d, sampled %d' % (row, passing, kept))
