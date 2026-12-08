#!/usr/bin/env python3
"""Two-line recount test: compare recounted k-mer counts with the v4 table's presence bits (count >= 2, MAC >= 5).

usage: compare_to_table.py KMERDIR COUNTDIR SAMPLE COL
KMERDIR = the run's kmer/ dir (kmers.npy order, found.npy, presence_words.npy, control_index.npy, absence_index.npy).
"""
import json, sys
import numpy as np

kd, cd, sample, col = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
c = np.fromfile(f'{cd}/{sample}.bin', dtype=np.uint8)
found = np.load(f'{kd}/found.npy').astype(bool)
words = np.load(f'{kd}/presence_words.npy', mmap_mode='r')
assert len(c) == len(found) == words.shape[0], (len(c), len(found), words.shape)
w = np.asarray(words[:, col // 64]) if words.ndim == 2 else None
tab = ((w >> np.uint64(col % 64)) & np.uint64(1)).astype(bool)
nka = len(found) - len(np.load(f'{kd}/control_index.npy'))   # assay + absence keys precede the controls
info = json.load(open(f'{cd}/{sample}.json'))
print(sample, 'col', col, json.dumps(info))
for name, sel in (('all', np.ones(len(c), bool)), ('assay+absence', np.arange(len(c)) < nka), ('controls', np.arange(len(c)) >= nka)):
    f = found & sel
    t, r2, r1 = tab[f], c[f] >= 2, c[f] >= 1
    print(f'  [{name}] in table: {int(f.sum()):,}; table present {int(t.sum()):,}')
    print(f'    recount>=2 vs table: both {int((t & r2).sum()):,}  table-only {int((t & ~r2).sum()):,}  recount-only {int((~t & r2).sum()):,}'
          f'  agreement {float((t == r2).mean()):.5f}')
    print(f'    recount>=1 present {int(r1.sum()):,} (+{int((r1 & ~t).sum()):,} not present in table)')
    nf = ~found & sel
    print(f'    not in table: {int(nf.sum()):,}; recount>=1 {int((c[nf] >= 1).sum()):,}  >=2 {int((c[nf] >= 2).sum()):,}')
