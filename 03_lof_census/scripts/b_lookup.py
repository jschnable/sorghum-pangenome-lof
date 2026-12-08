#!/usr/bin/env python3
"""B-perf-5: k-mer table lookup with a finer cached index (one key every 256 rows) and 32-KiB sub-block reads.

Exact-match semantics are those of v5.4 table.lookup (same canonical MSB keys, same searchsorted + equality on the
same records); v54_reused/table.py is unchanged. The index is built once per table by a sequential scan and cached in
ref/kmer_index/ under a name keyed by the table size, its 16-byte header and the sha256 of its .names file.
Outputs identical in content to table.lookup: kmer/presence_words.npy, kmer/found.npy, kmer/table_lookup_check.json
(same 2,000-key exact cross-check with the same seed).
Usage: b_lookup.py index | lookup <run>
"""
import hashlib
import json
import os
import sys
from pathlib import Path
import numpy as np
import config as C
from table import open_table, exact_lookup

STEP = 256

def index_path(prefix=C.KMER_FULL):
    size = Path(prefix + '.table').stat().st_size
    head = Path(prefix + '.table').open('rb').read(16).hex()
    names = hashlib.sha256(Path(prefix + '.names').read_bytes()).hexdigest()[:16]
    return C.output(C.ROOT / 'ref/kmer_index' / f'v4table_{size}_{head}_{names}_step{STEP}.npy')

def build(prefix=C.KMER_FULL):
    out = index_path(prefix)
    if out.exists():
        print('index exists', out); return out
    out.parent.mkdir(parents=True, exist_ok=True)
    names, t = open_table(prefix); rows, rec = t.shape
    idx = np.empty((rows + STEP - 1) // STEP, dtype=np.uint64)
    chunk = STEP * 4096
    with open(prefix + '.table', 'rb') as f:
        for start in range(0, rows, chunk):
            n = min(chunk, rows - start)
            f.seek(16 + start * rec * 8)
            blk = np.frombuffer(f.read(n * rec * 8), dtype='<u8').reshape(n, rec)
            idx[start // STEP:(start + n + STEP - 1) // STEP] = blk[::STEP, 0]
    tmp = out.with_suffix('.tmp.npy')
    np.save(tmp, idx); os.replace(tmp, out)
    print('built', out, len(idx))
    return out

def lookup(run, prefix=C.KMER_FULL):
    out = C.output(Path(run) / 'kmer')
    cal = json.load(open(out / 'table_calibration.json'))
    if cal['rule'] != 'msb_min' or cal['table'] != str(prefix) or cal['table_size'] != Path(prefix + '.table').stat().st_size:
        raise ValueError('Calibration/table mismatch')
    names, t = open_table(prefix); rows, rec = t.shape; w = rec - 1
    idx = np.load(index_path(prefix))
    import b_stage
    b_stage.guard(out / 'table_lookup_check.json', [out / 'presence_words.npy', out / 'found.npy'])   # B-rev9-2
    keys0 = np.load(out / 'kmers.npy'); n = len(keys0)
    # B-rev6-6: the key space is no longer globally sorted (absence keys are grouped by assay); look up in sorted order
    # and store results in the original key order (same per-key results as before)
    srt = np.argsort(keys0, kind='stable'); keys = keys0[srt]
    found = np.zeros(n, dtype=bool); presence = np.zeros((n, w), dtype='<u8')
    blocks = np.maximum(0, np.searchsorted(idx, keys, side='right') - 1)
    cuts = np.r_[0, np.flatnonzero(np.diff(blocks)) + 1, n]
    with open(prefix + '.table', 'rb') as src:
        for s0, s1 in zip(cuts[:-1], cuts[1:]):
            if s0 == s1:
                continue
            b = int(blocks[s0]); lo = b * STEP; hi = min(rows, lo + STEP)
            src.seek(16 + lo * rec * 8)
            blk = np.frombuffer(src.read((hi - lo) * rec * 8), dtype='<u8').reshape(hi - lo, rec)
            qi = np.arange(s0, s1)
            p = np.searchsorted(blk[:, 0], keys[qi]); valid = p < len(blk); safe = np.minimum(p, len(blk) - 1); valid &= blk[safe, 0] == keys[qi]
            oi = srt[qi[valid]]; found[oi] = True; presence[oi] = blk[safe[valid], 1:]   # original key order
    keys = keys0
    sample = np.random.default_rng(20261024).choice(n, min(2000, n), replace=False)
    bad = []
    for i in sample:
        expect = exact_lookup(t, int(keys[i]))
        if (expect is None) != (not found[i]) or (expect is not None and not np.array_equal(expect, presence[i])):
            bad.append(int(i))
    if bad:
        raise ValueError(f'Exact-key crosscheck failed: {len(bad)}')
    t.close()
    np.save(out / 'presence_words.npy', presence); np.save(out / 'found.npy', found)
    b_stage.finish(out / 'table_lookup_check.json', json.dumps(dict(keys=n, found=int(found.sum()), tested=len(sample), mismatches=bad), sort_keys=True, indent=2) + '\n')
    print(f'Lookup: {int(found.sum())}/{n}; exact-key check {len(sample)} passed', flush=True)

if __name__ == '__main__':
    if sys.argv[1] == 'index':
        build()
    else:
        lookup(sys.argv[2])
