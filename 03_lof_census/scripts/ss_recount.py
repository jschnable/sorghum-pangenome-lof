#!/usr/bin/env python3
"""Sorghum-specific add-on (SS-1, James 2026-10-28): the recount of the NEW k-mers only, and the reuse of the r6 counts.

newkeys <run> <b_archive_kmer_dir> <recount_dir>
    The SS design's whitelist (<run>/kmer/kmers.npy) minus every key of the frozen B whitelist (pipelineB_final kmer/kmers.npy,
    the keys r6_recount_B_final counted in all 916 lines) -> <recount_dir>/kmers_new.txt (SS order) and kmers_new.txt.md5
    (md5sum format; recount_line.sh / cram_tail_line.sh / sra_line.sh record it in each .done) and newkeys.json (key numbers,
    both whitelist md5s); also <run>/kmer/kmers.txt.md5 (the SS whitelist id that pack checks). Refuses if kmers_new.txt exists.
merge <run> <b_recount_dir> <b_whitelist_md5_file> <recount_dir> [--lines a,b]
    SS-8 (reuse by key): a key's count in a line is a function of the key and the line's reads only (count_kmers_fq counts
    every whitelist key independently, saturating at 255), and r6_recount_B_final counted the same reads (same manifest
    sources: md5-checked staged FASTQs / CRAMs, the same fastp and counter) with the same binary. So for every SS key that is
    in the B whitelist the line's count is taken from r6_recount_B_final/counts/<sample>.bin at the key's B index, and every
    other key from the new recount (<recount_dir>/counts/<sample>.bin, kmers_new.txt order). Writes <run>/recount/manifest.tsv
    (= the B-final manifest) and <run>/recount/counts/<sample>.bin in the SS kmers.txt order with a .done
    (col, sample, platform, sources of the new recount, SS whitelist md5) and the new recount's .readcheck.json, so that
    b06_panel.py pack runs unchanged on <run>/recount. Fails if any line lacks a B .done with the B whitelist md5 or a new
    .done with the kmers_new md5, if a .done's col / sample differs from the manifest, or a .bin has the wrong size.
    --lines: test only (a subset of lines; the run directory is then incomplete for pack).
"""
import argparse
import hashlib
import json
import os
import shutil
from pathlib import Path
import numpy as np
import config as C
from common import read_tsv
import b_absence as BAB
import b_stage

def md5_of(path):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 24), b''):
            h.update(b)
    return h.hexdigest()

def newkeys(run, bk, rc):
    run, bk = Path(run), Path(bk); rc = C.output(rc); rc.mkdir(parents=True, exist_ok=True)
    out = rc / 'kmers_new.txt'
    if out.exists():
        raise SystemExit(f'refusing: {out} exists')
    ss = np.load(run / 'kmer/kmers.npy'); b = np.load(bk / 'kmers.npy')
    new = ss[~np.isin(ss, b)]   # SS order kept
    with open(b_stage.atomic(out), 'xb') as f:
        for s0 in range(0, len(new), 1 << 22):
            f.write(BAB.decode(new[s0:s0 + (1 << 22)]))
    os.replace(b_stage.atomic(out), out)
    m = md5_of(out); ssm = md5_of(run / 'kmer/kmers.txt')
    (rc / 'kmers_new.txt.md5').write_text(f'{m}  kmers_new.txt\n')
    (C.output(run / 'kmer') / 'kmers.txt.md5').write_text(f'{ssm}  kmers.txt\n')
    doc = dict(ss_kmers=int(len(ss)), reused_from_b_whitelist=int(len(ss) - len(new)), new_kmers=int(len(new)), kmers_new_md5=m,
               ss_whitelist_md5=ssm, b_whitelist_md5=(bk / 'kmers.txt.md5').read_text().split()[0])
    (rc / 'newkeys.json').write_text(json.dumps(doc, indent=2) + '\n')
    print(json.dumps(doc))

def done_fields(p):
    return p.read_text().rstrip('\n').split('\t') if p.exists() else []

def merge(run, brc, bmd5file, rc, lines=None):
    run, brc, rc = Path(run), Path(brc), Path(rc)
    out = C.output(run / 'recount'); cd = out / 'counts'
    if not lines:
        b_stage.guard(out / 'merge.done', [cd])   # requeue-safe: an interrupted merge is redone from scratch
    cd.mkdir(parents=True, exist_ok=True)
    man = sorted(read_tsv(brc / 'manifest.tsv'), key=lambda x: int(x['col']))
    if [int(x['col']) for x in man] != list(range(len(man))):
        raise ValueError('B-final manifest cols are not 0..n-1')
    shutil.copyfile(brc / 'manifest.tsv', out / 'manifest.tsv')
    bmd5 = Path(bmd5file).read_text().split()[0]
    nmd5 = (rc / 'kmers_new.txt.md5').read_text().split()[0]
    ssmd5 = (run / 'kmer/kmers.txt.md5').read_text().split()[0]   # written by newkeys
    ss = np.load(run / 'kmer/kmers.npy')
    bk = np.load(Path(bmd5file).parent / 'kmers.npy', mmap_mode='r'); nb = len(bk)
    order = np.argsort(bk, kind='stable'); sb = np.asarray(bk)[order]
    j = np.searchsorted(sb, ss); j[j >= nb] = 0
    inb = sb[j] == ss
    bidx = order[j[inb]]                                  # B whitelist index of every reused SS key
    nnew = int((~inb).sum())
    nk_new = (rc / 'kmers_new.txt').stat().st_size // 32
    if nnew != nk_new:
        raise ValueError(f'kmers_new.txt has {nk_new} keys, the SS whitelist minus the B whitelist has {nnew}')
    bad = []
    for x in man:
        s = x['sample']
        if lines and s not in lines:
            continue
        fb = done_fields(brc / 'counts' / f'{s}.done'); fn = done_fields(rc / 'counts' / f'{s}.done')
        if not fb or fb[-1] != bmd5 or fb[0] != x['col'] or fb[1] != s:
            bad.append(f'{s}:B_done'); continue
        if not fn or fn[-1] != nmd5 or fn[0] != x['col'] or fn[1] != s:
            bad.append(f'{s}:new_done'); continue
        pb, pn = brc / 'counts' / f'{s}.bin', rc / 'counts' / f'{s}.bin'
        if pb.stat().st_size != nb or pn.stat().st_size != nk_new:
            bad.append(f'{s}:bin_size'); continue
        v = np.empty(len(ss), np.uint8)
        v[inb] = np.fromfile(pb, dtype=np.uint8)[bidx]
        v[~inb] = np.fromfile(pn, dtype=np.uint8)
        o = cd / f'{s}.bin'
        v.tofile(b_stage.atomic(o)); os.replace(b_stage.atomic(o), o)
        rj = rc / 'counts' / f'{s}.readcheck.json'
        if rj.exists():
            shutil.copyfile(rj, cd / f'{s}.readcheck.json')
        (cd / f'{s}.done').write_text('\t'.join([x['col'], s, x['platform'], fn[3] + f' (SS-8: {int(inb.sum())} keys reused from r6_recount_B_final)', ssmd5]) + '\n')
    if bad:
        raise ValueError(f'{len(bad)} lines incomplete: {bad[:20]}')
    msg = f'merged {len(lines) if lines else len(man)} lines; {int(inb.sum())} reused keys, {nnew} new keys'
    if not lines:
        b_stage.finish(out / 'merge.done', msg + '\n')
    print(msg, flush=True)

if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('mode', choices=['newkeys', 'merge']); p.add_argument('args', nargs='+'); p.add_argument('--lines')
    a = p.parse_args()
    if a.mode == 'newkeys':
        newkeys(*a.args)
    else:
        merge(*a.args, lines=set(a.lines.split(',')) if a.lines else None)
