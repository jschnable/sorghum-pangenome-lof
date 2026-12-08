"""B-rev7-2 (HCC): read-only access used by the exon sequence check in b05.

other_spans(asm, chrom, lo, hi, exclude): v4 round-1 loci (ts, te) of BTx623 genes other than `exclude` overlapping
  [lo, hi) in that assembly (the same loci B-23 masks), from C.V4_ANALYZE_R1/<asm>.jsonl.gz (status present/displaced).
fetch(asm, chrom, lo, hi): forward genomic sequence of [lo, hi) clipped to the chromosome, from the per-chromosome
  FASTA in C.MCD (single record, fixed line width; same coordinates as the assemblies used by b04, checked on IS12661
  chr6). Sequences outside chromosomes 1-10 (unplaced scaffolds) -> None (region not available).
"""
import bisect
import collections
import gzip
import json
import os
import config as C

_R1 = {}
_FA = {}

def _r1(asm):
    if asm not in _R1:
        by = collections.defaultdict(list)
        p = f'{C.V4_ANALYZE_R1}/{asm}.jsonl.gz'
        if os.path.exists(p):
            for l in gzip.open(p, 'rt'):
                x = json.loads(l)
                if x['status'] in ('present', 'displaced') and x.get('chr') and x.get('ts') is not None:
                    by[str(x['chr'])].append((x['ts'], x['te'], x['gene']))
        for v in by.values():
            v.sort()
        _R1[asm] = dict(by)
    return _R1[asm]

def other_spans(asm, chrom, lo, hi, exclude):
    v = _r1(asm).get(str(chrom), [])
    return [(ts, te) for ts, te, g in v if te > lo and ts < hi and g not in exclude]

def _fa(asm, chrom):
    k = (asm, str(chrom))
    if k not in _FA:
        p = f'{C.MCD}/chr{chrom}/{asm}.fa'
        if str(chrom) not in C.CHROMS or not os.path.exists(p):
            _FA[k] = None
        else:
            h = open(p, 'rb'); hdr = h.readline(); w = len(h.readline()) - 1
            size = os.path.getsize(p); body = size - len(hdr)
            h.seek(size - 1); last_nl = h.read(1) == b'\n'
            nlen = body - body // (w + 1) - (1 if last_nl and body % (w + 1) else 0)   # B-rev8: no off-by-one at a short last line
            _FA[k] = (h, len(hdr), w, nlen)
    return _FA[k]

def fetch(asm, chrom, lo, hi):
    f = _fa(asm, chrom)
    if f is None:
        return None
    h, o0, w, n = f
    lo = max(0, lo); hi = min(n, hi)
    if hi <= lo:
        return None
    h.seek(o0 + lo + lo // w)
    raw = h.read((hi - lo) + (hi - lo) // w + 2).replace(b'\n', b'')
    return dict(seq=raw[:hi - lo].decode().upper(), lo=lo, hi=hi, contig_len=n)
