#!/usr/bin/env python3
"""B-rev6-6 (final design, James): one-sided whole-gene absence genotyping in the 916-line panel.

Marker k-mers of a gene: canonical 31-mers found in ANY intact-allele assembly's gene span (first to last coding base,
CDS plus introns; every distinct intact allele), found in NO assembly called absent (whole-genome count 0), single-copy
within each intact assembly that has them (whole-genome count <= 1). No thinning. (C-1: every key is counted in every line by
the r6 recount, so the former 'present in the v4 table' filter no longer removes any.)

Coverage floor c0 (one value for the whole panel): each line's effective coverage is estimated from control k-mers
(C.B_ABS_N_CONTROL random canonical 31-mers of the BTx623 genome kept only if single-copy in every one of the 108
assemblies). Detected fraction d of a line -> invert the presence rule (C-1: r6 recount count >= C.B_ABS_KMC_MIN_COUNT = 1):
d = 1 - exp(-c_k) (count >= 2, the former v4 table: 1 - exp(-c_k)(1 + c_k)), c_k = c (L - k + 1) / L with the line's platform read length L. c0 = the lowest effective
coverage among the 916 lines (C.B_ABS_C0_OVERRIDE only on James's instruction); outliers are reported, never removed.

Null: for each distinct intact allele, reads are simulated at coverage c0 with Poisson read starts and read length
L = the longest platform read length (conservative: longer reads clump k-mers more); a marker is seen if >= min_count
(C.B_ABS_KMC_MIN_COUNT = 1, C-1) reads contain it (the presence rule); C.B_ABS_REPS replicates (>= 20,000). Overlapping k-mers share reads, so clumping is
modelled directly. T_a = C.B_ABS_Q (1%) lower quantile; T = min over intact alleles. Call: observed markers < T -> absent (1);
otherwise present (0); T = 0 -> the gene is NA.
"""
import gzip
import hashlib
import json
import numpy as np
import config as C

LUT = np.full(256, -1, dtype=np.int64)
for i, ch in enumerate('ACGT'):
    LUT[ord(ch)] = i; LUT[ord(ch.lower())] = i

def kmer_codes(seq, k=31):
    """Canonical 2-bit (MSB-first, A<C<G<T) codes of every k-mer start of seq; positions with a non-ACGT base -> -1 (as int64 view)."""
    b = LUT[np.frombuffer(seq.encode(), dtype=np.uint8)]
    n = len(b) - k + 1
    if n <= 0:
        return np.zeros(0, dtype=np.uint64), np.zeros(0, dtype=bool)
    bad = b < 0
    ok = ~np.convolve(bad, np.ones(k, dtype=int), 'valid').astype(bool)
    c = np.where(bad, 0, b).astype(np.uint64)
    f = np.zeros(n, dtype=np.uint64); r = np.zeros(n, dtype=np.uint64)
    for t in range(k):
        f = (f << np.uint64(2)) | c[t:t + n]
        r = r | ((np.uint64(3) - c[t:t + n]) << np.uint64(2 * t))
    return np.minimum(f, r), ok

def decode(codes, k=31):
    """uint64 codes -> bytes of newline-terminated k-mers (for count_kmers)."""
    codes = np.asarray(codes, dtype=np.uint64)
    out = np.empty((len(codes), k + 1), dtype=np.uint8); out[:, k] = 10
    alpha = np.frombuffer(b'ACGT', dtype=np.uint8)
    for t in range(k):
        out[:, k - 1 - t] = alpha[((codes >> np.uint64(2 * t)) & np.uint64(3)).astype(np.int64)]
    return out.tobytes()

def control_candidates(n=None, seed=20261025):
    """Random canonical 31-mers (no N) of the BTx623 genome (deterministic)."""
    import lofcore as L
    n = n or C.B_ABS_N_CONTROL
    g = L.load_genome('BTx623')
    names = sorted(g); lens = np.array([len(g[x]) for x in names]); cum = np.cumsum(lens)
    rng = np.random.default_rng(seed); out = []
    while len(out) < n:
        p = rng.integers(0, cum[-1] - 31, size=2 * n)
        for x in p:
            i = int(np.searchsorted(cum, x, side='right')); off = int(x - (cum[i - 1] if i else 0))
            s = g[names[i]][off:off + 31]
            if len(s) == 31:
                c, ok = kmer_codes(s)
                if len(c) and ok[0]:
                    out.append(int(c[0]))
            if len(out) >= n:
                break
    return np.unique(np.array(out, dtype=np.uint64))

def expected_detected(ck, min_count=None):
    m = min_count or C.B_ABS_KMC_MIN_COUNT
    return 1 - np.exp(-ck) * (1 + ck) if m == 2 else 1 - np.exp(-ck)

def invert_coverage(d, L_, k=31):
    """Base coverage c whose expected detected fraction (presence rule) is d; bisection on c_k in [0, 50]."""
    if d <= 0:
        return 0.0
    lo, hi = 0.0, 50.0
    if expected_detected(hi) <= d:
        return hi * L_ / (L_ - k + 1)
    for _ in range(80):
        mid = (lo + hi) / 2
        if expected_detected(mid) < d:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2 * L_ / (L_ - k + 1)

def simulate(P, c0, L_, reps, seed, k=31, min_count=None, chunk=1000):
    """Seen-marker counts of one allele in `reps` replicates. P = marker k-mer start positions (sorted, allele coords).
    Exact sparse Poisson process: total reads per replicate N ~ Poisson((c0 / L_) * S), start positions uniform on [0, S).
    A read starting at s covers marker q = p - base iff s <= q < s + W (where W = L_ - k + 1).
    Uses vectorized searchsorted + bincount difference array over marker indices (exact for any min_count >= 1,
    ~91x fewer RNG draws and bounded memory independent of genomic span S)."""
    m = min_count or C.B_ABS_KMC_MIN_COUNT
    P = np.asarray(P, dtype=np.int64)
    M = len(P)
    if not M:
        return np.zeros(reps, dtype=np.int64)
    if M > 1 and (P[1:] < P[:-1]).any():
        P = np.sort(P)
    W = L_ - k + 1
    base = int(P[0]) - (W - 1)
    Q = P - base
    S = int(Q[-1]) + 1
    mu = (c0 / L_) * S
    rng = np.random.default_rng(seed)
    stride = M + 1
    # Bound working difference array to <= ~16 MiB regardless of M
    eff_chunk = max(1, min(chunk, 2_000_000 // stride))
    out = np.empty(reps, dtype=np.int64)
    for r0 in range(0, reps, eff_chunk):
        b = min(eff_chunk, reps - r0)
        n_reads = rng.poisson(mu, size=b)
        tot = int(n_reads.sum())
        if not tot:
            out[r0:r0 + b] = 0
            continue
        starts = rng.integers(0, S, size=tot, dtype=np.int64)
        i_lo = np.searchsorted(Q, starts, side='left')
        i_hi = np.searchsorted(Q, starts + W, side='left')
        hit = i_hi > i_lo
        if not hit.any():
            out[r0:r0 + b] = 0
            continue
        rep_ids = np.repeat(np.arange(b, dtype=np.int64), n_reads)
        off = rep_ids[hit] * stride
        diff = (np.bincount(off + i_lo[hit], minlength=b * stride)
                - np.bincount(off + i_hi[hit], minlength=b * stride)).reshape(b, stride)
        cov = np.cumsum(diff[:, :-1], axis=1)
        out[r0:r0 + b] = (cov >= m).sum(axis=1)
    return out

def lower_quantile(x, q):
    """Value at the floor(q (n - 1)) order statistic: P(X < value) <= q (B-rev8-14: C.B_ABS_Q = 1% lower quantile)."""
    s = np.sort(x)
    return int(s[int(np.floor(q * (len(s) - 1)))])

def seed_of(*parts):
    return int(hashlib.sha256('|'.join(map(str, parts)).encode()).hexdigest()[:15], 16)
