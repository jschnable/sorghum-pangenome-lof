"""Shared helpers for the LoF census: genome loading, miniprot PAF parsing and the cg walker.

miniprot cg:Z operators (verified on pilot alignments, see README 'miniprot CIGAR'):
  M n : n codons aligned to n query aa (3n genome nt)
  I n : n query aa with no genome sequence (in-frame deletion in the genome)
  D n : n genome codons with no query aa (in-frame insertion in the genome)
  F n : n (1-2) genome nt skipped, no query aa  (frameshift: genome has n extra nt)
  G n : n (1-2) genome nt aligned to one query aa (frameshift: genome lacks 3-n nt)
  N n : phase-0 intron of n nt
  U n : phase-1 intron; n = intron + the 3 nt of the split codon (1 nt before, 2 after); consumes 1 query aa
  V n : phase-2 intron; n = intron + 3 codon nt (2 before, 1 after); consumes 1 query aa
PAF target coordinates exclude the stop codon; the walk is done on the alignment-oriented genome region."""
import gzip, re, os, sys
import config as C

comp = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
def rc(s): return s.translate(comp)[::-1]
CODON = {a + b + c: 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'[16 * i + 4 * j + k]
         for i, a in enumerate('TCAG') for j, b in enumerate('TCAG') for k, c in enumerate('TCAG')}
STOPS = {'TAA', 'TAG', 'TGA'}
def tr(s): return ''.join(CODON.get(s[i:i + 3], 'X') for i in range(0, len(s) - 2, 3))

def readfa(path):
    op = gzip.open if path.endswith('.gz') else open
    d = {}; cur = None; buf = []
    with op(path, 'rt') as fh:
        for l in fh:
            if l[0] == '>':
                if cur is not None: d[cur] = ''.join(buf).upper()
                cur = l[1:].split()[0]; buf = []
            else: buf.append(l.strip())
    if cur is not None: d[cur] = ''.join(buf).upper()
    return d

def keyfile():
    return {l.split()[1]: l.split()[0] for l in open(C.KEYFILE) if l.strip()}

def load_genome(asm):
    f = keyfile().get(asm)
    if f and os.path.exists(f): return readfa(f)
    g = {}
    for c in C.CHROMS: g.update(readfa(f'{C.MCD}/chr{c}/{asm}.fa'))
    return g

def annot_basename(asm):
    f = keyfile().get(asm)
    return os.path.basename(f).replace('.dna.toplevel.fa.gz', '') if f else None

def read_faa(path):
    return readfa(path)

def paf_iter(path):
    """yield dict per PAF line (miniprot)."""
    with gzip.open(path, 'rt') as fh:
        for i, l in enumerate(fh):
            if l.startswith('#'): continue
            t = l.rstrip('\n').split('\t')
            if len(t) < 12: continue
            tags = {x[:2]: x[5:] for x in t[12:]}
            yield dict(idx=i, q=t[0], qlen=int(t[1]), qs=int(t[2]), qe=int(t[3]), strand=t[4], chr=t[5], tlen=int(t[6]),
                       ts=int(t[7]), te=int(t[8]), nmatch=int(t[9]), alen=int(t[10]), ms=int(tags.get('ms', 0)),
                       AS=int(tags.get('AS', 0)), np=int(tags.get('np', 0)), fs=int(tags.get('fs', 0)), st=int(tags.get('st', 0)),
                       cg=tags.get('cg', ''))

CG = re.compile(r'(\d+)([MIDFGNUV])')

def homopolymer_run(seq, i, j):
    """longest run of one base touching the interval seq[i:j] (i<=j); interval may be empty (an insertion point)."""
    best = 0
    lo, hi = max(0, i - 1), min(len(seq), max(j, i + 1) + 1)
    for p in range(lo, hi):
        if p >= len(seq): break
        b = seq[p]; a = p
        while a > 0 and seq[a - 1] == b: a -= 1
        z = p
        while z + 1 < len(seq) and seq[z + 1] == b: z += 1
        best = max(best, z - a + 1)
    return best

def walk(hit, G, qseq):
    """Walk one miniprot alignment. Returns a dict of raw facts (no LoF rules applied here).
    Splice-junction repair: miniprot sometimes places an intron a few nt away from the best boundary (seen in BTx623
    self-alignments: a mismatching codon plus a hidden stop in a split codon).  Each intron is re-placed by an equal
    shift of donor and acceptor (|d| <= JUNCTION_SHIFT nt, intron length unchanged, new pair canonical) if that strictly
    lowers 10 x stops + mismatches of the spliced junction (+-60 nt) translated against the query, + 3 if the
    dinucleotide pair is non-canonical (so an equally good canonical placement is preferred).  Native translation,
    stops and dinucleotides are taken after repair; miniprot's own frameshift (F/G) events are kept as reported."""
    ch = G[hit['chr']]; ts, te, st = hit['ts'], hit['te'], hit['strand']
    up = 3 * C.START_RESCUE_UP; ext = C.EXT_NT
    if st == '+':
        R = ch[ts:te]; pre = ch[max(0, ts - up):ts]; post = ch[te:te + ext]
        gpos = lambda o: ts + o
    else:
        R = rc(ch[ts:te]); pre = rc(ch[te:te + up]); post = rc(ch[max(0, ts - ext):ts])
        gpos = lambda o: te - 1 - o
    n_R = len(R)
    exon = bytearray(n_R); qlab = [-1] * n_R
    q = hit['qs']; o = 0
    qmap = {}                                    # query aa -> genome forward coord of codon nt1 (aligned codons only)
    fsl, iruns, druns, ints = [], [], [], []
    mcod = []                                    # (q, o) of M codons, for start identity
    def mark(o0, n, qq):
        for k in range(o0, o0 + n): exon[k] = 1; qlab[k] = qq
    for n, op in CG.findall(hit['cg']):
        n = int(n)
        if op == 'M':
            for k in range(n):
                qmap[q] = gpos(o); mcod.append((q, o)); mark(o, 3, q); o += 3; q += 1
        elif op == 'I':
            iruns.append((q, n)); q += n
        elif op == 'D':
            druns.append((q, n, gpos(o))); mark(o, 3 * n, q); o += 3 * n
        elif op == 'F':
            fsl.append((q, 'F', n, gpos(o), R[o:o + n], homopolymer_run(R, o, o + n))); mark(o, n, q); o += n
        elif op == 'G':
            qmap[q] = gpos(o)
            fsl.append((q, 'G', n, gpos(o), R[o:o + n], homopolymer_run(R, o, o + n))); mark(o, n, q); o += n; q += 1
        elif op == 'N':
            ints.append([o, o + n, q, 0]); o += n
        elif op == 'U':
            qmap[q] = gpos(o); mark(o, 1, q); il = n - 3
            ints.append([o + 1, o + 1 + il, q, 1]); mark(o + 1 + il, 2, q); o += n; q += 1
        elif op == 'V':
            qmap[q] = gpos(o); mark(o, 2, q); il = n - 3
            ints.append([o + 2, o + 2 + il, q, 2]); mark(o + 2 + il, 1, q); o += n; q += 1
    assert o == n_R, (hit['q'], o, n_R)
    # ---- junction repair
    W = C.JUNCTION_SHIFT
    pref = [0] * (n_R + 1)
    for k in range(n_R): pref[k + 1] = pref[k] + exon[k]
    def jscore(ex, ql, lo, hi):
        f = pref[lo] % 3
        idx = [k for k in range(lo, hi) if ex[k]]
        s = ''.join(R[k] for k in idx); start = (3 - f) % 3
        sc = 0
        for j in range(start, len(s) - 2, 3):
            aa = CODON.get(s[j:j + 3], 'X'); qq = ql[idx[j]]
            if aa == '*': sc += 10
            elif 0 <= qq < len(qseq) and aa != qseq[qq]: sc += 1
        return sc
    nrep = 0
    for ii, (i0, i1, qi, ph) in enumerate(ints):
        lo_b = (ints[ii - 1][1] + 3) if ii else 3
        hi_b = (ints[ii + 1][0] - 3) if ii + 1 < len(ints) else n_R - 3
        lo = max(0, i0 - 60); hi = min(n_R, i1 + 60)
        if ii and ints[ii - 1][1] > lo: lo = ints[ii - 1][1]
        if ii + 1 < len(ints) and ints[ii + 1][0] < hi: hi = ints[ii + 1][0]
        pen = lambda a, b: 0 if (R[a:a + 2], R[b - 2:b]) in C.CANON_SPLICE else 3
        base = jscore(exon, qlab, lo, hi) + pen(i0, i1); best = (base, 0)
        if base == 0: continue
        for d in range(-W, W + 1):
            if d == 0 or i0 + d < lo_b or i1 + d > hi_b or i0 + d < lo or i1 + d > hi: continue
            if (R[i0 + d:i0 + d + 2], R[i1 + d - 2:i1 + d]) not in C.CANON_SPLICE: continue
            ex = bytearray(exon); ql = list(qlab)
            if d > 0:
                lab = qlab[i0 - 1] if i0 > 0 else qi
                for k in range(i0, i0 + d): ex[k] = 1; ql[k] = lab
                for k in range(i1, i1 + d): ex[k] = 0
            else:
                lab = qlab[i1] if i1 < n_R else qi
                for k in range(i0 + d, i0): ex[k] = 0
                for k in range(i1 + d, i1): ex[k] = 1; ql[k] = lab
            sc = jscore(ex, ql, lo, hi)
            if sc < best[0]: best = (sc, d, ex, ql)
        if best[1] != 0:
            exon[:] = best[2]; qlab[:] = best[3]; ints[ii][0] += best[1]; ints[ii][1] += best[1]; nrep += 1
            for k in range(n_R): pref[k + 1] = pref[k] + exon[k]
    introns = [(qi, ph, i1 - i0, R[i0:i0 + 2], R[i1 - 2:i1], gpos(i0), gpos(i1 - 1)) for i0, i1, qi, ph in ints]
    nat_o = [k for k in range(n_R) if exon[k]]
    nat = ''.join(R[k] for k in nat_o); nat_q = [qlab[k] for k in nat_o]
    stops = []
    for qq, oo in mcod:
        cod = R[oo:oo + 3]
        if exon[oo] and exon[oo + 1] and exon[oo + 2] and CODON.get(cod) == '*': stops.append((qq, cod, gpos(oo)))
    # mis-framed aligned codons: M codons whose first nt is not at a native codon boundary
    misframed = 0; first_misframe = -1
    idx_of_o = {oo: k for k, oo in enumerate(nat_o)}
    for qq, oo in mcod:
        k = idx_of_o.get(oo)
        if k is not None and k % 3 != 0:
            misframed += 1
            if first_misframe < 0: first_misframe = qq
    # start identity: first 10 aligned codons vs query
    sid = [CODON.get(R[oo:oo + 3]) == qseq[qq] for qq, oo in mcod[:10] if 0 <= qq < len(qseq)]
    start_ident = sum(sid) / len(sid) if sid else 0.0
    # native translation from alignment start
    nstop_q = -1; nstop_g = -1; ext_aa = -1; nat_prot = []
    for k in range(0, len(nat) - 2, 3):
        cod = nat[k:k + 3]
        if cod in STOPS:
            nstop_q = nat_q[k]; nstop_g = gpos(nat_o[k]); break
        nat_prot.append(CODON.get(cod, 'X'))
    stop_after = ''
    if nstop_q < 0:
        rem = len(nat) % 3
        tail = nat[len(nat) - rem:] if rem else ''
        s = tail + post
        stop_after = s[:3]
        for k in range(0, len(s) - 2, 3):
            cod = s[k:k + 3]
            if cod in STOPS: ext_aa = k // 3; break
            nat_prot.append(CODON.get(cod, 'X'))
        nstop_q = hit['qe'] + (ext_aa if ext_aa >= 0 else len(s) // 3)
    # start codon and rescue
    start = R[0:3] if hit['qs'] == 0 else ''
    resc_up = -1
    if hit['qs'] == 0 and start != 'ATG':
        for k in range(1, len(pre) // 3 + 1):
            cod = pre[len(pre) - 3 * k:len(pre) - 3 * k + 3]
            if cod in STOPS: break
            if cod == 'ATG': resc_up = k; break
    resc_down = -1
    if hit['qs'] == 0 and start != 'ATG':
        lim = int(C.START_RESCUE_DOWN_FRAC * hit['qlen'])
        for k in range(0, len(nat) - 2, 3):
            if nat_q[k] > lim: break
            cod = nat[k:k + 3]
            if cod in STOPS: break
            if cod == 'ATG': resc_down = nat_q[k]; break
    return dict(R=R, gpos=gpos, qmap=qmap, cds=nat, cds_coords=[gpos(x) for x in nat_o], cds_q=nat_q, frameshifts=fsl, stops=stops, iruns=iruns, druns=druns, introns=introns,
                misframed=misframed, first_misframe=first_misframe, native_stop_q=nstop_q, native_stop_g=nstop_g,
                ext_aa=ext_aa, native_prot=''.join(nat_prot), start=start, resc_up=resc_up, resc_down=resc_down,
                stop_after=stop_after, start_ident=round(start_ident, 2), junction_repairs=nrep)

def gap_in(G, chrom, a, b, nrun=None):
    nrun = nrun or C.GAP_NRUN
    s = G.get(chrom, '')[max(0, a):b]
    return ('N' * nrun) in s

def longest_orf_overlapping(G, chrom, strand, a, b, flank=3000):
    """Longest ATG..stop ORF on the given strand that overlaps [a,b) (forward coords), searched in [a-flank, b+flank)."""
    ch = G[chrom]; lo, hi = max(0, a - flank), min(len(ch), b + flank)
    s = ch[lo:hi] if strand == '+' else rc(ch[lo:hi])
    oa, ob = (a - lo, b - lo) if strand == '+' else (hi - b, hi - a)
    best = ''
    for fr in range(3):
        aa = tr(s[fr:])
        i = 0
        for seg in aa.split('*'):
            j = seg.find('M')
            if j >= 0:
                p0 = fr + 3 * (i + j); p1 = fr + 3 * (i + len(seg))
                if p0 < ob and p1 > oa and len(seg) - j > len(best): best = seg[j:]
            i += len(seg) + 1
    return best

def btx_refinfo(models_path, faa_path):
    """reference info for BTx623 primary models: qlen, starts_M, intron q positions/phases, non-canonical intron q's."""
    prot = read_faa(faa_path)
    rows = [l.rstrip('\n').split('\t') for l in open(models_path)]
    h = rows[0]; out = {}
    for r in rows[1:]:
        m = dict(zip(h, r)); g = m['gene']
        ex = [tuple(map(int, x.split('-'))) for x in m['cds_exons'].split(',')]
        exo = ex if m['strand'] == '+' else ex[::-1]
        cum = 0; introns = []; bounds = {}; micro = []
        for i, (a, b) in enumerate(exo[:-1]):
            cum += b - a + 1
            introns.append((cum // 3, cum % 3))
            ilen = (exo[i + 1][0] - b - 1) if m['strand'] == '+' else (a - exo[i + 1][1] - 1)
            if ilen < C.NOVEL_INTRON_MIN: micro.append(cum // 3)
            # genome coords of this intron
            if m['strand'] == '+': bounds[(exo[i][1] + 1, exo[i + 1][0] - 1)] = cum // 3
            else: bounds[(exo[i + 1][1] + 1, exo[i][0] - 1)] = cum // 3
        nc = set()
        if m['noncanon_list'] != '-':
            for x in m['noncanon_list'].split(';'):
                a, b = map(int, x.split(':')[0].split('-'))
                if (a, b) in bounds: nc.add(bounds[(a, b)])
        p = prot.get(g, '')
        out[g] = dict(qlen=len(p), starts_M=p[:1] == 'M', introns=[x for x in introns if x[0] not in micro], noncanon=nc, micro=micro, model=m)
    return out
