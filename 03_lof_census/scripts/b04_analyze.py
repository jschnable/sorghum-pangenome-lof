#!/usr/bin/env python3
"""B step 4, one assembly: syntenic hit choice, raw alignment facts, locus extraction, 5'UTR start-rescue facts.

Reuses v4 05_analyze.py logic (hit choice inside the syntenic interval, copy counting, gap check) and the
v5.4 walker (lofcore.walk) and extraction (extract.py) unchanged. B differences (decisions log):
  * templates are the A-derived units (b02), not BTx623 proteins or majority candidates;
  * BTx623 genes: interval = v4 round-1 window of the gene; the hit overlapping the gene's own v4 round-1
    ortholog hit is preferred (keeps tandem-array genes on their own locus) (B-10);
  * shared-model units exclude hits overlapping the partner gene's own round-1 hit (B-10);
  * missing-in-BTx623 units: interval between the two flanking BTx623 genes' round-1 hits +-20 kb (B-11);
  * every other qualifying hit is walked; copy intactness is recorded (compensating-copy rule, B-12);
  * start-rescue facts per SPEC_B (spliced 5' UTR, 210-nt floor) are computed here (b_start.py).
Usage: b04_analyze.py <run> <array index 1..108>
"""
import bisect
import collections
import gzip
import json
import sqlite3
import sys
import zlib
from pathlib import Path
import config as C
from common import require_compute
import lofcore as L
import b_start
import os
# Production rules (D14 RBH + HITCHOICE) are hardcoded; B_FEATURES env-var toggle removed.

def overlap(a0, a1, b0, b1):
    return max(0, min(a1, b1) - max(a0, b0))

def read_hits_fh(fh):
    """Parse miniprot --gff stream: '##PAF' lines followed by GFF; Identity from mRNA."""
    H = collections.defaultdict(list); last = None
    for i, l in enumerate(fh):
        if l.startswith('##PAF\t'):
            t = l.rstrip('\n').split('\t')[1:]
            tags = {x[:2]: x[5:] for x in t[12:]}
            h = dict(idx=i, q=t[0], qlen=int(t[1]), qs=int(t[2]), qe=int(t[3]), strand=t[4], chr=t[5], tlen=int(t[6]),
                     ts=int(t[7]), te=int(t[8]), nmatch=int(t[9]), alen=int(t[10]), ms=int(tags.get('ms', 0)),
                     AS=int(tags.get('AS', 0)), np=int(tags.get('np', 0)), fs=int(tags.get('fs', 0)), st=int(tags.get('st', 0)),
                     cg=tags.get('cg', ''), identity=None, positive=None)
            h['qcov'] = (h['qe'] - h['qs']) / h['qlen']
            H[h['q']].append(h); last = h
        elif not l.startswith('#') and last is not None:
            t = l.rstrip('\n').split('\t')
            if len(t) >= 9 and t[2] == 'mRNA':
                a = dict(x.split('=', 1) for x in t[8].split(';') if '=' in x)
                last['identity'] = float(a.get('Identity', 'nan')); last['positive'] = float(a.get('Positive', 'nan'))
                last = None
    for v in H.values():
        v.sort(key=lambda h: (-h['AS'], h['idx']))
    return H

def read_hits(path):
    """miniprot --gff output: '##PAF' lines (same fields as v4 paf_iter) followed by GFF; Identity from mRNA."""
    with gzip.open(path, 'rt') as fh:
        return read_hits_fh(fh)

def hit_blocks(h):
    """Exonic genome intervals (forward coordinates) of one miniprot alignment, from its cg string."""
    o = 0; blocks = []
    def put(a, b):
        if b > a:
            blocks.append((h['ts'] + a, h['ts'] + b) if h['strand'] == '+' else (h['te'] - b, h['te'] - a))
    for n, op in L.CG.findall(h['cg']):
        n = int(n)
        if op in 'MD':
            put(o, o + 3 * n); o += 3 * n
        elif op in 'FG':
            put(o, o + n); o += n
        elif op == 'N':
            o += n
        elif op in 'UV':
            k = 1 if op == 'U' else 2
            put(o, o + k); put(o + n - (3 - k), o + n); o += n
    return blocks

class GeneIndex:
    """v4 round-1 ortholog hits of every BTx623 gene in this assembly (bisect + prefix-max end index)."""
    def __init__(self, r1):
        self.by = collections.defaultdict(list)
        self.starts = {}
        self.pmax = {}
        for g, x in r1.items():
            if x['status'] in ('present', 'displaced') and x['chr']:
                self.by[x['chr']].append((x['ts'], x['te'], g))
        for ch, v in self.by.items():
            v.sort()
            self.starts[ch] = [x[0] for x in v]
            pm = []
            m = -1
            for _, te, _ in v:
                if te > m:
                    m = te
                pm.append(m)
            self.pmax[ch] = pm
    def others(self, chrom, blocks, exclude, own=None):
        """Other genes' loci overlapped by exonic blocks lying outside the gene's own round-1 hit span."""
        hit = collections.Counter()
        v = self.by.get(chrom)
        if not v:
            return {}
        starts = self.starts[chrom]; pmax = self.pmax[chrom]
        if own and own[0] == chrom:
            cut = []
            for a, b in blocks:
                if a < own[1]:
                    cut.append((a, min(b, own[1])))
                if b > own[2]:
                    cut.append((max(a, own[2]), b))
            blocks = [(a, b) for a, b in cut if b > a]
        for a, b in blocks:
            hi = bisect.bisect_left(starts, b)
            for k in range(hi - 1, -1, -1):
                if pmax[k] <= a:
                    break
                ts, te, g = v[k]
                if te <= a or g in exclude:
                    continue
                if own and own[0] == chrom and te > own[1] and ts < own[2]:
                    continue   # B-rev9-8: a locus overlapping the gene's own v4 hit is never 'another gene's locus' (6b)
                hit[g] += min(b, te) - max(a, ts)
        return {g: n for g, n in hit.items() if n >= 30}
    def spans(self, chrom, lo, hi, exclude):
        v = self.by.get(chrom)
        if not v:
            return []
        starts = self.starts[chrom]; pmax = self.pmax[chrom]
        idx = bisect.bisect_left(starts, hi)
        out = []
        for k in range(idx - 1, -1, -1):
            if pmax[k] <= lo:
                break
            ts, te, g = v[k]
            if te > lo and g not in exclude:
                out.append((ts, te))
        out.reverse()
        return out

class ChrOrder:
    """Pre-sorted per-chromosome BTx623 gene order built once per assembly run (replaces O(N log N) per-unit sorts)."""
    def __init__(self, r1b):
        self.genes = collections.defaultdict(list)
        self.rank = {}
        for g, x in r1b.items():
            if x['chr'] and x['ts'] is not None and x['status'] in ('present', 'displaced'):
                self.genes[x['chr']].append((x['ts'], x['te'], g))
        for ch, v in self.genes.items():
            v.sort(key=lambda t: (t[0], t[2]))
            for idx, (_, _, g) in enumerate(v):
                self.rank[g] = (ch, idx)

def realign_masked(u, G, chrom, lo, hi, masks, tmp):
    """miniprot (same options, 1 thread) of one template on [lo,hi) with other genes' loci masked to N (B-23)."""
    import os, subprocess, tempfile
    seq = bytearray(G[chrom][lo:hi], 'ascii')
    for a, b in masks:
        a0, b0 = max(lo, a) - lo, min(hi, b) - lo
        if b0 > a0:
            seq[a0:b0] = b'N' * (b0 - a0)
    with tempfile.TemporaryDirectory(dir=tmp) as d:
        fa = os.path.join(d, 't.fa'); fq = os.path.join(d, 'q.faa'); fo = os.path.join(d, 'o.gff')
        with open(fa, 'w') as f:
            f.write(f'>{chrom}\n{seq.decode()}\n')
        with open(fq, 'w') as f:
            f.write(f">{u['unit_id']}\n{u['protein']}\n")
        with open(fo, 'w') as f:
            subprocess.run([C.MINIPROT, '-t', '1', '--outs=0.5', '-p', '0.5', '-N', str(C.MINIPROT_N), '--gff', fa, fq], stdout=f, stderr=subprocess.DEVNULL, check=True)
        with open(fo) as f:
            hs = read_hits_fh(f).get(u['unit_id'], [])
    for h in hs:
        h['ts'] += lo; h['te'] += lo; h['tlen'] = len(G[chrom]); h['realigned_masked'] = True
    return hs

def dedup(hits):
    """Collapse hits on the same locus (>=50% reciprocal-shorter overlap), keeping the higher AS (ties: genomic coordinate)."""
    out = []
    for h in sorted(hits, key=lambda h: (-h['AS'], h['chr'], h['ts'], h['te'], h['strand'])):
        if not any(x['chr'] == h['chr'] and overlap(x['ts'], x['te'], h['ts'], h['te']) >= 0.5 * min(x['te'] - x['ts'], h['te'] - h['ts']) for x in out):
            out.append(h)
    return out

def resolve_tandem(ins, anchor, own, bref, orient, rbh=None, strict=False):
    """B-rev3-9 / B-rev3-14: resolve tandem ortholog copy.
    Returns (chosen, resolution, n_candidates, similarity_pick_ts) with no mutable function state."""
    ch, a0, a1 = anchor
    cand = dedup([h for h in ins if h['chr'] == ch and h['qcov'] >= C.COPY_MIN_QCOV and h['te'] > a0 - C.TANDEM_DIST and h['ts'] < a1 + C.TANDEM_DIST])
    cand.sort(key=lambda h: (h['chr'], h['ts'], h['te'], h['strand']))   # B-rev3-10: every remaining tie broken by genomic coordinate
    on_own = lambda h: own and h['chr'] == own[0] and overlap(h['ts'], h['te'], own[1], own[2]) >= 0.3 * min(h['te'] - h['ts'], own[2] - own[1])
    if len(cand) <= 1 and not (strict and cand and not on_own(cand[0])):
        return (cand[0] if cand else None), 'single_copy', len(cand), 'unset'
    if not cand:
        return None, 'single_copy', 0, 'unset'
    if own:
        on = [h for h in cand if h['chr'] == own[0] and overlap(h['ts'], h['te'], own[1], own[2]) >= 0.3 * min(h['te'] - h['ts'], own[2] - own[1])]
        if on:
            return max(on, key=lambda h: (h['AS'], -h['ts'], -h['te'])), 'own_syntenic_hit', len(cand), 'unset'
    sim_pick = 'unset'
    if rbh is not None:
        sc = rbh(cand)
        if sc is None:
            return None, 'rbh_pending', len(cand), 'unset'
        ids = sorted(((h['identity'] or 0), i) for i, h in enumerate(cand))
        sim_pick = cand[ids[-1][1]]['ts'] if len(ids) == 1 or ids[-1][0] - ids[-2][0] >= 0.02 else None
        q = [(st, i) for i, (st, so) in enumerate(sc) if st > 0 and st > so]
        if q:
            top = max(st for st, i in q)
            best = [i for st, i in q if st == top]
            if len(best) == 1:
                return cand[best[0]], 'reciprocal_best_hit', len(cand), sim_pick
    elif len(cand) > 1:
        ids = sorted(((h['identity'] or 0), i) for i, h in enumerate(cand))
        if ids[-1][0] - ids[-2][0] >= 0.02:
            return cand[ids[-1][1]], 'similarity', len(cand), 'unset'
    if bref and bref[1] is not None and len(bref[0]) == len(cand) and orient in (1, -1):
        xs = sorted(cand, key=lambda h: h['ts'])
        bi = bref[1]
        return (xs[bi] if orient == 1 else xs[len(xs) - 1 - bi]), 'gene_order', len(cand), sim_pick
    return None, 'unresolved', len(cand), sim_pick

def array_orientation(gene, bspan, r1b, r1x, chrom, chr_order=None):
    """+1 / -1 from the nearest flanking BTx623 genes outside the BTx623 array span (bspan = chr, lo, hi) that have
    v4 round-1 hits on the same assembly sequence; None when either flank is missing."""
    bc, lo, hi = bspan
    if chr_order is not None:
        genes = chr_order.genes.get(bc, ())
        left = [g for ts, te, g in genes if te < lo and g != gene]
        right = [g for ts, te, g in genes if ts > hi and g != gene]
    else:
        genes = sorted((x['ts'], g) for g, x in r1b.items() if x['chr'] == bc and x['status'] in ('present', 'displaced') and x['ts'] is not None)
        left = [g for ts, g in genes if r1b[g]['te'] < lo and g != gene]
        right = [g for ts, g in genes if r1b[g]['ts'] > hi and g != gene]
    def first(gs):
        for g in gs:
            x = r1x.get(g)
            if x and x['status'] in ('present', 'displaced') and x['chr'] == chrom:
                return x['ts']
        return None
    lx = first(reversed(left[-5:])); rx = first(right[:5])
    if lx is None or rx is None or lx == rx:
        return None
    return 1 if lx < rx else -1

def raw_record(asm, u, h, G, status, flags, win, extra):
    w = L.walk(h, G, u['protein'])
    rec = dict(asm=asm, gene=u['gene'], unit=u['unit_id'], query=u['unit_id'], qlen=u['qlen'], status=status, flags=flags,
               win=list(win) if win else None, chr=h['chr'], ts=h['ts'], te=h['te'], strand=h['strand'], qs=h['qs'], qe=h['qe'],
               AS=h['AS'], np=h['np'], fs=h['fs'], st=h['st'], cg=h['cg'], identity=h['identity'], positive=h['positive'],
               frameshifts=w['frameshifts'], stops=w['stops'], iruns=w['iruns'], druns=w['druns'], introns=w['introns'],
               misframed=w['misframed'], first_misframe=w['first_misframe'], native_stop_q=w['native_stop_q'],
               native_stop_g=w['native_stop_g'], ext_aa=w['ext_aa'], start=w['start'], resc_up=w['resc_up'], resc_down=w['resc_down'],
               stop_after=w['stop_after'], native_len=len(w['native_prot']), native_prot=w['native_prot'],
               start_ident=w['start_ident'], junction_repairs=w['junction_repairs'], **extra)
    return rec, w

def extract(rec, w, G, u):
    """v5.4 extract.py locus record (flank B_FLANK)."""
    r = rec; ch = G[r['chr']]
    lo = max(0, r['ts'] - C.B_FLANK); hi = min(len(ch), r['te'] + C.B_FLANK)
    cds, coords, cq = w['cds'], w['cds_coords'], w['cds_q']
    trimmed = False
    if 0 < r['qs'] <= 3 and r['resc_up'] == r['qs'] and r.get('start_ident', 0) >= C.START_MIN_IDENT:
        pc = list(range(r['ts'] - 3 * r['qs'], r['ts'])) if r['strand'] == '+' else list(range(r['te'] + 3 * r['qs'] - 1, r['te'] - 1, -1))
        prefix = ''.join(ch[p] for p in pc)
        if r['strand'] == '-':
            prefix = prefix.translate(L.comp)
        if prefix.startswith('ATG'):
            cds = prefix + cds; coords = pc + coords; cq = [i // 3 for i in range(len(pc))] + cq; trimmed = True
    tail_coords = list(range(r['te'], min(len(ch), r['te'] + 90))) if r['strand'] == '+' else list(range(r['ts'] - 1, max(-1, r['ts'] - 91), -1))
    tail = ''.join(ch[p] for p in tail_coords)
    if r['strand'] == '-':
        tail = tail.translate(L.comp)
    return dict(asm=r['asm'], chr=r['chr'], strand=r['strand'], lo=lo, hi=hi, genomic=ch[lo:hi], cds=cds + tail,
                cds_coords=coords + tail_coords, cds_q=cq + [r['qe'] + i // 3 for i in range(len(tail))], aligned_cds_length=len(cds),
                introns=w['introns'], qmap=w['qmap'], trimmed_start_rescue=trimmed)

def walk_flank(gene, side, r1, r1b, steps=C.B_FLANK_WALK, chr_order=None):
    """B-rev8-9: the next BTx623 gene outward from `gene` (BTx623 order on its chromosome; left = lower coordinates)
    that has a v4 round-1 hit in this assembly, within `steps` genes."""
    if chr_order is not None:
        pos = chr_order.rank.get(gene)
        if pos is None:
            return None
        ch, i = pos
        entries = chr_order.genes[ch]
        step = -1 if side == 'left_flank_gene' else 1
        for k in range(1, steps + 1):
            j = i + step * k
            if not 0 <= j < len(entries):
                return None
            nm = entries[j][2]
            x = r1.get(nm)
            if x and x['status'] in ('present', 'displaced') and x['chr']:
                return dict(x, gene=nm)
        return None
    me = r1b.get(gene)
    if not me or not me['chr'] or me['ts'] is None:
        return None
    order = sorted((x['ts'], g) for g, x in r1b.items() if x['chr'] == me['chr'] and x['ts'] is not None and x['status'] in ('present', 'displaced'))
    names = [g for ts, g in order]
    if gene not in names:
        return None
    i = names.index(gene); step = -1 if side == 'left_flank_gene' else 1
    for k in range(1, steps + 1):
        j = i + step * k
        if not 0 <= j < len(names):
            return None
        x = r1.get(names[j])
        if x and x['status'] in ('present', 'displaced') and x['chr']:
            return dict(x, gene=names[j])
    return None

def quick_intact(r, L_):
    return (r['qs'] == 0 and r['start'] == 'ATG' and not r['frameshifts'] and not r['stops'] and r['native_stop_q'] >= C.B_INTACT_MIN_COV * L_
            and (r['qe'] - r['qs']) >= C.B_INTACT_MIN_COV * L_ and not any(3 * x[1] >= C.B_INSERTION_LOF_NT for x in r['druns']))

def absence_check(run, asm, G, pending, tmp, scorer):
    """B-rev3-4 / B-rev3-11 (scoring in b_diamond.Scorer, B-perf-2 threads + cache). For every pending absent unit, every
    other template hit (qcov >= 0.5) is scored against the BTx623 proteome and the unit's own template. present
    elsewhere if a candidate's template bitscore > 0 and >= its best bitscore to any other BTx623 protein (the unit's
    own BTx623 gene excluded, every template type: B-rev3-15); ties -> present (uncertain). The 1e-5 e-value
    cutoff is applied after the search; the decision without it is recorded too."""
    import b_diamond as BD
    for k, (u, locus, cands) in enumerate(pending):
        rec = locus['raw']; res = []
        regions = [G[h['chr']][h['ts']:h['te']] for h in cands]
        sc = scorer.score(regions, u['unit_id'], u['protein'])
        for h, b in zip(cands, sc):
            st, so, sid = BD.compare(b, u['unit_id'], u['gene'], float('inf'))   # B-rev5-13: bitscore rule only, no e-value cutoff
            st0, so0, sid0 = BD.compare(b, u['unit_id'], u['gene'], 1e-5)   # recorded only: what a 1e-5 cutoff would have decided
            tid = 'TPL|' + u['unit_id']
            res.append(dict(chr=h['chr'], ts=h['ts'], te=h['te'], qcov=round(h['qcov'], 3), bitscore_template=st, best_other=sid, bitscore_other=so,
                            present_elsewhere=bool(st > 0 and st >= so), present_elsewhere_with_evalue_1e5_cutoff=bool(st0 > 0 and st0 >= so0),
                            template_hit_excluded_by_evalue=bool(b.get(tid) and b[tid][1] > 1e-5)))
        rec['absence_check'] = dict(n_candidates=len(cands), candidates=res[:20], dbsize=C.B_DIAMOND_DBSIZE,
                                    decision_would_change_with_evalue_1e5_cutoff=any(x['present_elsewhere'] for x in res) != any(x['present_elsewhere_with_evalue_1e5_cutoff'] for x in res))
        for h, x in zip(cands, res):
            x['own_v4_locus'] = bool(h.get('own_v4_locus'))
        if any(x['present_elsewhere'] for x in res):
            rec['status'] = 'absent_present_elsewhere'; rec['flags'].append('absence_check_present_elsewhere')
            if any(x['present_elsewhere'] and x['own_v4_locus'] for x in res):
                rec['flags'].append('present_at_own_v4_locus(B-rev10-7)')

def main(run, idx):
    require_compute()
    run = C.output(run)
    asm = C.assemblies()[idx - 1]
    final = C.output(run / 'loci' / f'{asm}.sqlite'); final.parent.mkdir(parents=True, exist_ok=True)
    import b_stage
    b_stage.guard(run / 'loci' / f'{asm}.done', [final, b_stage.atomic(final)])   # B-rev9-2: requeue-safe
    out = b_stage.atomic(final)
    T = json.load(gzip.open(run / 'templates/templates.json.gz'))['units']
    if os.environ.get('B_UNITS'):
        keep = set(open(os.environ['B_UNITS']).read().split())   # identity-check sample only
        T = [u for u in T if u['unit_id'] in keep]
    H = read_hits(run / 'miniprot' / f'{asm}.out.gz')
    r1 = {}
    for l in gzip.open(f'{C.V4_ANALYZE_R1}/{asm}.jsonl.gz', 'rt'):
        x = json.loads(l)
        r1[x['gene']] = dict(status=x['status'], win=x['win'], chr=x.get('chr'), ts=x.get('ts'), te=x.get('te'), flags=x.get('flags', []),
                             n_anchor=x.get('n_anchor'))
    G = L.load_genome(asm)
    GI = GeneIndex(r1)
    HB = H if asm == 'BTx623' else read_hits(run / 'miniprot' / 'BTx623.out.gz')
    r1b = {}
    for l in gzip.open(f'{C.V4_ANALYZE_R1}/BTx623.jsonl.gz', 'rt'):
        x = json.loads(l)
        r1b[x['gene']] = dict(status=x['status'], chr=x.get('chr'), ts=x.get('ts'), te=x.get('te'))
    GIB = GeneIndex(r1b)
    chr_order = ChrOrder(r1b)
    pending = []
    tmp = Path(os.environ['TMPDIR']) if os.environ.get('TMPDIR') else C.output(C.ROOT / 'tmp')   # B-rev9-6: node-local per-job temp
    tmp.mkdir(parents=True, exist_ok=True)
    import b_diamond as BD
    scorer = BD.Scorer(run, asm, tmp)
    print(asm, 'genome', len(G), 'hits for', len(H), 'queries', file=sys.stderr)
    db = sqlite3.connect(out); db.execute('PRAGMA journal_mode=OFF')
    db.execute('CREATE TABLE loci (unit TEXT PRIMARY KEY, record BLOB)')

    def finalize_unit(u, hs, flags, extra, win, own, chosen, status):
        rec = dict(asm=asm, gene=u['gene'], unit=u['unit_id'], query=u['unit_id'], qlen=u['qlen'], status=status, flags=flags,
                   win=list(win) if win else None, **extra)
        locus = dict(raw=rec)
        copies = []
        if chosen is not None:
            rec, w = raw_record(asm, u, chosen, G, status, flags, win, extra)
            locus = dict(raw=rec, **extract(rec, w, G, u))
            rec['gap_in_gene'] = L.gap_in(G, rec['chr'], rec['ts'], rec['te'], nrun=C.GAP_NRUN)
            rec['n_run_any'] = 'N' * 10 in G[rec['chr']][rec['ts']:rec['te']]
            others = [x for x in hs if x is not chosen and (x['chr'] != chosen['chr'] or overlap(x['ts'], x['te'], chosen['ts'], chosen['te']) < 0.5 * (chosen['te'] - chosen['ts']))
                      and x['qcov'] >= C.COPY_MIN_QCOV and x['AS'] >= C.COPY_MIN_SCORE * chosen['AS']]
            for x in others[:8]:
                cr, cw = raw_record(asm, u, x, G, 'copy', [], None, {})
                tand = x['chr'] == chosen['chr'] and abs(x['ts'] - chosen['ts']) < C.TANDEM_DIST
                in_win = bool(win) and x['chr'] == win[0] and overlap(x['ts'], x['te'], win[1], win[2]) > 0
                copies.append(dict(chr=x['chr'], ts=x['ts'], te=x['te'], strand=x['strand'], AS=x['AS'], qcov=round(x['qcov'], 3),
                                   identity=x['identity'], tandem=tand, in_window=in_win, ratio_AS=round(x['AS'] / max(1, chosen['AS']), 3),
                                   quick_intact=quick_intact(cr, u['qlen']), native_len=cr['native_len'],
                                   frameshifts=len(cr['frameshifts']), stops=len(cr['stops']), qs=cr['qs'], qe=cr['qe']))
            rec['n_copy_tandem'] = sum(c['tandem'] for c in copies)
            rec['n_copy_other'] = sum(not c['tandem'] for c in copies)
            rec['n_copy_ge095_AS'] = sum(c['ratio_AS'] >= C.CLOSE_PARALOG_RATIO for c in copies)   # column only (B-rev3-3)
            rec['copies'] = copies
            rec['start_assessment'] = b_start.assess(rec, w, G, u)
        elif hs:
            x = hs[0]
            cr, cw = raw_record(asm, u, x, G, 'copy', [], None, {})
            rec['best_elsewhere'] = dict(chr=x['chr'], ts=x['ts'], te=x['te'], AS=x['AS'], qcov=round(x['qcov'], 3), identity=x['identity'],
                                         quick_intact=quick_intact(cr, u['qlen']), native_len=cr['native_len'])
        if status == 'absent':
            cands = [h for h in hs if h['qcov'] >= C.COPY_MIN_QCOV]
            if own and u['gene_kind'] == 'btx623_gene':
                cands = cands + [dict(chr=own[0], ts=own[1], te=own[2], qcov=1.0, own_v4_locus=True)]
            rec['absence_check'] = dict(n_candidates=len(cands))
            if cands:
                pending.append((u, locus, cands)); return
        db.execute('INSERT INTO loci VALUES (?,?)', (u['unit_id'], zlib.compress(json.dumps(locus, separators=(',', ':')).encode())))

    # Single-pass unit processing: only the small subset of units needing RBH DIAMOND scores are deferred.
    deferred = []
    for u in T:
        hs = H.get(u['unit_id'], [])
        flags = []; extra = {}
        own = None; partner = None; win = None
        if u['gene_kind'] == 'btx623_gene':
            x = r1.get(u['gene'])
            if x:
                win = tuple(x['win']) if x['win'] else None
                if x['status'] in ('present', 'displaced') and x['chr']:
                    own = (x['chr'], x['ts'], x['te'])
                extra['v4_r1'] = dict(status=x['status'], own_hit=own, n_anchor=x['n_anchor'], flags=x['flags'])
            if u['role'] == 'shared':
                pg = (u['a_flags'].get('shared_ancestral_model') or '')
                if pg.startswith('Sobic.') and pg in r1 and r1[pg]['chr']:
                    partner = (r1[pg]['chr'], r1[pg]['ts'], r1[pg]['te'])
                extra['shared_partner'] = pg; extra['partner_hit'] = partner
        else:
            m = u['missing']; fl = []
            for side in ('left_flank_gene', 'right_flank_gene'):
                x = r1.get(m[side])
                if not (x and x['status'] in ('present', 'displaced') and x['chr']):
                    x = walk_flank(m[side], side, r1, r1b, chr_order=chr_order)
                    if x:
                        extra.setdefault('flank_walked', []).append(dict(side=side, gene=x['gene']))
                if x and x['status'] in ('present', 'displaced') and x['chr']:
                    fl.append((x['chr'], x['ts'], x['te']))
            if len(fl) == 2 and fl[0][0] == fl[1][0] and max(f[2] for f in fl) - min(f[1] for f in fl) <= 5_000_000:
                win = (fl[0][0], max(0, min(f[1] for f in fl) - C.B_MISSING_FLANK_PAD), max(f[2] for f in fl) + C.B_MISSING_FLANK_PAD, 2, 2)
                extra['interval_basis'] = 'both_flanking_genes'
            elif fl:
                f = fl[0]
                win = (f[0], max(0, f[1] - C.WINDOW_PAD), f[2] + C.WINDOW_PAD, 1, 0)
                flags.append('one_flank_only'); extra['interval_basis'] = 'one_flanking_gene'
            else:
                extra['interval_basis'] = 'no_flanking_gene_hits'
        chosen = None; status = None
        if win is None:
            status = 'absent_nosynteny'   # B-rev5-7 / HITCHOICE hardcoded
            if hs:
                flags.append('hits_without_syntenic_window')
            finalize_unit(u, hs, flags, extra, win, own, chosen, status)
            continue
        ch, lo, hi = win[0], win[1], win[2]
        ins = [h for h in hs if h['chr'] == ch and overlap(h['ts'], h['te'], lo, hi) > 0]
        if partner:
            ex = [h for h in ins if h['chr'] == partner[0] and overlap(h['ts'], h['te'], partner[1], partner[2]) > 0]
            ins = [h for h in ins if h not in ex]
            if ex:
                flags.append('partner_locus_hits_excluded')
        if own and ins:
            on = [h for h in ins if h['chr'] == own[0] and overlap(h['ts'], h['te'], own[1], own[2]) >= 0.3 * min(h['te'] - h['ts'], own[2] - own[1])]
            if on:
                ins = on
            else:
                flags.append('not_at_btx623_ortholog_hit')
        elif u['gene_kind'] == 'btx623_gene' and not own:
            flags.append('no_v4_r1_ortholog_hit')
        excl = {u['gene'], extra.get('shared_partner', '')}
        if not ins and own and u['gene_kind'] == 'btx623_gene':
            rh = realign_masked(u, G, own[0], max(0, own[1] - C.B_FLANK), own[2] + C.B_FLANK, [], tmp)
            rh = [h for h in rh if overlap(h['ts'], h['te'], own[1], own[2]) > 0]
            flags.append('realigned_on_own_v4_locus' if rh else 'own_v4_locus_realigned_nothing_found')
            ins = rh
        if ins:
            clean = [h for h in ins if not GI.others(h['chr'], hit_blocks(h), excl, own)]
            if clean:
                if clean[0] is not ins[0]:
                    flags.append('chose_hit_not_overlapping_other_gene_loci')
                ins = clean
            else:
                other = GI.others(ins[0]['chr'], hit_blocks(ins[0]), excl, own)
                extra['borrowed_loci'] = sorted(other)
                seg = (max(0, own[1] - 50000), own[2] + 50000) if own else (lo, min(hi, lo + 2_000_000))
                msk = [sp for sp in GI.spans(ch, seg[0], seg[1], excl) if not (own and own[0] == ch and overlap(sp[0], sp[1], own[1], own[2]) > 0)]
                rh = realign_masked(u, G, ch, seg[0], seg[1], msk, tmp)
                if own:
                    rh = [h for h in rh if overlap(h['ts'], h['te'], own[1], own[2]) > 0]
                rh = [h for h in rh if not GI.others(h['chr'], hit_blocks(h), excl, own)]
                flags.append('realigned_other_gene_loci_masked')
                ins = rh
        if ins:
            anchor = own if own and own[0] == ch else (ins[0]['chr'], ins[0]['ts'], ins[0]['te'])
            bref = None; orient = None
            bown = r1b.get(u['gene']) if u['gene_kind'] == 'btx623_gene' else None
            if bown and bown['status'] in ('present', 'displaced') and bown['chr']:
                bo = (bown['chr'], bown['ts'], bown['te'])
                bpart = r1b.get(extra.get('shared_partner', ''))
                bc = sorted(dedup([h for h in HB.get(u['unit_id'], []) if h['chr'] == bo[0] and h['qcov'] >= C.COPY_MIN_QCOV
                                   and h['te'] > bo[1] - C.TANDEM_DIST and h['ts'] < bo[2] + C.TANDEM_DIST
                                   and not (bpart and bpart['chr'] == h['chr'] and overlap(h['ts'], h['te'], bpart['ts'], bpart['te']) > 0)
                                   and not GIB.others(h['chr'], hit_blocks(h), excl, bo)]), key=lambda h: h['ts'])
                bi = [i for i, h in enumerate(bc) if overlap(h['ts'], h['te'], bo[1], bo[2]) >= 0.3 * min(h['te'] - h['ts'], bo[2] - bo[1])]
                bref = (bc, bi[0] if len(bi) == 1 else None)
                if bc and bref[1] is not None:
                    orient = array_orientation(u['gene'], (bo[0], min(h['ts'] for h in bc), max(h['te'] for h in bc)), r1b, r1, ch, chr_order=chr_order)
            pool = [h for h in hs if h['chr'] == ch and overlap(h['ts'], h['te'], lo, hi) > 0 and (not partner or not (h['chr'] == partner[0] and overlap(h['ts'], h['te'], partner[1], partner[2]) > 0))
                    and (h.get('realigned_masked') or not GI.others(h['chr'], hit_blocks(h), excl, own))]
            if 'realigned_other_gene_loci_masked' in flags:
                pool = ins
            own_ch = own if own and own[0] == ch else None
            strict_flag = (u['gene_kind'] == 'btx623_gene')
            pending_cands = []
            def rbh_defer(cand):
                pending_cands.append(cand)
                return None
            pick, res, ncand, sim_pick = resolve_tandem(pool, anchor, own_ch, bref, orient, rbh_defer, strict=strict_flag)
            if res == 'rbh_pending':
                deferred.append((u, hs, flags, extra, win, own, own_ch, ins, pool, anchor, bref, orient, strict_flag, pending_cands[0]))
                continue
            extra['tandem_resolution'] = dict(resolution=res, n_candidates=ncand, orientation=orient, btx623_self_check=bool(bref and bref[1] is not None))
            if sim_pick != 'unset':
                extra['tandem_resolution']['similarity_margin_pick_ts'] = sim_pick
            if res == 'unresolved':
                flags.append('paralog_ambiguous_tandem')
                pick = ins[0]
            elif pick is None:
                pick = ins[0]
            elif res in ('similarity', 'gene_order', 'own_syntenic_hit', 'reciprocal_best_hit'):
                flags.append('tandem_ortholog_resolved_by_' + res)
            chosen = pick; status = 'present'
            if own and not (chosen['chr'] == own[0] and overlap(chosen['ts'], chosen['te'], own[1], own[2]) > 0) and 'not_at_btx623_ortholog_hit' not in flags:
                flags.append('not_at_btx623_ortholog_hit')
            if hs and hs[0] is not chosen and hs[0]['AS'] > 1.05 * chosen['AS']:
                flags.append('ortholog_not_best_hit')
        else:
            if 'realigned_other_gene_loci_masked' in flags:
                flags.append('masked_realignment_found_nothing(B-rev8-7: normal absence path)')
            disp = [h for h in hs if h['qcov'] >= 0.8 and h['np'] >= 0.95 * (h['qe'] - h['qs'])]
            if disp:
                # B-rev5-8 / HITCHOICE hardcoded: strong non-syntenic hit goes through the absence check, never to calling
                flags.append('strong_non_syntenic_hit_sent_to_absence_check')
            if L.gap_in(G, ch, lo, hi):
                status = 'absent_gap'
            else:
                status = 'absent'
                if hs:
                    flags.append('paralog_elsewhere')
        finalize_unit(u, hs, flags, extra, win, own, chosen, status)

    # Batch-score only the deferred RBH tandem units (pre-warm shared BTx623 proteome DIAMOND search in ONE call)
    if deferred:
        all_btx_items = []
        for item in deferred:
            cand = item[-1]
            for h in cand:
                seq = G[h['chr']][h['ts']:h['te']]
                all_btx_items.append((BD.sha(seq) + '|' + scorer.btx_tag + '|' + scorer.ptag, seq))
        scorer._run(scorer.btx_db, all_btx_items, 'btx623')
        for (u, hs, flags, extra, win, own, own_ch, ins, pool, anchor, bref, orient, strict_flag, cand) in deferred:
            regs = [G[h['chr']][h['ts']:h['te']] for h in cand]
            sc = scorer.score(regs, u['unit_id'], u['protein'])
            rbh_scores = [BD.compare(b, u['unit_id'], u['gene'], float('inf'))[:2] for b in sc]
            pick, res, ncand, sim_pick = resolve_tandem(pool, anchor, own_ch, bref, orient, lambda _: rbh_scores, strict=strict_flag)
            extra['tandem_resolution'] = dict(resolution=res, n_candidates=ncand, orientation=orient, btx623_self_check=bool(bref and bref[1] is not None))
            if sim_pick != 'unset':
                extra['tandem_resolution']['similarity_margin_pick_ts'] = sim_pick
            if res == 'unresolved':
                flags.append('paralog_ambiguous_tandem')
                pick = ins[0]
            elif pick is None:
                pick = ins[0]
            elif res in ('similarity', 'gene_order', 'own_syntenic_hit', 'reciprocal_best_hit'):
                flags.append('tandem_ortholog_resolved_by_' + res)
            chosen = pick; status = 'present'
            if own and not (chosen['chr'] == own[0] and overlap(chosen['ts'], chosen['te'], own[1], own[2]) > 0) and 'not_at_btx623_ortholog_hit' not in flags:
                flags.append('not_at_btx623_ortholog_hit')
            if hs and hs[0] is not chosen and hs[0]['AS'] > 1.05 * chosen['AS']:
                flags.append('ortholog_not_best_hit')
            finalize_unit(u, hs, flags, extra, win, own, chosen, status)

    if pending:
        # Pre-warm shared BTx623 proteome DIAMOND search across ALL pending absence units in ONE call
        all_abs_items = []
        for u, locus, cands in pending:
            for h in cands:
                seq = G[h['chr']][h['ts']:h['te']]
                all_abs_items.append((BD.sha(seq) + '|' + scorer.btx_tag + '|' + scorer.ptag, seq))
        scorer._run(scorer.btx_db, all_abs_items, 'btx623')
        absence_check(run, asm, G, pending, tmp, scorer)
        for u, locus, cands in pending:
            db.execute('INSERT INTO loci VALUES (?,?)', (u['unit_id'], zlib.compress(json.dumps(locus, separators=(',', ':')).encode())))
    db.commit(); db.close()
    os.replace(out, final)
    b_stage.finish(run / 'loci' / f'{asm}.done', json.dumps(dict(rule_version=C.B_RULE_VERSION, diamond_runs=scorer.calls, diamond_cache_hits=scorer.hits)) + '\n')
    print('done', asm, len(T), f'(deferred_rbh={len(deferred)}, pending_abs={len(pending)})', file=sys.stderr)

if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]))
