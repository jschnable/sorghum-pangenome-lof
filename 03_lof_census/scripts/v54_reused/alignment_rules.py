"""LoF rules applied to one gene x assembly record (raw facts from 05_analyze.py) against one reference protein.

ref = dict(qlen, starts_M, introns=[(q, phase)], noncanon=set(q))
Every lesion: dict(type, q (0-based aa where the protein is first affected), lost (fraction of the reference protein
removed/affected), lof (bool: lost >= LOST_FRAC), gpos (assembly forward coordinate), detail, key (allele identity key),
small_indel (bool), hp (homopolymer run at the lesion, frameshifts only)).
Lesion types: frameshift, stop_gained, start_lost, splice_site, CDS_insertion (novel intron >= NOVEL_INTRON_MIN nt inside
reference exon sequence), CDS_insertion_inframe (>= INFRAME_INS_LOF_AA extra codons, no stop), CDS_insertion_stop
(stop codon inside extra in-frame genome codons), inframe_deletion (>= LOST_FRAC of the protein missing internally),
frameshift_compensated (frame restored, but >= LOST_FRAC of the protein mis-framed), Nterm_missing / Cterm_missing
(unaligned ends >= LOST_FRAC), gene_absent (no hit at the syntenic position, no assembly gap there).
"""
import config as C
STOPS = {'TAA', 'TAG', 'TGA'}

def frame_runs(fsl):
    """sorted frameshift events -> list of (q, shift_after, event); shift = cumulative genome-extra nt mod 3."""
    out = []; s = 0
    for e in sorted(fsl, key=lambda e: e[0]):
        q, op, n = e[0], e[1], e[2]
        s = (s + (n if op == 'F' else n - 3)) % 3
        out.append((q, s, e))
    return out

def classify(r, ref):
    L = ref['qlen']; LOST = C.LOST_FRAC
    st = r['status']
    if st in ('absent_gap', 'absent_nosynteny'):
        return dict(state='unresolved', why=st, lesions=[], intact_strict=False, qcov=0.0)
    if st == 'absent':
        les = dict(type='gene_absent', q=0, lost=1.0, lof=True, gpos=-1, detail=f"no hit in syntenic window {r['win']}",
                   key=('gene_absent',), small_indel=False, hp=0)
        return dict(state='LoF', why='gene_absent', lesions=[les], intact_strict=False, qcov=0.0)
    qs, qe = r['qs'], r['qe']; qcov = (qe - qs) / L
    les = []
    def add(t, q, lost, gpos, detail, key, small=False, hp=0):
        les.append(dict(type=t, q=q, lost=round(lost, 4), lof=lost >= LOST, gpos=gpos, detail=detail, key=key, small_indel=small, hp=hp))
    # --- truncation (native ORF stops early) ---
    ns = r['native_stop_q']
    if ns < L * (1 - LOST) and ns < qe:
        runs = frame_runs(r['frameshifts'])
        shift = 0; run_start = None
        for q, s, e in runs:
            if q > ns: break
            if shift == 0 and s != 0: run_start = e
            shift = s
        if shift != 0 and run_start is not None:
            q, op, n, gp, seq, hp = run_start
            # Raw miniprot signature only; exact DNA event identity is built in events.py.
            # This legacy carrier run is diagnostic; events.py reconstructs the longer allele.
            add('frameshift', q, 1 - q / L, gp, f"{op}{n} {'+' + seq if op == 'F' else '-' + str(3 - n) + 'nt'}; native stop at aa {ns}",
                ('frameshift', q, op, n, seq, shift, ns), small=True, hp=hp)
        else:
            sc = [x for x in r['stops'] if x[0] == ns]
            dr = [x for x in r['druns'] if x[0] == ns]
            if sc:
                add('stop_gained', ns, 1 - ns / L, sc[0][2], f"codon {sc[0][1]} at aa {ns}", ('stop', ns, sc[0][1] if sc else 'unknown'))
            elif dr:
                add('CDS_insertion_stop', ns, 1 - ns / L, dr[0][2], f"{dr[0][1]} extra genome codons incl. stop at aa {ns}",
                    ('stop', ns, sc[0][1] if sc else 'unknown'))
            else:
                add('stop_gained', ns, 1 - ns / L, r['native_stop_g'], f"native stop at aa {ns} (frame 0, no aligned stop codon)",
                    ('stop', ns, sc[0][1] if sc else 'unknown'))
    elif qe < L * (1 - LOST) and ns >= qe:
        add('Cterm_missing', qe, (L - qe) / L, r['te'] if r['strand'] == '+' else r['ts'], f"aa {qe}-{L} unaligned",
            ('Cterm_missing', qe))
    # --- start ---
    if qs == 0 and ref['starts_M'] and r['start'] != 'ATG' and r['resc_up'] < 0 and r['resc_down'] < 0 and r.get('start_ident', 1) >= C.START_MIN_IDENT:
        g0 = r['ts'] if r['strand'] == '+' else r['te'] - 1
        add('start_lost', 0, 1.0, g0, f"start codon {r['start']}", ('start_lost', r['start']))
    if qs >= L * LOST:
        add('Nterm_missing', 0, qs / L, r['ts'] if r['strand'] == '+' else r['te'], f"aa 0-{qs} unaligned", ('Nterm_missing', qs))
    # --- introns ---
    rint = ref['introns']
    for (q, ph, ln, d, a, g0, g1) in r['introns']:
        m = [x for x in rint if abs(x[0] - q) <= C.NOVEL_INTRON_TOL]
        if m:
            if (d, a) not in C.CANON_SPLICE and not any(abs(x - q) <= C.NOVEL_INTRON_TOL for x in ref['noncanon']):
                add('splice_site', q, 1 - q / L, g0, f"intron at aa {q} ({ln} nt) {d}..{a}", ('splice_site', m[0][0], d, a))
        elif ln >= C.NOVEL_INTRON_SV_MIN:
            # Genomic insertion with an aligner-implied transcript: neither
            # established intact rescue nor an experimentally confirmed LoF.
            add('CDS_insertion_large', q, 1 - q / L, g0, f"{ln}-nt insertion (large-insertion class; splice pair {d}..{a} "
                f"{'canonical' if (d, a) in C.CANON_SPLICE else 'non-canonical'}) spliced around by aligner at aa {q}; {g0}-{g1}",
                ('CDS_insertion_large', q, ln))
        elif ln >= C.NOVEL_INTRON_MIN:
            canon = (d, a) in C.CANON_SPLICE
            # v4: a 30-499 nt novel intron with canonical splice sites and continued alignment is not LoF (recorded only)
            add('CDS_insertion' if not canon else 'novel_intron', q, (1 - q / L) if not canon else 0.0, g0,
                f"{ln}-nt {'non-canonical' if not canon else 'canonical'} novel intron at aa {q} ({d}..{a}); {g0}-{g1}",
                ('CDS_insertion' if not canon else 'novel_intron', q, ln))
    for x in les:
        if x['type'] == 'CDS_insertion_large':
            x['lof'] = False
            x['structural_candidate'] = x['lost'] >= LOST
    # --- in-frame indels ---
    for q, n in r['iruns']:
        if n >= L * LOST:
            add('inframe_deletion', q, n / L, -1, f"{n} aa missing at aa {q}", ('inframe_deletion', q, n))
    for q, n, gp in r['druns']:
        if n >= C.INFRAME_INS_LOF_AA and not any(x['type'] == 'CDS_insertion_stop' and x['q'] == q for x in les):
            add('CDS_insertion_inframe', q, 1 - q / L, gp, f"{n} extra in-frame codons at aa {q}", ('CDS_insertion_inframe', q, n))
    # --- compensated frameshifts ---
    if not any(x['type'] in ('frameshift', 'stop_gained', 'CDS_insertion_stop') for x in les) and r['misframed'] >= L * LOST:
        fsl = sorted(r['frameshifts'], key=lambda e: e[0])
        e = fsl[0] if fsl else None
        add('frameshift_compensated', r['first_misframe'], r['misframed'] / L, e[3] if e else -1,
            f"{r['misframed']} aa read out of frame from aa {r['first_misframe']}",
            ('frameshift_compensated', r['first_misframe'], e[1] if e else '', e[2] if e else 0,
             ((e[2] if e[1] == 'F' else e[2] - 3) % 3) if e else 0),
            small=True, hp=e[5] if e else 0)
    # v5: no extension exemptions in calling. Reject unjustified replacements
    # during selection; sequence evidence is never erased by homology boundaries.
    lof = [x for x in les if x['lof']]
    ext_ok = r['ext_aa'] >= 0 and r['ext_aa'] <= 0.05 * L
    # Observed ATG or explicit in-frame rescue ATG is required for every reference;
    # an alignment that starts after aa 0 never passes (start not observed)
    start_ok = (qs == 0 and (r['start'] == 'ATG' or r['resc_up'] >= 0 or r['resc_down'] >= 0)) or (0 < qs <= 3 and r['resc_up'] == qs and r.get('start_ident',0)>=C.START_MIN_IDENT)
    end_ok = ext_ok or (r['native_stop_q'] >= L * (1 - LOST) and r['native_stop_q'] <= L * 1.05)
    pending=any(x.get('structural_candidate') for x in les)
    intact_strict = (not lof) and not pending and qcov >= C.INTACT_MIN_QCOV and start_ok and end_ok
    return dict(state='LoF' if lof else 'insertion_transcript_pending' if pending else 'intact', why=','.join(sorted(set(x['type'] for x in lof))), lesions=les,
                intact_strict=intact_strict, qcov=round(qcov, 4), start_ok=start_ok, end_ok=end_ok)

def extended(r, L):
    """native ORF >= EXT_TRIGGER_FRAC longer than the reference (read-through / longer allele)."""
    return r['status'] in ('present', 'displaced') and r['native_stop_q'] >= L * (1 + C.EXT_TRIGGER_FRAC)


FAMILY = {'stop_gained': 'stop', 'CDS_insertion_stop': 'stop'}
def same(x, y):
    """Exact equality only; raw alignment signatures are not normalized events.
    Kept for regression tests. v5 does not propagate self masks to other assemblies.
    """
    return x['type'] == y['type'] and tuple(x['key']) == tuple(y['key'])

def consequence(x):
    """Raw exact consequence diagnostic for regression tests, never event identity."""
    t = FAMILY.get(x['type'], x['type'])
    if t == 'frameshift': return ('fs', x['key'][5], x['key'][6])
    if t == 'stop': return ('stop', x['key'][1])
    return None

def self_artifacts(btx_class, ref):
    """Legacy diagnostic retained for reproductions; production never propagates masks."""
    if btx_class is None: return [], []
    mask, keep = [], []
    for x in btx_class['lesions']:
        if any(abs(x['q'] - m) <= C.NOVEL_INTRON_TOL for m in ref.get('micro', [])): keep.append(x)
        else: mask.append(x)
    return mask, keep

def apply_mask(k, mask):
    """remove masked lesions from a classify() result; recompute state."""
    if not mask: return k
    les = [x for x in k['lesions'] if not any(same(x, m) for m in mask)]
    lof = [x for x in les if x['lof']]
    masked = len(k['lesions']) - len(les)
    pending=any(x.get('structural_candidate') for x in les)
    out = dict(k, lesions=les, state=('LoF' if lof else ('unresolved' if k['state'] == 'unresolved' else 'insertion_transcript_pending' if pending else 'intact')),
               why=','.join(sorted(set(x['type'] for x in lof))), n_masked=masked)
    # v4: recompute intact_strict with all criteria (v3 used coverage alone here)
    out['intact_strict'] = (not lof) and not pending and out['qcov'] >= C.INTACT_MIN_QCOV and k.get('start_ok', False) and k.get('end_ok', False) \
        if k['state'] != 'unresolved' else False
    return out

def btx_masks(btx_jsonl, REF):
    """gene -> (mask lesions, kept micro-intron lesions) from BTx623's round-1 self-alignment."""
    import gzip, json
    out = {}
    for l in gzip.open(btx_jsonl, 'rt'):
        rr = json.loads(l)
        if rr['status'] not in ('present', 'displaced'): continue
        k = classify(rr, REF[rr['gene']])
        out[rr['gene']] = self_artifacts(k, REF[rr['gene']])
    return out
