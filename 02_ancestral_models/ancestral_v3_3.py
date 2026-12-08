"""v3.3: identical to ancestral_v3_1.py except that it imports cv6lib_v3_3 (keeps the PAF cs per alignment, V33-3b).
v3.1 (2026-10-24): identical to ancestral_v3.py except that it imports cv6lib_v3_1 (corrected miniprot break
parser, V31-3).
v3 (2026-10-24, reviews of v2): consensus start prefers ATG (V3-5). Otherwise identical to v2.
v2 (2026-10-24, James-approved): exact break positions from miniprot PAF tags, start/stop
terminal tolerance (10 aa), micro-exon rescue. Otherwise identical to ancestral.py (v1).

Gene-relative ancestral model from supporting outgroup orthologs, and its projection onto BTx623.

Layer 1 (ancestral_model): codon-aware alignment (MAFFT protein alignment, back-translated) of the
supporting outgroup CDSs. Introns (with phase), exons, start and stop are placed on alignment columns
and on a majority-rule consensus CDS. Every feature carries the species that support it
(homeologs of one species count once).

Layer 2 (btx623_projection): each outgroup protein is spliced-aligned to the BTx623 locus with
miniprot; ancestral features are placed in BTx623 genomic coordinates or marked absent with a reason.
James's rule: absent_in_BTx623 (or any 'BTx623 broken/incomplete' call) needs >= 3 non-sorghum
species supporting the feature; otherwise the feature is lineage_variable.
"""
import os, collections, statistics
import cv6lib as L

MIN_SPECIES_CORE = 3
TERM_TOL_AA = 10          # v2: start/stop placed if an alignment reaches within 10 aa of the terminus
MICRO_NT = 30             # v2: exons shorter than this are micro-exons (rescue / never absent)
INTRON_COL_TOL = 3        # alignment columns: same intron if same phase and within this many columns
MIN_FRAMESHIFT_GAP = 30   # miniprot CDS pieces closer than this are a frameshift/indel, not an intron
CANONICAL = {('GT', 'AG'), ('GC', 'AG'), ('AT', 'AC')}


def sp_count(seqs):
    return len({s['species'] for s in seqs})


def back_translate(aln_prot, cds):
    out = []; i = 0
    for a in aln_prot:
        if a == '-': out.append('---')
        else: out.append(cds[3 * i:3 * i + 3]); i += 1
    return ''.join(out)


def build_model(gene, orthos, tmpdir):
    """orthos: list of dicts with keys species, gene, cds (with stop if present), exon_lengths (CDS exon
    lengths in transcription order), introns_dinuc (list of 'GT-AG' etc. per intron, outgroup genome).
    Returns model dict or None."""
    seqs = []
    for o in orthos:
        cds = o['cds'].upper()
        has_stop = len(cds) >= 3 and cds[-3:] in L.STOPS
        core = cds[:-3] if has_stop else cds
        core = core[:len(core) - len(core) % 3]
        prot = L.translate(core).replace('*', 'X')
        if len(prot) < 10: continue
        seqs.append(dict(o, name=f"{o['species']}|{o['gene']}", core=core, prot=prot,
                         stop_codon=cds[-3:] if has_stop else ''))
    if not seqs: return None
    aln = L.mafft_align([(s['name'], s['prot']) for s in seqs], tmpdir)
    ncol = len(next(iter(aln.values())))
    for s in seqs:
        a = aln[s['name']]; s['aln'] = a
        s['colmap'] = [c for c, ch in enumerate(a) if ch != '-']   # residue index -> column
        s['codon_aln'] = back_translate(a, s['core'])
    species = sorted({s['species'] for s in seqs}, key=L.PRIORITY.index)
    nsp = len(species)
    # ---- start / stop columns
    starts = collections.defaultdict(set); stops = collections.defaultdict(set)
    for s in seqs:
        starts[s['colmap'][0]].add(s['species']); stops[s['colmap'][-1]].add(s['species'])

    def pick(d):
        return max(d.items(), key=lambda kv: (len(kv[1]), -min(L.PRIORITY.index(x) for x in kv[1])))[0]
    c_start = pick(starts); c_stop = pick(stops)
    if c_stop < c_start: c_start, c_stop = min(starts), max(stops)
    # ---- column presence (species-level)
    pres = [set() for _ in range(ncol)]
    for s in seqs:
        for c in s['colmap']: pres[c].add(s['species'])
    # species whose sequence spans each column (between its own first and last residue)
    spans = [set() for _ in range(ncol)]
    for s in seqs:
        for c in range(s['colmap'][0], s['colmap'][-1] + 1): spans[c].add(s['species'])
    keep = [c for c in range(c_start, c_stop + 1) if len(pres[c]) * 2 >= max(1, len(spans[c]))]
    keepset = set(keep)
    if c_start not in keepset: keep.insert(0, c_start); keepset.add(c_start)
    keep.sort()
    kept_before = {}
    n = 0
    for c in range(ncol):
        kept_before[c] = n
        if c in keepset: n += 1
    # ---- consensus codons
    bysp = collections.defaultdict(list)
    for s in seqs: bysp[s['species']].append(s)
    cons_codons = []
    for c in keep:
        votes = collections.Counter(); first = {}
        for sp in species:
            for s in bysp[sp]:
                cod = s['codon_aln'][3 * c:3 * c + 3]
                if cod != '---' and 'N' not in cod:
                    votes[cod] += 1; first.setdefault(cod, L.PRIORITY.index(sp)); break
        if not votes: cons_codons.append('NNN'); continue
        best = max(votes.items(), key=lambda kv: (kv[1], -first[kv[0]]))[0]
        if c == c_start and best != 'ATG':
            # v3: the start column is where the supporting species actually start; prefer their ATG
            # over the majority codon of species that start further upstream
            st_cod = [s['codon_aln'][3 * c:3 * c + 3] for s in seqs if s['colmap'][0] == c]
            if 'ATG' in st_cod or 'ATG' in votes: best = 'ATG'
        cons_codons.append(best)
    stopvotes = collections.Counter(s['stop_codon'] for s in seqs if s['stop_codon'])
    stop_codon = stopvotes.most_common(1)[0][0] if stopvotes else 'TAA'
    cons_cds = ''.join(cons_codons) + stop_codon
    cons_prot = L.translate(cons_cds)
    cons_internal_stops = cons_prot[:-1].count('*')
    # ---- introns
    events = []
    for s in seqs:
        acc = 0; nres = len(s['prot'])
        for i, Lx in enumerate(s['exon_lengths'][:-1]):
            acc += Lx
            k, ph = acc // 3, acc % 3
            if k >= nres:          # intron inside / just before the stop codon
                col = s['colmap'][-1] + 1
            else:
                col = s['colmap'][k]
            din = s['introns_dinuc'][i] if i < len(s.get('introns_dinuc', [])) else 'NA'
            events.append(dict(col=col, phase=ph, species=s['species'], gene=s['gene'], res=k, dinuc=din,
                               gcoords=s['introns_gcoords'][i] if i < len(s.get('introns_gcoords', [])) else None))
    events.sort(key=lambda e: (e['phase'], e['col']))
    clusters = []
    for e in events:
        for cl in clusters:
            if cl['phase'] == e['phase'] and abs(cl['col0'] - e['col']) <= INTRON_COL_TOL:
                cl['ev'].append(e); break
        else:
            clusters.append(dict(phase=e['phase'], col0=e['col'], ev=[e]))
    introns = []
    for cl in clusters:
        cols = [e['col'] for e in cl['ev']]
        col = int(statistics.median_low(cols))
        sup = sorted({e['species'] for e in cl['ev']}, key=L.PRIORITY.index)
        cover = {x for x in spans[min(col, ncol - 1)]} if col < ncol else set(species)
        cover |= set(sup)
        consensus = len(sup) * 2 >= len(cover) and (len(sup) >= 2 or nsp == 1)
        inside = c_start <= col <= c_stop + 1
        r = kept_before.get(col, len(keep)) if col < ncol else len(keep)
        cons_off = 3 * r + cl['phase']
        if cl['phase'] == 0 and col in keepset: cons_off = 3 * r
        dins = ['%s:%s:%s' % (e['species'], e['gene'], e['dinuc']) for e in cl['ev']]
        canon = ['%s:%s' % (e['species'], 'Y' if tuple(e['dinuc'].split('-')) in CANONICAL else 'N') for e in cl['ev']]
        introns.append(dict(col=col, phase=cl['phase'], support=sup, n_support=len(sup), n_cover=len(cover),
                            consensus=bool(consensus and inside), cons_offset=cons_off, dinucs=dins, canonical=canon,
                            events=cl['ev'], col_spread=max(cols) - min(cols)))
    introns.sort(key=lambda x: x['cons_offset'])
    cons_introns = [x for x in introns if x['consensus']]
    # dedupe consensus introns landing on the same consensus offset
    seen = set(); ded = []
    for x in cons_introns:
        if x['cons_offset'] in seen or x['cons_offset'] <= 0 or x['cons_offset'] >= len(cons_cds) - 3:
            x['consensus'] = False; continue
        seen.add(x['cons_offset']); ded.append(x)
    cons_introns = ded
    for i, x in enumerate(cons_introns): x['fid'] = f'I{i + 1}'
    k = 0
    for x in introns:
        if not x['consensus']:
            k += 1; x['fid'] = f'LI{k}'   # lineage-specific / non-consensus intron
    # ---- exons (consensus CDS coordinates, 0-based half-open)
    bounds = [0] + [x['cons_offset'] for x in cons_introns] + [len(cons_cds)]
    # consensus residue -> column
    res2col = keep
    exons = []
    for i in range(len(bounds) - 1):
        a, b = bounds[i], bounds[i + 1]
        r0 = a // 3; r1 = min((b - 1) // 3, len(res2col) - 1)
        cols = res2col[r0:r1 + 1] if r0 <= r1 else []
        sup = []
        for sp in species:
            best = 0
            for s in bysp[sp]:
                if cols:
                    cov = sum(1 for c in cols if s['aln'][c] != '-') / len(cols)
                    best = max(best, cov)
            if best >= 0.5: sup.append(sp)
        exons.append(dict(fid=f'E{i + 1}', cons_start=a, cons_end=b, length=b - a, cols=(cols[0], cols[-1]) if cols else None,
                          support=sup, n_support=len(sup)))
    # ---- start / stop features
    start_sup = sorted(starts[c_start], key=L.PRIORITY.index)
    stop_sup = sorted(stops[c_stop], key=L.PRIORITY.index)
    alt_starts = {c: sorted(v) for c, v in starts.items() if c != c_start}
    alt_stops = {c: sorted(v) for c, v in stops.items() if c != c_stop}
    flags = []
    if alt_starts: flags.append('alternative_start')
    if any(c > c_stop for c in alt_stops): flags.append('C_terminal_extension_in_some')
    if any(c < c_stop for c in alt_stops): flags.append('C_terminal_truncation_in_some')
    if any(not x['consensus'] for x in introns): flags.append('lineage_specific_intron')
    if any(e['n_support'] < max(1, (nsp + 1) // 2) for e in exons): flags.append('weakly_supported_exon')
    if any(x['col_spread'] > 0 for x in cons_introns): flags.append('intron_column_jitter')
    if cons_internal_stops: flags.append('consensus_internal_stop')
    if cons_cds[:3] != 'ATG': flags.append('consensus_no_ATG')
    if len(cons_cds) % 3: flags.append('consensus_not_mod3')
    # per-seq extra columns (insertions relative to consensus) > 10 aa
    for s in seqs:
        ins = sum(1 for c in s['colmap'] if c not in keepset and c_start <= c <= c_stop)
        if ins > 10: flags.append(f'lineage_insertion:{s["species"]}:{ins}aa')
    return dict(gene=gene, seqs=seqs, species=species, n_species=nsp, aln=aln, ncol=ncol, keep=keep,
                c_start=c_start, c_stop=c_stop, cons_cds=cons_cds, cons_prot=cons_prot.rstrip('*'),
                introns=introns, cons_introns=cons_introns, exons=exons, start_sup=start_sup,
                stop_sup=stop_sup, alt_starts=alt_starts, alt_stops=alt_stops, flags=flags)


# --------------------------------------------------------------------------------------------
# Projection onto BTx623


def residue_genomic(aln_rec, r):
    """Approximate genomic coordinate (first base of codon) of query residue r (1-based) in a miniprot
    alignment; None if r is not inside an aligned CDS piece."""
    for gs, ge, ph, ts, te in aln_rec['cds']:
        if ts <= r <= te:
            ph = int(ph) if ph in '012' else 0
            if aln_rec['strand'] == '+':
                return min(ge, gs + ph + 3 * (r - ts))
            return max(gs, ge - ph - 3 * (r - ts))
    return None


def miniprot_introns(aln_rec):
    """Introns implied by gaps between consecutive CDS pieces (in query order): list of
    (res_before, res_after, lo, hi) genomic ascending."""
    out = []
    cds = aln_rec['cds']
    for a, b in zip(cds[:-1], cds[1:]):
        if aln_rec['strand'] == '+':
            lo, hi = a[1] + 1, b[0] - 1
        else:
            lo, hi = b[1] + 1, a[0] - 1
        if hi - lo + 1 >= MIN_FRAMESHIFT_GAP:
            out.append((a[4], b[3], lo, hi))
    return out


def default_def_ok(species):
    """Deficiency rule (James, Q4): >= 3 non-sorghum species, or both maize and Miscanthus."""
    S = set(x for x in species if x)
    return len(S) >= MIN_SPECIES_CORE or set(L.ANDRO) <= S


def project(model, fa, chrom, region_lo, region_hi, tmpdir, genomic_aln=None, offset_name='locus', span=None,
            def_ok=default_def_ok):
    """Run miniprot of every supporting protein against BTx623 chrom:region_lo-region_hi.
    genomic_aln: optional dict species -> list of (q_lo, q_hi, t_lo, t_hi, strand) minimap2 blocks
    (outgroup locus vs BTx623 region) used to give reasons for absence.
    Returns projection dict."""
    seq = fa.fetch(chrom, region_lo, region_hi)
    tfa = os.path.join(tmpdir, 'target.fa'); qfa = os.path.join(tmpdir, 'query.faa')
    with open(tfa, 'w') as f: f.write(f'>{offset_name}\n{seq}\n')
    with open(qfa, 'w') as f:
        for s in model['seqs']: f.write(f">{s['name']}\n{s['prot']}\n")
    try:
        allr = L.miniprot_full(tfa, qfa)
    except Exception:
        allr = {}
    off = region_lo - 1
    # one alignment per query: best-scoring one overlapping the focal gene span (if given)
    alns = {}
    for q, recs in allr.items():
        a = L.best_alignment(recs, span[0] - off, span[1] - off) if span else L.best_alignment(recs)
        if a is not None:
            a['overlaps_span'] = (not span) or (a['start'] <= span[1] - off and a['end'] >= span[0] - off)
            alns[q] = a
    for a in alns.values():
        a['start'] += off; a['end'] += off
        a['cds'] = [(gs + off, ge + off, ph, ts, te) for gs, ge, ph, ts, te in a['cds']]
        if a['stop']: a['stop'] = (a['stop'][0] + off, a['stop'][1] + off)
        a['breaks'] = [(k, q, gp + off) for k, q, gp in a.get('breaks', [])]
        a['qlen'] = len(next(s['prot'] for s in model['seqs'] if s['name'] == a['query']))
        a['cov'] = (a['tend'] - a['tstart'] + 1) / a['qlen']
    byname = {s['name']: s for s in model['seqs']}
    feats = []
    # ---- introns
    for x in model['introns']:
        placements = []
        for e in x['events']:
            nm = f"{e['species']}|{e['gene']}"
            a = alns.get(nm)
            if not a: continue
            k = e['res']   # 0-based residue index starting the downstream exon (phase 0) / split residue
            for rb, ra, lo, hi in miniprot_introns(a):
                if abs(rb - k) <= 2 or abs(ra - 1 - k) <= 2:
                    placements.append((e['species'], lo, hi)); break
        feats.append(_place_feature(x['fid'], 'intron', x['n_support'], x['support'], placements, fa, chrom,
                                    strand_of(alns), extra=dict(phase=x['phase'], consensus=x['consensus'])))
    # ---- exons
    for ex in model['exons']:
        placements = []
        if ex['cols']:
            c0, c1 = ex['cols']
            for s in model['seqs']:
                a = alns.get(s['name'])
                if not a: continue
                rs = [i + 1 for i, c in enumerate(s['colmap']) if c0 <= c <= c1]
                if not rs: continue
                # residues -> (aligned CDS piece, genomic position); keep the piece holding most residues
                pieces = collections.defaultdict(list)
                for r in rs:
                    for pi, (gs, ge, ph, ts, te) in enumerate(a['cds']):
                        if ts <= r <= te:
                            pieces[pi].append(residue_genomic(a, r)); break
                n_al = sum(len(v) for v in pieces.values())
                if n_al >= 0.5 * len(rs):
                    pi = max(pieces, key=lambda k: len(pieces[k]))
                    gg = pieces[pi]; gs, ge = a['cds'][pi][0], a['cds'][pi][1]
                    lo_, hi_ = min(gg), max(gg) + 2
                    placements.append((s['species'], max(gs, lo_), min(ge, hi_)))
        feats.append(_place_feature(ex['fid'], 'exon', ex['n_support'], ex['support'], placements, fa, chrom,
                                    strand_of(alns), interval=True, extra=dict(length=ex['length'])))
    # ---- start
    placements = []
    for s in model['seqs']:
        if s['species'] not in model['start_sup'] or s['colmap'][0] != model['c_start']: continue
        a = alns.get(s['name'])
        if a and a['tstart'] == 1:
            g = residue_genomic(a, 1)
            if g is not None: placements.append((s['species'], g, g + 2) if a['strand'] == '+' else (s['species'], g - 2, g))
    tol = False
    if False:
        # (terminal tolerance is applied after micro-exon rescue: see apply_terminal_tolerance)
        for s in model['seqs']:
            if s['species'] not in model['start_sup']: continue
            a = alns.get(s['name'])
            if a and a['tstart'] <= 1 + TERM_TOL_AA and a.get('overlaps_span', True):
                c0 = a['cds'][0]
                g = c0[0] if a['strand'] == '+' else c0[1]
                placements.append((s['species'], g, g + 2) if a['strand'] == '+' else (s['species'], g - 2, g)); tol = True
    fS = _place_feature('START', 'start_codon', len(model['start_sup']), model['start_sup'], placements, fa,
                        chrom, strand_of(alns), interval=True)
    if tol and fS['status'] != 'unplaced':
        fS['status'] = 'placed'; fS['btx_ok'] = ''; fS['reason'] = f'terminal_tolerance(<={TERM_TOL_AA}aa)'
    feats.append(fS)
    # ---- stop
    placements = []
    for s in model['seqs']:
        if s['species'] not in model['stop_sup'] or s['colmap'][-1] != model['c_stop']: continue
        a = alns.get(s['name'])
        if a and a['tend'] == a['qlen']:
            last = a['cds'][-1]
            if a['strand'] == '+':
                p = (last[1] + 1, last[1] + 3) if not a['stop'] else a['stop']
            else:
                p = (last[0] - 3, last[0] - 1) if not a['stop'] else a['stop']
            placements.append((s['species'], p[0], p[1]))
    tol = False
    if False:
        for s in model['seqs']:
            if s['species'] not in model['stop_sup']: continue
            a = alns.get(s['name'])
            if a and a['tend'] >= a['qlen'] - TERM_TOL_AA and a.get('overlaps_span', True):
                last = a['cds'][-1]
                if a['stop']: p = a['stop']
                elif a['strand'] == '+': p = (last[1] + 1, last[1] + 3)
                else: p = (last[0] - 3, last[0] - 1)
                placements.append((s['species'], p[0], p[1])); tol = True
    fT = _place_feature('STOP', 'stop_codon', len(model['stop_sup']), model['stop_sup'], placements, fa,
                        chrom, strand_of(alns), interval=True)
    if tol and fT['status'] != 'unplaced':
        fT['status'] = 'placed'; fT['btx_ok'] = ''; fT['reason'] = f'terminal_tolerance(<={TERM_TOL_AA}aa)'
    feats.append(fT)
    strand = strand_of(alns)
    # ---- refine exon boundaries from placed flanking introns / start / stop
    fd = {f['fid']: f for f in feats}
    ci = [x['fid'] for x in model['cons_introns']]
    for i, ex in enumerate(model['exons']):
        f = fd[ex['fid']]
        if f['status'] != 'placed': continue
        up = fd.get(ci[i - 1]) if i > 0 else fd.get('START')
        dn = fd.get(ci[i]) if i < len(ci) else fd.get('STOP')
        ok = lambda g: g is not None and g['status'] in ('placed', 'placed_defective') and g['start'] != ''
        lo, hi = f['start'], f['end']
        if strand == '+':
            if ok(up): lo = up['end'] + 1 if up['type'] == 'intron' else up['start']
            if ok(dn): hi = dn['start'] - 1 if dn['type'] == 'intron' else dn['end']
        else:
            if ok(up): hi = up['start'] - 1 if up['type'] == 'intron' else up['end']
            if ok(dn): lo = dn['end'] + 1 if dn['type'] == 'intron' else dn['start']
        if lo <= hi:
            f['residue_based'] = f"{f['start']}-{f['end']}"; f['start'], f['end'] = lo, hi
    for f in feats:
        ca = f.get('coord_agreement', '')
        if ca:
            a_, b_ = map(int, ca.split('/'))
            if a_ * 2 < b_: f['reason'] = (f['reason'] + ';low_coordinate_agreement').strip(';')
    # ---- v2 micro-exon rescue (backstop)
    for f in feats: f.setdefault('microexon', '')
    rescue_microexons(model, feats, fa, chrom, strand)
    apply_terminal_tolerance(model, feats, alns, fa, chrom, strand)
    # ---- absence reasons
    present_andro = {s['species'] for s in model['seqs']} & set(L.ANDRO)
    for f in feats:
        if f['status'] != 'unplaced': continue
        sup = set(f['support'].split(',')) if f['support'] else set()
        if not def_ok(sup):
            f['status'] = 'lineage_variable'
            f['reason'] = f'support_{f["n_support"]}_species_below_deficiency_rule'
            continue
        if present_andro and not (sup & present_andro):
            # BTx623 shares the state of every Andropogoneae outgroup in the model: a change that
            # predates sorghum, not a BTx623 deficiency
            f['status'] = 'lineage_variable'
            f['reason'] = 'also_absent_in_Andropogoneae_outgroups(' + ','.join(sorted(present_andro)) + ')'
            continue
        if f['type'] == 'intron':
            # intron loss with contiguous coding sequence: some supporting species' alignment
            # runs through the intron position inside one aligned CDS piece
            x = next(x for x in model['introns'] if x['fid'] == f['fid'])
            through = []
            for e in x['events']:
                a = alns.get(f"{e['species']}|{e['gene']}")
                if a and any(ts + 1 <= e['res'] + 1 <= te - 1 for gs, ge, ph, ts, te in a['cds']):
                    through.append(e['species'])
            if through:
                f['status'] = 'absent_in_BTx623'
                f['reason'] = 'intron_lost_coding_contiguous[' + ','.join(sorted(set(through))) + ']'
                continue
        f['status'] = 'absent_in_BTx623'
        f['reason'] = absence_reason(f, model, genomic_aln)
    return dict(alns=alns, feats=feats, strand=strand_of(alns), chrom=chrom, region=(region_lo, region_hi))


def _ident(a, b):
    return sum(1 for x, y in zip(a, b) if x == y) / max(1, len(b))


def rescue_microexons(model, feats, fa, chrom, strand, max_window=10000):
    """Consensus exons < MICRO_NT nt that no alignment placed: search the BTx623 sequence between the
    placed neighbouring exons for an exactly-sized (hence in-frame) segment flanked by AG...GT
    (first exon: starts with ATG; last exon: ends with a stop codon). Placed -> microexon='rescued' and the
    two flanking introns are re-set around it; otherwise microexon='unplaceable_microexon' (never absent,
    never a boundary shift)."""
    fd = {f['fid']: f for f in feats}
    ex = model['exons']; ci = [x['fid'] for x in model['cons_introns']]
    n = len(ex)
    ok = lambda g: g is not None and g['status'] in ('placed', 'placed_defective') and g['start'] != ''
    def consistent(i, f):
        # a residue-placed micro-exon is trusted only if both flanking introns abut it exactly
        if not ok(f): return False
        for k, side in ((i - 1, 'up'), (i, 'down')):
            if k < 0 or k >= len(ci): continue
            fi = fd[ci[k]]
            if not ok(fi): return False
            if strand == '+':
                if side == 'up' and fi['end'] + 1 != f['start']: return False
                if side == 'down' and fi['start'] - 1 != f['end']: return False
            else:
                if side == 'up' and fi['start'] - 1 != f['end']: return False
                if side == 'down' and fi['end'] + 1 != f['start']: return False
        return True
    for i, e in enumerate(ex):
        f = fd[e['fid']]
        if e['length'] >= MICRO_NT or consistent(i, f): continue
        prev = fd[ex[i - 1]['fid']] if i > 0 else None
        nxt = fd[ex[i + 1]['fid']] if i < n - 1 else None
        if (i > 0 and not ok(prev)) or (i < n - 1 and not ok(nxt)) or (prev is None and nxt is None):
            f['microexon'] = 'unplaceable_microexon'; continue
        # window in transcription orientation
        if strand == '+':
            lo = prev['end'] + 1 if prev else nxt['start'] - max_window
            hi = nxt['start'] - 1 if nxt else prev['end'] + max_window
        else:
            hi = prev['start'] - 1 if prev else nxt['end'] + max_window
            lo = nxt['end'] + 1 if nxt else prev['start'] - max_window
        lo = max(1, lo)
        if hi - lo < e['length'] + 40 or hi - lo > max_window:
            f['microexon'] = 'unplaceable_microexon'; continue
        w = fa.fetch(chrom, lo, hi)
        w = w if strand == '+' else L.rc(w)
        q = model['cons_cds'][e['cons_start']:e['cons_end']]
        Lx = len(q); best = None
        for p in range(20, len(w) - Lx - 20):
            seg = w[p:p + Lx]
            if i > 0 and w[p - 2:p] != 'AG': continue
            if i < n - 1 and w[p + Lx:p + Lx + 2] != 'GT': continue
            if i == 0 and not seg.startswith('ATG'): continue
            if i == n - 1 and seg[-3:] not in L.STOPS: continue
            sc = _ident(seg, q)
            if best is None or sc > best[0]: best = (sc, p)
        need = 0.6 if Lx >= 12 else 0.75
        if not best or best[0] < need:
            f['microexon'] = 'unplaceable_microexon'; continue
        p = best[1]
        if strand == '+': gs, ge = lo + p, lo + p + Lx - 1
        else: ge = hi - p; gs = hi - p - Lx + 1
        f.update(start=gs, end=ge, status='placed', microexon='rescued',
                 reason=f'micro_exon_rescue(nt_identity={best[0]:.2f})')
        if i == 0 and not ok(fd['START']):
            c = (gs, gs + 2) if strand == '+' else (ge - 2, ge)
            fd['START'].update(start=c[0], end=c[1], btx_seq='ATG', btx_ok='Y', status='placed', reason='micro_exon_rescue')
        if i == n - 1 and not ok(fd['STOP']):
            c = (ge - 2, ge) if strand == '+' else (gs, gs + 2)
            fd['STOP'].update(start=c[0], end=c[1], btx_seq=w[p + Lx - 3:p + Lx], btx_ok='Y', status='placed', reason='micro_exon_rescue')
        # re-set flanking introns
        for k, side in ((i - 1, 'up'), (i, 'down')):
            if k < 0 or k >= len(ci): continue
            fi = fd[ci[k]]
            if strand == '+':
                ilo, ihi = (prev['end'] + 1, gs - 1) if side == 'up' else (ge + 1, nxt['start'] - 1)
            else:
                ilo, ihi = (ge + 1, prev['start'] - 1) if side == 'up' else (nxt['end'] + 1, gs - 1)
            if ihi - ilo < 19: continue
            # neighbour-exon boundaries come from residue mapping (+/- a few bp): snap the far end of the
            # intron to the nearest canonical splice dinucleotide within 4 bp, adjusting the neighbour exon
            best_ = None
            for dlt in sorted(range(-4, 5), key=abs):
                a2, b2 = (ilo + dlt, ihi) if ((strand == '+') == (side == 'up')) else (ilo, ihi + dlt)
                if strand == '-': a2, b2 = ((ilo, ihi + dlt) if side == 'up' else (ilo + dlt, ihi))
                dd, aa = L.splice_dinucs(fa, chrom, a2, b2, strand)
                if (dd, aa) in CANONICAL: best_ = (a2, b2); break
            if best_:
                nb = prev if side == 'up' else nxt
                if strand == '+':
                    if side == 'up': nb['end'] = best_[0] - 1
                    else: nb['start'] = best_[1] + 1
                else:
                    if side == 'up': nb['start'] = best_[1] + 1
                    else: nb['end'] = best_[0] - 1
                ilo, ihi = best_
            d, a_ = L.splice_dinucs(fa, chrom, ilo, ihi, strand)
            fi.update(start=ilo, end=ihi, btx_seq=f'{d}-{a_}', btx_ok='Y' if (d, a_) in CANONICAL else 'N',
                      status='placed' if (d, a_) in CANONICAL else 'placed_defective',
                      reason=(fi.get('reason', '') + ';micro_exon_rescue').strip(';'), microexon='flank_of_rescued')
    # introns next to an unplaceable micro-exon are never absent and never a boundary shift
    for i, e in enumerate(ex):
        if fd[e['fid']].get('microexon') != 'unplaceable_microexon': continue
        fd[e['fid']]['status'] = 'lineage_variable'; fd[e['fid']]['reason'] = 'unplaceable_microexon'
        for k in (i - 1, i):
            if 0 <= k < len(ci):
                fi = fd[ci[k]]; fi['microexon'] = 'adjacent_to_unplaceable_microexon'
                if fi['status'] == 'unplaced':
                    fi['status'] = 'lineage_variable'; fi['reason'] = 'adjacent_to_unplaceable_microexon'
        if i == 0 and fd['START']['status'] == 'unplaced':
            fd['START']['status'] = 'lineage_variable'; fd['START']['reason'] = 'in_unplaceable_microexon'
        if i == len(ex) - 1 and fd['STOP']['status'] == 'unplaced':
            fd['STOP']['status'] = 'lineage_variable'; fd['STOP']['reason'] = 'in_unplaceable_microexon'


def apply_terminal_tolerance(model, feats, alns, fa, chrom, strand):
    """START/STOP still unplaced after rescue: placed if a supporting alignment reaches within
    TERM_TOL_AA residues of the terminus (coordinates of the alignment end; btx_ok not assessed)."""
    fd = {f['fid']: f for f in feats}
    for fid, sup in (('START', model['start_sup']), ('STOP', model['stop_sup'])):
        f = fd.get(fid)
        if not f or f['status'] != 'unplaced': continue
        pl = []
        for s in model['seqs']:
            if s['species'] not in sup: continue
            a = alns.get(s['name'])
            if not a or not a.get('overlaps_span', True): continue
            if fid == 'START' and a['tstart'] <= 1 + TERM_TOL_AA:
                c0 = a['cds'][0]; g = c0[0] if a['strand'] == '+' else c0[1]
                pl.append((s['species'], g, g + 2) if a['strand'] == '+' else (s['species'], g - 2, g))
            if fid == 'STOP' and a['tend'] >= a['qlen'] - TERM_TOL_AA:
                last = a['cds'][-1]
                if a['stop']: p = a['stop']
                elif a['strand'] == '+': p = (last[1] + 1, last[1] + 3)
                else: p = (last[0] - 3, last[0] - 1)
                pl.append((s['species'], p[0], p[1]))
        if pl:
            c = collections.Counter((p[1], p[2]) for p in pl)
            (lo, hi), k = c.most_common(1)[0]
            seq = fa.fetch(chrom, lo, hi); seq = seq if strand == '+' else L.rc(seq)
            f.update(start=lo, end=hi, btx_seq=seq, btx_ok='', status='placed', n_placed=len({p[0] for p in pl}),
                     placed_by=','.join(sorted({p[0] for p in pl})), coord_agreement=f'{k}/{len(pl)}',
                     reason=f'terminal_tolerance(<={TERM_TOL_AA}aa)')


def strand_of(alns):
    c = collections.Counter(a['strand'] for a in alns.values() if a['cov'] >= 0.3) if alns else None
    if not c:
        c = collections.Counter(a['strand'] for a in alns.values())
    return c.most_common(1)[0][0] if c else '+'


def _place_feature(fid, ftype, n_support, support, placements, fa, chrom, strand, interval=False, extra=None):
    f = dict(fid=fid, type=ftype, n_support=n_support, support=','.join(support),
             n_placed=len({p[0] for p in placements}), placed_by=','.join(sorted({p[0] for p in placements})),
             chrom=chrom, start='', end='', strand=strand, btx_seq='', btx_ok='', status='unplaced', reason='')
    if extra: f.update(extra)
    if placements:
        c = collections.Counter((p[1], p[2]) for p in placements)
        (lo, hi), _ = c.most_common(1)[0]
        f['start'], f['end'] = lo, hi
        f['coord_agreement'] = f'{c.most_common(1)[0][1]}/{len(placements)}'
        if ftype == 'intron':
            d, a = L.splice_dinucs(fa, chrom, lo, hi, strand)
            f['btx_seq'] = f'{d}-{a}'; f['btx_ok'] = 'Y' if (d, a) in CANONICAL else 'N'
        elif ftype == 'start_codon':
            s = fa.fetch(chrom, lo, hi); s = s if strand == '+' else L.rc(s)
            f['btx_seq'] = s; f['btx_ok'] = 'Y' if s == 'ATG' else 'N'
        elif ftype == 'stop_codon':
            s = fa.fetch(chrom, lo, hi); s = s if strand == '+' else L.rc(s)
            f['btx_seq'] = s; f['btx_ok'] = 'Y' if s in L.STOPS else 'N'
        f['status'] = 'placed' if f['btx_ok'] in ('', 'Y') else 'placed_defective'
    return f


def _collinear_blocks(blocks, anchor):
    """Blocks consistent in order/orientation with the anchor block (q_lo,q_hi,t_lo,t_hi,strand)."""
    out = []
    for b in blocks:
        if b[4] != anchor[4]: continue
        if b == anchor: out.append(b); continue
        dq = (b[0] + b[1]) / 2 - (anchor[0] + anchor[1]) / 2
        dt = (b[2] + b[3]) / 2 - (anchor[2] + anchor[3]) / 2
        if anchor[4] == '-': dt = -dt
        if dq * dt > 0: out.append(b)
    return out


def absence_reason(f, model, genomic_aln, feats=None):
    """deleted / divergent / unaligned, from genomic alignment (minimap2 asm20) of each outgroup locus
    to the BTx623 region. Only blocks collinear with the block that carries the outgroup's placed
    features are used. deleted: collinear flanking blocks on both sides and the BTx623 gap between them
    is shorter than the outgroup gap by >= half the feature length; divergent: the outgroup feature
    region aligns (DNA level) but no protein-level placement; unaligned: neither."""
    if not genomic_aln: return 'unaligned(no_genomic_alignment)'
    placed = {x['fid'] for x in (feats or []) if x['status'] in ('placed', 'placed_defective')}
    votes = collections.Counter(); detail = []
    for s in model['seqs']:
        ga = genomic_aln.get(s['name'])
        if not ga or 'feat_gcoords' not in s: continue
        iv = s['feat_gcoords'].get(f['fid'])
        if not iv: continue
        lo, hi = iv; blocks = ga['blocks']
        if not blocks:
            votes['unaligned'] += 1; detail.append(f"{s['species']}:unaligned"); continue
        # anchor = block overlapping most of this outgroup's placed features
        def score(b):
            return sum(max(0, min(b[1], v[1]) - max(b[0], v[0]) + 1) for k, v in s['feat_gcoords'].items() if k in placed)
        anchor = max(blocks, key=score)
        if score(anchor) == 0:
            anchor = max(blocks, key=lambda b: b[1] - b[0])
        col = _collinear_blocks(blocks, anchor)
        covered = sum(max(0, min(hi, b[1]) - max(lo, b[0]) + 1) for b in col)
        if covered >= 0.5 * (hi - lo + 1):
            r = 'divergent'
        else:
            left = [b for b in col if b[1] < lo]; right = [b for b in col if b[0] > hi]
            r = 'unaligned'
            if left and right:
                bl = max(left, key=lambda b: b[1]); br = min(right, key=lambda b: b[0])
                qgap = br[0] - bl[1]
                tgap = (br[2] - bl[3]) if anchor[4] == '+' else (bl[2] - br[3])
                if qgap - tgap >= 0.5 * (hi - lo + 1):
                    r = f'deleted(outgroup_gap={qgap},btx623_gap={max(tgap, 0)})'
                else:
                    r = 'unaligned(flanks_collinear_no_size_loss)'
            elif left or right:
                r = 'unaligned(one_flank)'
        votes[r.split('(')[0]] += 1; detail.append(f"{s['species']}:{r}")
    if not votes: return 'unaligned(no_outgroup_coords)'
    for key in ('deleted', 'divergent'):
        if votes.get(key):
            top = key; break
    else:
        top = votes.most_common(1)[0][0]
    return f'{top} [{";".join(detail)}]'
