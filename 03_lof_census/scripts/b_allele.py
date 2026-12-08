"""B-rev5-1: whole-allele test against the TEMPLATE (replaces the per-event D16 rule).

The carrier's coding sequence is read through the donor's exon structure, applying ALL of the carrier's differences
together (every edit of the ONE anchored donor-to-carrier genomic alignment, coding variants included), translated and
judged as one allele:
  * premature stop: the carrier's first stop codon lies before the donor's stop codon (donor CDS coordinates);
  * frameshift: the frame is shifted and not restored within C.B_COMPENSATED_FS_NT (30) nt of donor CDS before a stop
    or the end; restored after > 30 nt with no stop -> issue (uncertain; B-6, restored by B-results-96 after B-rev8-2);
  * stop loss is a separate, non-LoF outcome only when an indel overlaps the stop codon itself (B-rev5-3);
  * splice loss: a changed dinucleotide at a TEMPLATE rule-supported intron projected into the donor (never the
    donor's aligner-only introns);
  * insertion >= 50 bp inside a donor coding exon before the stop codon;
  * missing template-supported exon: every donor coding base of a rule-supported exon removed;
  * start loss: the ancestral ATG changed (LoF decided later by the carrier's rescue facts).
Large replaced blocks (B-rev6-1; B-rev8-1/3/5): when a donor exon lies inside or across a replaced block (an edit >= 50 nt
that covers the whole exon or crosses one of its boundaries), each assembly is judged on its own:
  1. the donor exon is searched (full length, >= 90% identity, one best location) only in the carrier sequence between
     the allele's two outer anchors (no masking; matches elsewhere never count) -> found: read from there;
  2. otherwise the exon is READ from the carrier's own template alignment (codon-aware: each carrier base takes the donor
     position of the same template codon), using only carrier bases between the anchors, if those cover >= 50% of the
     exon's codons; >= 50 carrier bases read into the CDS with no template counterpart = insertion_ge50; an aligner
     intron is never an insertion; lesions inside such an exon cite the block edit;
  3. otherwise the exon is absent -> exon deletion (rule-supported exon) / splice loss; a non-rule exon is read as
     missing. Uncertain only for an assembly gap (>= 100 N) in the replaced sequence, or a too-short / ambiguous exon
     that is not aligned.
Anchors may be stepped inward into the first / last exon (b_events.anchored_index, B-rev8-5); exons left outside the
anchored span are searched in the carrier beyond that anchor and read or called absent the same way.
Smaller (< 50 nt) edits that cross an exon boundary are read through (B-rev6-7). A frame shift restored within 30 nt of
donor CDS before any stop is an in-frame change; restored only after > 30 nt with no stop it is an issue (uncertain; B-6,
restored by B-results-96, which reverses B-rev8-2). A lesion with no causal edit is not counted (issue). The start codon is
judged from the carrier's sequence at the donor start (B-rev7-1), with the SPEC_B rescue rules applied to the carrier's
own sequence; a rescued start is not a lesion (B-rev8-3a, in b05).
Each lesion edit must pass the 24-nt verification against the same alignment (other edited bases within +-24 nt <= 7);
pure indels <= 3 nt take the homopolymer status of the matching exact event (unknown -> that lesion is dropped,
reason recorded: the per-lesion homopolymer gate, B-rev5-11).
Junction repair is never used here (B-rev5-14): only genomic sequence and the donor's exon coordinates.
"""
import collections
import config as C
import lofcore as L
import b_events as BE

STOPS = {'TAA', 'TAG', 'TGA'}
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')

MASK = 'X'   # outside the anchored window (N is kept for assembly gaps)
_DONOR_STRUCT_CACHE = {}   # bounded cache of (exons, inv, dq) per donor across carrier calls


def _donor_struct(donor):
    key = (id(donor), donor['lo'], donor['aligned_cds_length'])
    cached = _DONOR_STRUCT_CACHE.get(key)
    if cached is not None and cached[0] is donor:
        return cached[1], cached[2], cached[3]
    exons = donor_exons(donor)
    inv = {g: i for i, g in enumerate(donor['cds_coords'])}
    dq = collections.defaultdict(list)
    for g, q in zip(donor['cds_coords'][:donor['aligned_cds_length']], donor['cds_q'][:donor['aligned_cds_length']]):
        dq[q].append(g)
    if len(_DONOR_STRUCT_CACHE) >= 32:
        _DONOR_STRUCT_CACHE.clear()
    _DONOR_STRUCT_CACHE[key] = (donor, exons, inv, dq)
    return exons, inv, dq

def donor_exons(donor):
    """Forward-strand exon intervals of the donor coding sequence, in transcript order, from its cds_coords."""
    coords = donor['cds_coords'][:donor['aligned_cds_length']]
    runs = []; s = coords[0]; prev = coords[0]
    step = 1 if donor['strand'] == '+' else -1
    for c in coords[1:]:
        if c != prev + step:
            runs.append((s, prev)); s = c
        prev = c
    runs.append((s, prev))
    return [(min(a, b), max(a, b) + 1) for a, b in runs]

def apply_edits_forward(seq, lo, s, e, edits, skip=(), edge=()):
    """Bases of donor forward interval [s, e) with the carrier's edits applied: list of (base, donor_pos or -1).

    Edits fully inside are applied; substituted bases keep their donor position (pairwise over the shorter of REF/ALT),
    extra ALT bases are insertions (-1). Edits that overlap the interval only partially (an exon/intron boundary) are read
    through (B-rev6-7): the overlapped donor bases are replaced by the ALT bases on that side (ALT prefix when the edit
    starts inside, ALT suffix when it starts before); insertions exactly at the boundary are not exonic. Edits in `skip`
    (large blocks handled by the exon sequence check) are ignored.
    """
    out = []; pos = s
    use = []
    for x in edits:
        p, r, a = x
        if x in skip:
            continue
        if not r:
            if s < p < e or (x in edge and s <= p <= e):   # B-results-78: a frame-restoring insertion at the exon edge is exonic
                use.append((p, p, a))
            continue
        lo_, hi_ = max(s, p), min(e, p + len(r))
        if hi_ <= lo_:
            continue
        ov = hi_ - lo_
        if p >= s and p + len(r) <= e:
            use.append((p, p + len(r), a))
        elif p < s:
            use.append((lo_, hi_, a[len(a) - min(len(a), ov):]))
        else:
            use.append((lo_, hi_, a[:min(len(a), ov)]))
    for p0, p1, a in sorted(use):
        while pos < p0:
            out.append((seq[pos - lo], pos)); pos += 1
        for j, b in enumerate(a):
            out.append((b, p0 + j if p0 + j < p1 else -1))
        pos = max(pos, p1)
    while pos < e:
        out.append((seq[pos - lo], pos)); pos += 1
    return out

def find_exon(exon_seq, target):
    """B-rev6-1 exon sequence check: full-length HW alignment of the donor exon in the carrier locus with <= 10% edits
    (>= 90% identity over the whole exon). Returns ('present', start, end, None) for a unique best hit, ('absent',),
    ('ambiguous',) for several equally good hits, or ('too_short',) for exons < C.B_EXON_MIN_SEARCH nt.
    B-results-39: among tied end locations of the same hit, the one whose span is closest to the exon length is taken (the
    unit-cost tie at a terminal mismatch made a 1-nt indel); the bases are read by exon_bases_from_hit (affine)."""
    import edlib
    if len(exon_seq) < C.B_EXON_MIN_SEARCH:
        return ('too_short',)
    k = int(C.B_EXON_MAX_EDIT_FRAC * len(exon_seq))
    al = edlib.align(exon_seq, target, mode='HW', task='locations', k=k)
    if al['editDistance'] < 0:
        return ('absent',)
    locs = al['locations']
    starts = {a for a, b in locs}
    if len(starts) > 1 and max(starts) - min(starts) > len(exon_seq):
        return ('ambiguous',)
    a, b = min(locs, key=lambda x: (abs(x[1] + 1 - x[0] - len(exon_seq)), x[0], x[1]))
    return ('present', a, b + 1, None)

READ_PAD = 12   # B-results-39: carrier bases on each side of a hit given to the affine re-read (free end gaps in the carrier)

def exon_copies(exon_seq, target, max_copies=3):
    """B-results-48: every location of the exon in `target` that passes the same >= 90% full-length presence test
    (find_exon), found by masking each hit and searching again (up to max_copies)."""
    out = []; t = target
    for _ in range(max_copies):
        r = find_exon(exon_seq, t)
        if r[0] == 'ambiguous':
            return out + [r, r]   # equally good hits more than one exon apart: at least two copies
        if r[0] != 'present':
            break
        out.append(r)
        t = t[:r[1]] + 'X' * (r[2] - r[1]) + t[r[2]:]
    return out

def divergent_copies(exon_seq, target, max_copies=3):
    """B-results-63: copies of an exon in `target` under the divergent read's own presence criterion (divergent_exon), found
    by masking each located window and searching again (up to max_copies)."""
    out = []; t = target
    for _ in range(max_copies):
        w = divergent_exon(exon_seq, t)
        if not w:
            break
        out.append(w)
        t = t[:w[0]] + 'X' * (w[1] - w[0]) + t[w[1]:]
    return out

def _affine_pairs(exon_seq, win, local=False):
    """Affine alignment of the donor exon (query) to a carrier window (target): v5.4 sequence.alignment scores (match 2,
    mismatch -3, gap open -8, extend -1); the carrier's ends are free (global mode) or the alignment is local. Returns the
    aligned blocks as (window_start, window_end, exon_start, exon_end) coordinates of the best alignment."""
    from Bio.Align import PairwiseAligner
    al = PairwiseAligner(mode='local' if local else 'global', match_score=2, mismatch_score=-3, open_gap_score=-8, extend_gap_score=-1)
    if not local:
        al.query_end_gap_score = 0   # carrier (target) bases beyond the exon at either end are free
        al.target_end_open_gap_score = -8; al.target_end_extend_gap_score = -1
    best = al.align(win, exon_seq)[0]
    co = best.coordinates
    return [(int(co[0, i]), int(co[0, i + 1]), int(co[1, i]), int(co[1, i + 1])) for i in range(co.shape[1] - 1)]

def exon_bases_from_hit(exon_seq, s, target, a, cigar=None, b=None, tpos=None, local=False):
    """Carrier bases of a re-found exon, mapped onto donor forward positions s.. (insertions -1). B-results-39 (round-5
    reviews): read with the affine aligner over the hit padded by READ_PAD carrier bases (free carrier end gaps), not with
    the unit-cost cigar; tpos (dict), when given, receives donor position -> carrier target index (for start_rescue)."""
    b = b if b is not None else a + len(exon_seq)
    w0 = max(0, a - READ_PAD); w1 = min(len(target), b + READ_PAD)
    win = target[w0:w1]
    segs = _affine_pairs(exon_seq.upper(), win.upper(), local=local)
    out = []
    first = next((i for i, x in enumerate(segs) if x[0] != x[1] and x[2] != x[3]), None)
    last = max((i for i, x in enumerate(segs) if x[0] != x[1] and x[2] != x[3]), default=None)
    for i, (t0, t1, q0, q1) in enumerate(segs):
        if t1 > t0 and q1 > q0:
            for j in range(t1 - t0):
                out.append((win[t0 + j], s + q0 + j))
                if tpos is not None:
                    tpos[s + q0 + j] = w0 + t0 + j
        elif t1 > t0 and first is not None and first < i < last:   # carrier bases inside the exon with no donor counterpart
            for j in range(t1 - t0):
                out.append((win[t0 + j], -1))
    return out

def divergent_exon(exon_seq, target):
    """B-results-43 (James 2026-10-26 via coordinator: an exon present at 80-87% identity is not deleted; read divergent
    exons when >= C.B_EXON_DIVERGENT_COV of their codons are covered). The exon is located by edlib HW (no edit bound) and
    aligned locally with the affine aligner; a codon is covered when its three bases lie in aligned (non-gap) columns. Returns
    the window start/end to read, or None when < 50% of the exon's codons are covered (absent: a random best local alignment
    spans only a short stretch)."""
    import edlib
    if len(exon_seq) < C.B_EXON_MIN_SEARCH:
        return None
    r = edlib.align(exon_seq, target, mode='HW', task='locations')
    if r['editDistance'] < 0 or not r['locations']:
        return None
    a, b = r['locations'][0]
    w0 = max(0, a - READ_PAD); w1 = min(len(target), b + 1 + READ_PAD)
    segs = _affine_pairs(exon_seq.upper(), target[w0:w1].upper(), local=True)
    cov = set()
    for t0, t1, q0, q1 in segs:
        if t1 > t0 and q1 > q0:
            cov.update(range(q0, q1))
    n = len(exon_seq) // 3
    covered = sum(1 for c in range(n) if all(3 * c + j in cov for j in range(3)))
    return (w0, w1) if n and covered >= C.B_EXON_DIVERGENT_COV * n else None

def contains_own_cds(donor, ins):
    """B-results-4 (fix 3): does inserted sequence `ins` contain >= C.B_TANDEM_ARTIFACT_CDS_FRAC of the donor's own coding
    bases? Each donor coding exon counts if found full length at the exon-presence standard (<= 10% edits, edlib HW),
    either orientation; exons shorter than C.B_EXON_MIN_SEARCH cannot be searched and count as not found."""
    import edlib
    exons = donor_exons(donor); seq = donor['genomic']; lo = donor['lo']
    tot = sum(e - s for s, e in exons)
    best = 0
    for tgt in (ins.upper(), L.rc(ins.upper())):
        f = 0
        for s_, e_ in exons:
            ex = seq[s_ - lo:e_ - lo].upper()
            if len(ex) < C.B_EXON_MIN_SEARCH or len(ex) > len(tgt) * 1.1:
                continue
            al = edlib.align(ex, tgt, mode='HW', task='distance', k=int(C.B_EXON_MAX_EDIT_FRAC * len(ex)))
            if al['editDistance'] >= 0:
                f += e_ - s_
        best = max(best, f)
    return tot > 0 and best >= C.B_TANDEM_ARTIFACT_CDS_FRAC * tot

def allele_test(u, info, donor, locus, idx, events_by_key, rule_sites, donor_stop, exclude=frozenset(), ghost=frozenset()):
    res = _allele_test(u, info, donor, locus, idx, events_by_key, rule_sites, donor_stop, ghost=ghost, whole_locus=False)
    if res.get('all_exons_absent') and idx is not None and not _hit_outside_syntenic_span(donor, locus, idx):
        # B-results-80 / B-results-72: explicit whole_locus=True flag (no mutation of idx)
        r2 = _allele_test(u, info, donor, locus, idx, events_by_key, rule_sites, donor_stop, ghost=ghost, whole_locus=True)
        if not r2.get('all_exons_absent'):
            r2['notes'] = r2['notes'] + ['exons_read_over_whole_locus_after_all_absent_between_anchors(B-results-72)']
            if 'ortholog_not_best_hit' in (locus.get('raw') or {}).get('flags', []) and r2['lesions']:
                # B-results-87a: a whole-locus read of a hit that b04 flags ortholog_not_best_hit never produces LoF -> uncertain
                r2 = dict(r2, lesions=[], issues=r2['issues'] + ['whole_locus_read_of_non_best_hit_not_scored'])
            return r2
    return res

def _dup_across_exon_edge(seq, lo, p, ins, exons):
    """B-results-83: inserted bases equal the donor sequence right after or right before the insertion point (a tandem
    duplication) and the duplicated span crosses an exon edge."""
    i = p - lo; n = len(ins); u = ins.upper()
    for d0 in ((i, i + n), (i - n, i)):
        if d0[0] >= 0 and seq[d0[0]:d0[1]].upper() == u:
            g0, g1 = lo + d0[0], lo + d0[1]
            if any(g0 < s_ < g1 or g0 < e_ < g1 for s_, e_ in exons):
                return True
    return False

def _hit_outside_syntenic_span(donor, locus, idx):
    r = locus.get('raw') or {}
    if 'ortholog_not_best_hit' not in r.get('flags', []) or not isinstance(r.get('ts'), int):
        return False
    lx = idx.get('locus_ext') or locus; dx = idx.get('donor_ext') or donor
    same = lx['strand'] == dx['strand']
    pos = sorted((g - lx['lo']) if same else (lx['hi'] - 1 - g) for g in (r['ts'], r['te'] - 1))
    return pos[1] < idx['wa0'] or pos[0] >= idx['wa1']   # B-results-85: outside the nearest-anchor window

def _allele_test(u, info, donor, locus, idx, events_by_key, rule_sites, donor_stop, ghost=frozenset(), whole_locus=False):
    """Whole-allele test with the B-results rules applied on top of the read (_allele_core):
    B-results-3 (James 2026-10-26; fix 2): pure indels <= C.HOMOPOLYMER_MAX_INDEL nt in a homopolymer run >= C.HOMOPOLYMER_RUN
    (b_events.hp_indel) are never lesions. If any of them is a causal edit of a lesion, the allele is read again with every
    such indel ignored; lesions caused only by them disappear (out['homopolymer_indels_not_scored'] lists them).
    B-results-4 (fix 3): an insertion >= 50 nt whose inserted sequence contains >= 70% of the donor's own CDS is an anchoring
    artifact (a tandem copy), not a lesion: the allele is read again with that edit ignored (out['tandem_anchor_artifact']).
    B-results-25: `ghost` edits (small indels carried only by error-prone assemblies) do not exist: always ignored."""
    ghost = frozenset(ghost) & set(idx['sorted']) if idx else frozenset()
    # first read with every edit (to find which lesions the ghost / homopolymer / artifact / gap edits cause); the final
    # read always ignores the ghost edits
    res = _allele_core(u, info, donor, locus, idx, events_by_key, rule_sites, donor_stop, whole_locus=whole_locus)
    if not res['evaluable']:
        return res
    D = idx.get('donor_ext') or donor
    raw = res.get('raw_lesions', [])
    causal = {tuple(e) for x in raw for e in x['edits']}
    hp = {x for x in idx['sorted'] if BE.hp_indel(D, x)}
    hp_causal = sorted(hp & causal)
    art = sorted({e for x in raw if x['type'] == 'insertion_ge50' and not x.get('via')
                  for e in map(tuple, x['edits']) if len(e[2]) - len(e[1]) >= C.B_INSERTION_LOF_NT and contains_own_cds(D, e[2])})
    # B-results-31 (James 2026-10-26, Claude results review #1): an edit with any N in either allele is missing data (an
    # assembly gap), never a lesion
    # B-results-44: an edit that goes to the exon-presence search (>= 50 nt over an exon boundary or a whole exon, e.g. one
    # unaligned chain gap, B-results-28) is not itself a gap edit; only the bases actually read count (n_in_read)
    dex, _, _ = _donor_struct(D)
    def is_block(x):
        return bool(x[1]) and max(len(x[1]), len(x[2])) >= C.B_SV_BLOCK_NT and any(
            min(e_, x[0] + len(x[1])) - max(s_, x[0]) > 0 and not (x[0] >= s_ and x[0] + len(x[1]) <= e_) for s_, e_ in dex)
    gap = {x for x in idx['sorted'] if gap_edit(x) and not is_block(x)}
    gap_causal = sorted(gap & causal)
    ghost_causal = ghost & causal
    if not hp_causal and not art and not ghost and not gap_causal:
        return exonwise_judgement(res, u, info, donor, locus, idx, events_by_key, rule_sites, donor_stop, frozenset(), whole_locus=whole_locus)
    ign = frozenset((hp if hp_causal else set()) | set(art) | ghost | (gap if gap_causal else set()))
    res2 = _allele_core(u, info, donor, locus, idx, events_by_key, rule_sites, donor_stop, ignore=ign, whole_locus=whole_locus)
    def dropped(edset):
        return [x for x in raw if any(tuple(e) in edset for e in x['edits'])
                and not any(y['type'] == x['type'] and abs((y['q'] or 0) - (x['q'] or 0)) <= 4 for y in res2['lesions'])]
    if hp_causal:
        res2['homopolymer_indels_not_scored'] = [f"{x['type']}@aa{x['q']}" for x in raw if any(tuple(e) in hp for e in x['edits'])]
        res2['homopolymer_indel_edits'] = [list(e) for e in hp_causal]
        res2['notes'].append('homopolymer_indel_not_scored:' + ','.join(f"{e[0]}:{e[1] or '-'}>{e[2] or '-'}" for e in hp_causal))
        # B-results-30: the dropped lesions with their homopolymer events, for the panel rescue (b06 design, b07 rescue)
        res2['hp_lesions'] = [dict(type=x['type'], q=x['q'], event_ids=sorted({events_by_key[tuple(e)]['event_id'] for e in x['edits']
                                                                              if tuple(e) in hp and tuple(e) in events_by_key}))
                              for x in dropped(hp)]
    if gap_causal:
        res2['assembly_gap_lesions'] = [f"{x['type']}@aa{x['q']}" for x in dropped(set(gap_causal))]
        res2['notes'].append('assembly_gap_in_edit:' + ','.join(f"{e[0]}:{len(e[1])}>{len(e[2])}" for e in gap_causal))
    if ghost_causal:
        # B-results-25: lesions that existed only through ghost edits (no flag column; used only so that the carrier's
        # template-alignment candidates of the same indels are explained, b05_calls)
        res2['ghost_lesions'] = [f"{x['type']}@aa{x['q']}" for x in raw if any(tuple(e) in ghost for e in x['edits'])]
    if ghost:
        # B-results-74 / 89 / 90: for the panel rescue (b06 design, b07) the error-prone-only events are read with the allele:
        # B-results-89: an event whose edit contains N is never a rescue candidate; B-results-90: events within
        # C.B_COMPENSATED_FS_NT (30) nt of each other in the same carrier form a cluster and every subset of a cluster is read
        # TOGETHER (the other ignored edits still ignored), so that a supported set that is in frame together gives no
        # frameshift (B-rev8-2); b07 takes the reading of exactly the supported subset
        cand = sorted(e for e in ghost if e in events_by_key and 'N' not in (e[1] + e[2]).upper())
        clusters = []
        for e in cand:
            if clusters and e[0] - (clusters[-1][-1][0] + len(clusters[-1][-1][1])) <= C.B_COMPENSATED_FS_NT:
                clusters[-1].append(e)
            else:
                clusters.append([e])
        import itertools
        combos = []; gle = []
        # B-results-102 (review B-final B3): besides these readings, one reading of exactly the members of every b_events
        # cluster (same carriers, B-results-97; any size) whose members are all ghost edits of this carrier
        bev = collections.defaultdict(set)
        for e in cand:
            if events_by_key[e].get('ep_cluster_id'):
                bev[events_by_key[e]['ep_cluster_id']].add(e)
        extra = {tuple(sorted(v)): k_ for k_, v in sorted(bev.items()) if len(v) == len(events_by_key[next(iter(v))]['ep_cluster_members'])}
        done_ = set()
        for cl in clusters + [None]:
            if cl is None:
                subs = [x for x in extra if x not in done_]
            else:
                subs = [c for n in range(1, min(len(cl), 4) + 1) for c in itertools.combinations(cl, n)] if len(cl) <= 4 else [(e,) for e in cl]
            for sub in subs:
                done_.add(tuple(sorted(sub)))
                r1 = _allele_core(u, info, donor, locus, idx, events_by_key, rule_sites, donor_stop, ignore=ign - set(sub), whole_locus=whole_locus)
                if 'exonwise_read_exons_out_of_order' in r1['issues'] or r1.get('exon_tandem_unresolved'):
                    continue   # B-results-81: the row-level vetoes apply to the ghost read too
                ids = sorted(events_by_key[e]['event_id'] for e in sub)
                les1 = [dict(type=x['type'], q=x['q']) for x in r1['lesions']
                        if not any(y['type'] == x['type'] and abs((y['q'] or 0) - (x['q'] or 0)) <= 4 for y in res2['lesions'])]
                combos.append(dict(events=ids, lesions=les1, issues=list(r1['issues'])))   # B-results-102: issues kept (e.g. B-96)
                if tuple(sorted(sub)) in extra:
                    combos[-1]['cluster_id'] = extra[tuple(sorted(sub))]   # the reading of exactly a b_events cluster
                if len(sub) == 1:
                    gle += [dict(x, event_ids=ids) for x in les1]
        res2['ghost_lesion_events'] = gle
        res2['ghost_combos'] = combos
        res2['ghost_clusters'] = [sorted(events_by_key[e]['event_id'] for e in cl) for cl in clusters]
    if art:
        res2['tandem_anchor_artifact'] = [f"{e[0]}:+{len(e[2]) - len(e[1])}nt" for e in art]
        res2['notes'].append('tandem_anchor_artifact:' + ','.join(res2['tandem_anchor_artifact']))
    return exonwise_judgement(res2, u, info, donor, locus, idx, events_by_key, rule_sites, donor_stop, ign, whole_locus=whole_locus)

def gap_edit(x):
    """B-results-31: an edit that is missing data (assembly gap). C.B_GAP_EDIT_MODE 'any_N' (James's wording: any N in either
    allele) or 'carrier_N_ge_half' (the review's evidence: the carrier allele is >= 50% N)."""
    if C.B_GAP_EDIT_MODE == 'carrier_N_ge_half':
        return bool(x[2]) and x[2].upper().count('N') >= 0.5 * len(x[2])
    return 'N' in x[1].upper() or 'N' in x[2].upper()

def _boundary_only(x, events_by_key):
    eds = [tuple(e) for e in x['edits']]
    return bool(eds) and all(events_by_key.get(e, {}).get('b_class') == 'exon_intron_boundary_unresolved' for e in eds)

def exonwise_judgement(res, u, info, donor, locus, idx, events_by_key, rule_sites, donor_stop, ignore, whole_locus=False):
    """B-results-29 (James 2026-10-26): when every event behind a lesion crosses an exon-intron boundary
    (b_class exon_intron_boundary_unresolved), the carrier is judged by finding each donor exon in the carrier's own
    sequence with the existing exon-presence search (find_exon >= 90% full length between the anchors, else the codon-aware
    read of the carrier's own template alignment, else absent) and reading the joined exons: all found, in order, canonical
    splice dinucleotides at rule-supported introns and no frameshift / stop -> those lesions disappear (intact if nothing
    else); a missing rule-supported exon -> exon_deletion; a non-canonical site -> splice_site; a frameshift or stop in the
    joined CDS stands. Lesions with any non-boundary event keep the normal read. miniprot / b_intact are not used."""
    if not res.get('evaluable'):
        return res
    les = res.get('raw_lesions', []) or []
    bnd = [x for x in les if _boundary_only(x, events_by_key)]
    if not bnd:
        return res
    ew = _allele_core(u, info, donor, locus, idx, events_by_key, rule_sites, donor_stop, ignore=ignore, exonwise=True, whole_locus=whole_locus)
    keep = [x for x in res['lesions'] if not _boundary_only(x, events_by_key)]
    if ew.get('exon_tandem_unresolved'):
        # B-results-50: the exon-wise read found an exon among tandem copies: the row is tandem_unresolved (flag carried over)
        # and none of that read's lesions is taken
        out = dict(res, lesions=keep, exon_tandem_unresolved=True)
        out['notes'] = res['notes'] + [n for n in ew['notes'] if n not in res['notes']]
        return out
    bed = {tuple(e) for x in bnd for e in x['edits']}; bq = [x['q'] or 0 for x in bnd]
    for x in ew['lesions']:
        # B-results-40 (round-5 reviews): a lesion of the exon-wise read is taken only when it replaces a boundary-only lesion
        # (cites one of its edits, or lies within 10 aa of it) and is not caused only by edits the read must ignore
        eds = {tuple(e) for e in x['edits']}
        replaces = bool(eds & bed) or any(abs((x['q'] or 0) - q) <= 10 for q in bq)
        if not replaces or (eds and eds <= set(ignore)):
            continue
        if not any(y['type'] == x['type'] and abs((y['q'] or 0) - (x['q'] or 0)) <= 4 for y in keep):
            keep.append(x)
    out = dict(res, lesions=keep)
    out['issues'] = [i for i in res['issues'] if not any(i.endswith(f"{x['type']}@aa{x['q']}") for x in bnd)] + \
                    [i for i in ew['issues'] if i not in res['issues']]
    out['notes'] = res['notes'] + [n for n in ew['notes'] if n not in res['notes']]
    out['exonwise_judged'] = [f"{x['type']}@aa{x['q']}" for x in bnd]
    if 'start' in ew and not any(x['type'] == 'start_lost' and not _boundary_only(x, events_by_key) for x in res['lesions']):
        out['start'] = ew['start']; out['start_codon'] = ew.get('start_codon')
    return out

def _allele_core(u, info, donor, locus, idx, events_by_key, rule_sites, donor_stop, ignore=frozenset(), exonwise=False, whole_locus=False):
    """ignore: edits treated as absent from the carrier (B-results-3/4)."""
    out = dict(evaluable=False, lesions=[], issues=[], notes=[])
    if idx is None:
        out['issues'].append('no_anchored_donor_alignment'); return out
    if idx.get('donor_ext'):
        donor, locus = idx['donor_ext'], idx['locus_ext']   # B-rev10-6: windows widened to find a chain k-mer on each flank
        out['notes'].append(f"anchor_window_extended_by_{idx['extended_by']}nt")
    exons, inv, dq = _donor_struct(donor)
    # the nearest chain k-mers flank the coding span (B-rev10-6), so no exon lies beyond the window; kept for safety
    outside = {i for i, (s_, e_) in enumerate(exons) if e_ <= idx['wlo'] or s_ >= idx['whi']}
    partial = {i for i, (s_, e_) in enumerate(exons) if i not in outside and (s_ < idx['wlo'] or e_ > idx['whi'])}
    if len(outside) == len(exons):
        out['issues'].append('donor_exons_outside_anchored_alignment'); return out
    out['evaluable'] = True
    seq = donor['genomic']; lo = donor['lo']
    # B-results-2 (fix 1): an indel touching codons 0-2 in any equivalent placement is read at its 5'-most placement (a 5'
    # UTR indel is never read into the start codon); orig maps the read placement back to the alignment's edit
    # B-results-62 (coordinator for James 2026-10-26; B-rev8-3a "the rescued ATG is the start"): when the donor's own model
    # start is not ATG and is rescued downstream, the donor CDS starts at the rescued ATG; carrier edits wholly upstream of it
    # are not coding (ignored in the read) and the carrier's codon at the rescued ATG is judged by the start rules below
    dsa = (donor.get('raw') or {}).get('start_assessment') or {}
    rd = None
    if donor['cds'][:3] != 'ATG' and dsa.get('rescue') == 'rescued_downstream' and isinstance((dsa.get('downstream') or {}).get('cds_pos'), int):
        rd = dsa['downstream']['cds_pos']
        if not 0 < rd < len(donor['cds_coords']):
            rd = None
    if rd is not None:
        g_r = donor['cds_coords'][rd]
        def before_rescue(x):
            return (x[0] + max(1, len(x[1])) <= g_r) if donor['strand'] == '+' else (x[0] > g_r)
    orig = {}
    for x in idx['sorted']:
        if x in ignore or (rd is not None and before_rescue(x)):
            continue
        orig[BE.boundary_shift(donor, BE.start_shift(donor, x))] = x   # B-results-17: no needless exon-boundary crossing
    edits = sorted(orig)
    span_mismatch = abs(idx['donor_span'] - idx['carrier_span']) >= 1000
    if span_mismatch:
        out['notes'].append(f"anchor_span_mismatch(donor {idx['donor_span']} nt vs carrier {idx['carrier_span']} nt)")
    cq = donor['cds_q']
    def qof(i):
        return cq[i] if 0 <= i < len(cq) else None
    les = []
    def add(t, q, eds, **kw):
        if t == 'splice_site' and any(x['type'] == t and x['q'] == q and x.get('site') == kw.get('site') for x in les):
            return   # B-rev8: one splice lesion per (intron, site)
        les.append(dict(type=t, q=q, edits=[list(x) for x in eds], **kw))
    # ---- large replaced blocks over exons: exon sequence check (B-rev6-1; B-rev8-1: matches count only between the
    # allele's two outer anchors; no masking, no search beyond the anchors)
    from reconstruction import oriented
    target = oriented(locus, donor)
    A0, A1 = idx['wa0'], idx['wa1']                    # B-rev10-6: carrier interval between the NEAREST flanking chain k-mers
    def window(i):
        """Carrier sequence where exon i may be found: between the anchors; for an exon outside the anchored span (B-rev8-5),
        the carrier beyond the anchor on that side (the anchor included)."""
        s_, e_ = exons[i]
        if i not in outside:
            return 'X' * A0 + target[A0:A1] + 'X' * (len(target) - A1), 'between_anchors'
        if s_ < idx['wlo']:
            return target[:A0 + 40] + 'X' * (len(target) - A0 - 40), 'beyond_left_anchor'
        return 'X' * (A1 - 40) + target[A1 - 40:], 'beyond_right_anchor'
    blocks = {}
    for i, (s_, e_) in enumerate(exons):
        # large replaced blocks over the exon (an edit >= 50 nt that covers the whole exon or crosses one of its boundaries)
        # -> exon sequence check; smaller boundary-crossing edits are read through (B-rev6-7); edits inside an exon are read
        # normally (insertions >= 50 nt there stay LoF)
        bl = [x for x in edits if x[1] and min(e_, x[0] + len(x[1])) - max(s_, x[0]) > 0 and not (x[0] >= s_ and x[0] + len(x[1]) <= e_)
              and (exonwise or max(len(x[1]), len(x[2])) >= C.B_SV_BLOCK_NT)]
        if (bl or i in outside or exonwise) and i not in partial:
            blocks[i] = bl   # B-results-29: exonwise read = every exon not crossed by an anchor goes through the exon search
            # (between the anchors, B-results-40)
    rule_ex = []
    for q0, q1 in info['rule_exons']:
        rule_ex.append((q0, q1))
    def exon_is_rule(s_, e_):
        qs_ = [qof(inv[g]) for g in range(s_, e_) if g in inv]
        qs_ = [q for q in qs_ if q is not None]
        return bool(qs_) and any(min(q1, max(qs_) + 1) - max(q0, min(qs_)) >= 0.5 * (max(qs_) + 1 - min(qs_)) for q0, q1 in rule_ex)
    # the carrier's own template alignment (CDS bases in transcript order, template codon of each), used only to READ an
    # exon that has no >= 90% match (B-rev8-3); never as evidence of a lesion by itself
    same = locus['strand'] == donor['strand']
    def or_pos(g):
        return g - locus['lo'] if same else locus['hi'] - 1 - g
    ccds = locus.get('cds', ''); cco = locus.get('cds_coords', []); cqq = locus.get('cds_q', [])
    nal = locus.get('aligned_cds_length', 0)
    whole_read = bool(whole_locus)
    exon_bases = {}; tx_read = {}; read_ranges = []; found_at = {}; whole_locus = set(); widened_multi = []; absent_set = set(); widened_div = []; n_exons = []; ambiguous_dup = set()
    TP = {}   # B-results-39: donor position -> carrier target index for bases read from exon hits / the carrier alignment
    def n_in_read(b, q_ex, s_, e_):
        # B-results-44: an N in the carrier bases actually read for an exon is missing data (assembly gap)
        if any(c in 'Nn' for c, g in b):
            out['issues'].append(f'exon_at_aa{q_ex}_read_contains_N_assembly_gap'); cut_at(s_, e_)
            qq = [qof(inv[g]) for g in range(s_, e_) if g in inv and qof(inv[g]) is not None]
            if qq:
                n_exons.append((min(qq), max(qq)))   # B-results-71: lesions in this exon are missing data too
    cut_d = None   # donor CDS index where the read becomes unreliable (data missing at an exon)
    def cut_at(s_, e_):
        nonlocal cut_d
        d0 = min(inv[g] for g in range(s_, e_) if g in inv); cut_d = d0 if cut_d is None else min(cut_d, d0)
    for i, bl in blocks.items():
        s_, e_ = exons[i]
        ex_seq = seq[s_ - lo:e_ - lo]
        q_ex = qof(inv[s_]) if donor['strand'] == '+' else qof(inv[e_ - 1])
        sz = max([max(len(x[1]), len(x[2])) for x in bl] or [0])
        tseq, where = window(i)
        if idx.get('extended_by'):
            # B-results-59 / 59a (James 2026-10-26, option a, refined): when the anchor windows were widened, the >= 90% copies
            # are counted across the whole extracted locus; with >= 2 copies the exon is ambiguous among tandem copies, which
            # makes the row tandem_unresolved only if the read produces a lesion (checked at the end); a clean read is kept
            cpw = exon_copies(ex_seq, target)
            if len(cpw) > 1:
                widened_multi.append(f'exon_at_aa{q_ex}_{len(cpw)}_copies_in_widened_locus')
        res = find_exon(ex_seq, tseq)
        if res[0] == 'absent' and any('N' in x[2].upper() for x in bl):
            # B-results-71: the exon's own place in the carrier is (partly) an assembly gap: missing data, no search elsewhere
            out['issues'].append(f'exon_at_aa{q_ex}_not_found_assembly_gap'); cut_at(s_, e_); continue
        if res[0] == 'absent':
            # B-results-48 (coordinator for James 2026-10-26): not found between the anchors -> search the whole extracted locus at
            # the same presence test. Exactly one copy: accepted if collinear with the gene's other found exons (checked after
            # the loop) and read the same way; more than one copy: the exon is ambiguous among tandem copies -> the row is
            # tandem_unresolved (reported separately, no call); none: absent as before
            cp = exon_copies(ex_seq, target)
            if len(cp) == 1:
                res = cp[0]; tseq, where = target, 'carrier_locus_single_copy'; whole_locus.add(i)
            elif len(cp) > 1:
                out['exon_tandem_unresolved'] = True
                out['notes'].append(f'exon_at_aa{q_ex}_absent_between_anchors_{len(cp)}_copies_in_locus(tandem_unresolved)')
                cut_at(s_, e_); continue
        if res[0] == 'present':
            found_at[i] = res[1]
            tpm = {}
            exon_bases[i] = exon_bases_from_hit(ex_seq, s_, tseq, res[1], b=res[2], tpos=tpm)
            TP.update(tpm)
            n_in_read(exon_bases[i], q_ex, s_, e_)
            if bl:   # B-results-39: lesions inside a re-read exon are caused by the block that replaced it
                read_ranges.append((min(inv[g] for g in range(s_, e_) if g in inv), max(inv[g] for g in range(s_, e_) if g in inv), bl))
            c0 = tpm.get(s_, res[1]); c1 = tpm[e_ - 1] + 1 if (e_ - 1) in tpm else res[2]   # carrier exon ends from the affine read
            out['notes'].append(f'exon_at_aa{q_ex}_present_{where}' + (f'_despite_{sz}nt_block' if bl else ''))
            for site in rule_sites:
                for kind in ('donor_site', 'acceptor_site'):
                    iv = tuple(site[kind])
                    if iv == (e_, e_ + 2):
                        obs = tseq[c1:c1 + 2]
                    elif iv == (s_ - 2, s_):
                        obs = tseq[max(0, c0 - 2):c0]
                    else:
                        continue
                    tx = obs if donor['strand'] == '+' else obs.translate(COMP)[::-1]
                    if 'N' in tx.upper():
                        # B-results-51: an N in the carrier's splice dinucleotide is missing data (N rule): no splice lesion
                        out['issues'].append(f"splice_site_at_aa{site['q']}_reads_N_assembly_gap"); continue
                    ok = tx in (('GT', 'GC', 'AT') if kind == 'donor_site' else ('AG', 'AC'))
                    if not ok:
                        add('splice_site', site['q'], bl, site=kind, size=sz, via='exon_sequence_check')
            continue
        # B-rev8-3: no >= 90% match -> read the exon from the carrier's own template alignment (codon-aware: each carrier
        # base takes the donor position of the same template codon and codon position), using only carrier bases inside the
        # same search window; needs >= C.B_EXON_DIVERGENT_COV of the exon's codons. An aligner intron is never an insertion:
        # only >= 50 carrier bases actually read into the CDS with no template counterpart are.
        lo_w = A0 if i not in outside else (0 if s_ < idx['wlo'] else A1 - 40)
        hi_w = A1 if i not in outside else (A0 + 40 if s_ < idx['wlo'] else len(target))
        if whole_read:
            lo_w, hi_w = 0, len(target)   # B-results-72: the gene was absent between the anchors: read over the whole locus
        Q = sorted({qof(inv[g]) for g in range(s_, e_) if g in inv} - {None}); Qs = set(Q)
        sel = [k for k in range(nal) if cqq[k] in Qs and lo_w <= or_pos(cco[k]) < hi_w]
        covq = len({cqq[k] for k in sel}) / max(1, len(Q))
        if sel and covq >= C.B_EXON_DIVERGENT_COV:
            used = collections.Counter(); b = []
            for k in sel:
                q = cqq[k]; j_ = used[q]; used[q] += 1
                if j_ < len(dq.get(q, [])):
                    g = dq[q][j_]
                    if g not in range(s_, e_):
                        continue   # B-results-37 (bug fix): a base of a codon split by the intron belongs to the neighbouring exon
                else:
                    if dq.get(q) and dq[q][-1] not in range(s_, e_):
                        continue   # B-results-45: an extra base of a split codon is added once, to the exon holding its last base
                    g = -1         # an extra carrier base in this codon: inserted
                if g == donor['cds_coords'][0]:
                    TP[g] = or_pos(cco[k])
                b.append((ccds[k], g))
            run = best = 0
            for c_, g in b:
                run = run + 1 if g == -1 else 0; best = max(best, run)
            if best >= C.B_INSERTION_LOF_NT:
                add('insertion_ge50', q_ex, bl, size=best, via='extra_bases_read_into_cds')
            tx_read[i] = b
            if whole_read:
                # B-results-85 (round-9 Grok #1): the whole-locus codon-aware read gets the same guards as the divergent read:
                # its position for the collinearity check, and >= 2 candidate copies -> tandem_unresolved
                found_at[i] = min(or_pos(cco[k]) for k in sel)
                if len(divergent_copies(ex_seq, target)) > 1:
                    # B-results-85a (coordinator; B-results-59a precedent): tandem_unresolved only if the read gives a lesion
                    widened_multi.append(f'exon_at_aa{q_ex}_several_copies_in_whole_locus_read')
            n_in_read(b, q_ex, s_, e_)
            out['notes'].append(f'exon_at_aa{q_ex}_read_from_carrier_alignment({len({cqq[k] for k in sel})}/{len(Q)}_codons)')
            read_ranges.append((min(inv[g] for g in range(s_, e_) if g in inv), max(inv[g] for g in range(s_, e_) if g in inv), bl))
            continue
        if res[0] == 'absent':
            dv = divergent_exon(ex_seq, target if whole_read else tseq)
            if dv:
                # B-results-43: present below 90% identity but >= 50% of its codons aligned: read, not deleted
                found_at[i] = dv[0]; tpm = {}
                exon_bases[i] = exon_bases_from_hit(ex_seq, s_, target if whole_read else tseq, dv[0] + READ_PAD, b=dv[1] - READ_PAD, tpos=tpm)   # B-results-52: global affine read
                TP.update(tpm); n_in_read(exon_bases[i], q_ex, s_, e_)
                if bl:
                    read_ranges.append((min(inv[g] for g in range(s_, e_) if g in inv), max(inv[g] for g in range(s_, e_) if g in inv), bl))
                out['notes'].append(f'exon_at_aa{q_ex}_divergent_read_{where}(B-results-43)')
                if whole_read and len(divergent_copies(ex_seq, target)) > 1:
                    # B-results-80: in the whole-locus read (B-72) >= 2 candidate copies make the exon ambiguous among tandem copies
                    out['exon_tandem_unresolved'] = True
                    out['notes'].append(f'exon_at_aa{q_ex}_several_copies_in_whole_locus_read(tandem_unresolved)')
                if idx.get('extended_by'):
                    # B-results-63: in a widened window a divergent read is subject to the same copy guard (B-results-59a),
                    # with the divergent presence criterion over the whole extracted locus
                    ndc = len(divergent_copies(ex_seq, target))
                    if ndc > 1:   # only a lesion that this divergent read gives counts (checked at the end)
                        qq = [qof(inv[g]) for g in range(s_, e_) if g in inv]
                        widened_div.append((min(qq), max(qq), f'exon_at_aa{q_ex}_{ndc}_divergent_copies_in_widened_locus'))
                continue
        if res[0] in ('ambiguous', 'too_short'):
            out['issues'].append(f'exon_at_aa{q_ex}_sequence_check_{res[0]}_and_not_aligned'); cut_at(s_, e_); continue
        # absent between the anchors. The block lies between unique anchors, so the carrier's sequence at the exon's own
        # place is observed; data are missing only if that sequence contains an assembly gap (>= C.GAP_NRUN N, B-rev8)
        # B-results-71 (round-9; Claude results-3 #4): an exon absent next to or inside an N block is missing data: any N in a
        # block edit over the exon (was a >= 100-N run only), or a gap run beyond the anchor
        if any('N' in x[2].upper() for x in bl) or (i in outside and ('N' * C.GAP_NRUN) in tseq.upper()):
            out['issues'].append(f'exon_at_aa{q_ex}_not_found_assembly_gap'); cut_at(s_, e_); continue
        sp = [(h[0], x) for x in bl for h in [BE.splice_hit(dict(pos0=x[0], ref=x[1], alt=x[2]), donor, rule_sites)] if h]
        for h, x in sp:
            add('splice_site', h['q'], [x], site=h['site'], size=sz, via='exon_sequence_check')
        absent_set.add(i)
        if exon_is_rule(s_, e_):
            add('exon_deletion', q_ex, bl, size=sz, via='exon_sequence_check' if bl else 'exon_absent_beyond_anchor')
        else:
            out['notes'].append(f'non_rule_supported_exon_at_aa{q_ex}_absent_in_carrier(read_through)')
    skip = {x for bl in blocks.values() for x in bl}
    # B-results-78 (round-8 review, Claude #1): an insertion exactly at an exon edge is real carrier sequence; it is read as
    # exonic when it restores the frame of the exon's other indels (the restored-frame rule then applies: within 30 nt in-frame,
    # longer an issue, B-results-96), e.g. 002G056100
    # (+G at the exon-2 edge compensating -G at aa 6 with the model-built donor)
    edge = set()
    for i_, (s_, e_) in enumerate(exons):
        if i_ in blocks:
            continue
        inside = [x for x in edits if x not in skip and ((x[1] and x[0] >= s_ and x[0] + len(x[1]) <= e_) or (not x[1] and s_ < x[0] < e_))]
        delta = sum(len(x[2]) - len(x[1]) for x in inside)
        if delta % 3:
            for x in edits:
                if not x[1] and x not in skip and x[0] in (s_, e_) and (delta + len(x[2])) % 3 == 0:
                    edge.add(x); break
    if exons and len(absent_set) == len(exons):
        # B-results-61: every template exon is absent between the anchors and in the whole extracted locus -> the gene is
        # absent in this carrier (b05 applies the existing absence-path flank checks); no read-through lesions
        out['all_exons_absent'] = True
        out['notes'].append('all_exons_absent_in_carrier_locus(B-results-61)')
    for i in sorted(whole_locus):
        # B-results-48: a single whole-locus copy must be collinear with the exons found between the anchors (same strand by
        # construction; in exon order), else the placement is ambiguous -> tandem_unresolved
        before = [found_at[j] for j in found_at if j < i and j not in whole_locus]; after = [found_at[j] for j in found_at if j > i and j not in whole_locus]
        p_ = found_at[i]
        ok = (all(p_ > x for x in before) and all(p_ < x for x in after)) if donor['strand'] == '+' else (all(p_ < x for x in before) and all(p_ > x for x in after))
        if not ok:
            out['exon_tandem_unresolved'] = True
            out['notes'].append(f'exon_{i}_single_locus_copy_not_collinear(tandem_unresolved)')
    if whole_read and found_at:
        # B-results-80: exons read over the whole locus must come from one collinear copy (in exon order)
        order_w = [found_at[i] for i in sorted(found_at)]
        if not (all(b > a for a, b in zip(order_w, order_w[1:])) if donor['strand'] == '+' else all(b < a for a, b in zip(order_w, order_w[1:]))):
            out['exon_tandem_unresolved'] = True
            out['notes'].append('whole_locus_read_exons_not_collinear(tandem_unresolved)')
    if exonwise:
        # B-results-29: the re-found exons must lie in transcript order in the carrier (donor-oriented target: increasing for a
        # plus-strand donor, decreasing for a minus-strand donor); otherwise the allele cannot be read as one gene copy
        order = [found_at[i] for i in sorted(found_at)]
        mono = all(b > a for a, b in zip(order, order[1:])) if donor['strand'] == '+' else all(b < a for a, b in zip(order, order[1:]))
        if not mono:
            out['issues'].append('exonwise_read_exons_out_of_order')
        out['notes'].append('exonwise_read(B-results-29)')
    # ---- splice loss at template rule-supported introns projected into the donor (small edits)
    for x in edits:
        if x in skip:
            continue
        h = BE.splice_hit(dict(pos0=x[0], ref=x[1], alt=x[2]), donor, rule_sites)
        if h:
            add('splice_site', h[0]['q'], [x], site=h[0]['site'], size=max(len(x[1]), len(x[2])))
    # ---- exons with an anchor inside them (B-rev8-5): the part inside the anchored span is read through the edits; the
    # part beyond the anchor is searched in the carrier beyond that anchor (found -> read from there; not found -> missing)
    part_bases = {}
    for i in partial:
        s_, e_ = exons[i]; b = []
        if s_ < idx['wlo']:
            sub = seq[s_ - lo:idx['wlo'] - lo]; w_ = target[:A0 + 40] + 'X' * (len(target) - A0 - 40)
            r_ = find_exon(sub, w_) if len(sub) >= C.B_EXON_MIN_SEARCH else ('too_short',)
            if r_[0] == 'present':
                b += exon_bases_from_hit(sub, s_, w_, r_[1], b=r_[2])
            else:
                out['notes'].append(f'exon_part_beyond_left_anchor_{r_[0]}({len(sub)}nt)')
        b += apply_edits_forward(seq, lo, max(s_, idx['wlo']), min(e_, idx['whi']), edits, set())
        if e_ > idx['whi']:
            sub = seq[idx['whi'] - lo:e_ - lo]; w_ = 'X' * (A1 - 40) + target[A1 - 40:]
            r_ = find_exon(sub, w_) if len(sub) >= C.B_EXON_MIN_SEARCH else ('too_short',)
            if r_[0] == 'present':
                b += exon_bases_from_hit(sub, idx['whi'], w_, r_[1], b=r_[2])
            else:
                out['notes'].append(f'exon_part_beyond_right_anchor_{r_[0]}({len(sub)}nt)')
        part_bases[i] = b
    # ---- read the carrier allele through the donor exon structure
    bases = []
    for i, (s_, e_) in enumerate(exons):   # transcript order (donor_exons)
        if i in tx_read:
            bases.extend(tx_read[i]); continue   # already in transcript orientation (B-rev8-3)
        if i in part_bases:
            b = part_bases[i]
            if donor['strand'] == '-':
                b = [(c.translate(COMP), g) for c, g in reversed(b)]
            bases.extend(b); continue
        if i in blocks:
            b = exon_bases.get(i, [])      # re-found exon (absent or ambiguous exons contribute nothing)
        else:
            b = apply_edits_forward(seq, lo, s_, e_, edits, skip, edge)
        if donor['strand'] == '-':
            b = [(c.translate(COMP), g) for c, g in reversed(b)]
        bases.extend(b)
    # downstream tail (up to 3 kb past the last exon, within the alignment), for read-through
    if donor['strand'] == '+':
        e_last = exons[-1][1]; t = apply_edits_forward(seq, lo, e_last, min(idx['hi'], e_last + C.EXT_NT), edits, skip)
    else:
        s_last = exons[-1][0]; t = apply_edits_forward(seq, lo, max(idx['lo'], s_last - C.EXT_NT), s_last, edits, skip)
        t = [(c.translate(COMP), g) for c, g in reversed(t)]
    tail_start = len(bases)
    bases.extend((c, -2) for c, g in t)   # -2: past the donor CDS
    # B-results-86: carrier index of the donor's own stop codon (first base) in the read-through tail, if read there
    g_stop = donor['cds_coords'][3 * donor_stop] if 3 * donor_stop < len(donor['cds_coords']) else None
    stop_k = next((tail_start + j for j, (c, g) in enumerate(t) if g == g_stop), None) if g_stop is not None else None
    cds = ''.join(c for c, g in bases)
    stop_d = 3 * donor_stop   # donor CDS index of the first base of the donor stop codon
    # donor CDS index of each carrier base (inserted bases inherit the previous mapped index)
    dmap = []; last = -1
    for c, g in bases:
        if g >= 0 and g in inv:
            last = inv[g]
        dmap.append(last if g != -2 else 10 ** 9)
    # start (B-rev7-1): judged from the carrier's sequence at the donor allele's start position; rescue rules as in b_start
    out['start_codon'] = cds[:3]
    if cut_d is not None and cut_d < 3:
        # B-rev10: the exon carrying the start could not be read (assembly gap / unsearchable): the start is not judged
        out['issues'].append('start_not_evaluated_first_exon_unreadable'); out['start_codon'] = None
        out['start'] = dict(state='not_evaluated')
    elif cds[:3] != donor['cds'][:3] and donor['cds'][:3] == 'ATG':
        add('start_lost', 0, [x for x in edits if any(inv.get(g, 99) < 3 for g in range(x[0], x[0] + max(1, len(x[1]))))])
        out['start'] = start_rescue(u, donor, idx, target, cds, dmap, qof, TP, stop_d=stop_d, stop_k=stop_k)
    elif rd is not None:
        # B-results-62: the start is judged at the donor's rescued ATG
        ks = [k for k in range(len(bases)) if bases[k][1] >= 0 and inv.get(bases[k][1]) == rd]
        cod = cds[ks[0]:ks[0] + 3] if ks else None
        out['rescued_start_codon'] = cod; out['start_codon'] = cod
        if cod == 'ATG' or cod is None:
            out['start'] = dict(state='start_ok_at_donor_rescued_ATG' if cod else 'not_evaluated_rescued_start_not_read')
        else:
            q_r = qof(rd); k0 = ks[0]
            add('start_lost', q_r, [x for x in edits if any(rd <= inv.get(g, -1) < rd + 3 for g in range(x[0], x[0] + max(1, len(x[1]))))])
            st = dict(state='start_lost', ancestral_codon_observed=cod, source='whole_allele_sequence_at_donor_rescued_ATG')
            up = 'none'
            for k in range(k0 - 3, -1, -3):   # in-frame ATG upstream of the rescued start, no stop in between
                if cds[k:k + 3] in STOPS:
                    break
                if cds[k:k + 3] == 'ATG':
                    up = 'ATG_rescue'; break
            down = dict(result='none')
            for k in range(k0 + 3, len(cds) - 2, 3):
                if cds[k:k + 3] in STOPS:
                    down = dict(result='stop_first', cds_pos=k); break
                if cds[k:k + 3] == 'ATG':
                    q = qof(dmap[k]) if dmap[k] < 10 ** 9 else None
                    keep = (u['qlen'] - (q if q is not None else u['qlen'])) / u['qlen']
                    down = dict(result='ATG_rescue' if keep >= C.B_START_DOWN_KEEP else 'ATG_too_late', cds_pos=k, q=q, kept_fraction=round(keep, 4)); break
            st.update(upstream=dict(result=up), downstream=down,
                      rescue='rescued_upstream' if up == 'ATG_rescue' else 'rescued_downstream' if down['result'] == 'ATG_rescue' else 'no_rescue')
            out['start'] = st
    else:
        out['start'] = dict(state='start_ok' if cds[:3] == 'ATG' else 'not_ATG_in_donor')
    out['donor_rescued_start_q'] = qof(rd) if rd is not None else None
    # frame tracking; every premature stop (each can be the verified one); stop loss only for indels on the stop codon
    first_stop = None; shift_start = None; shift_runs = []; stops = []
    def inframe_shifted_stop(d):
        # B-results-5 (fix 4, M3): b_class's in-frame stop-index shift (b_events.b_class, B-fix-1): with in-frame indels of
        # net length delta (< 0) at this stop, the stop is premature only if it lies before the donor stop shifted by delta
        near = [x for x in edits if any(abs(inv.get(g, -10 ** 6) - d) <= 3 for g in range(x[0], x[0] + max(1, len(x[1]))))]
        delta = sum(len(x[2]) - len(x[1]) for x in near)
        return near and delta < 0 and delta % 3 == 0 and d >= stop_d + delta
    for k in range(0, len(cds) - 2, 3):
        d = dmap[k]
        offset = None
        if bases[k][1] in inv and 0 <= d < stop_d + 3:
            offset = (k - d) % 3   # only at codons whose first base is a donor base
        if offset is not None:
            if offset and shift_start is None:
                shift_start = d
            elif not offset and shift_start is not None:
                shift_runs.append((shift_start, d)); shift_start = None
        if cds[k:k + 3] in STOPS:
            if first_stop is None:
                first_stop = (k, d)
            if d < stop_d and not (shift_start is None and inframe_shifted_stop(d)):
                stops.append((k, d, shift_start))
                continue
            break
    stop_overlap = [x for x in edits if (len(x[1]) - len(x[2])) % 3 and any(stop_d <= inv.get(g, -1) < stop_d + 3 for g in range(x[0], x[0] + max(1, len(x[1]))))]
    def in_read(d):
        # B-rev8-3: a lesion inside an exon read from the carrier's alignment is caused by that exon's replaced block
        return [x for r0, r1, bl in read_ranges if r0 - 3 <= d <= r1 + 3 for x in bl]
    def cds_span(x):
        # B-rev10-4: every CDS index the edit touches (its first base minus one through its last base), not just its first base
        return [inv[g] for g in range(x[0] - 1, x[0] + max(1, len(x[1])) + 1) if g in inv]
    def fs_edits(a0, a1):
        e_ = [x for x in edits if (len(x[2]) - len(x[1])) % 3 and any(a0 - 3 <= c <= a1 for c in cds_span(x))]
        return e_ or in_read(a0)
    seen_d = set()
    for k, d, sh in stops:
        if d in seen_d:
            continue   # several stop codons inside one insertion map to the same donor position
        seen_d.add(d)
        if sh is not None:
            if ('fs', sh) in seen_d:
                continue
            seen_d.add(('fs', sh))
            add('frameshift', qof(sh), fs_edits(sh, d), stop_at_donor_cds=d)
        else:
            eds = [x for x in edits if any(abs(inv.get(g, -10 ** 6) - d) <= 3 for g in range(x[0], x[0] + max(1, len(x[1]))))] or in_read(d)
            add('stop_gained', qof(d) if d >= 0 else None, eds, stop_at_donor_cds=d)
    if not stops:
        if shift_start is not None:
            if stop_overlap:
                out['notes'].append('stop_lost_by_indel_overlapping_stop_codon')
            else:
                # B-results-6 (fix 5, M5): an indel past the donor stop cannot cause the frameshift
                add('frameshift', qof(shift_start), fs_edits(shift_start, stop_d + 2), frame_not_restored=True)
        elif first_stop is None:
            out['notes'].append('no_stop_found_within_tail')
        elif first_stop[1] >= stop_d + 3:
            out['notes'].append('stop_lost_read_through')
    first_stop = stops[0][:2] if stops else first_stop
    fs_end = {}
    for a0, a1 in shift_runs:
        if a1 - a0 > C.B_COMPENSATED_FS_NT and not any(d <= a1 for k, d, sh in stops):
            # B-results-96 (James 2026-10-27; reverses B-rev8-2, restores B-6): a frame restored only after > 30 nt of donor
            # CDS (measured on the donor) with no stop is NOT intact: an issue -> uncertain (LoF if the allele has a stop or
            # another lesion; a stop inside the shifted run is already a frameshift / stop lesion above)
            out['issues'].append(f'frameshift_restored_after_{a1 - a0}nt_no_stop(aa{qof(a0)}-aa{qof(a1)})')
            fs_end[out['issues'][-1]] = a1   # B-results-101: donor CDS index of the restoration (for the cut_d filter)
        elif a1 - a0 <= C.B_COMPENSATED_FS_NT:
            out['notes'].append(f'frame_restored_within_{a1 - a0}nt_at_aa{qof(a0)}')
    # insertion >= 50 bp inside a donor coding exon before the stop codon
    for x in edits:
        p, r, a = x
        if x in skip:
            continue
        if len(a) - len(r) >= C.B_INSERTION_LOF_NT:
            inside = any((s < p < e) if not r else (p >= s and p + len(r) <= e) for s, e in exons)
            dpos = inv.get(p, inv.get(p - 1, None))
            if inside and dpos is not None and dpos < stop_d:
                if not r and _dup_across_exon_edge(seq, lo, p, a, exons):
                    # B-results-83 (round-8 review, Claude #1, PI533869): a tandem duplication of the sequence across an exon
                    # edge (it carries a second copy of the splice site): which splice site is used is ambiguous -> uncertain
                    ambiguous_dup.add(x)
                    out['issues'].append(f'tandem_duplication_across_exon_edge_ambiguous_splice_site@aa{qof(dpos)}')
                    continue
                add('insertion_ge50', qof(dpos), [x], size=len(a) - len(r))
    if ambiguous_dup:
        les[:] = [x for x in les if not any(tuple(e) in ambiguous_dup for e in x['edits'])]
    if cut_d is not None:
        # B-rev6-1: downstream of an exon that could not be read, frame and stop positions are meaningless
        drop = [x for x in les if x['type'] in ('frameshift', 'stop_gained', 'insertion_ge50') and x.get('via') != 'extra_bases_read_into_cds' and
                (x.get('frame_not_restored') or (x.get('stop_at_donor_cds') if x['type'] != 'insertion_ge50' else 3 * (x['q'] or 0)) >= cut_d)]
        for x in drop:
            out['issues'].append(f"lesion_after_unreadable_exon_not_evaluated:{x['type']}@aa{x['q']}")
        les[:] = [x for x in les if x not in drop]
        # B-results-101: compare donor CDS positions (was the template aa of the issue string x 3 against the donor CDS index)
        out['issues'] = [x for x in out['issues'] if not (x in fs_end and fs_end[x] >= cut_d)]
    # ---- verification, homopolymer, SV hold, boundary
    kept = []
    for x in les:
        x['edits'] = [list(orig.get(tuple(e), tuple(e))) for e in x['edits']]   # B-results-2: back to the alignment's edits
    out['raw_lesions'] = [dict(type=x['type'], q=x['q'], via=x.get('via'), edits=[list(e) for e in x['edits']]) for x in les]
    for x in les:
        eds = [tuple(e) for e in x['edits']]
        if x.get('via') == 'exon_absent_beyond_anchor':
            x['event_ids'] = []; kept.append(x); continue   # B-rev8-5: observed absence beyond a stepped-in anchor (no edit)
        if not eds:
            # a lesion must be attributable to >= 1 edit of the anchored alignment (e.g. a frame change caused only by a
            # boundary read-through has none) -> uncertain
            out['issues'].append(f"lesion_without_causal_edit:{x['type']}@aa{x['q']}"); continue
        bad = [e for e in eds if not verified(idx, e)]
        if bad:
            out['issues'].append(f"unverified_lesion_edit:{x['type']}@aa{x['q']}"); continue
        # B-results-27 (James 2026-10-26): the legacy carrier/noncarrier homopolymer reconstruction is no longer a gate;
        # homopolymer indels are handled only by the donor-sequence test (allele_test, b_events.hp_indel)
        x['event_ids'] = sorted({events_by_key[e]['event_id'] for e in eds if e in events_by_key})
        if not x['event_ids'] and x['type'] == 'stop_gained':
            # B-results-8 (M4): substitutions merged into one codon event are looked up through their components
            x['event_ids'] = sorted({ev['event_id'] for ev in events_by_key.values() if ev.get('merged_from') and
                                     {tuple(c) for c in ev['merged_from']} <= set(eds)})
        kept.append(x)
    if n_exons:
        nk = [x for x in kept if any(a0 <= (x['q'] or 0) <= a1 for a0, a1 in n_exons)]
        for x in nk:
            out['issues'].append(f"lesion_in_exon_read_with_N_not_evaluated:{x['type']}@aa{x['q']}")
        kept = [x for x in kept if x not in nk]
    out['lesions'] = kept
    # B-results-92 (James 2026-10-27, flag only): the carrier keeps the start ATG, its first lesion is a truncating frameshift or
    # stop, and a downstream in-frame ATG whose own frame reaches the donor stop (the B-86 test) keeps >= 70% of the protein
    if kept and cds[:3] == 'ATG':
        first = min(kept, key=lambda x: (x['q'] if x['q'] is not None else 10 ** 9))
        if first['type'] in ('frameshift', 'stop_gained'):
            dm = _downstream_met(cds, dmap, qof, u, stop_k)
            if dm is not None:
                out['downstream_met_keeps_ge70'] = dm
    real = [x for x in kept if not (x['type'] == 'start_lost' and (out.get('start') or {}).get('rescue') in ('rescued_upstream', 'rescued_downstream'))]
    div_hit = [w for q0, q1, w in widened_div if any(q0 - 1 <= (x['q'] or 0) <= q1 + 1 for x in real)]
    if div_hit:   # B-results-63
        out['exon_tandem_unresolved'] = True
        out['notes'].append(','.join(div_hit) + '(tandem_unresolved)')
    if widened_multi and (real or any(i.startswith(('lesion_without_causal_edit', 'unverified_lesion_edit')) for i in out['issues'])):
        out['exon_tandem_unresolved'] = True   # B-results-59a: a lesion read where the exon has >= 2 copies in the widened locus
        out['notes'].append(','.join(widened_multi) + '(tandem_unresolved)')
    out['carrier_protein_len_to_first_stop'] = (first_stop[0] // 3) if first_stop else None
    return out

def carrier_pos(idx, x):
    """Donor forward position x -> carrier position in the oriented (donor-forward) target of the anchored alignment."""
    y = idx['a0'] + (x - idx['r0'])
    for p, r, a in idx['sorted']:
        if p + len(r) <= x:
            y += len(a) - len(r)
        elif p < x:
            y -= x - p   # x inside an edited span: map to the edit start
    return y

def _downstream_met(cds, dmap, qof, u, stop_k):
    """B-results-92: template aa of the first ATG (at a donor codon start) whose in-frame stop is the donor's own stop codon and
    that keeps >= C.B_START_DOWN_KEEP of the protein (the B-86 frame test), or None."""
    if stop_k is None:
        return None
    for k in range(3, len(cds) - 2):
        if cds[k:k + 3] != 'ATG' or dmap[k] >= 10 ** 9 or dmap[k] % 3:
            continue
        ks = next((j for j in range(k, len(cds) - 2, 3) if cds[j:j + 3] in STOPS), None)
        if ks != stop_k:
            continue
        q = qof(dmap[k])
        if q is not None and (u['qlen'] - q) / u['qlen'] >= C.B_START_DOWN_KEEP:
            return q
        return None   # first frame-valid ATG keeps < 70%: later ones keep even less
    return None

def start_rescue(u, donor, idx, target, cds, dmap, qof, TP=None, stop_d=0, stop_k=None):
    """B-rev7-1: SPEC_B start-loss rescue (b_start rules) on the carrier's own sequence, located through the anchored
    donor-to-carrier alignment (not through the template alignment's start placement)."""
    import b_start as BS
    g = donor['cds_coords'][0]
    if TP and g in TP:
        # B-results-39: the first exon was read from an exon hit / the carrier alignment: the carrier's own start position
        U = target[:TP[g]] if donor['strand'] == '+' else L.rc(target[TP[g] + 1:])
    elif donor['strand'] == '+':
        U = target[:carrier_pos(idx, g)]
    else:
        U = L.rc(target[carrier_pos(idx, g + 1):])
    U = U.upper()
    out = dict(state='start_lost', ancestral_codon_observed=cds[:3], source='whole_allele_sequence')
    utr = u['utr']; target_len = utr['target_len']; segs = utr.get('segments') or []
    if segs:
        mapped, complete, notes = BS.project_utr(U, segs)
        spliced = ''.join(U[a:b] for a, b in mapped)
        if complete and len(spliced) < target_len:
            top = mapped[0][0] if mapped else len(U)
            spliced = U[max(0, top - (target_len - len(spliced))):top] + spliced
        window_complete = complete
    else:
        spliced = U[-target_len:] if target_len <= len(U) else U
        window_complete = len(spliced) >= target_len
    if 'N' in spliced:
        spliced = spliced[spliced.rfind('N') + 1:]; window_complete = False
    out['upstream'] = BS.scan_upstream(spliced, window_complete)
    # B-results-69 (round-9; Claude results-3 #1): the downstream rescue is the first ATG whose own open reading frame runs to
    # the donor's stop codon (the frame the rescued protein is read in), not the first ATG in the frame shifted by a
    # start-adjacent indel; >= C.B_START_DOWN_KEEP of the protein must be kept (B-rev8-3a / SPEC_B)
    down = dict(result='none')
    # B-results-79 (round-8 review, Claude #2): the rescued ATG must sit at a donor codon start (dmap % 3 == 0) and its frame
    # must reach the donor's own stop codon in frame (the donor stop is the first base of the read-through tail, dmap 10**9)
    ts = next((i for i in range(len(dmap)) if dmap[i] >= 10 ** 9), len(cds))
    for k in range(1, len(cds) - 2):
        if cds[k:k + 3] != 'ATG' or dmap[k] >= 10 ** 9 or dmap[k] % 3:
            continue
        ks = next((j for j in range(k, len(cds) - 2, 3) if cds[j:j + 3] in STOPS), None)
        if ks is None or stop_k is None or ks != stop_k:
            continue   # B-results-86: the ATG's in-frame stop must be the donor's own stop codon (coordinate), else no rescue
        q = qof(dmap[k])
        keep = (u['qlen'] - (q if q is not None else u['qlen'])) / u['qlen']
        down = dict(result='ATG_rescue' if keep >= C.B_START_DOWN_KEEP else 'ATG_too_late', cds_pos=k, q=q, kept_fraction=round(keep, 4)); break
    if stop_k is None and down['result'] != 'ATG_rescue':
        # B-results-87b: the donor stop codon could not be located in the read (last exon not read): rescue unknown
        down = dict(result='unknown_donor_stop_not_read')
    out['downstream'] = down
    up = out['upstream']['result']
    if up == 'ATG_rescue' or down['result'] == 'ATG_rescue':
        out['rescue'] = 'rescued_upstream' if up == 'ATG_rescue' else 'rescued_downstream'
    elif up == 'unknown_beyond_projection' or down['result'] == 'unknown_donor_stop_not_read':   # B-results-87b
        out['rescue'] = 'rescue_unknown'
    else:
        out['rescue'] = 'no_rescue'
    return out

def _run_end(issue, qof):
    """End template aa of a frameshift_restored_after_ issue string (..._(aaA-aaB))."""
    try:
        return int(issue.rsplit('-aa', 1)[1].rstrip(')'))
    except (IndexError, ValueError):
        return None

def verified(idx, e, pad=C.LOCAL_GENOMIC_PAD):
    # B-results-4 (fix 3): the same coverage test as b_events.fast_verify: an edit whose +-24-nt window is not inside the
    # anchored alignment (an edit at the chain edge) is not verified
    # B-results-26 (builder, same reasoning as James's retirement for chain events): lesion edits are chain edits, so the
    # v5.4 other-edits rule (<= 7 within +-24 nt) is retired here too; only the coverage test remains
    return not (e[0] - pad < idx['lo'] or e[0] + len(e[1]) + pad > idx['hi'])
