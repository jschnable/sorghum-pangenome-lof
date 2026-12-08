"""Exact sequence events for one template unit, against a template-anchored sorghum donor.

Adapted from v5.4 events.gene_events (scripts/v54_reused/events.py). Unchanged v5.4 pieces, imported:
exact left-normalized events from CDS alignment (sequence.alignment/genomic_edit), bounded genomic-haplotype
reconstruction (reconstruction.genomic_candidates), structural insertion reconstruction
(events.structural_candidates), splice dinucleotide events (events.splice_candidates), genomic verification
with 24-nt flanks (events.verify_genomic_event), noncarrier projection and local allele adjudication,
homopolymer reconstruction, assay windows.
Replaced: donor = the template-anchored donor chosen in b05 (never a sorghum-majority model); no
reference tiers, no model-evidence route, no specificity gates; event consequence is the B lesion class
(no size or position cutoff) computed on the donor CDS.
"""
import collections
import config as C
from common import stable_id
from sequence import alignment, genomic_edit, forward_interval, normalize, reconstruct_hp
import lofcore as L
from molecular import describe
from functional import coding_effect
from reconstruction import adjudicate_local_allele
import events as V5E

STOPS = {'TAA', 'TAG', 'TGA'}
# Production rules (C: k-mer-chain fast_verify) are hardcoded; B_FEATURES env-var toggle removed.
GHOST = set()   # B-results-25: (pos0, ref, alt) of the last gene_events call's small-indel events carried only by error-prone assemblies
VIDX = {}   # (unit, assembly) -> anchored donor-to-assembly alignment index (shared with b05 / b_allele); cleared per unit
_REF_KMER_CACHE = {}   # bounded cache of donor single-copy 31-mer indexes (reused across all ~107 carriers per unit)
from reconstruction import oriented

K_ANCHOR = 31
ANCHOR_STATS = collections.Counter()
FAIL_CAUSE = {}   # B-results-16: (carrier asm, carrier locus lo) -> why anchored_index returned None (cleared with VIDX per unit)
FETCH = None   # B-rev10-6: callable(asm, chrom, lo, hi) -> dict(seq, lo, hi, contig_len) forward genomic (b_genome_access.fetch), or None
EXTEND_STEPS = (5000, 10000, 20000, 50000, 100000)   # B-rev10-6: window extension when a flank has no chain k-mer

def _codes(seq, k=K_ANCHOR):
    """Forward and canonical 2-bit codes of every k-mer start (non-ACGT k-mers flagged)."""
    import numpy as np
    lut = np.full(256, -1, dtype=np.int64)
    for i_, ch in enumerate('ACGT'):
        lut[ord(ch)] = i_; lut[ord(ch.lower())] = i_
    b = lut[np.frombuffer(seq.encode(), dtype=np.uint8)]
    n = len(b) - k + 1
    if n <= 0:
        return np.zeros(0, np.uint64), np.zeros(0, np.uint64), np.zeros(0, bool)
    bad = b < 0
    ok = ~np.convolve(bad, np.ones(k, dtype=int), 'valid').astype(bool)
    c = np.where(bad, 0, b).astype(np.uint64)
    f = np.zeros(n, np.uint64); r = np.zeros(n, np.uint64)
    for t in range(k):
        f = (f << np.uint64(2)) | c[t:t + n]
        r = r | ((np.uint64(3) - c[t:t + n]) << np.uint64(2 * t))
    return f, np.minimum(f, r), ok

def kmer_chain(ref, alt, k=K_ANCHOR, keep=None):
    """B-rev9-B (James): shared single-copy anchors. Canonical k-mers occurring exactly once in the donor region AND exactly
    once in the carrier region (B-rev10-3: counted over ACGT-only k-mers), on consistent strands (same forward k-mer, the
    carrier being oriented like the donor), chained collinearly: the longest chain increasing in both donor and carrier
    coordinates (rearranged or inverted pieces drop out). Returns the full chain [(donor_pos, carrier_pos), ...] sorted
    (not thinned; anchored_index thins it). keep: optional predicate keep(donor_pos, carrier_pos) applied to the unique
    pairs before chaining (B-results-4: widened windows)."""
    import numpy as np, bisect
    def singles(cc, ok):
        pos = np.flatnonzero(ok)
        v, idx, cnt = np.unique(cc[pos], return_index=True, return_counts=True)
        keep_ = cnt == 1
        return dict(zip(v[keep_].tolist(), pos[idx[keep_]].tolist()))
    rkey = (id(ref), len(ref), k)
    cached = _REF_KMER_CACHE.get(rkey)
    if cached is not None and cached[0] is ref:
        _, fr, sr = cached
    else:
        fr, cr, okr = _codes(ref, k)
        sr = singles(cr, okr)
        if len(_REF_KMER_CACHE) >= 16:
            _REF_KMER_CACHE.clear()
        _REF_KMER_CACHE[rkey] = (ref, fr, sr)
    fa, ca, oka = _codes(alt, k)
    sa = singles(ca, oka)
    pairs = sorted((i, sa[c]) for c, i in sr.items() if c in sa and fr[i] == fa[sa[c]])
    if keep is not None:
        pairs = [x for x in pairs if keep(*x)]
    if not pairs:
        return []
    tails = []; tidx = []; prev = [-1] * len(pairs)
    for n_, (i, j) in enumerate(pairs):
        p_ = bisect.bisect_left(tails, j)
        if p_ == len(tails):
            tails.append(j); tidx.append(n_)
        else:
            tails[p_] = j; tidx[p_] = n_
        prev[n_] = tidx[p_ - 1] if p_ else -1
    chain = []; n_ = tidx[-1]
    while n_ >= 0:
        chain.append(pairs[n_]); n_ = prev[n_]
    chain.reverse()
    return chain

def thin_chain(chain, forced, k=K_ANCHOR):
    """Non-overlapping chain k-mers, always keeping the `forced` ones (B-rev10-2: the outermost k-mer and the k-mers
    nearest the coding span on each side are kept even when they overlap a neighbour)."""
    forced = set(forced); out = []
    nxt_forced = {}
    nf = None
    for c in reversed(chain):
        nxt_forced[c] = nf
        if c in forced:
            nf = c
    for c in chain:
        if c in forced:
            out.append(c); continue
        if out and (c[0] < out[-1][0] + k or c[1] < out[-1][1] + k):
            continue
        f = nxt_forced[c]
        if f is not None and (f[0] < c[0] + k or f[1] < c[1] + k):
            continue
        out.append(c)
    return out

def _extend(d, l, E):
    """Donor and carrier loci re-fetched E nt wider on both sides (B-rev10-6); None when the genome is not available, the
    fetched sequence does not reproduce the stored window, or the contig ends before any widening."""
    if FETCH is None:
        return None
    out = []
    for x in (d, l):
        f = FETCH(x['asm'], x['chr'], max(0, x['lo'] - E), x['hi'] + E)
        if f is None:
            return None
        seq = f['seq']
        if seq[x['lo'] - f['lo']:x['hi'] - f['lo']] != x['genomic'].upper():
            return None
        out.append(dict(x, genomic=seq, lo=f['lo'], hi=f['hi'], extended_by=E, contig_end=(f['lo'] > max(0, x['lo'] - E) or f['hi'] < x['hi'] + E or x['lo'] - E < 0)))
    return out

def anchored_index(donor, locus, length):
    """B-rev3-C / B-rev9-B / B-rev10: ONE anchored genomic alignment of the donor gene region to this assembly's locus.
    Anchors are shared single-copy 31-mers chained collinearly (kmer_chain). The NEAREST chain k-mers upstream and
    downstream of the coding span define the allele window (exon search, exon reads); the full chain is used for the
    alignment, the edits and the projections: each gap between consecutive (thinned) chain k-mers is aligned with the
    affine aligner (v5.4 bounded_edits grouping). If a flank has no chain k-mer, both windows are widened with the genome
    fetch in steps up to 100 kb (stopping at a contig end). Not evaluable (None) if a flank still has no chain k-mer, or
    if any chain gap cannot be aligned (too large for the 40M-cell bound, or no alignment), or chain k-mers overlap
    inconsistently. Returns edits, raw carrier intervals and bases per edit, and the (possibly widened) loci."""
    key_ = (locus.get('asm'), locus.get('lo'))
    if 'genomic' not in locus or not donor.get('cds_coords'):
        FAIL_CAUSE[key_] = 'no_genomic_sequence_or_donor_cds'
        return None
    ANCHOR_STATS['evaluated'] += 1
    rejected_only = False
    coding = [p for p, q in zip(donor['cds_coords'], donor['cds_q']) if q < length]
    d, l = donor, locus; ext = None
    for E in (0,) + EXTEND_STEPS:
        if E:
            got = _extend(donor, locus, E)
            if got is None:
                break
            d, l = got
        ref = d['genomic']; alt = oriented(l, d)
        lo = min(coding) - d['lo']; hi = max(coding) + 1 - d['lo']
        keep = None   # B-results-4: no pair filter on the stored windows
        if E:
            # B-results-4 (James 2026-10-26; fix 3): widening may not create anchors that pair a k-mer inside one original
            # (stored) window with a k-mer outside the other one (that is how a widened chain reached a tandem copy, e.g.
            # 002G125300, 003G209900). A pair is kept only if both k-mers lie inside their original windows or both lie
            # outside them (in the added flanks).
            d0, d1 = donor['lo'] - d['lo'], donor['hi'] - d['lo']
            if l['strand'] == d['strand']:
                c0, c1 = locus['lo'] - l['lo'], locus['hi'] - l['lo']
            else:
                c0, c1 = l['hi'] - locus['hi'], l['hi'] - locus['lo']
            keep = (lambda i, j, d0=d0, d1=d1, c0=c0, c1=c1: (d0 <= i and i + K_ANCHOR <= d1) == (c0 <= j and j + K_ANCHOR <= c1))
        chain = kmer_chain(ref, alt, keep=keep)
        up = [c for c in chain if c[0] + K_ANCHOR <= lo]; down = [c for c in chain if c[0] >= hi]
        if up and down:
            ext = E; break
        if keep is not None and not rejected_only:
            # B-results-16: would the unfiltered widened chain have anchored? (cause bookkeeping only)
            ch0 = kmer_chain(ref, alt)
            rejected_only = any(c[0] + K_ANCHOR <= lo for c in ch0) and any(c[0] >= hi for c in ch0)
        if E and (d.get('contig_end') or l.get('contig_end')):
            break
    if ext is None:
        ANCHOR_STATS['no_chain_k_mer_on_one_flank'] += 1
        FAIL_CAUSE[key_] = 'widened_anchor_pairs_rejected(B-results-4)' if rejected_only else 'no_chain_k_mer_on_one_flank'
        return None
    ANCHOR_STATS[f'anchored_extension_{ext}'] += 1
    chain = thin_chain(chain, [chain[0], chain[-1], up[-1], down[0]])
    from sequence import alignment as _al
    from reconstruction import bounded_edits
    edits = []; cpos = {}
    for (i1, j1), (i2, j2) in zip(chain, chain[1:]):
        r0, r1 = i1 + K_ANCHOR, i2; a0, a1 = j1 + K_ANCHOR, j2
        if r1 < r0 or a1 < a0:
            if r1 - r0 != a1 - a0:
                ANCHOR_STATS['inconsistent_overlapping_anchors'] += 1
                FAIL_CAUSE[key_] = 'inconsistent_overlapping_anchors'
                return None
            continue   # overlapping k-mers on the same diagonal: no gap
        rr, aa = ref[r0:r1], alt[a0:a1]
        if rr == aa:
            continue
        if not rr or not aa:
            ops = [(0, rr, aa, 0)]
        else:
            al = _al(rr, aa, affine=True) if len(rr) * max(1, len(aa)) <= 40_000_000 else None
            if al is None:
                # B-results-28 (James 2026-10-26; replaces B-rev10-1): a chain gap too large to align (or with no alignment)
                # is ONE unaligned replacement edit (donor gap -> carrier gap). With no donor coding base inside it, it is
                # unaligned non-coding sequence; with donor coding exons inside or across it, the allele test's existing
                # exon-presence search (b_allele exon sequence check: >= 90% full-length match between the anchors, else
                # the codon-aware read of the carrier's own alignment, else absent) judges those exons
                ANCHOR_STATS['unalignable_chain_gap_as_block'] += 1
                ops = [(0, rr, aa, 0)]
            else:
                ops = bounded_edits(rr, aa, al['edits'])
        for p, r, a, q in ops:
            gp, nr, na = normalize(ref, r0 + p, r, a)
            if nr or na:
                key = (d['lo'] + gp, nr, na)
                edits.append(key); cpos[key] = (a0 + q, a0 + q + len(a), r, a)   # B-rev10-5: RAW carrier interval and bases
    nu, nd = up[-1], down[0]
    r0 = chain[0][0]; r1 = chain[-1][0] + K_ANCHOR; a0 = chain[0][1]; a1 = chain[-1][1] + K_ANCHOR
    return dict(edits=set(edits), sorted=sorted(edits), carrier_pos=cpos, lo=d['lo'] + r0 + K_ANCHOR, hi=d['lo'] + r1 - K_ANCHOR,
                donor_span=r1 - r0, carrier_span=a1 - a0, r0=d['lo'] + r0, a0=a0, a1=a1, n_chain=len(chain),
                wlo=d['lo'] + nu[0] + K_ANCHOR, whi=d['lo'] + nd[0], wa0=nu[1], wa1=nd[1] + K_ANCHOR,   # nearest-anchor window (B-rev10-6)
                extended_by=ext, donor_ext=d if ext else None, locus_ext=l if ext else None)

def merged_codon_substitutions(donor, edits):
    """B-results-8 (James 2026-10-26; fix 7, M4): substitutions of the chain alignment that fall in ONE donor codon
    (aligned CDS) and together create a stop codon that none of them creates alone -> one merged same-length edit
    (pos0, ref, alt) spanning them. Returns {merged_key: [component keys]}."""
    inv = {g: i for i, g in enumerate(donor['cds_coords'][:donor['aligned_cds_length']])}
    seq = donor['genomic']; lo = donor['lo']; cds = donor['cds']
    by = collections.defaultdict(list)
    for x in edits:
        p, r, a = x
        if r and len(r) == len(a) and len(r) <= 2:
            cs = {inv[g] // 3 for g in range(p, p + len(r)) if g in inv}
            if len(cs) == 1:
                by[cs.pop()].append(x)
    out = {}
    for c, xs in by.items():
        if len(xs) < 2 or 3 * c + 3 > len(cds) or cds[3 * c:3 * c + 3] in STOPS:
            continue
        p0 = min(x[0] for x in xs); p1 = max(x[0] + len(x[1]) for x in xs)
        if p0 < lo or p1 > lo + len(seq):
            continue
        if any(g not in inv for g in range(p0, p1)):
            continue   # B-results-20 (round-4 reviews): codon split by an intron (span holds a non-CDS base): no merge
        ref = seq[p0 - lo:p1 - lo]; alt = list(ref)
        for p, r, a in xs:
            alt[p - p0:p - p0 + len(a)] = a
        alt = ''.join(alt)
        def codon(sub):
            m = list(cds[3 * c:3 * c + 3])
            for g in range(p0, p1):
                if g in inv and inv[g] // 3 == c:
                    b = sub[g - p0]
                    m[inv[g] - 3 * c] = b if donor['strand'] == '+' else L.rc(b)
            return ''.join(m)
        if codon(alt) in STOPS and not any(codon(ref[:p - p0] + a + ref[p - p0 + len(a):]) in STOPS for p, r, a in xs):
            out[(p0, ref, alt)] = sorted(xs)
    return out

def chain_candidates(donor, locus, length, idx, sites=()):
    """B-rev9-B: exact events from the k-mer-chain alignment (replaces v5.4 genomic_candidates and the separately anchored
    structural_candidates). B-rev10-5: the carrier instance uses the RAW aligned bases and interval (as v5.4 did).
    B-results-8: also (M1) a non-coding edit that changes a canonical splice dinucleotide at a rule-supported intron
    (`sites` = donor_sites of the rule introns), and (M4) merged same-codon substitutions that create a stop."""
    from reconstruction import own_interval
    if idx is None:
        return
    donor = idx.get('donor_ext') or donor; locus = idx.get('locus_ext') or locus
    merged = merged_codon_substitutions(donor, idx['sorted'])
    for key in idx['sorted'] + sorted(merged):
        gp, rr, aa = key
        e = dict(pos0=gp, ref=rr, alt=aa, source_kind='genomic_haplotype_kmer_chain',
                 genomic_anchor_evidence=dict(donor_interval=[idx['r0'], idx['r0'] + idx['donor_span']], n_chain=idx['n_chain'], extended_by=idx['extended_by']))
        if key in merged:
            e['merged_from'] = [list(x) for x in merged[key]]; e['source_kind'] = 'genomic_haplotype_kmer_chain_merged_codon_substitutions'
            c0 = min(idx['carrier_pos'][x][0] for x in merged[key]); c1 = max(idx['carrier_pos'][x][1] for x in merged[key])
            cp = (c0, c1, rr, aa)
        else:
            cp = idx['carrier_pos'][key]
        effect = coding_effect(donor, e, length)
        if effect is None:
            sh = [h for h in splice_hit(e, donor, sites) if h['rule']] if sites else []
            if not sh:
                continue
            # M1: intronic edit destroying a canonical dinucleotide at a rule-supported intron
            q = sh[0]['q']
            e.update(type='splice_site', q=q, frac_lost=1 - q / length, stop_q=None, structural=max(len(rr), len(aa)) >= 30,
                     canonical_splice=False, coding_delta_nt=None)
            yield e, own_interval(locus, donor, cp[0], cp[1]), cp[2], cp[3]
            continue
        qpos = effect['cds_pos0']; q = donor['cds_q'][qpos] if qpos < len(donor['cds_q']) else length
        if q > length:
            continue
        typ = 'splice_site' if effect['spans_splice_boundary'] and aa else effect['isolated_consequence']
        e.update(type=typ, q=q, frac_lost=(1 - q / length if typ == 'splice_site' else effect['affected_fraction']), stop_q=effect['isolated_stop_aa'],
                 structural=max(len(rr), len(aa)) >= 30, canonical_splice=False, coding_delta_nt=effect['coding_delta_nt'])
        if typ in ('stop_gained', 'stop_lost', 'start_lost'):
            cs = 3 * (qpos // 3); e['ref_codon'] = donor['cds'][cs:cs + 3]
            mut = donor['cds'][:qpos] + effect['cds_alt'] + donor['cds'][qpos + len(effect['cds_ref']):]
            e['alt_codon'] = mut[cs:cs + 3]
        c0, c1, raw_r, raw_a = cp
        yield e, own_interval(locus, donor, c0, c1), raw_r, raw_a

def fast_verify(idx, e, pad=C.LOCAL_GENOMIC_PAD):
    """Event e (donor coordinates) verified against the assembly's single anchored alignment: the exact normalized
    operation is present in it. None if not covered (the +-24-nt window leaves the anchored alignment: chain edge).
    B-results-26 (James 2026-10-26): the v5.4 rule (other edited bases within +-24 nt <= 7) is retired for chain-derived
    events (it checked the chain alignment against itself); the coverage test is kept."""
    if idx is None or e['pos0'] - pad < idx['lo'] or e['pos0'] + len(e['ref']) + pad > idx['hi']:
        return None
    return (e['pos0'], e['ref'], e['alt']) in idx['edits']

LOF_CLASSES = ('exon_deletion', 'splice_site', 'start_lost', 'insertion_ge50', 'frameshift', 'stop_gained')

def donor_sites(donor, rule_introns):
    """Forward-strand intervals of the canonical donor/acceptor dinucleotides of the donor's introns
    that correspond (+-3 aa) to template introns; rule-supported flag kept."""
    out = []
    for q, ph, ln, d, a, g0, g1 in donor['introns']:
        rule = any(abs(x[0] - q) <= C.NOVEL_INTRON_TOL for x in rule_introns)
        if donor['strand'] == '+':
            dsite, asite = (g0, g0 + 2), (g1 - 1, g1 + 1)
        else:
            dsite, asite = (g0 - 1, g0 + 1), (g1, g1 + 2)
        out.append(dict(q=q, phase=ph, rule=rule, donor_site=dsite, acceptor_site=asite, dinuc=d + '-' + a))
    return out

def _touches(pos, ref, site):
    s0, s1 = site
    if ref:
        return pos < s1 and pos + len(ref) > s0
    return s0 < pos < s1

def _placements(seq, p, ref, alt):
    """All equivalent placements of a pure indel (left-normalized input), local coordinates."""
    out = [(p, ref, alt)]
    if ref and not alt:
        n = len(ref); q = p
        while q + n < len(seq) and seq[q] == seq[q + n]:
            q += 1; out.append((q, seq[q:q + n], ''))
    elif alt and not ref:
        a = alt; q = p
        while q < len(seq) and seq[q] == a[0]:
            q += 1; a = a[1:] + a[0]; out.append((q, '', a))
    return out

def splice_hit(e, donor, sites):
    """Event changes a canonical splice dinucleotide in every equivalent placement of the operation."""
    seq = donor['genomic']; lo = donor['lo']
    p = e['pos0'] - lo; ref, alt = e['ref'], e['alt']
    if seq[p:p + len(ref)] != ref:
        return []
    pl = _placements(seq, p, ref, alt)
    hits = []
    for s in sites:
        for kind in ('donor_site', 'acceptor_site'):
            site = (s[kind][0] - lo, s[kind][1] - lo)
            if not all(_touches(pp, rr, site) for pp, rr, aa in pl):
                continue
            if ref and alt and len(ref) == len(alt):
                mut = seq[:p] + alt + seq[p + len(ref):]
                sd = mut[s['donor_site'][0] - lo:s['donor_site'][1] - lo]; sa = mut[s['acceptor_site'][0] - lo:s['acceptor_site'][1] - lo]
                if donor['strand'] == '-':
                    sd, sa = L.rc(sd), L.rc(sa)
                if (sd, sa) in C.CANON_SPLICE:
                    continue
            elif len(ref) != len(alt):
                # B-results-7 (James 2026-10-26; fix 6, M2): after an indel, the carrier's dinucleotides are read at the
                # same exon boundaries (the exon side is fixed; an indel on the intron side shifts the intron bases).
                # Still canonical (GT/GC donor with AG acceptor, or AT-AC) -> no splice loss. An indel that crosses into
                # the exon keeps the boundary unresolved (still a hit).
                dn = next((x for x in (carrier_dinucleotides(seq, lo, pp, rr, aa, s, donor['strand']) for pp, rr, aa in pl) if x is not None), None)
                if dn is not None and dn in C.CANON_SPLICE:
                    continue
            hits.append(dict(q=s['q'], rule=s['rule'], site=kind))
    return hits

def carrier_dinucleotides(seq, lo, p, ref, alt, s, strand):
    """B-results-7: (donor, acceptor) dinucleotides (transcript orientation) of intron s after ONE edit at local position p,
    read at the fixed exon boundaries. None if the edit changes exon bases at either boundary (unresolved boundary)."""
    mut = seq[:p] + alt + seq[p + len(ref):]; delta = len(alt) - len(ref); end = p + len(ref)
    out = {}
    for kind in ('donor_site', 'acceptor_site'):
        s0, s1 = s[kind][0] - lo, s[kind][1] - lo
        if (kind == 'donor_site') == (strand == '+'):
            B = s0                     # intron starts at B (exon bases < B, unchanged by an edit at or after B)
            if p < B:
                return None
            b = mut[B:B + 2]
        else:
            B = s1                     # intron ends at B (exon bases >= B, shifted by delta after an upstream edit)
            if end > B or (not ref and p > B):
                return None
            b = mut[B + delta - 2:B + delta]
        out[kind] = b if strand == '+' else L.rc(b)
    return out['donor_site'], out['acceptor_site']

def _first_codons(donor, near):
    """{genomic position: CDS index} of the first `near` donor CDS bases."""
    return {g: i for i, g in enumerate(donor['cds_coords'][:near])}

def start_shift(donor, x, near=9):
    """B-results-2 (James 2026-10-26; fix 1): a pure indel any of whose equivalent placements touches the first `near`
    donor CDS bases (codons 0-2) is judged at its placement shifted as far 5' (transcript) as possible, so an indel in a
    5' UTR repeat is never normalized into the start codon. Other edits are returned unchanged. x = (pos0, ref, alt)."""
    p, r, a = x
    if bool(r) == bool(a) or len(r) >= C.B_SV_BLOCK_NT:
        return x
    seq = donor['genomic']; lo = donor['lo']
    if not (0 <= p - lo and p - lo + len(r) <= len(seq)) or seq[p - lo:p - lo + len(r)] != r:
        return x
    p0, r0, a0 = normalize(seq, p - lo, r, a)
    pl = _placements(seq, p0, r0, a0)
    inv = _first_codons(donor, near)
    def touched(pp, rr):
        return range(pp + lo, pp + lo + len(rr)) if rr else (pp + lo - 1, pp + lo)
    if not any(inv.get(g, near) < near for pp, rr, aa in pl for g in touched(pp, rr)):
        return x
    pp, rr, aa = pl[0] if donor['strand'] == '+' else pl[-1]
    return (pp + lo, rr, aa)

def boundary_shift(donor, x):
    """B-results-17 (coordinator for James 2026-10-26, Q6): a pure deletion (< 50 nt) whose placement crosses a donor
    coding-exon boundary is read at an equivalent placement that does not cross one (entirely intronic preferred, else
    entirely exonic), when such a placement exists: the carrier sequence is the same, and the exon boundary stays where the
    carrier's splice dinucleotides are (splice loss is judged separately, b_events.splice_hit / carrier_dinucleotides).
    Other edits are returned unchanged."""
    p, r, a = x
    if not r or a or len(r) >= C.B_SV_BLOCK_NT:
        return x
    seq = donor['genomic']; lo = donor['lo']
    if not (0 <= p - lo and p - lo + len(r) <= len(seq)) or seq[p - lo:p - lo + len(r)] != r:
        return x
    ex = donor.get('_exonic_set')
    if ex is None or ex[0] is not donor['cds_coords']:
        ex = donor['_exonic_set'] = (donor['cds_coords'], set(donor['cds_coords'][:donor['aligned_cds_length']]))
    ex = ex[1]
    def kind(pp, rr):
        k = {g in ex for g in range(pp, pp + len(rr))}
        return 'exon' if k == {True} else 'intron' if k == {False} else 'cross'
    if kind(p, r) != 'cross':
        return x
    p0, r0, a0 = normalize(seq, p - lo, r, a)
    pl = [(pp + lo, rr, aa) for pp, rr, aa in _placements(seq, p0, r0, a0)]
    for want in ('intron', 'exon'):
        for y in pl:
            if kind(y[0], y[1]) == want:
                return y
    return x

def _donor_with_edit(donor, e):
    """B-results-91: the donor locus with one event's edit applied (forward strand; coordinates after the edit shift by the
    length difference, which only matters for windows at or after the edit)."""
    i = e['pos0'] - donor['lo']; g = donor['genomic']
    if i < C.K or i + len(e['ref']) + C.K > len(g) or g[i:i + len(e['ref'])].upper() != e['ref'].upper():
        return None   # the event lies too close to / outside the stored donor window: no ALT window
    seq = g[:i] + e['alt'] + g[i + len(e['ref']):]
    return dict(asm=donor.get('asm', 'donor'), chr=donor['chr'], strand=donor['strand'], lo=donor['lo'], hi=donor['lo'] + len(seq), genomic=seq)

def _donor_with_edits(donor, es):
    """B-results-97: the donor locus with several non-overlapping edits applied (a cluster of error-prone-only indels).
    Returns (locus, start, end): the edited stretch from the first edit's start to the last edit's end, in edited coordinates;
    None when an edit does not match the donor, edits overlap, or the stretch lies within K of the stored window ends."""
    g = donor['genomic']; lo = donor['lo']; es = sorted(es, key=lambda e: e['pos0'])
    out = []; last = 0; shift = 0; end = None
    for e in es:
        i = e['pos0'] - lo
        if i < last or i < C.K or i + len(e['ref']) + C.K > len(g) or g[i:i + len(e['ref'])].upper() != e['ref'].upper():
            return None
        out.append(g[last:i]); out.append(e['alt']); last = i + len(e['ref'])
        end = e['pos0'] + shift + len(e['alt']); shift += len(e['alt']) - len(e['ref'])
    out.append(g[last:]); seq = ''.join(out)
    return dict(asm=donor.get('asm', 'donor'), chr=donor['chr'], strand=donor['strand'], lo=lo, hi=lo + len(seq), genomic=seq), es[0]['pos0'], end

def hp_run_donor(donor, x):
    """B-results-27: homopolymer run (longer allele, v5.4 hp_run) of a pure indel in the donor-coordinate sequence; 1 for
    mixed bases; None if not a pure indel or outside the donor sequence."""
    p, r, a = x
    if bool(r) == bool(a):
        return None
    bases = (r or a).upper()
    if len(set(bases)) > 1:
        return 1
    seq = donor['genomic'].upper(); i = p - donor['lo']
    if i < 0 or i + len(r) > len(seq):
        return None
    longer = seq if r else seq[:i] + a.upper() + seq[i:]
    from sequence import hp_run
    return hp_run(longer, i, i + len(bases))

def hp_indel(donor, x):
    """B-results-3 (James 2026-10-26; fix 2): a pure indel of <= C.HOMOPOLYMER_MAX_INDEL identical bases inside a
    homopolymer run >= C.HOMOPOLYMER_RUN (longer allele, v5.4 hp_run) in the donor-coordinate sequence."""
    p, r, a = x
    if bool(r) == bool(a):
        return False
    bases = r or a
    if len(bases) > C.HOMOPOLYMER_MAX_INDEL or len(set(bases.upper())) > 1:
        return False
    seq = donor['genomic'].upper(); i = p - donor['lo']
    if i < 0 or i + len(r) > len(seq):
        return False
    longer = seq if r else seq[:i] + a.upper() + seq[i:]
    from sequence import hp_run
    run = hp_run(longer, i, i + len(bases))
    return run is not None and run >= C.HOMOPOLYMER_RUN

def b_class(e, donor, info, sites, donor_stop):
    """B lesion class of one exact event on the donor CDS (no size/position cutoff)."""
    L_ = info['qlen']
    x5 = boundary_shift(donor, start_shift(donor, (e['pos0'], e['ref'], e['alt'])))
    if x5 != (e['pos0'], e['ref'], e['alt']):
        e = dict(e, pos0=x5[0], ref=x5[1], alt=x5[2])   # B-results-2: judged at the 5'-most placement
    eff = coding_effect(donor, e, L_)
    sh = splice_hit(e, donor, sites)
    out = dict(effect=eff, splice_hits=sh)
    if eff is not None:
        a = eff['cds_pos0']; b = a + len(eff['cds_ref'])
        aligned = donor.get('aligned_cds_length', len(donor['cds']))
        cq = donor['cds_q']
        for q0, q1 in info['rule_exons']:
            idx = [i for i in range(aligned) if q0 < cq[i] < q1 - 1] or [i for i in range(aligned) if q0 <= cq[i] < q1]
            if idx and eff['cds_alt'] == '' and a <= idx[0] and idx[-1] < b:
                return dict(out, b_class='exon_deletion', exon=[q0, q1])
            if idx and eff['cds_alt'] != '' and len(eff['cds_ref']) > len(eff['cds_alt']) and a <= idx[0] and idx[-1] < b:
                return dict(out, b_class='exon_deletion', exon=[q0, q1], replacement=True)
    if any(h['rule'] for h in sh):
        return dict(out, b_class='splice_site')
    if sh:
        return dict(out, b_class='splice_site_not_rule_supported')
    if eff is None:
        return dict(out, b_class='noncoding_or_unmapped')
    if eff['spans_splice_boundary']:
        return dict(out, b_class='exon_intron_boundary_unresolved')
    a = eff['cds_pos0']; cds = donor['cds']
    changed = cds[:a] + eff['cds_alt'] + cds[a + len(eff['cds_ref']):]
    delta = len(eff['cds_alt']) - len(eff['cds_ref'])
    if a < 3 and cds[:3] == 'ATG' and changed[:3] != 'ATG':
        return dict(out, b_class='start_lost')
    if a >= 3 * donor_stop + 3:
        return dict(out, b_class='after_stop')
    if a >= 3 * donor_stop:
        return dict(out, b_class='stop_lost' if changed[3 * donor_stop:3 * donor_stop + 3] not in STOPS else 'stop_codon_synonymous')
    p = L.tr(changed); s = p.find('*')
    if delta >= C.B_INSERTION_LOF_NT:
        if a + len(eff['cds_ref']) > 3 * donor_stop:
            return dict(out, b_class='stop_region_replacement')     # touches the stop codon: not "before the stop" (B-25)
        return dict(out, b_class='insertion_ge50')
    if delta % 3:
        if s < 0 or s >= donor_stop:
            return dict(out, b_class='stop_lost_by_frameshift')     # frameshift that only removes/extends past the stop (B-25)
        return dict(out, b_class='frameshift')
    if 0 <= s < donor_stop + delta // 3:   # B-fix-1 / B-rev5-12 STOPFIX, always on: an in-frame indel moves the stop by delta/3
        return dict(out, b_class='stop_gained', stop_q=s)
    if delta <= -3:
        return dict(out, b_class='inframe_deletion')
    return dict(out, b_class='coding_variant')

def classification_match(bclass, cls, q):
    """Is the exact event reflected in this carrier's own template alignment (B lesion candidates)?"""
    les = cls.get('lesions', [])
    def near(types, tol):
        return [x for x in les if x['type'] in types and abs(x['q'] - q) <= tol]
    if bclass == 'frameshift':
        return near(('frameshift', 'stop_gained'), 4)
    if bclass == 'stop_gained':
        return near(('stop_gained',), 1)
    if bclass == 'insertion_ge50':
        return near(('insertion_ge50', 'frameshift', 'stop_gained'), 4) or [x for x in cls.get('soft', []) if abs(x['q'] - q) <= 10]
    if bclass == 'start_lost':
        return near(('start_lost',), 0)
    if bclass == 'splice_site':
        return near(('splice_site', 'exon_deletion', 'frameshift', 'stop_gained', 'insertion_ge50'), 30)
    if bclass == 'exon_deletion':
        return [x for x in les if x['type'] in ('exon_deletion', 'start_lost')] or [x for x in les if x['type'] in ('frameshift', 'stop_gained') and abs(x['q'] - q) <= 4]
    return []

def gene_events(unit, info, loci, donor_name, assemblies, prone):
    """Return (events, windows, unresolved). Every event keeps all carriers' own instances."""
    donor = loci[donor_name]; length = info['qlen']; gene = unit['unit_id']
    sites = donor_sites(donor, info['rule_introns'])
    dprot = L.tr(donor['cds'][:donor['aligned_cds_length']] + donor['cds'][donor['aligned_cds_length']:])
    donor_stop = dprot.find('*'); donor_stop = donor_stop if donor_stop >= 0 else len(dprot)
    events = {}; alignments = {}; unresolved = []
    GHOST.clear()
    def in_chain(e, a):
        # B-results-38: the event's operation is in this assembly's chain alignment (merged codon events: every component)
        ix = VIDX.get((gene, a))
        if ix is None:
            return False
        if e.get('merged_from'):
            return all(tuple(c) in ix['edits'] for c in e['merged_from'])
        return (e['pos0'], e['ref'], e['alt']) in ix['edits']
    def verify(e, a, own):
        if (gene, a) not in VIDX:
            VIDX[(gene, a)] = anchored_index(donor, loci[a], length)
        if e.get('merged_from'):   # B-results-8: a merged codon event is verified when each component substitution is
            return all(fast_verify(VIDX[(gene, a)], dict(pos0=p_, ref=r_, alt=a_)) for p_, r_, a_ in e['merged_from'])
        r = fast_verify(VIDX[(gene, a)], e)
        return bool(r)   # B-rev9-B: outside the k-mer-chain alignment = not verified (no separate 40-nt anchors)
    def add(a, l, e, iv, raw_ref=None, raw_alt=None):
        key = (gene, donor_name, donor['chr'], e['pos0'], e['ref'], e['alt'])
        eid = stable_id(gene + ':E', key)
        own = V5E.instance(l, *iv, e['alt'] if raw_alt is None else raw_alt, e['ref'] if raw_ref is None else raw_ref, donor['strand'])
        if own is None:
            return
        if eid not in events:
            events[eid] = dict(e, event_id=eid, gene=gene, unit=gene, reference=gene, donor=donor_name, chr=donor['chr'], strand=donor['strand'],
                               instances={}, flags=[])
        events[eid]['instances'][a] = own
    for a, l in loci.items():
        if 'cds' not in l:
            alignments[a] = None; continue
        # B-rev9-B: events come from the one k-mer-chain anchored alignment (also used to verify them and by the allele test)
        if (gene, a) not in VIDX:
            VIDX[(gene, a)] = anchored_index(donor, l, length) if a != donor_name else None
        recon = list(chain_candidates(donor, l, length, VIDX[(gene, a)], [x for x in sites if x['rule']]))
        lx = (VIDX[(gene, a)] or {}).get('locus_ext') or l   # B-rev10-6: instances on the (possibly widened) locus
        for e, iv, rr, ra in recon:
            add(a, lx, e, iv, rr, ra)
        for e, iv, disruptive in V5E.splice_candidates(donor, l, info):
            add(a, l, e, iv)
        start_rescued = 0 < l['raw']['qs'] <= 3 and l['trimmed_start_rescue']
        if (l['raw']['qs'] > 0 and not start_rescued) or l['raw']['qe'] < .9 * length:
            alignments[a] = None
            unresolved.append(dict(unit=gene, assembly=a, reason='partial_alignment_no_CDS_breakpoint_alignment'))
            continue
        al = alignment(donor['cds'], l['cds'], max_distance=int(max(len(donor['cds']), len(l['cds'])) * C.MAX_CDS_ALIGN_DISTANCE_FRAC), affine=True)
        alignments[a] = al
        if al is None:
            unresolved.append(dict(unit=gene, assembly=a, reason='divergent_CDS_alignment')); continue
        for pos, r, alt, ap in al['edits']:
            if pos >= len(donor['cds_q']) or donor['cds_q'][pos] > length:
                continue
            ge = genomic_edit(donor, pos, r, alt)
            iv = forward_interval(l['cds_coords'], ap, len(alt))
            if ge is None or iv is None:
                continue
            e = dict(pos0=ge[0], ref=ge[1], alt=ge[2], q=donor['cds_q'][pos], source_kind='cds_alignment')
            rr, aa = (r, alt) if donor['strand'] == '+' else (L.rc(r), L.rc(alt))
            add(a, l, e, iv, rr, aa)
    # B-results-25 / B-results-41 (round-5 reviews): small indels (< 50 nt, unequal lengths) whose chain-alignment instances
    # are all in error-prone assemblies do not exist: removed here, before any competing-allele / overlapping-operation
    # logic, windows, verification or unresolved reasons (no rescue: b_panel_lib's error-prone rescue covers substitutions only)
    for eid in sorted(events):
        e = events[eid]
        cs = {a for a in e['instances'] if in_chain(e, a)}
        if len(e['ref']) != len(e['alt']) and max(len(e['ref']), len(e['alt'])) < C.B_INSERTION_LOF_NT and cs and not (cs - set(prone)):
            # B-results-74 (James 2026-10-26): kept as a panel-rescue candidate (flag error_prone_only_indel), processed after
            # every other event, never competing with them, never giving an unverified reason; the allele test ignores it
            GHOST.add((e['pos0'], e['ref'], e['alt'])); e['_ghost'] = True
    kept = []; windows = []
    # Pre-index non-ghost events by genomic start coordinate for fast competing-operation lookup (preserving order)
    import bisect as _bisect
    non_ghost_ordered = [(i_, ce, ce['pos0'], ce['pos0'] + max(1, len(ce['ref'])))
                         for i_, ce in enumerate(events.values()) if not ce.get('_ghost')]
    ng_by_start = sorted(non_ghost_ordered, key=lambda x: x[2])
    ng_starts = [x[2] for x in ng_by_start]
    ng_prefix_max_end = []
    _m = -1
    for _, _, _, en_ in ng_by_start:
        if en_ > _m:
            _m = en_
        ng_prefix_max_end.append(_m)
    def competing_for(ev_):
        a0 = ev_['pos0']; a1 = a0 + max(1, len(ev_['ref']))
        hi = _bisect.bisect_right(ng_starts, a1)
        cands = []
        for k_ in range(hi - 1, -1, -1):
            if ng_prefix_max_end[k_] < a0:
                break
            idx_, ce_, b0, b1 = ng_by_start[k_]
            if V5E.overlapping_operations(ev_, ce_):
                cands.append((idx_, ce_))
        cands.sort(key=lambda x: x[0])
        return [ce_ for _, ce_ in cands]
    for eid, e in sorted(events.items(), key=lambda kv: (bool(kv[1].get('_ghost')), kv[0])):
        bc = b_class(e, donor, info, sites, donor_stop)
        e['b_class'] = bc['b_class']; e['splice_hits'] = bc['splice_hits']
        if 'exon' in bc:
            e['exon'] = bc['exon']
        eff = bc['effect']
        e['coding_effect'] = {k: v for k, v in eff.items() if k != 'isolated_translation'} if eff else None
        e['q'] = (donor['cds_q'][eff['cds_pos0']] if eff and eff['cds_pos0'] < len(donor['cds_q']) else e.get('q', -1))
        e['frac_protein_after'] = round(max(0.0, 1 - e['q'] / length), 4) if e['q'] is not None and e['q'] >= 0 else None
        if e['b_class'] not in LOF_CLASSES + ('stop_lost', 'stop_lost_by_frameshift', 'stop_region_replacement', 'splice_site_not_rule_supported', 'exon_intron_boundary_unresolved'):
            continue
        e.update(describe(e['ref'], e['alt'], eff['coding_delta_nt'] if eff else None))
        e['type'] = e['b_class']
        e['functional_consequence'] = e['b_class']
        e['functional_category'] = 'B_LoF_class' if e['b_class'] in LOF_CLASSES else 'B_recorded_non_LoF'
        if hp_indel(donor, (e['pos0'], e['ref'], e['alt'])):
            e['flags'].append('homopolymer_indel_not_scored')   # B-results-3/30: a lesion only with a supported panel assay (hp rescue)
        rejected = [a for a, x in e['instances'].items() if not verify(e, a, x)]
        for a in rejected:
            # B-results-38 (James 2026-10-26, "aligner is never evidence"): only an event that IS in this assembly's chain
            # alignment (failing only the coverage test) leaves an unverified reason; one seen only by the CDS / miniprot
            # alignment does not, and the whole-allele test decides the row. B-results-42: every rejected instance is
            # removed (never a carrier, never an ALT window)
            if in_chain(e, a) and not e.get('_ghost'):
                unresolved.append(dict(unit=gene, assembly=a, reason='unverified_local_genomic_event', event_id=eid, b_class=e['b_class'], q=e['q'],
                                       hp_not_scored='homopolymer_indel_not_scored' in e['flags']))
            del e['instances'][a]
        e['unverified_assemblies'] = sorted(rejected)
        if not e['instances']:
            continue
        competing = competing_for(e)
        carriers = set(e['instances']); non = []; unknown = []; unknown_reasons = {}; ref_instances = {}
        for a in assemblies:
            if a in carriers:
                continue
            l = loci[a]
            iv = V5E.project_site(donor, l, alignments.get(a), e) if 'cds' in l and a not in rejected else None
            evidence = 'reference_matching_allele'
            if iv is None and a not in rejected:
                for ce in [ce for ce in competing if a in ce['instances']]:
                    own = ce['instances'][a]
                    if verify(ce, a, own):
                        iv = (own['pos0'], own['end0']); evidence = 'verified_alternative_allele:' + ce['event_id']; break
            if iv is None:
                local = adjudicate_local_allele(donor, l, e) if 'cds' in l else None
                if local:
                    if local['state'] == 'ALT':
                        own = V5E.instance(l, *local['interval'], e['alt'], e['ref'], donor['strand'])
                        if own and verify(e, a, own):
                            carriers.add(a); e['instances'][a] = own; continue
                    elif local['state'] == 'other_allele':
                        non.append(a); iv = local['interval']
                        ref_instances[a] = dict(assembly=a, chr=l['chr'], strand=l['strand'], pos0=iv[0], end0=iv[1], evidence='independently_anchored_alternative_allele',
                                                bases=l['genomic'][iv[0] - l['lo']:iv[1] - l['lo']])
                        continue
                    elif local['state'] == 'REF':
                        iv = local['interval']; evidence = 'anchored_reference_allele'
                if iv is None:
                    unknown.append(a); unknown_reasons[a] = 'absent_locus' if 'cds' not in l else 'unmapped_or_unverified_local_allele'
                    continue
            non.append(a)
            ref_instances[a] = dict(assembly=a, chr=l['chr'], strand=l['strand'], pos0=iv[0], end0=iv[1], evidence=evidence,
                                    bases=l['genomic'][iv[0] - l['lo']:iv[1] - l['lo']])
            if evidence in ('reference_matching_allele', 'anchored_reference_allele'):
                windows.extend(V5E.window(l, iv, 'REF', eid))
        if e.get('_ghost'):
            # B-results-91 (coordinator; design stage): an error-prone-only indel's ALT windows are the event alone applied to
            # the donor sequence, not the error-prone carrier's local haplotype (its nearby assembly errors would make the ALT
            # k-mers absent from real carriers, e.g. tan2-b in PI510757 next to an error-only 1197delC)
            dw = _donor_with_edit(donor, e)
            if dw is not None:
                # B-results-97 (fix of B-91): the window is labelled synthetic so the design keeps it although the donor is
                # never a carrier (assays.build), and specificity tests it against noncarriers only (b06 panel)
                windows.extend(dict(w, synthetic='donor_with_edit') for w in V5E.window(dw, (e['pos0'], e['pos0'] + len(e['alt'])), 'ALT', eid))
        else:
            for a, x in e['instances'].items():
                lw = (VIDX.get((gene, a)) or {}).get('locus_ext') or loci[a]   # widened locus when the anchoring was extended
                windows.extend(V5E.window(lw, (x['pos0'], x['end0']), 'ALT', eid))
        e.update(carriers=sorted(carriers), noncarriers=non, noncarrier_instances=ref_instances, uncertain=unknown, uncertain_reasons=unknown_reasons,
                 n_carriers=len(carriers), n_carriers_nonprone=len(carriers - prone), primary_carriers=[])
        if not carriers - prone:
            e['flags'].append('error_prone_origin_only')
        if len(carriers) > len(assemblies) / 2:
            e['flags'].append('majority_event')
        e['homopolymer_status'] = 'not_applicable'; e['hp_long'] = None; e['hp_evidence'] = []
        if e['hp_required']:
            hp = []
            for a, own in sorted(e['instances'].items()):
                la = (VIDX.get((gene, a)) or {}).get('locus_ext') or loci[a]   # B-launch-3: the locus the instance was built on
                for b in non:
                    lb = loci[b]
                    if la['strand'] != lb['strand'] or 'cds' not in lb:
                        continue
                    iv = V5E.project_site(donor, lb, alignments.get(b), e)
                    if iv is None:
                        continue
                    pa, pb = own['pos0'], iv[0]; nref = len(own['ref']); nalt = len(own['alt']); pad = 24
                    a0, a1 = pa - la['lo'] - pad, pa - la['lo'] + nalt + pad
                    b0, b1 = pb - lb['lo'] - pad, pb - lb['lo'] + nref + pad
                    if a0 < 0 or b0 < 0 or a1 > len(la['genomic']) or b1 > len(lb['genomic']):
                        continue   # B-launch-3: a +-24-nt window past either locus end (e.g. a site at a contig start): skip the pair
                    sa = la['genomic'][a0:a1]
                    sb = lb['genomic'][b0:b1]
                    run, why = reconstruct_hp(sb, sa, pad, own['ref'], own['alt'])
                    if run is not None:
                        hp.append(run); e['hp_evidence'].append(dict(carrier=a, noncarrier=b, run=run, why=why)); break
            # legacy carrier/noncarrier reconstruction kept for information only (B-results-27: never a gate)
            e['homopolymer_status_reconstructed'] = ('verified' if len(hp) == len(carriers) else 'partially_verified_unknown_carriers') if hp else 'unknown'
            e['hp_long_reconstructed'] = max(hp) if hp else None
            # B-results-27 (James 2026-10-26): the homopolymer run is measured directly on the donor sequence (hp_run_donor,
            # the hp_indel measure); it is the panel's Ultima-rule input (b_panel_lib.call_groups, rule unchanged)
            e['homopolymer_status'] = 'donor_measured'
            e['hp_long'] = hp_run_donor(donor, (e['pos0'], e['ref'], e['alt']))
            if e['hp_long'] is not None and e['hp_long'] >= C.HOMOPOLYMER_RUN:
                e['flags'].append('homopolymer')
        # carrier-level reflection in each carrier's own template alignment
        e['reflected_in_alignment'] = sorted(a for a in carriers if loci[a].get('bclass') and classification_match(e['b_class'], loci[a]['bclass'], e['q']))
        e['consequence_id'] = stable_id(gene + ':Q', (gene, e['b_class'], e.get('stop_q', e['q'])))
        if e.pop('_ghost', None):
            e['flags'].append('error_prone_only_indel')
        kept.append(e)
    # B-results-97 (James 2026-10-27, final B run): cluster assays. Error-prone-only indels (no N, B-results-89) with the SAME
    # carriers whose edits lie within C.B_COMPENSATED_FS_NT (30) nt of each other (gap from one edit's end to the next edit's
    # start; overlapping edits start a new cluster) form a cluster; besides each event's own assay, one assay is built from
    # the whole cluster applied to the donor (synthetic ALT window, event_id = the cluster id; REF = the members' REF windows,
    # b06 design). Whether an event counts through its own or its cluster's assay is decided in C.
    gh = collections.defaultdict(list)
    for e in kept:
        if 'error_prone_only_indel' in e['flags'] and 'N' not in (e['ref'] + e['alt']).upper() and e['carriers']:
            gh[tuple(e['carriers'])].append(e)
    for car_, es_ in sorted(gh.items()):
        es_.sort(key=lambda e: (e['pos0'], e['event_id'])); cur = []
        for e in es_ + [None]:
            if e is not None and cur and 0 <= e['pos0'] - (cur[-1]['pos0'] + len(cur[-1]['ref'])) <= C.B_COMPENSATED_FS_NT:
                cur.append(e); continue
            if len(cur) > 1:
                mem = sorted(x['event_id'] for x in cur); cid = stable_id(gene + ':K', mem)
                for x in cur:
                    x['ep_cluster_id'] = cid; x['ep_cluster_members'] = mem
                r_ = _donor_with_edits(donor, cur)
                if r_ is not None:
                    windows.extend(dict(w, synthetic='donor_with_cluster') for w in V5E.window(r_[0], (r_[1], r_[2]), 'ALT', cid))
            cur = [e] if e is not None else []
    # co-occurrence components (v5.4 rule): counting only
    parent = {e['event_id']: e['event_id'] for e in kept}
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for a in assemblies:
        ids = [e['event_id'] for e in kept if a in e['carriers']]
        for x in ids[1:]:
            ra, rb = find(ids[0]), find(x)
            if ra != rb:
                parent[max(ra, rb)] = min(ra, rb)
    groups = collections.defaultdict(list)
    for x in parent:
        groups[find(x)].append(x)
    for e in kept:
        e['component_id'] = stable_id(gene + ':C', sorted(groups[find(e['event_id'])]))
    return kept, windows, unresolved


def coding_runs(d):
    """Donor coding exons as forward genomic intervals (aligned CDS)."""
    cc = d['cds_coords'][:d['aligned_cds_length']]
    runs = []; s0 = prev = cc[0]
    for c in cc[1:]:
        if abs(c - prev) != 1:
            runs.append((min(s0, prev), max(s0, prev) + 1)); s0 = c
        prev = c
    runs.append((min(s0, prev), max(s0, prev) + 1))
    return runs
