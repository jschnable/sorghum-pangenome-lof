"""Exact nucleotide events. Coordinates are zero-based half-open, never aa clusters.

DNA alignments provide candidate edits; minimal, left-normalized genomic alleles
define identity. A transcript boundary is never crossed to invent a genomic edit.
"""
import re
import common  # sets the pinned vendor path
import edlib
from Bio.Align import PairwiseAligner
from lofcore import rc, tr

def normalize(seq, pos, ref, alt):
    """Minimal unanchored variant, then left-align a pure indel in genomic context."""
    if seq[pos:pos + len(ref)] != ref:
        raise ValueError('Reference bases do not match')
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        pos += 1
        ref, alt = ref[1:], alt[1:]
    if not ref or not alt:
        bases = ref or alt
        while bases and pos > 0 and seq[pos - 1] == bases[-1]:
            pos -= 1
            bases = bases[-1] + bases[:-1]
        if ref:
            ref = bases
        else:
            alt = bases
    return pos, ref, alt

def alignment(ref, alt, max_distance=None, affine=False):
    """edlib query=ALT, target=REF. '=' and 'X' consume both; I consumes ALT."""
    result = edlib.align(alt, ref, mode='NW', task='path', k=-1 if max_distance is None else max_distance)
    if result['editDistance'] < 0:
        return None
    if affine and any(op in (result['cigar'] or '') for op in 'ID'):
        aligner=PairwiseAligner(mode='global',match_score=2,mismatch_score=-3,open_gap_score=-8,extend_gap_score=-1)
        best=aligner.align(ref,alt)[0]
        segments=[]
        co=best.coordinates
        for i in range(co.shape[1]-1):
            r0,a0=int(co[0,i]),int(co[1,i]);r1,a1=int(co[0,i+1]),int(co[1,i+1])
            if r1==r0: segments.append((a1-a0,'I'))
            elif a1==a0: segments.append((r1-r0,'D'))
            else:
                for x,y in zip(ref[r0:r1],alt[a0:a1]):
                    op='=' if x==y else 'X'
                    if segments and segments[-1][1]==op:segments[-1]=(segments[-1][0]+1,op)
                    else:segments.append((1,op))
        result['cigar']=''.join(f'{n}{op}' for n,op in segments)
    rp = ap = 0
    edits = []
    mapping = {}  # reference base -> aligned assembly base, including substitutions
    for n, op in re.findall(r'(\d+)([=XID])', result['cigar'] or ''):
        n = int(n)
        if op in '=X':
            for j in range(n):
                mapping[rp + j] = ap + j
            if op == 'X':
                # Adjacent substituted bases are one exact MNV. This is essential
                # for TAA -> TGG stop-loss: neither single SNP loses the stop.
                edits.append((rp, ref[rp:rp+n], alt[ap:ap+n], ap))
            rp += n
            ap += n
        elif op == 'I':
            edits.append((rp, '', alt[ap:ap + n], ap))
            ap += n
        else:
            edits.append((rp, ref[rp:rp + n], '', ap))
            rp += n
    assert rp == len(ref) and ap == len(alt)
    return {'edits': edits, 'mapping': mapping, 'distance': result['editDistance'], 'cigar': result['cigar']}

def contiguous(coords):
    return len(coords) < 2 or all(b - a == 1 for a, b in zip(coords, coords[1:])) or all(b - a == -1 for a, b in zip(coords, coords[1:]))

def genomic_edit(locus, cds_pos, ref, alt):
    """Project a CDS edit into donor FORWARD genomic sequence and normalize there."""
    coords = locus['cds_coords']
    n = len(ref)
    if cds_pos < 0 or cds_pos > len(coords):
        return None
    if n:
        cc = coords[cds_pos:cds_pos + n]
        if len(cc) != n or not contiguous(cc):
            return None
        gp = min(cc)
    else:
        if not 0 < cds_pos < len(coords) or abs(coords[cds_pos] - coords[cds_pos - 1]) != 1:
            return None
        gp = max(coords[cds_pos], coords[cds_pos - 1])
    if locus['strand'] == '-':
        ref, alt = rc(ref), rc(alt)
    p, ref, alt = normalize(locus['genomic'], gp - locus['lo'], ref, alt)
    return p + locus['lo'], ref, alt

def forward_interval(coords, pos, n):
    if n:
        cc = coords[pos:pos + n]
        if len(cc) != n or not contiguous(cc):
            return None
        return min(cc), max(cc) + 1
    if not 0 < pos < len(coords) or abs(coords[pos] - coords[pos - 1]) != 1:
        return None
    gp = max(coords[pos], coords[pos - 1])
    return gp, gp

def hp_run(longer, start, end):
    """Longest homopolymer overlapping the actual inserted/deleted bases."""
    best = 0
    for i in range(start, end):
        if longer[i] not in 'ACGT':
            return None
        a, b = i, i + 1
        while a > 0 and longer[a - 1] == longer[i]: a -= 1
        while b < len(longer) and longer[b] == longer[i]: b += 1
        best = max(best, b - a)
    return best

def reconstruct_hp(ref_seq, alt_seq, pos, ref, alt, same_strand=True):
    """Require the stated operation, length AND bases, accepting repeat placements.

    Inputs are homologous, equally oriented windows with identical outer bounds.
    Other nearby substitutions make this comparison unknown, never guessed.
    """
    if not same_strand or bool(ref) == bool(alt):
        return None, 'strand_or_operation_mismatch'
    try:
        p, r, a = normalize(ref_seq, pos, ref, alt)
    except ValueError:
        return None, 'reference_mismatch'
    expected = ref_seq[:p] + a + ref_seq[p + len(r):]
    if expected != alt_seq:
        return None, 'operation_length_or_bases_not_verified'
    longer, bases = (ref_seq, r) if r else (alt_seq, a)
    if len(set(bases))>1:
        return 1, 'verified_mixed_bases_not_homopolymer_slip'
    run = hp_run(longer, p, p + len(bases))
    return run, 'verified' if run is not None else 'ambiguous_bases'

def event_effect(cds, pos, ref, alt, length):
    """Isolated edit consequence against the donor coding sequence, not a haplotype."""
    changed = cds[:pos] + alt + cds[pos + len(ref):]
    protein = tr(changed)
    stop = protein.find('*')
    stop = stop if stop >= 0 else None
    aa = pos // 3
    delta = len(alt) - len(ref)
    if pos < 3 and cds[:3] == 'ATG' and changed[:3] != 'ATG':
        return 'start_lost', 1.0, stop
    if aa>=int(length*(1-common.C.LOST_FRAC)) and delta%3 and (stop is None or stop>length+1):
        return 'stop_lost', 0.0, stop
    if delta % 3:
        return 'frameshift', max(0.0, 1 - aa / length), stop
    if stop is not None and stop < length * (1 - common.C.LOST_FRAC):
        return 'stop_gained', max(0.0, 1 - stop / length), stop
    if pos < (length + 1) * 3 and pos + len(ref) > length * 3 and cds[length * 3:length * 3 + 3] in ('TAA','TAG','TGA') and changed[length * 3:length * 3 + 3] not in ('TAA','TAG','TGA'):
        return 'stop_lost', 0.0, stop
    if delta <= -3:
        return 'inframe_deletion', -delta / (3 * length), stop
    if delta >= 150:
        return ('CDS_insertion_large', 0.0, stop) if delta >= 500 else ('CDS_insertion_inframe', max(0.0,1-aa/length), stop)
    return 'sequence_variant', 0.0, stop
