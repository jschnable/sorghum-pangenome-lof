"""B per-assembly classification of one walked alignment against the A-derived template.

Replaces v5.4 alignment_rules.classify for status purposes (that function is still reused unchanged for
its v5.4 'classification' field, which the reused event code reads). Differences (SPEC_B):
  * no size or position cutoff on lesions: any uncompensated frameshift or premature stop before the end of
    the aligned template is a lesion candidate, with its position kept;
  * splice-site loss counts only at A rule-supported introns;
  * insertion >=50 bp before the stop (novel intron >=50 nt inside template coding sequence, or >=17
    extra in-frame genome codons) is a lesion candidate;
  * a deletion removing a whole rule-supported template exon is a lesion candidate;
  * start loss is a lesion candidate whose LoF-ness depends on b_start rescue facts.
A lesion candidate becomes an LoF call only after exact-event verification (b05_calls.py).
"""
import config as C
import alignment_rules as R
from lofcore import rc

# Production rules (ALLELE, D12) are hardcoded; the B_FEATURES env-var toggle is removed.

LOF_TYPES = ('frameshift', 'stop_gained', 'splice_site', 'insertion_ge50', 'exon_deletion', 'start_lost')
FAMILY = {'frameshift': 'frameshift', 'stop_gained': 'stop', 'CDS_insertion_stop': 'stop', 'splice_site': 'splice',
          'insertion_ge50': 'insertion', 'exon_deletion': 'deletion', 'start_lost': 'start'}

ANNOTATED_TEMPLATE_SOURCES = ('btx623_model', 'a_corrected_model')

def annotated_splice_pair(intron, sequence, strand, offset=0):
    """Read the two splice dinucleotides from a forward-strand sequence at annotated coordinates."""
    start = intron['gstart'] - 1 - offset
    end = intron['gend'] - offset
    if start < 0 or end > len(sequence) or end - start < 4:
        return None
    left = sequence[start:start + 2].upper()
    right = sequence[end - 2:end].upper()
    if set(left + right) - set('ACGT'):
        return None
    return (left, right) if strand == '+' else (rc(right), rc(left))

def template_info(u, btx=None):
    """v5.4-style ref info (for the reused classify/event code) plus B structure."""
    introns = [(i['q'], i['phase']) for i in u['introns']]
    splice_pairs = {}
    if u['template_source'] in ANNOTATED_TEMPLATE_SOURCES:
        locus = u.get('btx623_locus') or {}
        for i in u['introns']:
            pair = i.get('splice_pair')
            if pair is None and locus and btx and 'genomic' in btx and str(btx.get('chr')) == str(locus.get('chr')):
                # Existing templates lack splice_pair. Use the annotated coordinates, independent of the aligned junction.
                pair = annotated_splice_pair(i, btx['genomic'], locus['strand'], btx['lo'])
            if pair is not None:
                splice_pairs[i['q'], i['phase']] = tuple(pair)
    return dict(qlen=u['qlen'], starts_M=u['starts_M'], introns=introns, noncanon=set(), micro=[], splice_pairs=splice_pairs,
                rule_introns=[(i['q'], i['phase']) for i in u['introns'] if i['rule_supported']],
                known_intron_q=sorted({i['q'] for i in u['introns']} | set(u.get('extra_intron_q', []))),
                rule_exons=[(e['q0'], e['q1']) for e in u['exons'] if e['rule_supported'] and e['q1'] > e['q0']])

def classify(r, u, info, start_assessment=None):
    L = info['qlen']
    st = r['status']
    out = dict(lesions=[], issues=[], notes=[], soft=[], intact=False, intact_fail=[], qcov=0.0)
    if st in ('absent_gap', 'absent_nosynteny', 'absent_after_masking_other_gene_loci', 'absent_present_elsewhere'):
        out['issues'].append(st); out['state'] = 'unresolved'; return out
    if st == 'absent':
        out['lesions'].append(dict(type='gene_absent', q=0, frac=1.0, gpos=-1, detail=f"no hit in syntenic interval {r.get('win')}"))
        out['state'] = 'absent'; return out
    qs, qe = r['qs'], r['qe']
    consensus = u['template_source'] in ('a_consensus', 'a_missing_consensus', 'outgroup_single_ortholog')
    ideleted = sum(n for q, n in r['iruns'])
    out['qcov'] = round((qe - qs - ideleted) / L, 4)
    les = out['lesions']
    def add(t, q, gpos, detail, **kw):
        les.append(dict(type=t, q=q, frac=round(max(0.0, 1 - q / L), 4), gpos=gpos, detail=detail, **kw))
    # ---- premature native stop / frameshift (no position cutoff)
    ns = r['native_stop_q']
    runs = R.frame_runs(r['frameshifts'])
    if ns < min(qe, L):
        shift = 0; run_start = None
        for q, s, e in runs:
            if q > ns:
                break
            if shift == 0 and s != 0:
                run_start = e
            shift = s
        if shift != 0 and run_start is not None:
            q, op, n, gp, seq, hp = run_start
            add('frameshift', q, gp, f"{op}{n}; native stop at aa {ns}", hp=hp, native_stop_q=ns)
        else:
            sc = [x for x in r['stops'] if x[0] == ns]
            dr = [x for x in r['druns'] if x[0] == ns]
            if sc:
                add('stop_gained', ns, sc[0][2], f"codon {sc[0][1]} at aa {ns}", codon=sc[0][1])
            elif dr:
                add('stop_gained', ns, dr[0][2], f"stop inside {dr[0][1]} extra genome codons at aa {ns}", in_insertion=True)
            else:
                add('stop_gained', ns, r['native_stop_g'], f"native stop at aa {ns}")
    else:
        final = runs[-1][1] if runs else 0
        if final != 0:
            # frame still shifted at the alignment end without a stop inside the aligned span
            e = [x for q, s, x in runs if s != 0][-1]
            add('frameshift', e[0], e[3], f"{e[1]}{e[2]}; frame not restored by alignment end", hp=e[5], native_stop_q=ns)
    if not any(x['type'] in ('frameshift', 'stop_gained') for x in les) and r['misframed'] > 0:
        if 3 * r['misframed'] > C.B_COMPENSATED_FS_NT:
            # B-rev8-2 (James): frame restored with no stop = in-frame change (note, not an issue)
            out['notes'].append(f"frameshift_compensated_long({r['misframed']}aa_misframed_from_aa{r['first_misframe']})")
        else:
            out['notes'].append(f"frameshift_compensated_short({r['misframed']}aa)")
    # ---- start (B-rev7-1 / ALLELE hardcoded): start is judged from carrier sequence in b_allele
    if qs > 0:
        out['notes'].append(f'Nterm_unaligned(aa0-{qs})')
    if qe < L:
        out['notes'].append(f'Cterm_unaligned(aa{qe}-{L})')
    # ---- giant introns: likely chimeric alignment across loci (B-25 / D12 hardcoded)
    for (q, ph, ln, d, a, g0, g1) in r['introns']:
        if ln >= 20000 and not any(abs(i['q'] - q) <= C.B_D12_TOL_AA for i in u['introns']):
            out['issues'].append(f'giant_intron_{ln}nt_at_aa{q}_inside_template_exon_possible_chimeric_alignment')
    # ---- introns: splice loss at rule-supported introns; aligner novel introns are never LoF evidence (ALLELE hardcoded)
    for (q, ph, ln, d, a, g0, g1) in r['introns']:
        m = [x for x in info['introns'] if abs(x[0] - q) <= C.NOVEL_INTRON_TOL]
        known = m or any(abs(x - q) <= C.NOVEL_INTRON_TOL for x in info['known_intron_q'])
        if m:
            if (d, a) not in C.CANON_SPLICE:
                same_phase = [x for x in m if x[1] == ph]
                nearest = min(same_phase, key=lambda x: abs(x[0] - q), default=None)
                if nearest is not None and info.get('splice_pairs', {}).get(nearest) == (d, a):
                    continue
                rule = any(abs(x[0] - q) <= C.NOVEL_INTRON_TOL for x in info['rule_introns'])
                if rule:
                    add('splice_site', q, g0, f"intron at aa {q} ({ln} nt) {d}..{a}", dinuc=d + '-' + a)
                else:
                    out['issues'].append(f'noncanonical_splice_at_non_rule_supported_intron(aa{q},{d}-{a})')
        elif not known:
            if ln >= C.NOVEL_INTRON_MIN:
                out['notes'].append(f'aligner_novel_intron_{ln}nt_at_aa{q}(not_evidence)')
    tint = {i['q']: i for i in u['introns']}
    for q, n, gp in r['druns']:
        ti = [i for i in u['introns'] if abs(i['q'] - q) <= C.NOVEL_INTRON_TOL and i.get('length') and abs(i['length'] - 3 * n) <= 6]
        if ti and 3 * n >= C.B_INSERTION_LOF_NT:
            # B-24: miniprot left a short template intron unspliced as in-frame extra codons (seen in BTx623 self-alignments)
            out['notes'].append(f'template_intron_left_unspliced_inframe_at_aa{q}({3 * n}nt)')
            continue
        if 3 * n >= C.B_INSERTION_LOF_NT and q < L and consensus:
            out['notes'].append(f'inframe_insertion_{n}codons_vs_consensus_at_aa{q}')   # B-22
            out['soft'].append(dict(type='insertion_candidate_vs_consensus', q=q, length=3 * n))
        elif 3 * n >= C.B_INSERTION_LOF_NT and q < L:
            add('insertion_ge50', q, gp, f"{n} extra in-frame genome codons at aa {q}", length=3 * n, kind='inframe_codons')
    # ---- whole rule-supported exon removed (unaligned or inside an I run)
    gaps = [(0, qs)] + [(q, q + n) for q, n in r['iruns']] + [(qe, L)]
    for q0, q1 in info['rule_exons']:
        inner0, inner1 = q0 + (1 if q0 > 0 else 0), q1 - 1 if q1 < L else q1
        if inner1 <= inner0:
            continue
        if any(a <= inner0 and b >= inner1 for a, b in gaps if b > a):
            add('exon_deletion', q0, -1, f"rule-supported exon aa {q0}-{q1} not aligned", exon=[q0, q1])
    for q, n in r['iruns']:
        if not any(x['type'] == 'exon_deletion' and x['exon'][0] >= q - 1 for x in les):
            out['notes'].append(f'inframe_deletion_{n}aa_at_aa{q}')
    # ---- intactness (B definition)
    fail = out['intact_fail']
    if st != 'present':
        fail.append('not_at_syntenic_interval')
    if any(x['type'] in LOF_TYPES for x in les):
        fail.append('lesion_candidate')
    if out['issues']:
        fail.append('issues')
    trimmed = 0 < qs <= 3 and r['resc_up'] == qs and r.get('start_ident', 0) >= C.START_MIN_IDENT   # B-rev6-7: I3 (upstream-ATG clause) removed
    if info['starts_M'] and not ((qs == 0 and r['start'] == 'ATG') or trimmed):
        fail.append('start_not_observed')
    if out['qcov'] < C.B_INTACT_MIN_COV:
        fail.append(f"coverage_{out['qcov']}")
    if ns < C.B_INTACT_MIN_COV * L:
        fail.append('orf_shorter_than_0.90')
    if r.get('gap_in_gene'):
        fail.append('assembly_gap_in_gene')
    if r['ext_aa'] < 0 and ns >= qe:
        fail.append('no_stop_found_within_3kb')
    out['intact'] = not fail
    out['ext_aa'] = r['ext_aa']
    out['native_stop_q'] = ns
    out['state'] = 'intact' if out['intact'] else ('lesion' if any(x['type'] in LOF_TYPES for x in les) else 'other')
    return out
