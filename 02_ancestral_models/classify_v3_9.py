"""v3.9 (2026-12-07): classify_v3_7 plus canonical fixes:
  V39-1 deduplicate lesion_type (order-preserving unique) at emission while keeping the raw
        multi-cluster lesion list for the V37-5 single-lesion guard (prevents multi-cluster
        same-kind breaks from being erased by one intron garbage window);
  V39-2 make the rice-only model guard tier-independent (removes ctx.get('tier')=='sorghum_specific',
        fixing weak-tier rice-only matches such as Sobic.010G206100 and Sobic.003G081300);
  V39-4 Rice Option 1 (PI-approved 2026-12-07): exclude Osativa from the disruption/deficiency quorum
        (len(S - {'Osativa'}) >= 3 or {'Zmays','Msinensis'} <= S) while keeping rice in alignments and
        the rice metadata column. Genes that would have been disrupted only with Osativa move to
        model_uncertain (status_reason='disruption_threshold_only_with_rice:...'). V31-5 deficiency-callable
        exon check also excludes Osativa.
v3.7 (2026-10-25; V37-* in logs/decisions.log): classify_v3_5 plus the classifier part of the v3.7 list:
  V37-3 a defective feature (start, splice) placed only by alignments that do not overlap the gene (at a paralog) is
        not a lesion; a gene left without lesions -> model_uncertain, reason defective_feature_placed_only_off_gene
  V37-4 rule A extended to deletion-only and splice-only calls: a gene-level maize/Miscanthus alignment at the locus
        with cov >= 0.9, no frameshift/stop and length within +/-5% of the BTx623 model -> model_uncertain,
        btx623_has_andropogoneae_form (Y1: its Andropogoneae alignments cover < 0.8)
  V37-5 reported break inside a BTx623 model intron with break_local_identity < 0.2 and one maize/Miscanthus alignment
        at the locus intact (cov >= 0.9, no frameshift/stop) within +/-5% of the model length -> model_uncertain,
        intron_readthrough_artifact (Grok v3.6 #1; 002G009900 has break_local_identity 0.4)
  V37_OFF (3,4,5) switches these off (reproduction runs only).
v3.5 (2026-10-25; V35-* in logs/decisions.log): classify_v3_3 plus the classifier part of the v3.5 fix list
(v3.4 reviews; tested thresholds from Claude's harness reviews/review_A_v3_4_claude_harness):
  V35-1a rule A: a core break cluster that no maize/Miscanthus sequence supports cannot make the gene disrupted when a
         gene-level maize/Miscanthus alignment at the BTx623 locus is intact (no frameshift, no stop, cov >= 0.9) and
         its protein length is within +/-5% of the BTx623 model -> reason btx623_has_andropogoneae_form
  V35-1b rule X intron margin 3 bp (was 10 bp)
  V35-1c rule X: a single gene-level maize or Miscanthus splicer (cov >= 0.9, no own break within 10 bp) counts when
         neither maize nor Miscanthus supports the break
  V35-2  a call whose only lesion is a deletion, on a QC-intact model >= 0.95 x ancestral length -> model_uncertain,
         reason deletion_without_protein_loss
  V35-5  corrected CDS may lie at most 20% on another BTx623 gene's CDS (was 50%); when every candidate correction fails
         that cap and the v5.1 model is QC-intact and >= 0.95 x ancestral, the v5.1 model is kept (matches, reason
         v51_model_kept:corrected_model_overlaps_neighbor); otherwise model_uncertain annotation_error_without_intact_corrected_model
  V35_OFF (1a,1b,1c,2,5) switches these off (attribution / reproduction runs only).
v3.3 (2026-10-24; V33-* in logs/decisions.log): classify_v3_2 with the coordinator's v3.3 fix list.
  V33-1   fragment rule: length ratio against the SHORTEST gene-level supporting ortholog protein (not the consensus);
          a model >= 0.70 of that is not a fragment (column fragment_denominator_aa)
  V33-3   V32-1 veto replaced by rule X+B (Claude review of v3.2, tested genome-wide):
          X  a core break >= 10 bp inside a canonical BTx623 model intron that gene-level outgroup species (not supporting
             the break, array-inherited excluded) splice identically (both ends +/-10 bp) and that pass the species rule
             is a read-through artifact -> not a lesion (reason intron_readthrough_artifact when nothing else is left)
          B  a gene-level maize/Miscanthus alignment (cov >= 0.9, inside an aligned CDS piece, no own break within
             +/-10 bp) vetoes only if the +/-30-aa windows on both sides align at identity >= 0.6 (a window may be
             shorter only where the alignment reaches the protein's own terminus); clusters supported by both maize
             and Miscanthus are exempt from B (reason conflicting_outgroup_alignment)
  V33-4   matches gene whose model removes a rule-supported core break with a model intron < 70 bp that no outgroup has
          -> model_uncertain, compensating_short_intron
  V33-6a  column break_local_identity (+ _detail): min identity of the supporting alignments in +/-30 aa around the
          reported break
  V33-7a  missing_aa of deletion calls = ancestral - model protein length (exon sum kept in missing_aa_absent_exon_sum;
          the call itself still uses the exon sum)
  V33-7b  break clusters: every member within +/-10 bp of the reported (median) position, otherwise split
  V33_OFF (comma list: 1,3,4,7b) switches fixes off (attribution runs only); V32 veto used when 3 is off.
v3.2 (2026-10-24; V32-* in logs/decisions.log): classify_v3_1 + exactly one new rule.
  V32-1  conflicting-outgroup veto: a rule-supported core break cluster cannot make a gene disrupted when a
         gene-level (array-inherited excluded) maize or Miscanthus ortholog aligns across the break position
         (miniprot cov >= 0.9, position inside one of its aligned CDS pieces) with no frameshift/stop of its own
         within +/-10 bp. Exempt: clusters supported by BOTH maize and Miscanthus. A gene left with no other
         qualifying lesion -> model_uncertain, reason conflicting_outgroup_alignment. Column outgroup_veto.
         V32_OFF=1 switches the rule off (reproduction check only).
v3.1 (2026-10-24; changes logged as V31-* in logs/decisions.log). Status logic otherwise identical to classify_v3.py.
  V31-2  break clustering counts breaks from every alignment overlapping the gene with cov >= 0.5 (v3: 0.7);
         species rule at the clustered position unchanged, array-inherited species still excluded
  V31-3  single-linkage break clusters capped at 20 bp span (break positions themselves: cv6lib_v3_1)
  V31-4  columns excluded_species (species dropped from the deficiency tally, with reason) and
         rice_needed_for_threshold / threshold_only_with_rice (calls that reach the species rule only with rice)
  V31-5  V2-8 tightened: an extra model intron is an equivalent difference only inside ancestral exon(s) that are
         (v3) supported by <60% of the model's species AND (V31-5b) NOT deficiency-callable (species rule, array-inherited excluded); never when model-vs-consensus identity
         < 0.80 (those go to the normal S3b test)
  V31-6  sorghum_specific-tier gene whose ancestral model rests on rice alone -> model_uncertain, rice_only_model
  V31_OFF (comma list of change numbers) switches changes off; used only for the change-attribution runs.
v3 (reviews of v2): splice-lesion filter (V3-3), micro-exon rule for start/splice (V3-6), corrected-model
checks (V3-2), fragment rule (V3-4), consensus_no_start (V3-5); break_clusters carry genomic positions.

v2 BTx623 model status (James-approved 2026-10-24). Exactly three statuses:
  matches         - identical, functionally equivalent differences, minor (terminal / compensated)
                    disruptions, and former annotation errors (corrected model provided)
  disrupted       - B: one break position (+/-10 bp) supported by >=3 species or maize+Miscanthus, or a
                    core splice defect, or lost ancestral start with no model ATG; not terminal, not compensated
                    L: >=30 aa or >=10% of the ancestral ORF missing (after terminal tolerance, excluding
                    micro-exons < 30 nt, intron-only absences, non-consensus / below-rule features)
  model_uncertain - consequential structure difference without a corrected model, array non-RBH partial
                    copy, or mixed / low-identity ortholog set
Every nuance is a column."""
import statistics, collections, re
import os
import cv6lib as L
import ancestral_v3_3 as A

OFF = set(filter(None, os.environ.get('V31_OFF', '').split(',')))
VETO_OFF = os.environ.get('V32_OFF', '') == '1'
VETO_COV, VETO_BP = 0.9, 10   # V32-1
OFF33 = set(filter(None, os.environ.get('V33_OFF', '').split(',')))
LOCAL_W, LOCAL_ID = 30, 0.6      # V33-3b
SHORT_INTRON = 70                # V33-4
FRAG_RATIO = 0.70
OFF35 = set(filter(None, os.environ.get('V35_OFF', '').split(',')))
X_MARGIN = 10 if '1b' in OFF35 else 3          # V35-1b
A_LEN_TOL = 0.05                                 # V35-1a
NEIGHBOR_CAP = 0.5 if '5' in OFF35 else 0.2      # V35-5
OFF37 = set(filter(None, os.environ.get('V37_OFF', '').split(',')))
GARBAGE_BLI = 0.2                                # V37-5
CHANGE2_MODE = os.environ.get('V31_CHANGE2_MODE', 'full')   # 'full' or 'enrich' (V31-2 guard; see decisions.log)
CLUSTER_SPAN_CAP = 20      # V31-3
BREAK_MIN_COV_V3, BREAK_MIN_COV = 0.7, 0.5   # V31-2
V28_MIN_IDENT = 0.80       # V31-5

BREAK_CLUSTER_BP = 10
TERMINAL_FRAC = 0.10
COMPENSATED_LEN = 0.95
MISSING_AA, MISSING_FRAC = 30, 0.10
END_TOL_AA = 10


def overlap(a, b):
    return max(0, min(a[1], b[1]) - max(a[0], b[0]) + 1)


def break_clusters(alns, strand, def_ok, min_cov=None):
    """Cluster exact break positions across species (+/-10 bp single linkage, span capped at 20 bp in v3.1);
    breaks from every alignment overlapping the gene with cov >= min_cov (v3.1: 0.5; v3: 0.7).
    Returns clusters in transcription order."""
    if min_cov is None: min_cov = BREAK_MIN_COV_V3 if '2' in OFF else BREAK_MIN_COV
    cap = None if '3' in OFF else CLUSTER_SPAN_CAP
    br = []
    for n, a in alns.items():
        if a['cov'] < min_cov or not a.get('overlaps_span'): continue
        for kind, q, gp in a.get('breaks', []):
            br.append(dict(sp=n.split('|')[0], name=n, kind=kind, qfrac=q / a['qlen'], gpos=gp))
    br.sort(key=lambda x: x['gpos'])
    cl = []
    for x in br:
        if cl and abs(x['gpos'] - cl[-1][-1]['gpos']) <= BREAK_CLUSTER_BP and \
                (cap is None or x['gpos'] - cl[-1][0]['gpos'] <= cap): cl[-1].append(x)
        else: cl.append([x])
    if '7b' not in OFF33:
        # V33-7b: every member within +/-10 bp of the reported (median) position; otherwise split at the largest gap
        def _split(c):
            med = int(statistics.median(x['gpos'] for x in c))
            if len(c) < 2 or all(abs(x['gpos'] - med) <= BREAK_CLUSTER_BP for x in c): return [c]
            c = sorted(c, key=lambda x: x['gpos'])
            i = max(range(len(c) - 1), key=lambda k: c[k + 1]['gpos'] - c[k]['gpos'])
            return _split(c[:i + 1]) + _split(c[i + 1:])
        cl = [y for c in cl for y in _split(c)]
    out = []
    for c in cl:
        sps = sorted({x['sp'] for x in c}, key=L.PRIORITY.index)
        out.append(dict(species=sps, ok=def_ok(sps), qfrac=round(statistics.median(x['qfrac'] for x in c), 3),
                        kind=collections.Counter(x['kind'] for x in c).most_common(1)[0][0],
                        gpos=int(statistics.median(x['gpos'] for x in c)), names=sorted({x['name'] for x in c})))
    out.sort(key=lambda x: x['gpos'] if strand == '+' else -x['gpos'])
    return out


def _resmap(a, off):
    """aligned query residues -> (q0, genomic position of the codon, identical?) from the PAF cs (insertions: None)"""
    p = a.get('_paf')
    if not p: return []
    q = p['qs']; t = 0; out = []
    g = lambda tp: (off + p['ts'] + tp + 1) if p['strand'] == '+' else (off + p['te'] - tp)
    for tok in L._CS.findall(p['cs']):
        c0 = tok[0]
        if c0 == ':':
            for _ in range(int(tok[1:])): out.append((q, g(t), True)); q += 1; t += 3
        elif c0 == '*':
            out.append((q, g(t), False)); q += 1; t += len(tok) - 2
        elif c0 == '+':
            for _ in range(len(tok) - 1): out.append((q, None, False)); q += 1
        elif c0 == '-': t += len(tok) - 1
        elif c0 == '~': t += int(re.findall(r'\d+', tok)[0])
    return out


def local_identity(a, gp, strand, off, W=LOCAL_W):
    """identity of the W aligned residues upstream and downstream (transcription order) of genomic position gp"""
    rm = _resmap(a, off)
    if not rm: return None
    after = (lambda x: x > gp) if strand == '+' else (lambda x: x < gp)
    last = None; rm2 = []
    for q, gpos, mt in rm:
        if gpos is None: gpos = last
        else: last = gpos
        rm2.append((q, gpos, mt))
    dn = [x for x in rm2 if x[1] is not None and after(x[1])]
    up = [x for x in rm2 if x[1] is not None and not after(x[1])]
    dnw, upw = dn[:W], up[-W:]
    idf = lambda w: (sum(1 for x in w if x[2]) / len(w)) if w else 0.0
    return dict(n_dn=len(dn), n_up=len(up), id_dn=round(idf(dnw), 2), id_up=round(idf(upw), 2))


def outgroup_veto(c, alns, excl, vx):
    """V33-3 rule X+B for one rule-supported core break cluster. Returns (state, notes, failed):
    state '' / 'vetoed_X' / 'vetoed_B' / 'exempt_maize+Miscanthus'."""
    gp = c['gpos']
    # X: read-through of a model intron that the other (gene-level) outgroups splice identically
    andro_sup = bool(set(L.ANDRO) & set(c['species']))
    for x, y in vx['mintr']:
        if not (x + X_MARGIN <= gp <= y - X_MARGIN): continue
        if L.splice_dinucs(vx['fa'], vx['chr'], x, y, vx['mstrand']) not in A.CANONICAL: continue
        spl = set(); spl_andro = set()
        for n, a in alns.items():
            sp = n.split('|')[0]
            if sp in excl or sp in c['species']: continue
            segs = sorted((min(p_[0], p_[1]), max(p_[0], p_[1])) for p_ in a['cds'])
            for (s0, e0), (s1, e1) in zip(segs, segs[1:]):
                if abs(e0 + 1 - x) <= 10 and abs(s1 - 1 - y) <= 10:
                    spl.add(sp)
                    if sp in L.ANDRO and a['cov'] >= 0.9 and not any(abs(b[2] - gp) <= 10 for b in a.get('breaks', [])): spl_andro.add(sp)
        if vx['def_ok'](spl) or ('1c' not in OFF35 and spl_andro and not andro_sup):
            return 'vetoed_X', [f"in_model_intron:{x}-{y}:spliced_by={'+'.join(sorted(spl, key=L.PRIORITY.index))}"], []
    # A (V35-1a): BTx623 has the Andropogoneae form - an intact gene-level maize/Miscanthus protein of the model's length
    if '1a' not in OFF35 and not andro_sup and vx.get('mlen'):
        av = [f"{n}(len={a['qlen']},model={vx['mlen']},cov={a['cov']:.2f},id={a['identity']})" for n, a in alns.items()
              if n.split('|')[0] in L.ANDRO and n.split('|')[0] not in excl and a.get('overlaps_span') and a['cov'] >= 0.9
              and not a['frameshift'] and not a['stopcodon'] and abs(a['qlen'] - vx['mlen']) <= A_LEN_TOL * vx['mlen']]
        if av: return 'vetoed_A', av, []
    # B: maize / Miscanthus aligning intact across the break with good local identity on both sides
    if set(L.ANDRO) <= set(c['species']): return 'exempt_maize+Miscanthus', [], []
    v, failed = [], []
    for n, a in alns.items():
        sp = n.split('|')[0]
        if sp not in L.ANDRO or sp in excl or a['cov'] < VETO_COV: continue
        if any(abs(b[2] - gp) <= VETO_BP for b in a.get('breaks', [])): continue
        if not any(min(x[0], x[1]) <= gp <= max(x[0], x[1]) for x in a['cds']): continue
        lc = local_identity(a, gp, vx['strand'], vx['off'])
        if lc is None: continue
        dn_ok = lc['n_dn'] >= LOCAL_W or (a['tend'] >= a['qlen'] - 3 and lc['n_dn'] >= 3)
        up_ok = lc['n_up'] >= LOCAL_W or (a['tstart'] <= 4 and lc['n_up'] >= 3)
        tag = f"{n}(up={lc['n_up']}aa@{lc['id_up']},dn={lc['n_dn']}aa@{lc['id_dn']})"
        if dn_ok and up_ok and lc['id_dn'] >= LOCAL_ID and lc['id_up'] >= LOCAL_ID: v.append(tag)
        else: failed.append(tag)
    return ('vetoed_B' if v else ''), v, failed


def _andro_form(alns, excl, mlen):
    """gene-level maize/Miscanthus alignments at the locus: cov >= 0.9, no frameshift/stop, length within A_LEN_TOL of the model"""
    if not mlen: return []
    return [f"{n}(len={a['qlen']},model={mlen},cov={a['cov']:.2f},id={a['identity']})" for n, a in alns.items()
            if n.split('|')[0] in L.ANDRO and n.split('|')[0] not in excl and a.get('overlaps_span') and a['cov'] >= 0.9
            and not a['frameshift'] and not a['stopcodon'] and abs(a['qlen'] - mlen) <= A_LEN_TOL * mlen]


def outgroup_veto_v32(c, alns, excl):
    """V32-1 for one break cluster (kept for V33_OFF=3). Returns (state, vetoing alignments, span-only alignments).
    state: '' (not vetoed) / 'vetoed' / 'exempt_maize+Miscanthus'."""
    if set(L.ANDRO) <= set(c['species']): return 'exempt_maize+Miscanthus', [], []
    gp = c['gpos']; v = []; span_only = []
    for n, a in alns.items():
        sp = n.split('|')[0]
        if sp not in L.ANDRO or sp in excl or a['cov'] < VETO_COV: continue
        if any(abs(b[2] - gp) <= VETO_BP for b in a.get('breaks', [])): continue
        tag = f"{n}(cov={a['cov']:.2f},id={a['identity']})"
        if any(min(x[0], x[1]) <= gp <= max(x[0], x[1]) for x in a['cds']): v.append(tag)
        elif a['start'] <= gp <= a['end']: span_only.append(tag)   # spans it only through an intron gap
    return ('vetoed' if v else ''), v, span_only


def pairwise_metrics(model_prot, cons_prot, seqs, td):
    a = L.mafft_align([('model', model_prot), ('anc', cons_prot)], td)
    x, y = a['model'], a['anc']
    lead = lambda s: len(s) - len(s.lstrip('-')); trail = lambda s: len(s) - len(s.rstrip('-'))
    ident = sum(1 for i, j in zip(x, y) if i == j and i != '-'); al = sum(1 for i, j in zip(x, y) if i != '-' and j != '-')
    core = list(zip(x, y))[max(lead(x), lead(y)):len(x) - max(trail(x), trail(y))]
    gaps = sum(1 for i, j in core if i == '-' or j == '-')
    firsts = [s['colmap'][0] for s in seqs]; lasts = [len(s['aln']) - 1 - s['colmap'][-1] for s in seqs]
    return dict(nterm_diff=max(lead(x), lead(y)), cterm_diff=max(trail(x), trail(y)),
                ident=round(ident / al, 3) if al else 0.0, internal_gap=gaps,
                start_spread=max(firsts) - min(firsts), end_spread=max(lasts) - min(lasts))


def classify_v2(g, model, proj, ctx, td):
    """v3.1 entry point. CHANGE2_MODE 'enrich' (V31-2 guard): the status is decided with v3 break clustering
    (cov >= 0.7); cov >= 0.5 clusters only enrich the lesion/break columns of genes that are disrupted either way."""
    if '2' in OFF or CHANGE2_MODE == 'full':
        return _classify(g, model, proj, ctx, td, None)
    c7, k7 = _classify(g, model, proj, ctx, td, BREAK_MIN_COV_V3)
    if c7['btx623_model_status'] != 'disrupted': return c7, k7
    c5, k5 = _classify(g, model, proj, ctx, td, BREAK_MIN_COV)
    return (c5, k5) if c5['btx623_model_status'] == 'disrupted' else (c7, k7)


def _classify(g, model, proj, ctx, td, min_cov):
    """V39-4 (Rice Option 1): exclude Osativa from disruption/deficiency quorum while keeping rice in
    alignments and metadata. Any gene that would have been disrupted ONLY because Osativa pushed a
    lesion over quorum routes cleanly to model_uncertain (disruption_threshold_only_with_rice)."""
    pm = pairwise_metrics(ctx['prot'], model['cons_prot'], model['seqs'], td)
    cols, corr = _classify_core(g, model, proj, ctx, td, min_cov, exclude_rice=True, pm=pm)
    if L.RICE in model['species'] and cols['btx623_model_status'] != 'disrupted':
        cols_r, _ = _classify_core(g, model, proj, ctx, td, min_cov, exclude_rice=False, pm=pm)
        if cols_r['btx623_model_status'] == 'disrupted':
            cols.update(
                btx623_model_status='model_uncertain',
                status_reason='disruption_threshold_only_with_rice:' + cols_r['status_reason'],
                lesion_type='', break_position_frac='', break_supporting_species='', missing_aa='',
                btx623_annotation_corrected='', corrected_model_source='', corrected_model_cds='', corrected_model_aa='',
                rice_needed_for_threshold=cols_r.get('rice_needed_for_threshold', ''),
                threshold_only_with_rice='',
            )
            corr = None
    return cols, corr


def _classify_core(g, model, proj, ctx, td, min_cov, exclude_rice=True, pm=None):
    """ctx: dict with SB_MODELS, SB_QC, SB_PROT (dict), def_ok, array_only, rbh_partner, excl, tier"""
    m = ctx['model']; q = ctx['qc']; def_ok_raw = ctx['def_ok']
    def_ok = (lambda S: def_ok_raw([x for x in S if x and x != L.RICE])) if exclude_rice else def_ok_raw
    feats = proj['feats']; alns = proj['alns']; strand = proj['strand']
    sp_of = lambda n: n.split('|')[0]
    core = lambda f: bool(f) and def_ok_raw(f['support'].split(','))
    core_disrupt = lambda f: bool(f) and def_ok(f['support'].split(','))
    mintr = L.genomic_introns(m)
    cl = sorted(m['cds_list'])
    mstart = (cl[0][0], cl[0][0] + 2) if m['strand'] == '+' else (cl[-1][1] - 2, cl[-1][1])
    mstop = (cl[-1][1] - 2, cl[-1][1]) if m['strand'] == '+' else (cl[0][0], cl[0][0] + 2)
    mlen = int(q['prot_len'] or 0); anc = len(model['cons_prot'])
    fd = {f['fid']: f for f in feats}
    unplace_micro = [f['fid'] for f in feats if f.get('microexon') == 'unplaceable_microexon']
    rescued_micro = [f['fid'] for f in feats if f.get('microexon') == 'rescued']
    # -------- disruption (B)
    clusters = break_clusters(alns, strand, def_ok, min_cov)
    supported = [c for c in clusters if c['ok']]
    model_cov = mlen / anc if anc else 0
    compensated = q['intact'] == '1' and model_cov >= COMPENSATED_LEN
    core_breaks = [c for c in supported if not (c['qfrac'] < TERMINAL_FRAC and model_cov >= 0.85) and c['qfrac'] < 1 - TERMINAL_FRAC]
    term_breaks = [c for c in supported if c not in core_breaks]
    splice_raw = [f for f in feats if f['type'] == 'intron' and f['status'] == 'placed_defective' and core_disrupt(f) and f.get('consensus')]
    # v3: a splice lesion needs (a) no canonical BTx623 model intron within 10 bp of both ends, and
    # (b) no micro-exon (<30 nt, rescued or not) on either side of the intron
    exlen = {e['fid']: e['length'] for e in model['exons']}
    cons_ids = [x['fid'] for x in model['cons_introns']]
    def _near_canonical_model_intron(f):
        for x, y in mintr:
            if abs(x - f['start']) <= 10 and abs(y - f['end']) <= 10:
                d, a_ = L.splice_dinucs(ctx['fa'], m['chr'], x, y, m['strand'])
                if (d, a_) in A.CANONICAL: return True
        return False
    def _next_to_micro(f):
        if f.get('microexon'): return True
        if f['fid'] in cons_ids:
            k = cons_ids.index(f['fid'])
            return exlen.get(f'E{k + 1}', 99) < A.MICRO_NT or exlen.get(f'E{k + 2}', 99) < A.MICRO_NT
        return False
    splice, splice_excluded = [], []
    for f in splice_raw:
        if _near_canonical_model_intron(f): splice_excluded.append(f"{f['fid']}:model_canonical_within_10bp")
        elif _next_to_micro(f): splice_excluded.append(f"{f['fid']}:adjacent_microexon")
        else: splice.append(f)
    # v3: no start lesion inside a micro first exon
    e1_micro = exlen.get('E1', 99) < A.MICRO_NT
    start_lost_noatg = [f for f in feats if f['type'] == 'start_codon' and f['status'] == 'placed_defective' and core_disrupt(f)
                        and q['start_ATG'] != '1' and not e1_micro]
    # V37-3: a defective feature counts only if an alignment that overlaps the gene placed it
    off_gene_defects = []
    if '3' not in OFF37:
        def _on_gene(f):
            sps_ = set(filter(None, str(f.get('placed_by', '')).split(',')))
            for n_, a_ in alns.items():
                if n_.split('|')[0] in sps_ and a_.get('overlaps_span') and f['start'] != '' and \
                        min(a_['start'], a_['end']) - 10 <= int(f['start']) <= max(a_['start'], a_['end']) + 10: return True
            return False
        off_gene_lesion = False
        for lst_, kind_ in ((splice, 'splice'), (start_lost_noatg, 'start')):
            for f in list(lst_):
                if not _on_gene(f):
                    lst_.remove(f); off_gene_defects.append(f"{f['fid']}:{f['btx_seq']}@{f['start']}(placed_by={f.get('placed_by', '')})")
                    # only a defect that would have been a lesion (a start, or a splice on a non-compensated model) matters
                    if kind_ == 'start' or not (q['intact'] == '1' and anc and mlen / anc >= COMPENSATED_LEN): off_gene_lesion = True
    # -------- absence (L)
    absent = []
    for f in feats:
        if f['status'] != 'absent_in_BTx623' or f['reason'].startswith('intron_lost'): continue
        if f['type'] == 'intron': continue
        if f.get('consensus') is False: continue
        if f['type'] == 'exon' and f.get('length', 99) < A.MICRO_NT: continue
        if exclude_rice and not core_disrupt(f): continue
        absent.append(f)
    min_start_gap = min([a['tstart'] - 1 for a in alns.values() if a.get('overlaps_span')] or [0])
    min_end_gap = min([a['qlen'] - a['tend'] for a in alns.values() if a.get('overlaps_span')] or [0])
    missing_aa = sum(f.get('length', 0) for f in absent if f['type'] == 'exon') / 3
    if any(f['type'] == 'start_codon' for f in absent): missing_aa = max(missing_aa, min_start_gap)
    if any(f['type'] == 'stop_codon' for f in absent): missing_aa = max(missing_aa, min_end_gap)
    lacks = bool(absent) and (missing_aa >= MISSING_AA or missing_aa >= MISSING_FRAC * anc)
    # -------- structure comparisons with the model
    placed_introns = [f for f in feats if f['type'] == 'intron' and f['status'] in ('placed', 'placed_defective') and f['start'] != '']
    tol = 6
    in_model = lambda f: any(abs(f['start'] - lo) <= tol and abs(f['end'] - hi) <= tol for lo, hi in mintr)
    ov_model = lambda f: any(overlap((f['start'], f['end']), (lo, hi)) > 0 for lo, hi in mintr)
    cons_core = lambda f: core(f) and f.get('consensus') and f.get('microexon') != 'adjacent_to_unplaceable_microexon'
    missing_core_introns = [f['fid'] for f in placed_introns if cons_core(f) and not in_model(f) and not ov_model(f)]
    shifts = []
    for f in placed_introns:
        if not cons_core(f) or in_model(f) or not ov_model(f): continue
        lo, hi = f['start'], f['end']
        a_, b_ = min(((x, y) for x, y in mintr if overlap((x, y), (lo, hi)) > 0), key=lambda t: abs(t[0] - lo) + abs(t[1] - hi))
        d = max(abs(a_ - lo), abs(b_ - hi)); frame_ok = ((hi - lo) - (b_ - a_)) % 3 == 0
        shifts.append((f['fid'], d, frame_ok))
    # spans between placed exons flanking an unplaceable micro-exon: model introns there are not "extra"
    micro_spans = []
    for fid in unplace_micro:
        k = int(fid[1:]); ex = [f for f in feats if f['type'] == 'exon' and not f['fid'].startswith('L')]
        nb = [fd.get(f'E{k - 1}'), fd.get(f'E{k + 1}')]
        pts = [p for f in nb if f and f['start'] != '' for p in (f['start'], f['end'])]
        if pts: micro_spans.append((min(pts), max(pts)))
    extra = [f'{lo}-{hi}' for lo, hi in mintr
             if not any(abs(f['start'] - lo) <= tol and abs(f['end'] - hi) <= tol for f in placed_introns)
             and not any(s_ <= lo and hi <= e_ for s_, e_ in micro_spans)]
    exons_outside = [f['fid'] for f in feats if f['type'] == 'exon' and f['status'] == 'placed' and core(f)
                     and f.get('length', 0) >= 30
                     and sum(overlap((f['start'], f['end']), c) for c in m['cds_list']) < 0.2 * (f['end'] - f['start'] + 1)]
    intact_full = sorted({sp_of(n) for n, a in alns.items() if a['tstart'] == 1 and a['tend'] == a['qlen']
                          and not a['frameshift'] and not a['stopcodon'] and a.get('overlaps_span')})
    # range of natural ORF-length variation: all supporting outgroup proteins (not only those that align intact)
    full_lens = [len(x['prot']) for x in model['seqs']]
    len_diff = bool(intact_full) and (q['intact'] != '1' or mlen < 0.9 * min(full_lens) or mlen > 1.1 * max(full_lens))
    micro_introns = [f'{lo}-{hi}' for lo, hi in mintr if hi - lo + 1 < 30]
    if pm is None:
        pm = pairwise_metrics(ctx['prot'], model['cons_prot'], model['seqs'], td)
    # mixed / low-identity ortholog set: most supporting proteins do not align well over the gene itself
    # (coverage threshold kept low so that genuine deletions, which shorten alignments, are not flagged)
    good = [a for a in alns.values() if a.get('overlaps_span') and a['cov'] >= 0.2]
    frac_good = len(good) / max(1, len(model['seqs']))
    med_id = statistics.median([a['identity'] for a in good]) if good else 0
    mixed = frac_good < 0.5 or med_id < 0.45
    # -------- consequential vs equivalent differences
    consequential, equivalent = [], []
    if missing_core_introns: consequential.append('missing_core_intron:' + ','.join(missing_core_introns))
    if exons_outside: consequential.append('core_exon_outside_model:' + ','.join(exons_outside))
    if len_diff: consequential.append('length_outside_intact_orf_range')
    if micro_introns: consequential.append('model_micro_intron:' + ','.join(micro_introns))
    for fid, d, fok in shifts:
        (consequential if (d > 30 or not fok) else equivalent).append(f'intron_boundary_shift:{fid}:{d}bp{"" if fok else ":frameshifting"}')
    lim = lambda spread: max(30, MISSING_FRAC * anc, spread + END_TOL_AA)
    st, sp_ = fd.get('START'), fd.get('STOP')
    start_mm = st and st['status'] in ('placed', 'placed_defective') and st['start'] != '' and (st['start'], st['end']) != mstart
    stop_mm = sp_ and sp_['status'] in ('placed', 'placed_defective') and sp_['start'] != '' and (sp_['start'], sp_['end']) != mstop
    # model start upstream and in frame with an intact ancestral ATG (model only extends the N-terminus):
    # an in-frame start shift, functionally equivalent whatever its size
    def _cds_off(pos):
        off = 0
        for x, y in (cl if m['strand'] == '+' else cl[::-1]):
            if x <= pos <= y: return off + (pos - x if m['strand'] == '+' else y - pos)
            off += y - x + 1
        return None
    inframe_up = False
    if st and st['status'] == 'placed' and st.get('btx_ok') == 'Y' and st['start'] != '':
        o = _cds_off(st['start'] if m['strand'] == '+' else st['end'])
        inframe_up = o is not None and o % 3 == 0 and o > 0
    if start_mm or (st and st['status'] == 'placed_defective'):
        big = pm['nterm_diff'] > lim(pm['start_spread']) and core(st) and not inframe_up
        (consequential if big else equivalent).append(f"Nterm_diff:{pm['nterm_diff']}aa(spread {pm['start_spread']}){':model_upstream_inframe' if inframe_up else ''}")
    if stop_mm or (sp_ and sp_['status'] == 'placed_defective'):
        (consequential if pm['cterm_diff'] > lim(pm['end_spread']) and core(sp_) else equivalent).append(f"Cterm_diff:{pm['cterm_diff']}aa(spread {pm['end_spread']})")
    # an extra model intron inside an ancestral exon that most outgroups do not share (lineage-variable
    # region) is within the outgroups' own variation
    exsup = {e['fid']: e['n_support'] / max(1, model['n_species']) for e in model['exons']}
    excall = {e['fid']: def_ok(e['support']) for e in model['exons']}     # V31-5: deficiency-callable exons
    def in_variable_region(iv):
        lo, hi = map(int, iv.split('-'))
        ov = [f for f in feats if f['type'] == 'exon' and f['start'] != '' and overlap((f['start'], f['end']), (lo, hi)) > 0]
        if '5' in OFF: return bool(ov) and all(exsup.get(f['fid'], 1) < 0.6 for f in ov)
        # V31-5b: strict tightening - the v3 condition (<60% of the model's species) AND not deficiency-callable
        return bool(ov) and all(exsup.get(f['fid'], 1) < 0.6 and not excall.get(f['fid'], True) for f in ov)
    extra_var = [iv for iv in extra if in_variable_region(iv)]
    v28_blocked = []
    if '5' not in OFF:
        # record extra introns that the v3 V2-8 rule (<60% exon support) would have excused but V31-5 does not
        def _v3_rule(iv):
            lo, hi = map(int, iv.split('-'))
            ov = [f for f in feats if f['type'] == 'exon' and f['start'] != '' and overlap((f['start'], f['end']), (lo, hi)) > 0]
            return [f['fid'] for f in ov] if ov and all(exsup.get(f['fid'], 1) < 0.6 for f in ov) else None
        callable_ = [(iv, _v3_rule(iv)) for iv in extra if iv not in extra_var and _v3_rule(iv)]
        if callable_:
            equivalent.append('V2-8_not_applied(deficiency_callable_exon):' + ','.join(f"{iv}[{'+'.join(fx)}]" for iv, fx in callable_))
    if extra_var and '5' not in OFF and pm['ident'] < V28_MIN_IDENT:
        # V31-5: V2-8 never rescues a model with identity < 0.80 to the consensus; normal S3b test instead
        v28_blocked = extra_var; extra_var = []
    extra_cons = [iv for iv in extra if iv not in extra_var]
    if extra_var: equivalent.append('extra_model_intron_in_lineage_variable_region:' + ','.join(extra_var))
    extra = extra_cons
    if extra:
        if pm['ident'] < 0.85 and pm['internal_gap'] > 0.10 * anc:
            consequential.append(f"extra_model_intron_with_divergence(ident={pm['ident']},internal_gap={pm['internal_gap']}aa):" + ','.join(extra))
        else:
            equivalent.append('extra_model_intron:' + ','.join(extra))
    if v28_blocked: equivalent.append(f"V2-8_not_applied(identity={pm['ident']}<{V28_MIN_IDENT}):" + ','.join(v28_blocked))
    lv = [f['fid'] for f in feats if f['status'] == 'lineage_variable']
    if lv: equivalent.append('lineage_variable_or_noncore:' + ','.join(lv))
    il = [f['fid'] for f in feats if f['reason'].startswith('intron_lost')]
    if il: equivalent.append('intron_loss_coding_contiguous:' + ','.join(il))
    corrected = (bool(missing_core_introns or exons_outside or len_diff or micro_introns)) and def_ok_raw(intact_full)
    # -------- status
    array_partial = ctx['array_only'] and max([a['cov'] for a in alns.values() if a.get('overlaps_span')] or [0]) < 0.5 \
        and (absent or supported or missing_core_introns or exons_outside)
    lesion, bpos, bsp, minor, reason = [], '', '', '', ''
    veto_notes, vetoed = [], []      # V32-1 / V33-3
    vx = dict(mintr=mintr, fa=ctx['fa'], chr=m['chr'], mstrand=m['strand'], def_ok=def_ok, strand=strand,
              off=proj['region'][0] - 1, mlen=mlen)
    if array_partial:
        status = 'model_uncertain'; reason = 'array_nonRBH_partial_copy(rbh_partner=' + ','.join(ctx['rbh_partner']) + ')'
    elif mixed:
        # breaks / absences from a mixed or low-identity ortholog set are not trusted
        status = 'model_uncertain'; reason = f'mixed_or_low_identity_orthologs(frac_aligned={frac_good:.2f},median_identity={med_id:.2f})'
    else:
        b_disrupt = [c for c in core_breaks] if not compensated else []
        # V32-1 conflicting-outgroup veto
        if b_disrupt and not VETO_OFF:
            keep_ = []
            for c in b_disrupt:
                lab = f"{c['kind']}@{c['qfrac']}@{c['gpos']}"
                if '3' in OFF33:
                    st_, v_, so_ = outgroup_veto_v32(c, alns, ctx.get('excl', set()))
                    if st_ == 'vetoed': st_ = 'vetoed_B'
                    so_note = 'spans_only_via_intron'
                else:
                    st_, v_, so_ = outgroup_veto(c, alns, ctx.get('excl', set()), vx)
                    so_note = 'local_window_failed'
                if st_.startswith('vetoed'):
                    veto_notes.append(f"{lab}:vetoed_by={'+'.join(v_)}" if '3' in OFF33 else f"{lab}:{st_}:{'+'.join(v_)}"); vetoed.append((c, st_))
                else:
                    keep_.append(c)
                    if st_: veto_notes.append(f"{lab}:{st_}")
                    elif so_: veto_notes.append(f"{lab}:not_vetoed({so_note}={'+'.join(so_)})")
            b_disrupt = keep_
        if b_disrupt:
            lesion.extend(c['kind'] for c in b_disrupt)
            c0 = b_disrupt[0]; bpos = c0['qfrac']; bsp = ','.join(c0['species'])
        if splice and compensated:
            # v3: QC-intact model >= 95% of ancestral length -> compensated, not disrupted
            minor_splice = 'compensated_splice:' + ','.join(f"{f['fid']}:{f['btx_seq']}" for f in splice)
            splice_excluded.append(minor_splice); splice = []
        if splice: lesion.append('splice')
        if start_lost_noatg: lesion.append('start')
        if lacks: lesion.append('deletion')
        if not lesion and vetoed:
            # V33-3 / V35-1: every lesion of this gene was a vetoed break cluster
            kinds_ = {k for _, k in vetoed}
            why_ = ('intron_readthrough_artifact' if kinds_ == {'vetoed_X'} else
                    'btx623_has_andropogoneae_form' if 'vetoed_A' in kinds_ and 'vetoed_B' not in kinds_ else 'conflicting_outgroup_alignment')
            status = 'model_uncertain'; reason = why_ + ':' + ';'.join(veto_notes)[:600]
        elif not lesion and off_gene_defects and off_gene_lesion:
            status = 'model_uncertain'; reason = 'defective_feature_placed_only_off_gene:' + ';'.join(off_gene_defects)
        elif '2' not in OFF35 and lesion == ['deletion'] and compensated:
            # V35-2: a deletion-only call on a QC-intact model >= 95% of the ancestral length loses no protein
            status = 'model_uncertain'
            reason = f'deletion_without_protein_loss(model {mlen}/{anc} aa={model_cov:.3f},QC-intact):absent:' + \
                ','.join(f"{f['fid']}({f['reason'].split(' ')[0]})" for f in absent)
        elif '4' not in OFF37 and lesion in (['deletion'], ['splice']) and _andro_form(alns, ctx.get('excl', set()), mlen):
            # V37-4: rule A for deletion-only / splice-only calls
            status = 'model_uncertain'
            reason = f"btx623_has_andropogoneae_form({lesion[0]}-only):" + '+'.join(_andro_form(alns, ctx.get('excl', set()), mlen))
        elif lesion:
            status = 'disrupted'
            reason = ';'.join(filter(None, [
                ','.join(f"break@{c['qfrac']}[{','.join(c['species'])}]" for c in b_disrupt),
                'splice:' + ','.join(f"{f['fid']}:{f['btx_seq']}" for f in splice) if splice else '',
                'start_lost_no_model_ATG' if start_lost_noatg else '',
                'absent:' + ','.join(f"{f['fid']}({f['reason'].split(' ')[0]})" for f in absent) if lacks else '']))
        else:
            minor = ';'.join(x for x in splice_excluded if x.startswith('compensated_splice'))
            if supported:
                minor = (minor + ';' if minor else '') + ','.join(f"{'terminal_Nterm' if c['qfrac'] < TERMINAL_FRAC else 'terminal_Cterm' if c['qfrac'] >= 1 - TERMINAL_FRAC else 'compensated'}@{c['qfrac']}[{','.join(c['species'])}]"
                                 for c in supported)
            if corrected:
                status = 'matches'; reason = 'annotation_corrected'
            elif consequential:
                status = 'model_uncertain'; reason = 'structure_differs_consequential:' + ';'.join(consequential)
            else:
                status = 'matches'
    if absent and not lacks and status != 'disrupted':
        equivalent.append('absent_below_size_threshold:' + ','.join(f['fid'] for f in absent) + f'({missing_aa:.0f}aa)')
    cols = dict(btx623_model_status=status, status_reason=reason, lesion_type=','.join(dict.fromkeys(lesion)),
                break_position_frac=bpos, break_supporting_species=bsp,
                missing_aa=(max(0, anc - mlen) if ('7a' not in OFF33 and lacks) else round(missing_aa)) if (lacks or absent) else '',
                missing_aa_absent_exon_sum=round(missing_aa) if (lacks or absent) else '',
                minor_disruption=minor, btx623_annotation_corrected='yes' if (status == 'matches' and reason == 'annotation_corrected') else '',
                consequential_differences=';'.join(consequential), equivalent_differences=';'.join(equivalent),
                unplaceable_microexons=','.join(unplace_micro), rescued_microexons=','.join(rescued_micro),
                model_vs_consensus_identity=pm['ident'], ortholog_set_flag=('mixed_or_low_identity' if mixed else ''),
                break_clusters=';'.join(f"{c['kind']}@{c['qfrac']}@{c['gpos']}[{','.join(c['species'])}]{'*' if c['ok'] else ''}" for c in clusters),
                splice_excluded=';'.join(splice_excluded),
                species_intact_full=','.join(intact_full),
                absent=';'.join(f"{f['fid']}({f['type']},n={f['n_support']}):{f['reason'].split(' ')[0]}" for f in absent))
    # corrected model for annotation-corrected genes: the full-length intact projected ORF (closest species first)
    corr = None; rejected = []
    if cols['btx623_annotation_corrected'] == 'yes':
        for n in sorted(alns, key=lambda n: (L.PRIORITY.index(sp_of(n)), -alns[n]['identity'])):
            a = alns[n]
            if sp_of(n) not in intact_full or not a.get('overlaps_span'): continue
            if a['strand'] != m['strand']: continue          # v3: correct strand
            segs = sorted((x[0], x[1]) for x in a['cds'])
            if a['stop']:
                s0, s1 = a['stop']
                if not any(x <= s0 and s1 <= y for x, y in segs):
                    if m['strand'] == '+' and segs[-1][1] + 1 == s0: segs[-1] = (segs[-1][0], s1)
                    elif m['strand'] == '-' and segs[0][0] - 1 == s1: segs[0] = (s0, segs[0][1])
                    else: segs.append((s0, s1)); segs.sort()
            cds = ''.join(ctx['fa'].fetch(m['chr'], x, y) for x, y in segs)
            if a['strand'] == '-': cds = L.rc(cds)
            if not a['stop']:
                # alignment ended on the last residue without a stop feature: take the next codon if it is a stop
                if a['strand'] == '+':
                    nx = ctx['fa'].fetch(m['chr'], segs[-1][1] + 1, segs[-1][1] + 3)
                    if nx in L.STOPS: segs[-1] = (segs[-1][0], segs[-1][1] + 3); cds += nx
                else:
                    nx = L.rc(ctx['fa'].fetch(m['chr'], segs[0][0] - 3, segs[0][0] - 1))
                    if nx in L.STOPS: segs[0] = (segs[0][0] - 3, segs[0][1]); cds += nx
            pr = L.translate(cds)
            ok_orf = cds[:3] == 'ATG' and pr.endswith('*') and '*' not in pr[:-1] and len(cds) % 3 == 0 and 'N' not in cds
            if ok_orf:
                why = corrected_model_check(segs, m, ctx.get('neighbors', []))
                if why: rejected.append(f'{n}:{why}'); continue
                corr = dict(source=n, segs=segs, cds=cds, strand=a['strand'], chrom=m['chr'])
                break
            elif 'N' in cds: rejected.append(f'{n}:contains_N')
        if corr is None and '5' not in OFF35 and any('neighbour_overlap' in x for x in rejected) and q['intact'] == '1' and anc and mlen >= 0.95 * anc:
            # V35-5: the v5.1 model is already QC-intact and full length; do not take a neighbour's CDS for a correction
            cols['btx623_annotation_corrected'] = ''
            cols['status_reason'] = 'v51_model_kept:corrected_model_overlaps_neighbor|rejected:' + ','.join(rejected)
        elif corr is None:
            # no intact full-length ORF could be assembled for the corrected model: not a usable correction
            cols['btx623_annotation_corrected'] = ''
            cols['btx623_model_status'] = 'model_uncertain'
            cols['status_reason'] = 'annotation_error_without_intact_corrected_model:' + cols['consequential_differences'] + \
                ('|rejected:' + ','.join(rejected) if rejected else '')
        cols['corrected_model_source'] = corr['source'] if corr else ''
        cols['corrected_model_cds'] = ','.join(f'{x}-{y}' for x, y in corr['segs']) if corr else ''
        cols['corrected_model_aa'] = (len(corr['cds']) // 3 - 1) if corr else ''
    # v3 fragment rule: model < 0.70 of ancestral length without a correction
    _gl = [len(x['prot']) for x in model['seqs'] if x['species'] not in ctx.get('excl', set())] or [len(x['prot']) for x in model['seqs']]
    frag_den = anc if '1' in OFF33 else min(_gl)          # V33-1: shortest gene-level supporting ortholog protein
    cols['fragment_denominator_aa'] = frag_den
    if cols['btx623_model_status'] == 'matches' and cols['btx623_annotation_corrected'] != 'yes' and frag_den and mlen / frag_den < FRAG_RATIO:
        dele = [f for f in feats if f['status'] == 'absent_in_BTx623' and f['reason'].startswith('deleted') and core_disrupt(f)
                and f['type'] in ('exon', 'start_codon', 'stop_codon')]
        # V3-4b (James): route by reliability of the ANCESTRAL model, not by the BTx623 locus.
        # reliable = species rule met by gene-level syntenic orthologs (array-inherited species excluded, Q8),
        #            ortholog set not mixed/low-identity, consensus CDS intact
        cp_ = L.translate(model['cons_cds'])
        cons_ok = model['cons_cds'][:3] == 'ATG' and cp_.endswith('*') and '*' not in cp_[:-1] and len(model['cons_cds']) % 3 == 0
        gene_level = [sp for sp in model['species'] if sp not in ctx.get('excl', set()) and (not exclude_rice or sp != L.RICE)]
        fails = []
        if not def_ok(model['species']): fails.append('species_rule_not_met_by_gene_level_orthologs(gene_level=' + ','.join(gene_level) + ')')
        if mixed: fails.append('mixed_or_low_identity_orthologs')
        if not cons_ok: fails.append('consensus_not_intact')
        if not fails:
            les = 'deletion' if dele else 'truncation'
            cols.update(btx623_model_status='disrupted', lesion_type=les, missing_aa=frag_den - mlen,
                        status_reason=(f'fragment_of_reliable_ancestral_model(model {mlen}/{anc} aa)' if '1' in OFF33 else
                           f'fragment_of_reliable_ancestral_model(model {mlen}/{frag_den} aa shortest gene-level ortholog; ancestral {anc} aa)') +
                        (':deleted=' + ','.join(f['fid'] for f in dele) if dele else ''))
        else:
            cols.update(btx623_model_status='model_uncertain',
                        status_reason=f'partial_copy_or_fragment(model {mlen}/{frag_den} aa{"" if "1" in OFF33 else " shortest gene-level ortholog"};unreliable_ancestral_model:' + ';'.join(fails) + ')')
        cols['fragment_rule'] = cols['btx623_model_status'] + ('/' + cols['lesion_type'] if cols['btx623_model_status'] == 'disrupted' else '')
    # v3: a consensus without ATG start cannot be 'matches'
    if model['cons_cds'][:3] != 'ATG' and cols['btx623_model_status'] == 'matches':
        cols.update(btx623_model_status='model_uncertain', status_reason='consensus_no_start',
                    btx623_annotation_corrected='', corrected_model_source='', corrected_model_cds='', corrected_model_aa='')
        corr = None
    # V33-4: a model that removes a rule-supported core break with a short intron no outgroup has is not a confident match
    cols['compensating_short_intron'] = ''
    if '4' not in OFF33 and cols['btx623_model_status'] == 'matches':
        hits = []
        for c in core_breaks:
            for lo, hi in mintr:
                if hi - lo + 1 >= SHORT_INTRON or not (lo - 10 <= c['gpos'] <= hi + 10): continue
                if any(abs(f['start'] - lo) <= tol and abs(f['end'] - hi) <= tol for f in placed_introns): continue
                hits.append(f"{c['kind']}@{c['qfrac']}[{','.join(c['species'])}]:model_intron_{lo}-{hi}({hi - lo + 1}bp)")
        if hits:
            cols['compensating_short_intron'] = ';'.join(hits)
            cols.update(btx623_model_status='model_uncertain', status_reason='compensating_short_intron:' + ';'.join(hits),
                        btx623_annotation_corrected='', corrected_model_source='', corrected_model_cds='', corrected_model_aa='')
            corr = None
    # V31-6 / V39-2: any gene whose ancestral model rests on rice alone has no confident model (tier-independent)
    if '6' not in OFF and set(model['species']) == {L.RICE} \
            and cols['btx623_model_status'] == 'matches':
        cols.update(btx623_model_status='model_uncertain', status_reason='rice_only_model',
                    btx623_annotation_corrected='', corrected_model_source='', corrected_model_cds='', corrected_model_aa='')
        corr = None
    # V31-4: species dropped from the deficiency tally (with reason), and calls that pass only with rice
    excl = sorted(set(model['species']) & set(ctx.get('excl', set())), key=L.PRIORITY.index)
    cols['excluded_species'] = ','.join(f'{sp}:array_inherited' for sp in excl)
    need, survives = [], []
    if cols['btx623_model_status'] == 'disrupted':
        no_rice = lambda S: def_ok([x for x in S if x and x != L.RICE])
        if cols.get('fragment_rule', '').startswith('disrupted'):
            if no_rice(model['species']): survives.append('fragment')
            else: need.append('fragment_rule:model_species')
        else:
            for c in [c for c in (core_breaks if not compensated else []) if c not in [v__[0] for v__ in vetoed]]:
                if no_rice(c['species']): survives.append('break')
                else: need.append(f"{c['kind']}@{c['qfrac']}")
            for f in splice:
                if no_rice(f['support'].split(',')): survives.append('splice')
                else: need.append(f"splice:{f['fid']}")
            for f in start_lost_noatg:
                if no_rice(f['support'].split(',')): survives.append('start')
                else: need.append('start')
            if lacks:
                keep_ = [f for f in absent if no_rice(f['support'].split(','))]
                need += [f"absent:{f['fid']}" for f in absent if f not in keep_]
                maa = sum(f.get('length', 0) for f in keep_ if f['type'] == 'exon') / 3
                if any(f['type'] == 'start_codon' for f in keep_): maa = max(maa, min_start_gap)
                if any(f['type'] == 'stop_codon' for f in keep_): maa = max(maa, min_end_gap)
                if keep_ and (maa >= MISSING_AA or maa >= MISSING_FRAC * anc): survives.append('deletion')
    cols['rice_needed_for_threshold'] = ','.join(need)
    cols['outgroup_veto'] = (('moved_to_model_uncertain' if cols['btx623_model_status'] == 'model_uncertain' and reason.startswith(('conflicting_outgroup', 'intron_readthrough_artifact', 'btx623_has_andropogoneae_form'))
                              else 'kept:' + cols['btx623_model_status'] + ('(other_lesion)' if vetoed else '')) + '|' + ';'.join(veto_notes)) if veto_notes else ''
    if cols['outgroup_veto'].startswith('moved_to_model_uncertain') and cols['status_reason'].startswith('intron_readthrough'):
        cols['outgroup_veto'] = cols['outgroup_veto'].replace('moved_to_model_uncertain', 'moved_to_model_uncertain(read-through)', 1)
    # V33-6a: local identity of the supporting alignments around the reported break
    cols['break_local_identity'] = ''; cols['break_local_identity_detail'] = ''
    c0_ = next((c for c in clusters if bpos != '' and c['qfrac'] == bpos and ','.join(c['species']) == bsp), None)
    if c0_ is not None:
        det, vals = [], []
        for n in c0_['names']:
            lc = local_identity(alns[n], c0_['gpos'], strand, proj['region'][0] - 1)
            if not lc: continue
            w = [x for x, k in ((lc['id_up'], lc['n_up']), (lc['id_dn'], lc['n_dn'])) if k >= 3]
            if w: vals.append(min(w))
            det.append(f"{n.split('|')[0]}:up={lc['id_up']}({lc['n_up']}),dn={lc['id_dn']}({lc['n_dn']})")
        cols['break_local_identity'] = min(vals) if vals else ''
        cols['break_local_identity_detail'] = ';'.join(det)
        # V37-5 / V39-1: intron break with a garbage local window and an intact Andropogoneae protein of the model length
        # Check the raw lesion list (len(lesion) == 1) so multiple same-kind break clusters are never cleared together.
        if '5' not in OFF37 and cols['btx623_model_status'] == 'disrupted' and len(lesion) == 1 and lesion[0] == c0_['kind'] \
                and cols['break_local_identity'] != '' and cols['break_local_identity'] < GARBAGE_BLI \
                and any(lo <= c0_['gpos'] <= hi for lo, hi in mintr):
            af = _andro_form(alns, ctx.get('excl', set()), mlen)
            if af:
                cols.update(btx623_model_status='model_uncertain',
                            status_reason=f"intron_readthrough_artifact(break_local_identity={cols['break_local_identity']}):"
                                          f"{c0_['kind']}@{c0_['qfrac']}@{c0_['gpos']}[{','.join(c0_['species'])}]:intact_andropogoneae=" + '+'.join(af),
                            lesion_type='', break_position_frac='', break_supporting_species='', missing_aa='',
                            rice_needed_for_threshold='', threshold_only_with_rice='')
                cols['outgroup_veto'] = ('moved_to_model_uncertain(read-through,garbage_window)|' + cols['outgroup_veto']).rstrip('|')
                return cols, corr
    cols['threshold_only_with_rice'] = 'yes' if (cols['btx623_model_status'] == 'disrupted' and not survives) else ''
    return cols, corr


def corrected_model_check(segs, m, neighbors):
    """v3: corrected ORF must overlap >=50% of the gene's own CDS and lie <=50% on another BTx623 gene's CDS"""
    tot = sum(y - x + 1 for x, y in segs)
    own = sum(overlap((x, y), c) for x, y in segs for c in m['cds_list'])
    own_len = sum(y - x + 1 for x, y in m['cds_list'])
    if own < 0.5 * own_len: return f'overlaps_only_{own}/{own_len}nt_of_own_CDS'
    for ng, ncds in neighbors:
        o = sum(overlap((x, y), c) for x, y in segs for c in ncds)
        if NEIGHBOR_CAP >= 0.5 and o > 0.5 * tot: return f'mostly_on_neighbour_{ng}'
        if NEIGHBOR_CAP < 0.5 and o > NEIGHBOR_CAP * tot: return f'neighbour_overlap_{round(o / tot, 3)}_gt_{NEIGHBOR_CAP}_on_{ng}'
    return ''
