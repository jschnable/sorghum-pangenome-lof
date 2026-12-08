#!/usr/bin/env python3
"""B step 5, one shard of template units: donor choice, exact events, per-assembly status (intact / LoF / uncertain).

Status rules (SPEC_B; decisions B-n):
  intact    : B-intact alignment (ORF >= 0.90 of template, observed ATG, no lesion candidate, no issue); for
              consensus templates also QC-intact (stop within 0.90-1.10 of template) and at the projected
              syntenic interval. No identity requirement (B-rev2-3); identity_to_template is a column only.
  LoF       : >= 1 lesion from the whole-allele test against the template-anchored donor (B-rev5-1; large blocks by the
              exon sequence check, B-rev6-1), or a verified absence (no hit in a gap-free syntenic interval); and no
              gate applies (error-prone assembly, ortholog_set_flag, unresolved tandem, gap in gene, alignment issue
              V7, presence-only scope). Disrupted genes with no intact sorghum allele anywhere are set aside
              (B-rev6-2): every row uncertain, with the former same-allele-as-BTx623 test as a descriptive column.
  uncertain : everything else; the reason is in status_reason.
Usage: b05_calls.py <run> --shard i --shards n
"""
import argparse
import collections
import os
import sys
import time
import csv
import gzip
import json
import sqlite3
import statistics
import zlib
from pathlib import Path
import config as C
from common import require_compute, read_tsv
import alignment_rules as R
import b_classify as BC
import b_events as BE
from reconstruction import unique_anchor
import lofcore as L
from sequence import alignment

def prone_set(asm):
    qc = list(read_tsv(C.V4_ASSEMBLY_QC))
    rates = [float(x['fs_rate']) for x in qc]
    med = statistics.median(rates); mad = statistics.median(abs(x - med) for x in rates)
    thr = C.INDELPRONE_FIXED   # B-results-49 (James): fixed natural-break threshold (was med + 3 MAD)
    return {x['assembly'] for x in qc if float(x['fs_rate']) > thr}, dict(median=med, mad=mad, threshold=thr)

def taxonomy():
    out = {}
    for line in open(C.TAXONOMY):
        if line.startswith('#') or line.startswith('sample\t'):
            continue
        t = line.rstrip('\n').split('\t')
        g = t[3]
        out[t[0]] = 'cultivated' if g.startswith('cultivated') else 'PI536008' if t[0] == 'PI536008' else 'wild_weedy_bicolor'
    return out

def protein_identity(a, b):
    aln = alignment(a, b)
    return sum(a[i] == b[j] for i, j in aln['mapping'].items()) / max(1, min(len(a), len(b)))

def strict_identity(u, l):
    """Identity to the template (column only since B-rev2-3; was the B-14 strict-bar identity)."""
    raw = l['raw']
    if u.get('identity_basis') == 'A_miniprot_identity_at_btx623_locus':
        return raw.get('identity'), 'miniprot_identity'
    if u.get('identity_basis') == 'outgroup_pairwise_protein_identity':
        nat = raw.get('native_prot') or ''
        return (protein_identity(u['protein'], nat) if nat else None), 'protein_identity'
    return None, 'none'

def strict_bar(u, l, cls):
    fails = []
    raw = l['raw']
    if not cls['intact']:
        fails.append('not_B_intact')
    ident, kind = strict_identity(u, l)   # B-rev2-3: reported as a column only; no identity requirement
    # B-rev8-8: consensus templates use the same hit choice as BTx623 genes (b04); placement flags are no longer a fail
    if raw['status'] != 'present':
        fails.append('not_at_projected_syntenic_interval')
    if raw.get('native_stop_q', -1) > 1.10 * u['qlen']:
        fails.append('stop_beyond_1.10_template')   # QC-intact: native stop within 0.90-1.10 of template
    return not fails, fails, ident

def same_allele(btx, l, site_lo, site_hi):
    """Bases between unique 40-nt BTx623 anchors equal in this assembly (B-16)."""
    seq = btx['genomic']; p0 = site_lo - btx['lo']; p1 = site_hi - btx['lo']
    if p0 < 40 or p1 + 40 > len(seq) or 'genomic' not in l:
        return None
    target = l['genomic'] if l['strand'] == btx['strand'] else L.rc(l['genomic'])
    left = unique_anchor(seq[p0 - 40:p0], target); right = unique_anchor(seq[p1:p1 + 40], target)
    if not left or not right or left[1] > right[0] or left[2] + right[2] > C.LOCAL_MAX_OTHER_EDITS:
        return None
    return target[left[1]:right[0]] == seq[p0:p1]

# B-results-3: intact-test failures of the carrier's template alignment that a homopolymer indel alone explains
HP_EXPLAINED_FAILS = {'lesion_candidate', 'orf_shorter_than_0.90', 'no_stop_found_within_3kb', 'not_B_intact', 'stop_beyond_1.10_template'}

A_FAMILY = {'frameshift': ('frameshift',), 'stop': ('stop_gained',), 'splice': ('splice_site',), 'start': ('start_lost',)}

def btx_reference_lesions(u, btxcls):
    """BTx623 lesion candidates that correspond to A's disrupted call (type + break position)."""
    types = [t for t in (u['a_flags'].get('lesion_type') or '').split(',') if t]
    fr = [float(x) for x in str(u['a_flags'].get('break_position_frac') or '').replace(';', ',').split(',') if x.replace('.', '', 1).isdigit()]
    want = {x for t in types for x in A_FAMILY.get(t, ())}
    out = []
    for les in btxcls.get('lesions', []):
        if les['type'] not in want or les.get('gpos', -1) < 0:
            continue
        if fr and les['type'] in ('frameshift', 'stop_gained') and not any(abs(les['q'] - f * u['qlen']) <= max(10, 0.03 * u['qlen']) for f in fr):
            continue
        out.append(les)
    return out

def marker_region(u, loci, donor, a):
    """B-rev9-UTR (James): the absence-marker region of intact allele `a` = start-stop (CDS plus introns) extended by the 5'
    and 3' UTRs (UTR exons and UTR introns). The donor's extended interval: for a BTx623 donor, the annotated BTx623 v5.1
    primary-transcript span (u['btx623_tx'], union with the coding span); for any other donor of a BTx623 gene, the
    donor's coding span extended by the same BTx623 UTR span lengths on each side. Projected into allele `a` through its
    anchored donor-to-carrier alignment (clipped to the anchored span). None (start-stop only) when there is no BTx623
    annotation (missing-in-BTx623 genes), no donor, or no anchored alignment."""
    tx = u.get('btx623_tx')
    if not tx or not donor:
        return None
    d = loci[donor]
    runs = BE.coding_runs(d); c0 = min(x[0] for x in runs); c1 = max(x[1] for x in runs)
    if donor == 'BTx623' and str(d['chr']) == str(tx['chr']):
        D0, D1 = min(c0, tx['start0']), max(c1, tx['end0'])
    else:
        left = tx['cds_start0'] - tx['start0']; right = tx['end0'] - tx['cds_end0']   # BTx623 forward-strand UTR span lengths
        if (d['strand'] == '+') != (tx['strand'] == '+'):
            left, right = right, left
        D0, D1 = c0 - max(0, left), c1 + max(0, right)
    D0, D1 = max(D0, d['lo']), min(D1, d['hi'])
    if a == donor:
        return d['genomic'][D0 - d['lo']:D1 - d['lo']]
    idx = BE.VIDX.get((u['unit_id'], a))
    if not idx:
        return None
    import b_allele as BA
    from reconstruction import oriented
    lo_, hi_ = idx['r0'], idx['r0'] + idx['donor_span']
    D0, D1 = max(D0, lo_), min(D1, hi_)
    y0, y1 = BA.carrier_pos(idx, D0), BA.carrier_pos(idx, D1)
    if y1 <= y0:
        return None
    return oriented(idx.get('locus_ext') or loci[a], idx.get('donor_ext') or d)[y0:y1]

def first_exon_prefix(l, u, info):
    """B-rev8-12 (Claude review D; James): sequence-based start for an alignment that begins qs codons into the template.
    The bases missing before the first aligned base are found in the carrier's own sequence: contiguous immediately
    upstream when no template intron lies in those codons, otherwise as the template's first coding exon (ATG ... with a
    GT/GC donor right after it) upstream of the first aligned base, within C.B_FIRST_EXON_WINDOW nt, unique, with every
    full codon translating to the template's. Returns (bases, forward coords, template codons) to prepend, or None."""
    r = l['raw']; qs = r.get('qs', 0); cq = l['cds_q']
    if qs <= 0 or not l.get('cds'):
        return None
    nq = 0
    while nq < len(cq) and cq[nq] == qs:
        nq += 1
    need = 3 * qs + (3 - nq) % 3 if nq < 3 else 3 * qs
    g0 = l['cds_coords'][0]; seq = l['genomic']; off = g0 - l['lo']
    W = C.B_FIRST_EXON_WINDOW
    if l['strand'] == '+':
        a = max(0, off - W); up = seq[a:off].upper(); pos = lambda t: l['lo'] + a + t
    else:
        a, b = off + 1, min(len(seq), off + 1 + W); up = L.rc(seq[a:b]).upper(); pos = lambda t: l['lo'] + a + (b - a - 1 - t)
    prot = u['protein']
    intron = [x for x in info['introns'] if x[0] <= qs]
    def ok_codons(ex):
        full = len(ex) // 3
        return ex[:3] == 'ATG' and L.tr(ex[:3 * full]) == prot[:full] and '*' not in L.tr(ex[:3 * full])
    if not intron:
        if len(up) < need or not ok_codons(up[len(up) - need:]):
            return None
        t0 = len(up) - need; hits = [t0]
    else:
        # the missing bases (need = what the carrier's alignment lacks before its first aligned base) form the first coding
        # exon, followed by a GT/GC donor; the carrier's intron may sit a base or two from the template's (phase may differ)
        hits = [t for t in range(0, len(up) - need - 2) if up[t:t + 3] == 'ATG' and up[t + need:t + need + 2] in ('GT', 'GC') and ok_codons(up[t:t + need])]
        if len(hits) != 1:
            return None
    t0 = hits[0]
    pre = up[t0:t0 + need]
    if '*' in L.tr((pre + l['cds'][:6])[:3 * (qs + 1)]):
        return None
    return pre, [pos(t0 + i) for i in range(need)], [i // 3 for i in range(need)]

def load(dbs, unit):
    out = {}
    for a, db in dbs.items():
        row = db.execute('SELECT record FROM loci WHERE unit=?', (unit,)).fetchone()
        if row is None:
            raise ValueError(f'missing locus {unit} {a}')
        out[a] = json.loads(zlib.decompress(row[0]))
    return out

def expected_chr(u):
    """B-results-70: the template gene's syntenic chromosome ('1'..'10'), or None when unknown."""
    import re
    m = re.match(r'Sobic\.(\d{3})G', u['gene'])
    if m:
        return str(int(m.group(1)))
    pc = (u.get('missing') or {}).get('proj_chr')
    return str(pc).replace('Chr', '').replace('chr', '').lstrip('0') or None if pc else None

def btx_locus_from_model(u, l):
    """B-results-68 (round-9; Claude results-3 #2): for a BTx623-model template (btx623_model / a_corrected_model) the BTx623
    allele IS the template model. miniprot cannot place a tiny first coding exon (median 6 nt in ~630 units) and aligns the
    first codons into the intron, so BTx623's CDS / coordinates are taken from the model's own CDS exons (u['exons'], BTx623
    v5.1 = pangenome BTx623 coordinates) plus the usual 90-nt tail. Returns True if replaced (model bases must equal the
    template CDS)."""
    ex = u.get('exons') or []
    if not ex or 'genomic' not in l or str(l.get('chr')) != str((u.get('btx623_locus') or {}).get('chr', l.get('chr'))):
        return False
    plus = l['strand'] == '+'
    coords = []
    for e in ex:   # transcript order
        rng = range(e['gstart'] - 1, e['gend']) if plus else range(e['gend'] - 1, e['gstart'] - 2, -1)
        coords.extend(rng)
    aligned = 3 * u['qlen']
    if len(coords) < aligned:
        return False
    last = coords[-1]
    coords = coords + [last + i if plus else last - i for i in range(1, C.B_TAIL_NT + 1)]
    if min(coords) < l['lo'] or max(coords) >= l['hi']:
        return False
    fwd = ''.join(l['genomic'][g - l['lo']] for g in coords)
    cds = fwd if plus else ''.join(L.rc(c) for c in fwd)
    if cds[:aligned].upper() != u['cds'][:aligned].upper():
        return False
    l['cds'] = cds; l['cds_coords'] = coords; l['cds_q'] = [i // 3 for i in range(len(coords))]; l['aligned_cds_length'] = aligned
    l['raw']['qs'] = 0; l['raw']['qe'] = u['qlen']; l['raw']['start'] = cds[:3]
    return True

def call_unit(u, loci, asm, prone, tax):
    info = BC.template_info(u, loci.get('BTx623'))
    L_ = u['qlen']
    rows = {}; ok_intact = {}; strict_fail = {}
    for a, l in loci.items():
        r = l['raw']
        l['bclass'] = BC.classify(r, u, info, r.get('start_assessment'))
        micro = u['template_source'] in ('btx623_model', 'a_corrected_model') and u.get('exons') and \
            (u['exons'][0]['gend'] - u['exons'][0]['gstart'] + 1) <= C.B_MICRO_EXON_NT
        if micro and 'cds' in l:
            # B-results-68: miniprot cannot place a micro first coding exon; its template-alignment lesion candidates inside
            # that exon are aligner artifacts (the allele test reads the exon from sequence through the model-built donor)
            cls = l['bclass']; q1 = u['exons'][0]['q1']
            l['_micro_saved'] = (list(cls.get('lesions', [])), list(cls.get('intact_fail', [])), cls.get('intact'))   # B-results-82
            cls['lesions'] = [x for x in cls.get('lesions', []) if not (x['q'] < q1 and x['type'] in BC.LOF_TYPES)]
            if not any(x['type'] in BC.LOF_TYPES for x in cls['lesions']) and 'lesion_candidate' in cls.get('intact_fail', []):
                cls['intact_fail'] = [x for x in cls['intact_fail'] if x != 'lesion_candidate']; cls['intact'] = not cls['intact_fail']
        if a == 'BTx623' and u['template_source'] in ('btx623_model', 'a_corrected_model') and 'cds' in l and r['status'] == 'present' \
                and not r.get('gap_in_gene') and not l['bclass'].get('issues') and btx_locus_from_model(u, l):
            # B-results-68: BTx623 = the template model (its CDS is the template CDS): intact unless its template alignment
            # has an independent issue. Shared annotated splice dinucleotides are handled in classify.
            l['bclass'].update(intact=True, intact_fail=[], lesions=[], notes=l['bclass'].get('notes', []) + ['btx623_locus_from_template_model(B-results-68)'])
        if u['strict_bar'] and 'cds' in l:
            ok, fails, ident = strict_bar(u, l, l['bclass'])
            ok_intact[a] = ok; strict_fail[a] = fails; l['strict_identity'] = ident
        else:
            ok_intact[a] = l['bclass']['intact'] and 'cds' in l
            strict_fail[a] = [] if ok_intact[a] else ['not_B_intact']
    # B-rev7-1 / B-rev8-12 (ALLELE hardcoded): missing start codons found in carrier sequence before donor choice
    for a, l in loci.items():
        cls = l['bclass']; r = l['raw']
        if 'cds' in l and cls.get('intact_fail') == ['start_not_observed'] and 0 < r.get('qs', 0):
            fx = first_exon_prefix(l, u, info)
            if fx:
                pre, co, qq = fx
                l['cds'] = pre + l['cds']; l['cds_coords'] = co + l['cds_coords']; l['cds_q'] = qq + l['cds_q']
                l['aligned_cds_length'] += len(pre); old_qs = r['qs']; r['qs'] = 0; r['start'] = 'ATG'
                cls['intact_fail'] = []; cls['intact'] = True; cls['notes'] = cls.get('notes', []) + [f"start_codons_0-{old_qs}_found_in_carrier_sequence(B-rev8-12)"]
                if u['strict_bar']:
                    ok, fails, ident = strict_bar(u, l, cls); ok_intact[a] = ok; strict_fail[a] = fails; l['strict_identity'] = ident
                else:
                    ok_intact[a] = True; strict_fail[a] = []
    # B-results-53 (applies B-rev8-3a rescued start before donor choice)
    for a, l in loci.items():
        cls = l['bclass']; r = l['raw']
        if 'cds' in l and cls.get('intact_fail') == ['start_not_observed'] and \
                (r.get('start_assessment') or {}).get('rescue') in ('rescued_upstream', 'rescued_downstream'):
            cls['intact_fail'] = []; cls['intact'] = True
            cls['notes'] = cls.get('notes', []) + [f"start_rescued_in_carrier_sequence({r['start_assessment']['rescue']},B-rev8-3a)"]
            if u['strict_bar']:
                ok, fails, ident = strict_bar(u, l, cls); ok_intact[a] = ok; strict_fail[a] = fails; l['strict_identity'] = ident
            else:
                ok_intact[a] = True; strict_fail[a] = []
    # ---- template-anchored donor (replaces v5.4 majority-intact reference selection)
    # B-rev9-7 (James): an assembly whose tandem ortholog cannot be resolved (own hit, RBH and gene order all fail) gets no
    # call: never intact, never LoF, never a donor; reported separately (report_class tandem_unresolved)
    tandem_unres = {a for a in asm if 'paralog_ambiguous_tandem' in loci[a]['raw'].get('flags', [])}
    for a in tandem_unres:
        ok_intact[a] = False; strict_fail[a] = ['tandem_ortholog_unresolved']
    # B-results-70 (round-9; Claude results-3 #3): the donor must lie on the template gene's syntenic chromosome (BTx623
    # genes: the Sobic.0NN chromosome; missing-in-BTx623 genes: the projected chromosome); no syntenic intact allele -> the
    # existing no-donor path
    exp_chr = expected_chr(u)
    cand = [a for a in asm if a not in prone and a not in tandem_unres and ok_intact[a] and 'cds' in loci[a] and loci[a]['raw']['qs'] == 0
            and (exp_chr is None or str(loci[a].get('chr')) == exp_chr)]
    donor = None
    if u['template_source'] in ('btx623_model', 'a_corrected_model') and 'BTx623' in cand:
        donor = 'BTx623'
    elif cand:
        # DONORID hardcoded (B-rev5-2 / B-rev10-8): S. bicolor first, highest miniprot identity, ties by assembly name
        donor = min(cand, key=lambda a: (tax.get(a) == 'PI536008', -(loci[a]['raw'].get('identity') or 0), a))
    # B-rev6-2: disrupted BTx623 genes with no intact sorghum allele anywhere are set aside (no LoF, no panel, no headline);
    # the same-allele-as-BTx623 test (old B-16 LoF path) is kept only as a descriptive column (shares_btx623_A_lesion)
    set_aside = not any(ok_intact[a] for a in asm)   # B-rev8-11: ANY unit with no intact assembly (every gene kind and scope)
    events, windows, unresolved = ([], [], []); ghost = frozenset()
    if donor and u['call_scope'] != 'presence_only':
        events, windows, unresolved = BE.gene_events(u, info, loci, donor, asm, prone)
        ghost = frozenset(BE.GHOST)   # B-results-25: small indels carried only by error-prone assemblies do not exist
    ev_key = {(e['pos0'], e['ref'], e['alt']): e for e in events}
    rule_sites = []; donor_stop = None
    if donor:
        rule_sites = [x for x in BE.donor_sites(loci[donor], info['rule_introns']) if x['rule']]
        dp = L.tr(loci[donor]['cds']); donor_stop = dp.find('*') if '*' in dp else len(dp)
    allele_res = {}
    if donor:
        # ALLELE hardcoded (B-rev5-1 / B-rev7-2): whole-allele test per assembly
        import b_allele as BA
        for a in asm:
            if a == donor or 'cds' not in loci[a]:
                continue
            if (u['unit_id'], a) not in BE.VIDX:   # B-rev10-6 / B9: a failed anchoring is cached too (no double count)
                BE.VIDX[(u['unit_id'], a)] = BE.anchored_index(loci[donor], loci[a], L_)
            idx = BE.VIDX[(u['unit_id'], a)]
            allele_res[a] = BA.allele_test(u, info, loci[donor], loci[a], idx, ev_key, rule_sites, donor_stop, ghost=ghost)
        # B-results-48: an exon ambiguous among tandem copies (or a non-collinear single copy) -> tandem_unresolved (no call)
        for a, res in allele_res.items():
            if res.get('exon_tandem_unresolved'):
                tandem_unres.add(a); ok_intact[a] = False; strict_fail[a] = ['tandem_exon_copy_unresolved']
        # B-results-82 (round-8 review, Claude #6): the micro-exon exemption (B-68a) holds only when the allele test reads the
        # exon; for a non-evaluable allele the template-alignment candidates in exon 1 are restored (the row is then not intact)
        for a, res in allele_res.items():
            sv = loci[a].pop('_micro_saved', None)
            if sv and not res.get('evaluable'):
                cls = loci[a]['bclass']; cls['lesions'], cls['intact_fail'], cls['intact'] = sv
                if u['strict_bar']:
                    ok, fails, ident = strict_bar(u, loci[a], cls); ok_intact[a] = ok; strict_fail[a] = fails
                else:
                    ok_intact[a] = bool(cls['intact']); strict_fail[a] = [] if ok_intact[a] else ['not_B_intact']
        # B-rev7-1: a start present in the carrier's sequence satisfies the intact test's start requirement
        for a, res in allele_res.items():
            cls = loci[a]['bclass']
            rescued = (res.get('start') or {}).get('rescue') in ('rescued_upstream', 'rescued_downstream')   # B-rev8-3a: a rescued start counts
            if res.get('evaluable') and (res.get('start_codon') == 'ATG' or rescued) and cls.get('intact_fail') == ['start_not_observed']:
                cls['intact_fail'] = []; cls['intact'] = True; cls['notes'] = cls.get('notes', []) + ['start_ATG_observed_in_carrier_sequence(B-rev7-1)']
                if u['strict_bar']:
                    ok, fails, ident = strict_bar(u, loci[a], cls); ok_intact[a] = ok; strict_fail[a] = fails
                else:
                    ok_intact[a] = True; strict_fail[a] = []
    ev_by_asm = collections.defaultdict(list)
    for e in events:
        for a in e['carriers']:
            ev_by_asm[a].append(e)
    unver = collections.defaultdict(list)
    for x in unresolved:
        unver[x['assembly']].append(x)
    # ---- no donor: same allele as BTx623 at the A-supported lesion (disrupted genes only)
    btx_les = []; fixed = []
    if set_aside and u['gene_kind'] == 'btx623_gene' and u['a_status'] == 'disrupted' and 'cds' in loci.get('BTx623', {}):
        btx_les = btx_reference_lesions(u, loci['BTx623']['bclass'])
        for les in btx_les:
            g = les['gpos']
            fixed.append(dict(lesion=les, site=(g - 3, g + 4)))   # B-rev6-2: descriptive only; reverted assays removed (James)
    copy_thr = u.get('median_outgroup_identity')
    out_rows = []
    for a in asm:
        l = loci[a]; r = l['raw']; cls = l['bclass']
        row = dict(unit=u['unit_id'], gene=u['gene'], role=u['role'], call_scope=u['call_scope'], a_status=u['a_status'],
                   template_source=u['template_source'], assembly=a, taxon_group=tax.get(a, 'unknown'), error_prone=int(a in prone),
                   donor=donor or '', raw_status=r['status'], presence='present' if r['status'] == 'present' else
                   'absent' if r['status'] == 'absent' else 'displaced' if r['status'] == 'displaced' else r['status'],
                   qcov=cls.get('qcov', ''), native_len=r.get('native_len', ''), template_len=L_, identity=r.get('identity', ''),
                   identity_to_template=l.get('strict_identity', ''), b_intact=int(bool(cls.get('intact'))), consensus_intact_fail=';'.join(strict_fail.get(a, [])),
                   lesion_candidates=';'.join(f"{x['type']}@aa{x['q']}" for x in cls.get('lesions', [])), issues=';'.join(cls.get('issues', [])),
                   notes=';'.join(cls.get('notes', [])), flags=';'.join(r.get('flags', [])),
                   start=json.dumps(r.get('start_assessment', {}), separators=(',', ':')) if r.get('start_assessment', {}).get('state') == 'start_lost' else (r.get('start_assessment', {}) or {}).get('state', ''),
                   ext_aa=r.get('ext_aa', ''), n_copy_tandem=r.get('n_copy_tandem', ''), n_copy_other=r.get('n_copy_other', ''),
                   raw_frameshift_ops=len(r.get('frameshifts') or []) if 'cds' in l else '',   # B-rev6-3: per-assembly frameshift rate (supplementary table)
                   set_aside='no_intact_sorghum_allele' if set_aside else '', shares_btx623_A_lesion='')
        status, reason = 'uncertain', []
        lof_les = []; verified_by = ''; allele = None; hp_intact = False
        row['homopolymer_indel_not_scored'] = ''; row['tandem_anchor_artifact'] = ''; row['allele_not_evaluable_cause'] = ''
        row['error_prone_indel_event_ids'] = ''; row['ep_rescue'] = ''; row['lesion_upstream_of_rescued_start'] = ''
        # LoF evidence
        if r['status'] == 'absent':
            v4 = r.get('v4_r1') or {}
            realigned = 'own_v4_locus_realigned_nothing_found' in r.get('flags', []) or any(f.startswith('masked_realignment_found_nothing') for f in r.get('flags', []))
            if u['gene_kind'] == 'btx623_gene' and v4.get('status') in ('present', 'displaced') and not realigned:   # only when b04 did not try the own-locus / masked re-alignment (older loci); b04 always does now
                reason.append('template_not_aligned_but_v4_btx623_protein_present')   # B-rev8-7: b04 now realigns on the own v4 locus first
            elif u['gene_kind'] == 'missing_in_btx623' and r.get('interval_basis') != 'both_flanking_genes':
                reason.append('absence_anchored_by_one_flanking_gene_only')   # B-rev5-9
            elif r.get('win') and (u['gene_kind'] == 'missing_in_btx623' or v4.get('n_anchor', 0) >= C.V4_MIN_ANCHORS):   # B-rev5-15: v4 window rule (>= 3 anchors)
                lof_les = [dict(type='gene_absent', q=0, event_id='')]; verified_by = 'absence_in_gap_free_syntenic_interval'
            else:
                reason.append('absence_without_anchored_interval')
        elif 'cds' in l:
            allele = None
            if donor:
                # ALLELE hardcoded (B-rev5-1): whole-allele test against the template, all carrier differences applied together
                if a == donor:
                    allele = dict(evaluable=True, lesions=[], issues=[], notes=['donor'])
                else:
                    allele = allele_res[a]
                row['allele_test'] = json.dumps(dict(evaluable=allele['evaluable'], lesions=[{k: v for k, v in x.items() if k != 'edits'} | dict(n_edits=len(x['edits'])) for x in allele['lesions']],
                                                     issues=allele['issues'], notes=allele['notes']), separators=(',', ':'))
                for x in allele['lesions']:
                    if x['type'] == 'start_lost':
                        sa = allele.get('start') or {}   # B-rev7-1: rescue from the carrier's sequence
                        row['start'] = json.dumps(sa, separators=(',', ':'))
                        if sa.get('rescue') in ('rescued_upstream', 'rescued_downstream'):
                            row['rescued_start'] = sa['rescue']; continue   # B-rev8-3a (James): a rescued start is not a lesion (intact if nothing else)
                        if sa.get('rescue') != 'no_rescue':
                            reason.append(f"start_loss_{sa.get('rescue', 'not_assessed')}"); continue
                    # B-rev8-4: small indel = every causal edit of THIS lesion is an indel whose longer side is < 50 nt
                    small = bool(x['edits']) and all(len(e[1]) != len(e[2]) and max(len(e[1]), len(e[2])) < C.B_INSERTION_LOF_NT for e in x['edits'])
                    lof_les.append(dict(type=x['type'], q=x['q'], event_id=','.join(x.get('event_ids', [])), hp='verified_or_not_required', hp_long=None,
                                        n_nonprone=None, indel=x['type'] in ('frameshift', 'insertion_ge50'), small_indel=small))
                sa_ = allele.get('start') or {}
                if sa_.get('rescue') == 'rescued_downstream' and isinstance((sa_.get('downstream') or {}).get('q'), int):
                    q_res = sa_['downstream']['q']
                    up_ = [x for x in lof_les if (x['q'] or 0) < q_res]
                    if up_:
                        row['lesion_upstream_of_rescued_start'] = ','.join(f"{x['type']}@aa{x['q']}" for x in up_)
                    lof_les = [x for x in lof_les if (x['q'] or 0) >= q_res]
                reason.extend(allele['issues'])
                if 'exonwise_read_exons_out_of_order' in allele['issues']:
                    lof_les = []
                if allele.get('all_exons_absent'):
                    lof_les = []; reason = [x for x in reason if not x.startswith('start_loss_')]
                    v4 = r.get('v4_r1') or {}
                    anchored = (v4.get('n_anchor', 0) >= C.V4_MIN_ANCHORS) if u['gene_kind'] == 'btx623_gene' else r.get('interval_basis') == 'both_flanking_genes'
                    lx = (BE.VIDX.get((u['unit_id'], a)) or {}).get('locus_ext') or l
                    if not anchored:
                        reason.append('absence_anchored_by_one_flanking_gene_only')
                    elif ('N' * C.GAP_NRUN) in lx['genomic'].upper():
                        reason.append('absent_gap(B-results-61)')
                    else:
                        lof_les = [dict(type='gene_absent', q=0, event_id='')]; verified_by = 'all_exons_absent_in_anchored_carrier_locus(B-results-61)'
                        row['notes'] += (';' if row['notes'] else '') + 'gene_absent_by_allele_test(B-results-61)'
                if allele.get('assembly_gap_lesions') and not allele['lesions']:
                    reason.append('assembly_gap_in_edit:' + ','.join(allele['assembly_gap_lesions']))
                row['homopolymer_indel_not_scored'] = ','.join(allele.get('homopolymer_indels_not_scored', []))
                row['tandem_anchor_artifact'] = ','.join(allele.get('tandem_anchor_artifact', []))
                row['allele_not_evaluable_cause'] = ('' if allele['evaluable'] else
                                                     BE.FAIL_CAUSE.get((l.get('asm'), l.get('lo')), allele['issues'][0] if allele['issues'] else 'unknown'))
                if not allele['evaluable'] and not ok_intact[a]:
                    reason.append('allele_test_not_evaluable')
                elif not allele['evaluable']:
                    row['notes'] += (';' if row['notes'] else '') + 'allele_test_not_evaluable(intact_by_alignment)'
                    reason = [x for x in reason if x not in allele['issues']]
            if lof_les and not verified_by:
                verified_by = 'whole_allele_vs_donor_' + donor
            # template-relative lesion candidates without an exact verified event
            cand_les = [x for x in cls.get('lesions', []) if x['type'] in BC.LOF_TYPES]
            unmatched = [x for x in cand_les if not any(BE.classification_match(lx['type'], dict(lesions=[x]), lx['q']) for lx in lof_les)]
            if set_aside and fixed:
                # B-rev6-2: descriptive only (was the B-16 LoF path)
                shared = []
                for f in fixed:
                    les0 = f['lesion']
                    near = [x for x in cand_les if x['type'] == les0['type'] and abs(x['q'] - les0['q']) <= 4]
                    if near and same_allele(loci['BTx623'], l, *f['site']):
                        shared.append('%s@aa%d' % (les0['type'], les0['q']))
                row['shares_btx623_A_lesion'] = ','.join(shared) if shared else '0'
            if unmatched and not lof_les:
                reason.append('unverified_lesion:' + ','.join(f"{x['type']}@aa{x['q']}" for x in unmatched))
                if donor is None:
                    reason.append('no_intact_sorghum_donor')
            for x in unver.get(a, []):
                if x['reason'] == 'unverified_local_genomic_event' and x.get('b_class') in BE.LOF_CLASSES and not x.get('hp_not_scored'):   # B-results-3
                    reason.append(f"unverified_exact_event:{x['b_class']}@aa{x.get('q')}")
            if cls.get('issues'):
                reason.extend(cls['issues'])
            # B-results-3 (James 2026-10-26: "it should be intact"): a row whose only lesions were homopolymer indels is
            # intact (flag homopolymer_indel_not_scored). The carrier's template alignment fails the intact test only
            # because of those indels (lesion candidate / short ORF), so those template-alignment reasons are dropped;
            # any other reason (allele-test issue, gap, coverage, start, other unverified events) keeps the row uncertain.
            q_r = (allele or {}).get('donor_rescued_start_q')
            sa_ = (allele or {}).get('start') or {}
            if q_r is None and sa_.get('rescue') == 'rescued_downstream' and isinstance((sa_.get('downstream') or {}).get('q'), int):
                q_r = sa_['downstream']['q']   # B-results-69: the carrier's own downstream rescue
            if allele and (allele.get('homopolymer_indels_not_scored') or allele.get('ghost_lesions') or q_r is not None) and not lof_les and not allele['issues']:
                # B-results-19 (round-4 reviews): only template-alignment lesion candidates tied to a dropped homopolymer
                # lesion (BE.classification_match, existing tolerances) are explained; any other candidate (e.g. an
                # unrelated miniprot stop) keeps its normal effect and the row is not overridden
                # B-results-25: lesions of ghost edits (error-prone-only small indels) are explained the same way, no flag
                hp_les = [dict(type=t.split('@aa')[0], q=int(t.split('@aa')[1])) for t in allele.get('homopolymer_indels_not_scored', []) + allele.get('ghost_lesions', [])
                          if '@aa' in t and t.split('@aa')[1].lstrip('-').isdigit()]
                unexpl = [x for x in cand_les if not any(BE.classification_match(h['type'], dict(lesions=[x]), h['q']) for h in hp_les)]
                # B-results-62: with a donor whose CDS starts at its rescued downstream ATG (q_r), template-alignment candidates
                # wholly upstream of q_r are 5' UTR, not coding; a carrier keeping the rescued ATG may then be intact
                ok_start = (q_r is not None and ((allele.get('start') or {}).get('state') == 'start_ok_at_donor_rescued_ATG' or sa_.get('rescue') in ('rescued_upstream', 'rescued_downstream'))) \
                    or allele.get('start_codon') == 'ATG'   # B-rev7-1: the start seen in the carrier's sequence counts
                if q_r is not None:
                    upc = [x for x in unexpl if x['q'] < q_r]
                    if upc:
                        row['lesion_upstream_of_rescued_start'] = ','.join(filter(None, [row.get('lesion_upstream_of_rescued_start', '')] + [f"{x['type']}@aa{x['q']}" for x in upc]))
                    unexpl = [x for x in unexpl if not (x['q'] < q_r)]
                rest = [x for x in reason if not x.startswith('unverified_lesion:')]
                fails = set(cls.get('intact_fail', [])) | set(strict_fail.get(a, []))
                if not unexpl and not rest and fails <= HP_EXPLAINED_FAILS | ({'start_not_observed'} if ok_start else set()):
                    hp_intact = True; reason = []
        else:
            reason.append(r['status'])
        # gates
        gates = []; removed = []
        if lof_les:
            if u['call_scope'] == 'presence_only':
                gates.append('model_uncertain_presence_only')
            if (u['a_flags'].get('ortholog_set_flag') or ''):
                if u['call_scope'] == 'association_unconfirmed':
                    removed.append('ortholog_set_flag(btx623_unconfirmed)')        # B-rev3-2: column only
                else:
                    gates.append('ortholog_set_flag:' + u['a_flags']['ortholog_set_flag'])
            if a in prone:
                # B-rev7-4 / ALLELE hardcoded: in error-prone assemblies only small-indel lesions (< 50 bp) are gated
                keep_ = [x for x in lof_les if not x.get('small_indel')]
                if len(keep_) < len(lof_les):
                    reason.append('error_prone_assembly_small_indel_lesion:' + ','.join(f"{x['type']}@aa{x['q']}" for x in lof_les if x not in keep_))
                lof_les = keep_
                if not lof_les:
                    gates.append('error_prone_assembly_small_indel')
            if a in tandem_unres:
                gates.append('tandem_ortholog_unresolved')   # B-rev9-7: no call
            # removed gates (B-rev3-3; B-rev3-7): evaluated only to count the calls they would have held back
            cps = r.get('copies', [])
            if any(c['ratio_AS'] >= C.CLOSE_PARALOG_RATIO and not c['tandem'] for c in cps):
                removed.append('paralog_ambiguous_elsewhere')
            comp = [c for c in cps if c['quick_intact'] and (c['tandem'] or c['in_window'])]
            if u['gene_kind'] == 'missing_in_btx623' and copy_thr is not None:
                comp += [c for c in cps if c['quick_intact'] and not (c['tandem'] or c['in_window']) and (c.get('identity') or 0) >= copy_thr]
            if comp:
                removed.append('compensating_intact_copy')
            if r.get('gap_in_gene'):
                gates.append('assembly_gap_in_gene')
            # B-rev5-11: the homopolymer rule is applied per lesion above (unverified lesions are dropped, not the whole row)
            # B-rev5-10: alignment-validity issues gate LoF (chimeric alignment, frame restored only after > 30 nt)
            iss = cls.get('issues', [])
            if any('possible_chimeric_alignment' in x for x in iss):
                gates.append('chimeric_alignment')
            if False:   # B-rev8-2 gate stays off; B-results-96: the > 30 nt rule is the allele test's issue (b_allele), not a gate
                gates.append('frameshift_restored_after_more_than_30nt')
            if all(x.get('indel') and (x.get('hp_long') or 0) >= C.HOMOPOLYMER_RUN and (x.get('n_nonprone') or 0) <= 1 for x in lof_les if x['type'] != 'gene_absent') and any(x['type'] != 'gene_absent' for x in lof_les):
                removed.append('private_homopolymer_indel')
        row['removed_gates_would_fire'] = ','.join(removed)
        # B-results-87c: b04 copy test recorded for every row (the B-77 flag also applies to rows that become LoF by a panel rescue)
        cps_ = r.get('copies', []) or []
        row['intact_copy_in_locus'] = int(any(c['quick_intact'] and (c['tandem'] or c['in_window']) for c in cps_ if isinstance(c, dict)))
        # B-results-30 (James 2026-10-26): homopolymer panel rescue. The dropped homopolymer lesions and their events are kept
        # for b06 design (assays) and b07 (rescue when an assay is supported). eligible = the row would be LoF if they were
        # scored: not set aside, not an error-prone assembly (small-indel gate, B-rev7-4) and no other gate.
        hpl = (allele or {}).get('hp_lesions', []) if 'cds' in l else []
        hp_gates = ((['model_uncertain_presence_only'] if u['call_scope'] == 'presence_only' else []) +
                    (['ortholog_set_flag'] if (u['a_flags'].get('ortholog_set_flag') or '') and u['call_scope'] != 'association_unconfirmed' else []) +
                    (['tandem_ortholog_unresolved'] if a in tandem_unres else []) + (['assembly_gap_in_gene'] if r.get('gap_in_gene') else []) +
                    (['chimeric_alignment'] if any('possible_chimeric_alignment' in x for x in cls.get('issues', [])) else []))
        row['homopolymer_indel_event_ids'] = ','.join(sorted({e for x in hpl for e in x['event_ids']}))
        # B-results-74 (James 2026-10-26): error-prone-only small indels are rescued by a supported panel assay (b07); eligible =
        # not set aside and no gate other than the error-prone small-indel gate (the rescued event is then a normal lesion)
        epl = [x for x in ((allele or {}).get('ghost_lesion_events', []) if 'cds' in l else []) if x['event_ids']]
        # B-results-90: clusters with any subset reading a lesion are rescue candidates; all their subsets' readings are kept
        allc = (allele or {}).get('ghost_combos', []) if 'cds' in l else []
        eclu = [c for c in ((allele or {}).get('ghost_clusters', []) if 'cds' in l else []) if any(x['lesions'] and set(x['events']) <= set(c) for x in allc)]
        ecombo = [x for x in allc if any(set(x['events']) <= set(c) for c in eclu)]
        row['error_prone_indel_event_ids'] = ','.join(sorted({e for c in eclu for e in c}))
        veto = 'exonwise_read_exons_out_of_order' in ((allele or {}).get('issues') or []) or a in tandem_unres   # B-results-81
        # B-results-102: the reading of exactly every b_events cluster (cluster_id) is saved even when no subset reads a lesion
        # (with its issues, e.g. frameshift_restored_after_*); eligibility is unchanged (lesion-bearing clusters only)
        esave = ecombo + [x for x in allc if x.get('cluster_id') and x not in ecombo]
        row['ep_rescue'] = json.dumps(dict(lesions=epl, combos=esave, clusters=eclu, eligible=bool(ecombo) and not set_aside and not hp_gates and not veto),
                                      separators=(',', ':')) if esave else ''
        row['hp_rescue'] = json.dumps(dict(lesions=hpl, eligible=bool(hpl) and not set_aside and a not in prone and not hp_gates and not veto), separators=(',', ':')) if hpl else ''
        if a in tandem_unres and not lof_les:
            reason.append('tandem_ortholog_unresolved')
        if set_aside:
            gates = []; lof_les = []
            status = 'uncertain'; reason = ['set_aside_no_intact_sorghum_allele(B-rev6-2)'] + reason
        elif lof_les and not gates:
            status = 'LoF'
        elif lof_les:
            status = 'uncertain'; reason = ['LoF_evidence_gated:' + ','.join(gates)] + reason
        elif not reason and (ok_intact[a] or hp_intact):
            status = 'intact'
            if u['call_scope'] == 'presence_only':
                status = 'uncertain'; reason = ['model_uncertain_presence_only(intact_ORF_vs_BTx623_model)']
        else:
            if not reason:
                reason = ['consensus_template_not_intact:' + ';'.join(strict_fail.get(a, []))] if u['strict_bar'] and 'cds' in l else (['not_intact:' + ';'.join(cls.get('intact_fail', []))] if 'cds' in l else [r['status']])
            if u['call_scope'] == 'presence_only':
                reason = ['model_uncertain_presence_only'] + reason
        # B-rev8-13: classes reported separately, never counted as uncertain
        row['report_class'] = ('set_aside_no_intact_allele' if set_aside else 'presence_only' if u['call_scope'] == 'presence_only'
                               else 'tandem_unresolved' if a in tandem_unres
                               else 'relocated' if r['status'] == 'absent_present_elsewhere' else '')
        row.setdefault('rescued_start', '')
        # B-results-9 (James 2026-10-26; fix 8): safety net: an LoF lesion with no exact event stays LoF but is flagged
        row['suspicious_no_event'] = int(status == 'LoF' and any(not x['event_id'] for x in lof_les if x['type'] != 'gene_absent'))
        row['downstream_met_keeps_ge70'] = (allele or {}).get('downstream_met_keeps_ge70', '') if status == 'LoF' else ''   # B-results-92 (flag)
        row.update(status=status, status_reason=';'.join(reason), lesion_type=','.join(sorted({x['type'] for x in lof_les})),
                   lesion_positions_aa=','.join(str(x['q']) for x in lof_les), event_ids=','.join(x['event_id'] for x in lof_les if x['event_id']),
                   verified_by=verified_by if lof_les else '', gates=','.join(gates))
        row['A_start_rule_supported'] = int(bool(u['start_rule_supported']))
        tr = r.get('tandem_resolution') or {}
        row['tandem_resolution'] = tr.get('resolution', '')
        if 'similarity_margin_pick_ts' in tr:   # B-rev3-14 attribution: what the old 0.02 margin would have picked
            row['tandem_similarity_margin_would_pick_other_copy'] = int(tr['similarity_margin_pick_ts'] is not None and tr['similarity_margin_pick_ts'] != r.get('ts'))
            row['tandem_similarity_margin_unresolved'] = int(tr['similarity_margin_pick_ts'] is None)
        row['template_basis'] = u['template_basis']; row['product'] = u['product']; row['template_member'] = u.get('template_member', '')
        if u['gene'] in ('Sobic.001G398100', 'Sobic.004G280800', 'Sobic.002G076600'):
            row['native_prot'] = r.get('native_prot', '')
        if r['status'] == 'absent' and r.get('best_elsewhere'):
            row['best_elsewhere'] = json.dumps(r['best_elsewhere'], separators=(',', ':'))
        out_rows.append(row)
    # B-rev10-9: flag (no gate) units whose only intact cultivated or wild bicolor allele is the donor itself (near-fixed
    # disruption); reported beside the segregating LoF
    ib = sorted(r['assembly'] for r in out_rows if r['status'] == 'intact' and r['taxon_group'] in ('cultivated', 'wild_weedy_bicolor'))
    single = int(bool(donor) and ib == [donor])
    for r in out_rows:
        r['single_intact_allele'] = single
    # B-rev6-6 (James, final design): one-sided whole-gene absence assay. Carriers = assemblies called absent (LoF gene_absent),
    # noncarriers = assemblies called intact. One GENE window per distinct intact allele (that assembly's own gene span, first to
    # last coding base, CDS plus introns, forward strand); the panel step builds the marker k-mers and the null (b_absence.py)
    absent_rows = [r for r in out_rows if r['status'] == 'LoF' and r['lesion_type'] == 'gene_absent']
    intact_asm = [r['assembly'] for r in out_rows if r['status'] == 'intact' and loci[r['assembly']].get('cds_coords')]
    import zlib as _z
    control = (not absent_rows and len(intact_asm) == len(asm) and u['call_scope'] == 'lof_calls'
               and _z.crc32(u['unit_id'].encode()) % C.B_ABS_CONTROL_EVERY == 0)   # B-rev8-15: negative control (intact in all assemblies)
    # B-results-98 (James 2026-10-27, final B run; B saves everything C could need): absence markers also for every unit with
    # an absent-type presence call (C.B_ABSENT_LIKE) in any assembly but no LoF gene_absent row: type gene_absent_candidate,
    # carriers = those assemblies (C decides whether and how they are used; never in the current matrices)
    absent_like = sorted(r['assembly'] for r in out_rows if r['presence'] in C.B_ABSENT_LIKE)
    candidate = not absent_rows and not control and bool(absent_like)
    if (absent_rows or control or candidate) and intact_asm:
        from common import stable_id
        alleles = collections.defaultdict(list); utr_used = 0
        for a in intact_asm:
            seq_ = marker_region(u, loci, donor, a)
            if seq_ is None:
                l = loci[a]; runs = BE.coding_runs(l); g0 = min(x[0] for x in runs); g1 = max(x[1] for x in runs)
                seq_ = l['genomic'][g0 - l['lo']:g1 - l['lo']]
            else:
                utr_used += 1
            alleles[seq_].append(a)
        eid = stable_id(u['unit_id'] + ':ABS', sorted(min(v) for v in alleles.values()))
        car = sorted(r['assembly'] for r in absent_rows) if not candidate else sorted(set(absent_like) - set(intact_asm)); non = sorted(intact_asm)
        assert not set(car) & set(non), (u['unit_id'], 'absence carriers and noncarriers overlap')   # B-results-103
        typ = 'gene_absent_candidate' if candidate else 'gene_absent_control' if control else 'gene_absent'
        events.append(dict(event_id=eid, unit=u['unit_id'], gene=u['unit_id'], reference=u['unit_id'], donor=donor or '', chr='', strand='',
                           pos0=0, ref='', alt='', q=0, type=typ, b_class='gene_absent_candidate' if candidate else 'gene_absent', functional_category='B_LoF_class',
                           functional_consequence='gene_absent', molecular_operation='gene_absent', is_indel=False, large_insertion=False,
                           homopolymer_status='not_applicable', hp_long=None, flags=['one_sided_gene_kmer_assay'], carriers=car, noncarriers=non,
                           uncertain=sorted(set(asm) - set(car) - set(non)), n_carriers=len(car), n_carriers_nonprone=len(set(car) - prone),
                           consequence_id=eid, component_id=eid, reflected_in_alignment=[], n_intact_alleles=len(alleles),
                           marker_region='start_stop_plus_utr' if utr_used else 'start_stop', n_alleles_with_utr=utr_used))
        for j_, (seq, aa) in enumerate(sorted(alleles.items(), key=lambda kv: min(kv[1]))):
            windows.append(dict(event_id=eid, role='GENE', site=f'A{j_}', assembly=min(aa), assemblies=sorted(aa), seq=seq))
        for r in absent_rows:
            r['event_ids'] = eid
    dco = {}
    if donor:   # B-results-58: donor coordinates for the results' unit_coordinates.tsv
        dl = loci[donor]; runs = BE.coding_runs(dl)
        dco = dict(donor_chr=dl['chr'], donor_strand=dl['strand'], donor_cds_start0=min(x[0] for x in runs), donor_cds_end0=max(x[1] for x in runs),
                   donor_coding_exons=[list(x) for x in runs])
    # B-results-103: a unit with an absence / absent-type call but no intact assembly with a CDS has no allele to take markers from
    meta = dict(unit=u['unit_id'], donor=donor or '', n_donor_candidates=len(cand), n_events=len(events), **dco,
                absence_markers_unavailable=int(bool(absent_rows or absent_like) and not intact_asm),
                btx623_reference_lesions=[dict(type=x['type'], q=x['q'], gpos=x['gpos']) for x in btx_les],
                fixed_lesions=[dict(lesion=dict(type=f['lesion']['type'], q=f['lesion']['q'], gpos=f['lesion']['gpos']), site=f['site']) for f in fixed])
    return out_rows, events, windows, unresolved, meta

# Production features (C, D12, D13, D14, ALLELE, DONORID, HITCHOICE) are hardcoded; B_FEATURES toggle removed.

def install_alignment_memo():
    """B-perf-1: exact per-unit memoization of sequence.alignment (pure function of its arguments); results are
    deep-copied so no caller can mutate a cached value. Also counts real alignments for the runtime guard (B-rev3-C)."""
    import copy, sequence, events as V5E, reconstruction, b_events
    orig = sequence.alignment
    state = dict(memo={}, calls=0, real=0, seconds=0.0)
    def memo_alignment(ref, alt, max_distance=None, affine=False):
        state['calls'] += 1
        k = (ref, alt, max_distance, affine)
        if k not in state['memo']:
            t = time.time(); state['memo'][k] = orig(ref, alt, max_distance, affine); state['seconds'] += time.time() - t; state['real'] += 1
        return copy.deepcopy(state['memo'][k])
    for mod in (sequence, V5E, reconstruction, b_events, sys.modules[__name__]):
        mod.alignment = memo_alignment
    return state

def main(run, shard, shards, units=None, tag='calls', plan=None):
    require_compute()
    run = C.output(run)
    asm = C.assemblies()
    prone, qc = prone_set(asm)
    tax = taxonomy()
    T = json.load(gzip.open(run / 'templates/templates.json.gz'))['units']
    dbs = {a: sqlite3.connect(f'file:{run}/loci/{a}.sqlite?mode=ro', uri=True) for a in asm}
    out = C.output(run / tag); out.mkdir(parents=True, exist_ok=True)
    paths = {k: out / f'{k}.{shard:03d}.jsonl.gz' for k in ('calls', 'events', 'windows', 'unresolved', 'meta')}
    import b_stage
    extra = [out / f'timing.{shard:03d}.tsv', out / f'runtime_guard.{shard:03d}.tsv']
    b_stage.guard(out / f'done.{shard:03d}', list(paths.values()) + extra + [b_stage.atomic(p) for p in list(paths.values()) + extra])   # B-rev9-2
    mine = None
    if plan:
        mine = set(json.load(open(plan))['shards'][shard])   # B-perf-3: cost-balanced deterministic plan
    memo = install_alignment_memo()
    import b_genome_access as GA
    BE.FETCH = GA.fetch   # B-rev10-6: window extension when a flank has no shared single-copy 31-mer
    fh = {k: gzip.open(b_stage.atomic(p), 'wt') for k, p in paths.items()}
    timing = open(b_stage.atomic(out / f'timing.{shard:03d}.tsv'), 'w'); timing.write('unit\tseconds\talignment_calls\tdistinct_alignments\talignment_seconds\tn_events\n')
    guard = open(b_stage.atomic(out / f'runtime_guard.{shard:03d}.tsv'), 'w'); guard.write('unit\tseconds\tdistinct_alignments\treason\n')
    for i, u in enumerate(T):
        if mine is not None:
            if u['unit_id'] not in mine:
                continue
        elif i % shards != shard or (units and u['unit_id'] not in units):
            continue
        t0 = time.time(); memo['memo'].clear(); memo.update(calls=0, real=0, seconds=0.0); BE.VIDX.clear(); BE.FAIL_CAUSE.clear()
        loci = load(dbs, u['unit_id'])
        rows, events, windows, unresolved, meta = call_unit(u, loci, asm, prone, tax)
        for k, items in (('calls', rows), ('events', events), ('windows', windows), ('unresolved', unresolved), ('meta', [meta])):
            for x in items:
                fh[k].write(json.dumps(x, separators=(',', ':')) + '\n')
        dt = time.time() - t0
        timing.write(f"{u['unit_id']}\t{dt:.2f}\t{memo['calls']}\t{memo['real']}\t{memo['seconds']:.2f}\t{len(events)}\n")
        if memo['real'] > C.B_GUARD_ALIGNMENTS or dt > C.B_GUARD_SECONDS:
            guard.write(f"{u['unit_id']}\t{dt:.2f}\t{memo['real']}\tREPORT_only(>{C.B_GUARD_ALIGNMENTS}_alignments_or_>{C.B_GUARD_SECONDS}s)\n")
        print(u['unit_id'], meta['donor'], len(events), collections.Counter(r['status'] for r in rows), f'{dt:.1f}s', flush=True)
    for f in fh.values():
        f.close()
    timing.close(); guard.close()
    for p in list(paths.values()) + extra:
        os.replace(b_stage.atomic(p), p)
    b_stage.finish(out / f'done.{shard:03d}', json.dumps(dict(rule_version=C.B_RULE_VERSION, prone=sorted(prone), qc=qc)) + '\n')

if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('run'); p.add_argument('--shard', type=int, default=0); p.add_argument('--shards', type=int, default=1)
    p.add_argument('--units', help='comma-separated unit ids (testing only)'); p.add_argument('--tag', default='calls'); p.add_argument('--plan')
    a = p.parse_args(); main(a.run, a.shard, a.shards, set(a.units.split(',')) if a.units else None, a.tag, a.plan)
