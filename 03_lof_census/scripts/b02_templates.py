#!/usr/bin/env python3
"""Build Workflow B templates from Workflow A (read-only) for the pilot set.

One template unit per gene (role 'primary') plus a 'shared' unit for
model_uncertain genes with shared_ancestral_model set. SPEC_B 'Which genes B tests':
  matches          -> BTx623 v5.1 primary model, or A corrected model if btx623_annotation_corrected=yes
  disrupted        -> A consensus CDS (outgroup anchored); strict evidence bar
  model_uncertain  -> BTx623 model, presence/absence only; + shared unit = A consensus CDS (strict bar)
  missing_in_btx623-> A outgroup-anchored consensus CDS (strict bar), assembly-level calls only
Writes work/templates/templates.json.gz, templates.faa (miniprot queries) and template_summary.tsv.
"""
import collections
import csv
import gzip
import json
import statistics
import sys
from pathlib import Path
import config as C
from b00_verify_A import verify
from b_classify import ANNOTATED_TEMPLATE_SOURCES, annotated_splice_pair
from common import write_tsv
import lofcore as L
from sequence import alignment

A = C.A_LOCAL
SPECIES = ['Zmays', 'Msinensis', 'Sviridis', 'Phallii', 'Ufusca', 'Pvaginatum', 'Claxum', 'Osativa']

def tsv(path):
    return list(csv.DictReader(open(path), delimiter='\t'))

def protein_identity(a, b):
    """v5.4 prepare.protein_identity (identical mapped residues / shorter length)."""
    aln = alignment(a, b)
    return sum(a[i] == b[j] for i, j in aln['mapping'].items()) / max(1, min(len(a), len(b)))

def translate_cds(cds):
    p = L.tr(cds)
    if p.endswith('*'):
        p = p[:-1]
    return p

def structure_from_genomic(cds_exons, strand):
    """Transcript-order exons -> CDS intervals and intron positions (cds nt after which each intron lies)."""
    ex = sorted(cds_exons)
    if strand == '-':
        ex = ex[::-1]
    out_ex, introns, cum = [], [], 0
    for i, (a, b) in enumerate(ex):
        n = b - a + 1
        out_ex.append(dict(gstart=a, gend=b, cds0=cum, cds1=cum + n))
        cum += n
        if i + 1 < len(ex):
            nx = ex[i + 1]
            iv = (b + 1, nx[0] - 1) if strand == '+' else (nx[1] + 1, a - 1)
            introns.append(dict(cds_pos=cum, gstart=iv[0], gend=iv[1], length=iv[1] - iv[0] + 1))
    return out_ex, introns, cum

def main(genes_file=None, outdir=None, a_dir=None):
    A = Path(a_dir).resolve() if a_dir else C.A_LOCAL
    A_ok = verify(A, full=True)
    pilot = tsv(genes_file or C.ROOT / 'pilot/pilot_genes.tsv')
    _stops = {'TAA', 'TAG', 'TGA'}
    def qc_clean(s):
        return s[:3] == 'ATG' and len(s) % 3 == 0 and s[-3:] in _stops and not any(s[i:i + 3] in _stops for i in range(0, len(s) - 3, 3))
    def eligible_unconfirmed(r, cds_map):
        if r['btx623_model_status'] != 'model_uncertain' or r['shared_ancestral_model']:
            return False
        if r['status_reason'].startswith('mixed_or_low_identity_orthologs(frac_aligned=0.00'):
            return False
        f = A / 'ortholog_alignments' / f"{r['gene']}.miniprot_to_btx623.tsv"
        n = sum(1 for _ in open(f)) - 1 if f.is_file() else 0
        return n >= 1 and qc_clean(cds_map.get(r['gene'], ''))
    st = {r['gene']: r for r in tsv(A / 'ancestral_structure.tsv')}
    sup = {r['gene']: r for r in tsv(A / 'gene_support.tsv')}
    am = collections.defaultdict(list)
    for r in tsv(A / 'ancestral_model.tsv'):
        am[r['gene']].append(r)
    proj = collections.defaultdict(list)
    for r in tsv(A / 'btx623_projection.tsv'):
        proj[r['gene']].append(r)
    mam = collections.defaultdict(list)
    for r in tsv(A / 'outgroup_anchored_missing_in_btx623_ancestral_model.tsv'):
        mam[r['gene']].append(r)
    miss = {r['model_id']: r for r in tsv(A / 'outgroup_anchored_missing_in_btx623.tsv')}
    cons = L.readfa(str(A / 'ancestral_consensus_cds.fa'))
    cons = {k.replace('_anc', ''): v for k, v in cons.items()}
    mcons = {k.replace('_anc', ''): v for k, v in L.readfa(str(A / 'outgroup_anchored_missing_in_btx623_consensus_cds.fa')).items()}
    corr = {k.split('.cv6corrected')[0]: v for k, v in L.readfa(str(A / 'btx623_corrected_models_cds.fa')).items()}
    corr_gff = collections.defaultdict(list)
    for line in open(A / 'btx623_corrected_models.gff3'):
        t = line.rstrip('\n').split('\t')
        if len(t) == 9 and t[2] == 'CDS':
            g = t[8].split('Parent=')[1].split('.cv6corrected')[0]
            corr_gff[g].append((t[0], int(t[3]), int(t[4]), t[6]))
    models = {r['gene']: r for r in tsv(C.A_DATA_LOCAL / 'Sbicolor.models.tsv')}
    btx_cds = L.readfa(str(C.A_DATA_LOCAL / 'Sbicolor.cds.fa'))
    v5prot = L.readfa(str(C.V5_LOCAL / 'ref/btx623_primary.faa'))
    og_models = {}
    for sp in SPECIES:
        for r in tsv(C.A_DATA_LOCAL / f'{sp}.models.tsv'):
            og_models[(sp, r['gene'])] = r
            og_models[(sp, r['transcript'])] = r
    _ogc = {}
    def og_cds(sp):
        if sp not in _ogc:
            _ogc[sp] = L.readfa(str(C.A_DATA_LOCAL / f'{sp}.cds.fa'))
        return _ogc[sp]
    print('loading BTx623 genome', file=sys.stderr)
    G = L.readfa(str(C.A_DATA_LOCAL.parent / 'raw/sorghum/Sbicolor_730_v5.0.fa'))

    def outgroup_identity(name, protein, missing=False):
        """Strict-bar identity threshold (B-14).

        Primary basis: median of A's outgroup-protein miniprot Identity values at the
        BTx623 (or projected) locus; compared later with the assembly's miniprot
        Identity for the consensus protein. Fallback when A has no at-locus alignment
        (absent from BTx623): median pairwise v5.4 protein identity among A's outgroup
        sequences; compared with the assembly ORF's protein identity to the consensus.
        """
        sub = A / 'ortholog_alignments' / ('outgroup_anchored' if missing else '')
        path = sub / f'{name}.miniprot_to_btx623.tsv'
        vals = []
        if path.is_file():
            vals = [dict(seq=r['query'], identity=float(r['identity'])) for r in csv.DictReader(open(path), delimiter='\t') if r['identity']]
        if vals:
            return dict(basis='A_miniprot_identity_at_btx623_locus', values=vals, median=statistics.median(v['identity'] for v in vals))
        seqs = []
        pf = sub / f'{name}.prot.fa'
        if pf.is_file():
            seqs = [s.replace('-', '').replace('*', '') for s in L.readfa(str(pf)).values()]
            seqs = [s for s in seqs if s]
        pair = [protein_identity(seqs[i], seqs[j]) for i in range(len(seqs)) for j in range(i + 1, len(seqs))]
        if pair:
            return dict(basis='outgroup_pairwise_protein_identity', values=[round(x, 4) for x in pair], median=statistics.median(pair))
        return dict(basis='none', values=[], median=None)

    def outgroup_utr_len(orthologs):
        best = []
        for sp, gid in orthologs:
            m = og_models.get((sp, gid))
            if m and m['cds_tx_offset'] not in ('', '.'):
                best.append((int(m['cds_tx_offset']), sp + ':' + gid))
        return max(best) if best else (0, '')

    def btx_utr_segments(model, cds_start_g, strand):
        """5' UTR exon pieces of the BTx623 primary transcript upstream of cds_start_g (genomic, transcript order)."""
        ex = sorted(tuple(map(int, x.split('-'))) for x in model['exons'].split(','))
        segs = []
        if strand == '+':
            for a, b in ex:
                if a >= cds_start_g:
                    break
                segs.append((a, min(b, cds_start_g - 1)))
            inside = any(a <= cds_start_g <= b for a, b in ex)
        else:
            for a, b in ex[::-1]:
                if b <= cds_start_g:
                    break
                segs.append((max(a, cds_start_g + 1), b))
            inside = any(a <= cds_start_g <= b for a, b in ex)
        if not inside:
            return [], 'cds_start_outside_btx623_transcript'
        out = []
        for a, b in segs:
            s = G[model['chr']][a - 1:b]
            out.append(dict(chr=model['chr'], start=a, end=b, strand=strand, seq=s if strand == '+' else L.rc(s)))
        return out, 'btx623_primary_transcript'

    def anc_struct(rows, cds):
        ex, introns = [], []
        for r in rows:
            if r['type'] == 'exon' and r['consensus'] == '1':
                ex.append(dict(feature=r['feature'], cds0=int(r['cons_cds_start']) - 1, cds1=int(r['cons_cds_end']),
                               rule_supported=r['deficiency_callable'] == '1'))
            if r['type'] == 'intron' and r['consensus'] == '1':
                introns.append(dict(feature=r['feature'], cds_pos=int(r['cons_cds_start']), rule_supported=r['deficiency_callable'] == '1',
                                    outgroup_dinucs=r['outgroup_splice_dinucs']))
        start = [r for r in rows if r['type'] == 'start_codon']
        extra = sorted({int(r['cons_cds_start']) // 3 for r in rows if r['type'] == 'intron' and r['consensus'] != '1' and r['cons_cds_start']})
        return sorted(ex, key=lambda x: x['cds0']), sorted(introns, key=lambda x: x['cds_pos']), bool(start and start[0]['deficiency_callable'] == '1'), extra

    units, faa, summary = [], [], []
    for p in pilot:
        if p['kind'] == 'btx623_baseline':
            # BL-1/BL-2 (James 2026-10-28): template = the gene's BTx623 v5.1 primary model, no Workflow A information
            # (no A flags, no outgroup bar); every model intron, exon and the start count as rule-supported.
            # SS-3: a model that is not a QC-clean ORF is set aside (not tested).
            g = p['id']; s = sup[g]
            if s['btx623_model_qc_intact'] != '1':
                summary.append(dict(unit_id='', gene=g, role='', call_scope='set_aside_btx623_model_not_qc_intact')); continue
            model = models[g]; cds = btx_cds[g]
            locus = dict(chr=s['chr'], start=int(s['start']), end=int(s['end']), strand=s['strand'])
            exs, ints, n = structure_from_genomic([tuple(map(int, x.split('-'))) for x in model['cds_exons'].split(',')], locus['strand'])
            if n != len(cds):
                raise ValueError(f'{g} btx623_baseline: CDS length {len(cds)} != exon sum {n}')
            for x in exs + ints:
                x['rule_supported'] = True; x['feature'] = ''
            segs, why = btx_utr_segments(model, exs[0]['gstart'] if locus['strand'] == '+' else exs[0]['gend'], locus['strand'])
            spl = sum(len(x['seq']) for x in segs)
            units.append(dict(unit_id=g + '#primary', gene=g, role='primary', gene_kind='btx623_gene', a_status='btx623_baseline',
                              call_scope='lof_calls', template_source='btx623_model', strict_bar=False, cds=cds, exons=exs, introns=ints,
                              start_rule_supported=True, utr=dict(segments=segs, spliced_len=spl, target_len=max(C.B_START_UTR_FLOOR, spl), structure=why),
                              btx623_locus=locus, a_flags={}, btx623_model_cds_exons=model['cds_exons']))
            continue
        if p['kind'] == 'not_in_A':
            summary.append(dict(unit_id='', gene=p['id'], role='', call_scope='not_tested_no_A_row'))
            continue
        if p['kind'] == 'missing_in_btx623' and p['id'] not in mcons:
            # B-rev2-2a: A gives no consensus for not_qualifying / absent_in_Andropogoneae_too rows; use one intact
            # outgroup member's own annotated CDS (Andropogoneae first), association-only, no rule-supported features
            g = p['id']; m = miss[g]
            mem = [x.split(':') for x in m['members'].split(';') if x.count(':') >= 2]
            order = {sp: i for i, sp in enumerate(['Msinensis', 'Zmays', 'Sviridis', 'Phallii', 'Ufusca', 'Pvaginatum', 'Claxum', 'Osativa'])}
            mem = sorted([x for x in mem if x[2] == 'intact' and x[0] in order], key=lambda x: (order[x[0]], x[1]))
            pick = None
            for sp, gid, _ in mem:
                mm = og_models.get((sp, gid))
                cs = og_cds(sp).get(gid)
                if mm and cs and L.tr(cs).rstrip('*').find('*') < 0 and len(cs) % 3 == 0:
                    pick = (sp, gid, mm, cs); break
            if pick is None:
                summary.append(dict(unit_id='', gene=g, role='', call_scope='not_tested_no_A_consensus_and_no_clean_outgroup_member'))
                continue
            sp, gid, mm, cs = pick
            cex = [tuple(map(int, x.split('-'))) for x in mm['cds_exons'].split(',')]
            exs, ints, n = structure_from_genomic(cex, mm['strand'])
            if n != len(cs):
                summary.append(dict(unit_id='', gene=g, role='', call_scope='not_tested_outgroup_member_structure_mismatch')); continue
            for i in ints:
                i['rule_supported'] = False; i['feature'] = ''
            for e in exs:
                e['rule_supported'] = False; e['feature'] = ''
            units.append(dict(unit_id=g + '#primary', gene=g, role='primary', gene_kind='missing_in_btx623', a_status=m['category'],
                              call_scope='missing_assembly_only', template_source='outgroup_single_ortholog', strict_bar=True, cds=cs,
                              exons=exs, introns=ints, start_rule_supported=False, extra_intron_q=[],
                              utr=dict(segments=[], target_len=max(C.B_START_UTR_FLOOR, int(mm['cds_tx_offset'] or 0)), outgroup_utr_len=int(mm['cds_tx_offset'] or 0),
                                       outgroup_utr_source=sp + ':' + gid, structure='unspliced_genomic_upstream(no_BTx623_locus)'),
                              btx623_locus=None, template_member=sp + ':' + gid,
                              missing=dict(proj_chr=m['proj_chr'], proj_start=m['proj_start'], proj_end=m['proj_end'], left_flank_gene=m['left_flank_gene'],
                                           right_flank_gene=m['right_flank_gene'], relocated_copy_candidate=m['relocated_copy_candidate'],
                                           best_btx623_hit=m['best_btx623_hit'], best_btx623_hit_loc=m['best_btx623_hit_loc'], flags=m['flags']),
                              a_flags=dict(ortholog_set_flag='', relocated_copy_candidate=m['relocated_copy_candidate'], category=m['category'])))
            continue
        if p['kind'] == 'missing_in_btx623':
            g = p['id']; m = miss[g]; cds = mcons[g]
            ex, introns, start_rs, extra_q = anc_struct(mam[g], cds)
            orth = [(x.split(':')[0], x.split(':')[1]) for x in m['members'].split(';') if x.count(':') >= 2]
            ul = outgroup_utr_len(orth)
            prot = translate_cds(cds)
            oi = outgroup_identity(g, prot, missing=True)
            u = dict(unit_id=g + '#primary', gene=g, role='primary', gene_kind='missing_in_btx623', a_status=m['category'],
                     call_scope='missing_assembly_only', template_source='a_missing_consensus', strict_bar=True, cds=cds,
                     exons=ex, introns=introns, start_rule_supported=start_rs, extra_intron_q=extra_q,
                     utr=dict(segments=[], target_len=max(C.B_START_UTR_FLOOR, ul[0]), outgroup_utr_len=ul[0], outgroup_utr_source=ul[1],
                              structure='unspliced_genomic_upstream(no_BTx623_locus)'),
                     btx623_locus=None, missing=dict(proj_chr=m['proj_chr'], proj_start=m['proj_start'], proj_end=m['proj_end'],
                                                     left_flank_gene=m['left_flank_gene'], right_flank_gene=m['right_flank_gene'],
                                                     relocated_copy_candidate=m['relocated_copy_candidate'], best_btx623_hit=m['best_btx623_hit'],
                                                     best_btx623_hit_loc=m['best_btx623_hit_loc'], flags=m['flags']),
                     a_flags=dict(ortholog_set_flag='', relocated_copy_candidate=m['relocated_copy_candidate'], category=m['category']),
                     outgroup_identity=oi, median_outgroup_identity=oi['median'], identity_basis=oi['basis'])
            units.append(u)
            continue
        g = p['id']; a = st[g]; s = sup[g]; status = a['btx623_model_status']
        flags = {k: a.get(k, '') for k in ('ortholog_set_flag', 'shared_ancestral_model', 'shared_model_flag', 'break_local_identity',
                                           'threshold_only_with_rice', 'same_lesion_as', 'override_n_species', 'override_min_identity',
                                           'corrected_identical_to_v51', 'btx623_annotation_corrected', 'lesion_type', 'break_position_frac',
                                           'status_reason', 'model_vs_consensus_identity', 'transcript_override_structure', 'consensus_cds_intact',
                                           'ancestral_prot_len', 'btx623_model_prot_len', 'missing_aa', 'paralog_window_test',
                                           'b_template_usable', 'b_template_source', 'b_template_reason')}
        flags['tier'] = a.get('tier') or s.get('tier', '')
        flags['rice'] = a.get('rice') or s.get('rice', '')
        locus = dict(chr=s['chr'], start=int(s['start']), end=int(s['end']), strand=s['strand'])
        model = models[g]
        orth = []
        for sp in SPECIES:
            for x in (s.get(sp + '_orthologs') or '').split(','):
                if x.strip():
                    orth.append((sp, x.strip()))
        # Rule-supported ancestral features placed in BTx623 coordinates.
        amf = {r['feature']: r for r in am[g]}
        placed_introns, placed_exons = [], []
        for r in proj[g]:
            ar = amf.get(r['feature'])
            if not ar or ar['consensus'] != '1' or r['deficiency_callable'] != '1' or not r['start']:
                continue
            if r['type'] == 'intron' and r['status'] in ('placed', 'placed_defective'):
                placed_introns.append((int(r['start']), int(r['end']), r['feature']))
            if r['type'] == 'exon' and r['status'] in ('placed', 'placed_defective'):
                placed_exons.append((int(r['start']), int(r['end']), r['feature']))
        start_proj = [r for r in proj[g] if r['type'] == 'start_codon']
        start_proj = start_proj[0] if start_proj else None

        def btx_template(cds, cds_exons, source):
            exs, ints, n = structure_from_genomic(cds_exons, locus['strand'])
            if n != len(cds):
                raise ValueError(f'{g} {source}: CDS length {len(cds)} != exon sum {n}')
            for i in ints:
                hit = [f for a0, b0, f in placed_introns if abs(a0 - i['gstart']) <= 3 and abs(b0 - i['gend']) <= 3]
                i['rule_supported'] = bool(hit); i['feature'] = hit[0] if hit else ''
            for e in exs:
                # B-rev5-6: rule-supported exon = >=50% reciprocal overlap with a placed rule-supported ancestral exon
                hit = [f for a0, b0, f in placed_exons
                       if (min(b0, e['gend']) - max(a0, e['gstart']) + 1) >= C.B_EXON_RECIPROCAL_OVERLAP * max(b0 - a0 + 1, e['gend'] - e['gstart'] + 1)]
                e['rule_supported'] = bool(hit); e['feature'] = ','.join(hit)
            cds_start_g = exs[0]['gstart'] if locus['strand'] == '+' else exs[0]['gend']
            srs = bool(start_proj and start_proj['deficiency_callable'] == '1' and start_proj['status'] in ('placed', 'placed_defective')
                       and start_proj['start'] and (int(start_proj['start']) == cds_start_g or int(start_proj['end']) == cds_start_g))
            segs, why = btx_utr_segments(model, cds_start_g, locus['strand'])
            spl = sum(len(x['seq']) for x in segs)
            utr = dict(segments=segs, spliced_len=spl, target_len=max(C.B_START_UTR_FLOOR, spl), structure=why)
            return exs, ints, srs, utr

        def make(role, scope, source, cds, exs, ints, srs, utr, strict):
            prot = translate_cds(cds)
            u = dict(unit_id=f'{g}#{role}', gene=g, role=role, gene_kind='btx623_gene', a_status=status, call_scope=scope,
                     template_source=source, strict_bar=strict, cds=cds, exons=exs, introns=ints, start_rule_supported=srs, utr=utr,
                     btx623_locus=locus, a_flags=flags, btx623_model_cds_exons=model['cds_exons'])
            if strict:
                oi = outgroup_identity(g, prot)
                u.update(outgroup_identity=oi, median_outgroup_identity=oi['median'], identity_basis=oi['basis'])
            units.append(u)

        has_v39_contract = 'b_template_source' in a
        usable_flag = str(a.get('b_template_usable', '')).strip().lower() == 'true'
        if status == 'matches' and a['btx623_annotation_corrected'] == 'yes':
            rows = corr_gff[g]
            exs, ints, srs, utr = btx_template(corr[g], [(x[1], x[2]) for x in rows], 'corrected')
            scope = 'lof_calls' if (not has_v39_contract or usable_flag) else 'presence_only'
            make('primary', scope, 'a_corrected_model', corr[g], exs, ints, srs, utr, False)
        elif status in ('matches', 'model_uncertain'):
            cds = btx_cds[g]
            cex = [tuple(map(int, x.split('-'))) for x in model['cds_exons'].split(',')]
            exs, ints, srs, utr = btx_template(cds, cex, 'btx623')
            if translate_cds(cds) != v5prot.get(g, translate_cds(cds)).rstrip('*'):
                raise ValueError(f'{g}: BTx623 CDS translation differs from v5.4 primary protein')
            if has_v39_contract:
                # Track A v3.9 decoupled contract: honor b_template_usable directly for both matches and model_uncertain
                # (gates out the 18 QC-failed non-corrected matches while keeping all clean intact andropogoneae_only,
                # F3'H, panicoid_non_andropogoneae, shared-model matches, and high-identity model_uncertain templates).
                scope = 'lof_calls' if usable_flag else ('association_unconfirmed' if eligible_unconfirmed(a, btx_cds) else 'presence_only')
            else:
                usable_uncertain = (status == 'model_uncertain' and usable_flag)
                scope = 'lof_calls' if (status == 'matches' or usable_uncertain) else ('association_unconfirmed' if eligible_unconfirmed(a, btx_cds) else 'presence_only')
            make('primary', scope, 'btx623_model', cds, exs, ints, srs, utr, False)
        if status == 'disrupted' or (status == 'model_uncertain' and a['shared_ancestral_model']):
            cds = cons[g]
            exs, ints, srs, extra_q = anc_struct(am[g], cds)
            ul = outgroup_utr_len(orth)
            segs, why = [], 'unspliced_genomic_upstream(ancestral_START_not_placed_in_BTx623_transcript)'
            if start_proj and start_proj['status'] in ('placed', 'placed_defective') and start_proj['start']:
                sg = int(start_proj['start']) if locus['strand'] == '+' else int(start_proj['end'])
                segs, why0 = btx_utr_segments(model, sg, locus['strand'])
                if segs:
                    why = 'btx623_transcript_exons_upstream_of_placed_ancestral_START'
            spl = sum(len(x['seq']) for x in segs)
            utr = dict(segments=segs, spliced_len=spl, target_len=max(C.B_START_UTR_FLOOR, ul[0], spl), outgroup_utr_len=ul[0],
                       outgroup_utr_source=ul[1], structure=why)
            role = 'primary' if status == 'disrupted' else 'shared'
            scope = 'lof_calls' if status == 'disrupted' else 'shared_model_flagged'
            make(role, scope, 'a_consensus', cds, exs, ints, srs, utr, True)
            units[-1]['extra_intron_q'] = extra_q
    for u in units:
        u['protein'] = translate_cds(u['cds'])
        if u['template_source'] in ('a_consensus', 'a_missing_consensus', 'outgroup_single_ortholog'):
            # B-rev3-5: flat 210 nt of unspliced genomic sequence upstream of the ancestral start; no outgroup UTRs
            u['utr'] = dict(segments=[], target_len=C.B_START_UTR_FLOOR, structure='flat_210nt_unspliced_genomic_upstream(rev3)',
                            superseded_rev2=dict((k, v) for k, v in u['utr'].items() if k != 'segments'))
        u['template_basis'] = {'lof_calls': {'btx623_model': 'A_matches_btx623_model', 'a_corrected_model': 'A_corrected_model', 'a_consensus': 'A_disrupted_consensus'}.get(u['template_source']),
                               'association_unconfirmed': 'btx623_unconfirmed', 'presence_only': 'btx623_model_presence_only',
                               'shared_model_flagged': 'shared_model_consensus', 'missing_assembly_only': 'A_missing_in_btx623_consensus'}[u['call_scope']]
        if u['template_source'] == 'outgroup_single_ortholog':
            u['template_basis'] = 'missing_no_A_consensus_single_outgroup_ortholog'
        if u['a_status'] == 'btx623_baseline':
            u['template_basis'] = 'btx623_baseline'
        u['product'] = {'lof_calls': 'headline+association', 'missing_assembly_only': 'headline+association(assembly_only)',
                        'association_unconfirmed': 'association_only', 'shared_model_flagged': 'association_only', 'presence_only': 'none(presence_only)'}[u['call_scope']]
        if u['template_source'] == 'outgroup_single_ortholog':
            u['product'] = 'association_only(assembly_only,no_A_consensus)'
        u['qlen'] = len(u['protein'])
        u['starts_M'] = u['protein'][:1] == 'M'
        u['template_internal_stop'] = '*' in u['protein']
        u['template_has_stop'] = L.tr(u['cds'][-3:]) == '*'
        for i in u['introns']:
            i['q'] = i['cds_pos'] // 3; i['phase'] = i['cds_pos'] % 3
            if u['template_source'] in ANNOTATED_TEMPLATE_SOURCES:
                loc = u['btx623_locus']
                i['splice_pair'] = annotated_splice_pair(i, G[loc['chr']], loc['strand'])
        for e in u['exons']:
            e['q0'] = e['cds0'] // 3; e['q1'] = (e['cds1'] + 2) // 3
        if not u['template_internal_stop']:
            faa.append((u['unit_id'], u['protein']))
        summary.append(dict(unit_id=u['unit_id'], gene=u['gene'], role=u['role'], call_scope=u['call_scope'], template_basis=u['template_basis'], product=u['product'], a_status=u['a_status'],
                            template_source=u['template_source'], strict_bar=int(u['strict_bar']), qlen=u['qlen'],
                            n_introns=len(u['introns']), n_rule_introns=sum(i['rule_supported'] for i in u['introns']),
                            n_exons=len(u['exons']), n_rule_exons=sum(e['rule_supported'] for e in u['exons']),
                            start_rule_supported=int(u['start_rule_supported']), utr_structure=u['utr']['structure'],
                            utr_target_len=u['utr']['target_len'], median_outgroup_identity=u.get('median_outgroup_identity', ''), identity_basis=u.get('identity_basis', ''),
                            template_internal_stop=int(u['template_internal_stop'])))
    out = C.output(outdir or C.ROOT / 'work/templates'); out.mkdir(parents=True, exist_ok=True)
    with gzip.open(out / 'templates.json.gz', 'wt') as f:
        json.dump(dict(a_verification=A_ok, units=units), f)
    with open(out / 'templates.faa', 'w') as f:
        for k, s in faa:
            f.write(f'>{k}\n{s}\n')
    summary_cols = ['unit_id', 'gene', 'role', 'call_scope', 'template_basis', 'product', 'a_status',
                    'template_source', 'strict_bar', 'qlen', 'n_introns', 'n_rule_introns', 'n_exons',
                    'n_rule_exons', 'start_rule_supported', 'utr_structure', 'utr_target_len',
                    'median_outgroup_identity', 'identity_basis', 'template_internal_stop']
    write_tsv(out / 'template_summary.tsv', summary, summary_cols)
    print(len(units), 'units;', len(faa), 'miniprot queries', collections.Counter(u['call_scope'] for u in units))

if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--genes')
    ap.add_argument('--out')
    ap.add_argument('--a-dir', help='Optional Workflow A release directory (defaults to config.A_LOCAL)')
    x = ap.parse_args(); main(x.genes, x.out, x.a_dir)
