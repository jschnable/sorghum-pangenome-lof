#!/usr/bin/env python3
"""Assemble the pilot deliverables from a finished run (local copy of calls/ and panel/).

Writes into pilot/: assembly_calls.tsv.gz, shared_model_flagged_calls.tsv.gz, events.tsv.gz,
panel_gene_matrix_v4.tsv.gz (+ flagged-class matrix), fixed_in_pangenome.tsv, gene_summary.tsv,
summary_counts.tsv, benchmark_report.tsv / .md, truth_recall.tsv.
Usage: b07_report.py <local run copy> [--out pilot]
"""
import argparse
import collections
import csv
import gzip
import json
import shutil
from pathlib import Path
import config as C
from common import write_tsv, jsonlines
import lofcore as L
from sequence import alignment
import b_lesions as BL

GROUPS = ('cultivated', 'wild_weedy_bicolor', 'PI536008')
A_COLS = ('ortholog_set_flag', 'break_local_identity', 'threshold_only_with_rice', 'shared_model_flag', 'shared_ancestral_model',
          'same_lesion_as', 'corrected_identical_to_v51', 'override_n_species', 'relocated_copy_candidate', 'category')

def it(run, kind):
    for p in sorted((run / 'calls').glob(f'{kind}.*.jsonl.gz')):
        yield from jsonlines(p)

def protein_identity(a, b):
    aln = alignment(a, b)
    return sum(a[i] == b[j] for i, j in aln['mapping'].items()) / max(1, min(len(a), len(b)))

def main(run, outdir, compare=None, compare_run=None):
    run = Path(run); out = C.output(outdir); out.mkdir(parents=True, exist_ok=True)
    T = {u['unit_id']: u for u in json.load(gzip.open(run / 'templates/templates.json.gz'))['units']}
    rows = sorted(it(run, 'calls'), key=lambda r: (r['unit'], r['assembly']))   # B-perf-3: fixed row order
    for r in rows:   # label rename (coordinator, after rev 3): no identity bar exists; these labels only described the consensus intact test
        if 'strict_identity' in r:
            r['identity_to_template'] = r.pop('strict_identity')
        if 'strict_bar_fail' in r:
            r['consensus_intact_fail'] = r.pop('strict_bar_fail')
        r['status_reason'] = r['status_reason'].replace('strict_bar_not_met:', 'consensus_template_not_intact:')
    meta = {m['unit']: m for m in it(run, 'meta')}
    events = sorted(it(run, 'events'), key=lambda e: e['event_id'])
    for r in rows:
        af = T[r['unit']]['a_flags']
        for k in A_COLS:
            r['A_' + k] = af.get(k, '')
    base = ['unit', 'gene', 'role', 'call_scope', 'product', 'template_basis', 'a_status', 'template_source', 'template_len', 'assembly', 'taxon_group', 'status', 'status_reason',
            'lesion_type', 'lesion_positions_aa', 'event_ids', 'verified_by', 'gates', 'presence', 'raw_status', 'error_prone', 'donor', 'qcov',
            'native_len', 'identity', 'identity_to_template', 'b_intact', 'consensus_intact_fail', 'lesion_candidates', 'issues', 'notes', 'flags', 'start', 'ext_aa',
            'n_copy_tandem', 'n_copy_other', 'best_elsewhere', 'template_member', 'removed_gates_would_fire',   # B-results-55a: no duplicate columns
            'set_aside', 'shares_btx623_A_lesion', 'raw_frameshift_ops', 'report_class', 'rescued_start', 'single_intact_allele',
            # B-results flag columns (James 2026-10-26)
            'homopolymer_indel_not_scored', 'tandem_anchor_artifact', 'suspicious_no_event', 'rare_absence', 'insertion_full_length_orf',
            'single_assembly_unobserved_in_panel', 'single_assembly_unobserved_reason', 'allele_not_evaluable_cause',
            'homopolymer_indel_panel_supported', 'homopolymer_indel_event_ids', 'error_prone_indel_panel_supported', 'error_prone_indel_event_ids',
            TANDEM_ARRAY_FLAG, 'intact_paralog_in_locus', 'lesion_upstream_of_rescued_start', 'downstream_met_keeps_ge70'] + ['A_' + k for k in A_COLS]
    ev_by_id = {e['event_id']: e for e in events}
    # Read assay_panel.tsv once and reuse across hp_rescue, events, lesions, and summary counts
    ap_rows = None
    pp = run / 'panel/assay_panel.tsv'
    has_panel = pp.is_file()
    if has_panel:
        ap_rows = list(csv.DictReader(open(pp), delimiter='\t'))
    hp_rescue(run, rows, ap_rows=ap_rows)   # B-results-30: before every count, table and flag below
    # B-results-94 (James 2026-10-27): a lesion is a site (unit, b_class, site), not an exact sequence; allele-level counts,
    # flags and confirmation tables are per lesion (carriers = union of the member events' carriers)
    ev2l, lesions = BL.group(events)
    obs = panel_observation(run, ev_by_id, ap_rows=ap_rows)
    if obs is not None:
        obs['les_rows'] = {lid: sorted({x for e in L_['member_event_ids'] for x in obs['ev_rows'].get(e, [])}) for lid, L_ in lesions.items()}
        obs['les_observed'] = {lid: any(obs['observed'].get(e, False) for e in L_['member_event_ids']) for lid, L_ in lesions.items()}
    row_flags(rows, ev_by_id, obs, ev2l, lesions)
    head = [r for r in rows if r['role'] == 'primary']
    flag = [r for r in rows if r['role'] == 'shared']
    write_tsv(out / 'assembly_calls.tsv.gz', head, base)
    write_tsv(out / 'shared_model_flagged_calls.tsv.gz', flag, base)
    # ---- panel results per assay
    panel = {}
    if has_panel:
        for x in ap_rows:
            for e in json.loads(x['member_event_ids']):
                panel.setdefault(e, []).append(x)
    status_by = collections.defaultdict(dict)
    for r in rows:
        status_by[r['unit']][r['assembly']] = r['status']
    # B-results-55b: every event id cited by a row must exist in the events table (fail loudly)
    eids = {e['event_id'] for e in events}
    cite = collections.Counter(x for r in rows if r['status'] == 'LoF' for x in set(filter(None, r['event_ids'].split(','))))
    missing = sorted(set(cite) - eids)
    if missing:
        raise SystemExit(f'{len(missing)} cited event ids are not in the events table, e.g. {missing[:5]}')
    erows = []
    for e in events:
        st = status_by[e['unit']]
        pa = panel.get(e['event_id'], [])
        erows.append(dict(event_id=e['event_id'], lesion_id=ev2l[e['event_id']], unit=e['unit'], gene=e['unit'].split('#')[0], call_scope=T[e['unit']]['call_scope'],
                          b_class=e['b_class'], lof_class=int(e['b_class'] in ('exon_deletion', 'splice_site', 'start_lost', 'insertion_ge50', 'frameshift', 'stop_gained')),
                          q_aa=e['q'], frac_protein_after=e.get('frac_protein_after'), donor=e['donor'], chr=e['chr'], donor_strand=e['strand'],
                          pos0=e['pos0'], ref=e['ref'] if len(e['ref']) <= 200 else e['ref'][:100] + f'...[{len(e["ref"])}nt]',
                          alt=e['alt'] if len(e['alt']) <= 200 else e['alt'][:100] + f'...[{len(e["alt"])}nt]', ref_nt=len(e['ref']), alt_nt=len(e['alt']),
                          molecular_operation=e.get('molecular_operation'), n_carriers=e['n_carriers'], n_carriers_nonprone=e['n_carriers_nonprone'],
                          carriers=','.join(e['carriers']), carriers_called_LoF=','.join(a for a in e['carriers'] if st.get(a) == 'LoF'),
                          carriers_reflected_in_alignment=','.join(e['reflected_in_alignment']), n_noncarriers=len(e['noncarriers']),
                          n_uncertain=len(e['uncertain']), unverified_assemblies=','.join(e.get('unverified_assemblies', [])),
                          homopolymer_status=e['homopolymer_status'], hp_long=e['hp_long'], flags=','.join(e['flags']),
                          splice_hits=json.dumps(e.get('splice_hits', [])), component_id=e['component_id'],
                          n_LoF_rows_citing=cite.get(e['event_id'], 0),   # B-results-55c (lof_class = the event's type, not causality)
                          panel_assays=','.join(x['assay_id'] for x in pa), panel_supported=int(any(x['supported'] == '1' for x in pa)),
                          panel_n_line_ALT=max([int(x['n_line_ALT']) for x in pa], default=''), panel_drop_reasons=';'.join(x['drop_reasons'] for x in pa)))
    write_tsv(out / 'events.tsv.gz', erows, list(erows[0]) if erows else ['event_id'])
    # B-results-94: one row per lesion (site); n_LoF_rows_citing = distinct LoF rows citing any member event
    lcite = collections.Counter(l for r in rows if r['status'] == 'LoF' for l in {ev2l[x] for x in filter(None, r['event_ids'].split(',')) if x in ev2l})
    lrows = []
    abs_sup = set()   # B-results-95: absence assays count as the gene_absent lesions' panel assays
    if (run / 'panel/absence_panel.tsv').exists():
        for x in csv.DictReader(open(run / 'panel/absence_panel.tsv'), delimiter='\t'):
            if x['supported'] == '1':
                abs_sup |= set(json.loads(x['member_event_ids'].replace("'", '"')))
    for lid, L_ in lesions.items():
        pa = [x for e in L_['member_event_ids'] for x in panel.get(e, [])]
        lrows.append(dict(lesion_id=lid, unit=L_['unit'], gene=L_['unit'].split('#')[0], call_scope=T[L_['unit']]['call_scope'], b_class=L_['b_class'],
                          lof_class=int(L_['b_class'] in ('exon_deletion', 'splice_site', 'start_lost', 'insertion_ge50', 'frameshift', 'stop_gained')),
                          site=L_['site'], pos0_min=L_['pos0_min'], pos0_max=L_['pos0_max'], n_members=L_['n_members'], member_event_ids=','.join(L_['member_event_ids']),
                          n_carriers=L_['n_carriers'], carriers=','.join(L_['carriers']),
                          n_LoF_rows_citing=lcite.get(lid, 0), panel_assays=','.join(sorted({x['assay_id'] for x in pa})),
                          panel_supported=int(any(x['supported'] == '1' for x in pa) or any(e in abs_sup for e in L_['member_event_ids'])),
                          panel_observed=int(obs['les_observed'].get(lid, False)) if obs is not None else ''))
    write_tsv(out / 'lesions.tsv.gz', lrows, list(lrows[0]) if lrows else ['lesion_id'])
    # B-results-55d: events.tsv shows ref/alt cut at 200 nt (first 100 + '...[N nt]', deliberate, for a readable table); the
    # full alleles are in events_alleles.jsonl.gz
    with gzip.open(out / 'events_alleles.jsonl.gz', 'xt') as fh:
        for e in events:
            fh.write(json.dumps(dict(event_id=e['event_id'], unit=e['unit'], chr=e['chr'], pos0=e['pos0'], ref=e['ref'], alt=e['alt'], merged_from=e.get('merged_from')), separators=(',', ':')) + '\n')
    # B-results-55f: unit coordinates (donor coding span and exons, BTx623 transcript where annotated)
    uc = []
    for unit in sorted(T):
        m = meta.get(unit, {}); tx = T[unit].get('btx623_tx') or {}
        uc.append(dict(unit=unit, gene=T[unit]['gene'], template_source=T[unit]['template_source'], template_len=T[unit]['qlen'], donor=m.get('donor', ''),
                       donor_chr=m.get('donor_chr', ''), donor_strand=m.get('donor_strand', ''), donor_cds_start0=m.get('donor_cds_start0', ''),
                       donor_cds_end0=m.get('donor_cds_end0', ''), donor_coding_exons=json.dumps(m.get('donor_coding_exons', [])),
                       btx623_tx_chr=tx.get('chr', ''), btx623_tx_strand=tx.get('strand', ''), btx623_tx_start0=tx.get('start0', ''), btx623_tx_end0=tx.get('end0', ''),
                       btx623_cds_start0=tx.get('cds_start0', ''), btx623_cds_end0=tx.get('cds_end0', '')))
    write_tsv(out / 'unit_coordinates.tsv', uc, list(uc[0]))
    for f in ('panel_gene_matrix_v4.tsv.gz', 'panel_gene_matrix_v4_association.tsv.gz', 'panel_gene_matrix_v4_summary.tsv',
              'panel_gene_matrix_v4_association_summary.tsv', 'assay_panel.tsv', 'assembly_panel_mapping.tsv', 'absence_panel.tsv', 'absence_genotyping_report.json',
              'absence_negative_control.tsv', 'absence_line_calls.tsv', 'absence_calls_with_coverage.tsv.gz',
              'assay_calls.npy', 'assay_rows.json', 'panel_names.json'):   # B-results-55f: per-assay line calls (rows = assay_rows.json, columns = panel_names.json)
        if (run / 'panel' / f).exists():
            shutil.copyfile(run / 'panel' / f, out / f)
    # ---- per-unit summary and fixed-in-pangenome
    by = collections.defaultdict(list)
    for r in rows:
        by[r['unit']].append(r)
    gsum = []; fixed = []
    psum = {}
    if (run / 'panel/panel_gene_matrix_v4_summary.tsv').exists():
        for f in ('panel_gene_matrix_v4_summary.tsv', 'panel_gene_matrix_v4_association_summary.tsv'):
            for x in csv.DictReader(open(run / 'panel' / f), delimiter='\t'):
                psum[x['unit']] = x
    for unit, rr_all in sorted(by.items()):
        u = T[unit]; m = meta.get(unit, {})
        rr = [r for r in rr_all if not r.get('report_class')]   # B-results-54: reported-separately rows (tandem_unresolved etc.) are not counted
        c = {g: collections.Counter(r['status'] for r in rr if r['taxon_group'] == g) for g in GROUPS}
        les = collections.Counter(t for r in rr if r['status'] == 'LoF' for t in r['lesion_type'].split(',') if t)
        row = dict(unit=unit, gene=u['gene'], role=u['role'], call_scope=u['call_scope'], a_status=u['a_status'], template_source=u['template_source'],
                   template_len=u['qlen'], donor=m.get('donor', ''), n_events=m.get('n_events', 0), lesion_types_in_LoF_calls=json.dumps(dict(les)))
        for g in GROUPS:
            for s in ('intact', 'LoF', 'uncertain'):
                row[f'{g}_{s}'] = c[g][s]
        cl = c['cultivated']
        row['cultivated_LoF_frequency_among_called'] = round(cl['LoF'] / (cl['LoF'] + cl['intact']), 4) if cl['LoF'] + cl['intact'] else ''
        row['BTx623_status'] = next((r['status'] for r in rr if r['assembly'] == 'BTx623'), '')
        ps = psum.get(unit, {})
        row.update(panel_n_assays=ps.get('n_assays', ''), panel_n_supported=ps.get('n_supported_assays', ''), panel_n_line_LoF=ps.get('n_line_LoF', ''),
                   panel_n_line_nonLoF=ps.get('n_line_nonLoF', ''), panel_n_line_NA=ps.get('n_line_NA', ''))
        for k in A_COLS:
            row['A_' + k] = u['a_flags'].get(k, '')
        gsum.append(row)
        row['n_rows_reported_separately'] = len(rr_all) - len(rr)
        if u['call_scope'] != 'presence_only' and cl['intact'] == 0 and cl['LoF'] >= 1 and not any(r.get('set_aside') for r in rr_all):
            # B-results-55e: "fixed" / "lost" only when LoF calls are the majority of the cultivated calls; otherwise (uncertain
            # outnumbers or equals LoF) no_intact_cultivated_allele_observed (report label only)
            maj = cl['LoF'] > 0.5 * (cl['LoF'] + cl['uncertain'] + cl['intact'])
            fixed.append(dict(unit=unit, gene=u['gene'], call_scope=u['call_scope'], a_status=u['a_status'],
                              cultivated_LoF=cl['LoF'], cultivated_uncertain=cl['uncertain'], cultivated_intact=cl['intact'],
                              n_LoF=sum(c[g]['LoF'] for g in GROUPS), n_uncertain=sum(c[g]['uncertain'] for g in GROUPS), n_intact=sum(c[g]['intact'] for g in GROUPS),
                              all_101_cultivated_called_LoF=int(cl['LoF'] == 101),
                              wild_weedy_bicolor_intact=c['wild_weedy_bicolor']['intact'], wild_weedy_bicolor_LoF=c['wild_weedy_bicolor']['LoF'],
                              wild_weedy_bicolor_uncertain=c['wild_weedy_bicolor']['uncertain'],
                              PI536008_status=next((r['status'] for r in rr if r['assembly'] == 'PI536008'), ''),
                              lesion_types=json.dumps(dict(les)), donor=m.get('donor', ''),
                              panel_n_supported=ps.get('n_supported_assays', ''), panel_n_line_nonLoF=ps.get('n_line_nonLoF', ''),
                              template_basis=u['template_basis'],
                              label=('absence_descriptive_only(no_A_consensus_class; never counted as lost in sorghum)' if u['template_source'] == 'outgroup_single_ortholog'
                                     else 'no_intact_cultivated_allele_observed' if not maj
                                     else 'lost_in_sampled_cultivated_sorghum' if u['gene_kind'] == 'missing_in_btx623' else 'fixed_in_sampled_cultivated_sorghum'),
                              note='descriptive only; never a gate'))
    write_tsv(out / 'gene_summary.tsv', gsum, list(gsum[0]))
    write_tsv(out / 'fixed_in_pangenome.tsv', fixed, list(fixed[0]) if fixed else ['unit'])
    no_intact_table(out, by, T, meta)
    ep = error_prone_table(run, out, rows)
    confirmation_tables(run, out, rows, ev_by_id, obs, ep, ev2l, lesions)
    # ---- summary counts
    sc = []
    def add(section, key, value):
        sc.append(dict(section=section, key=key, value=value))
    for scope in ('lof_calls', 'missing_assembly_only', 'association_unconfirmed', 'shared_model_flagged', 'presence_only'):
        rr = [r for r in rows if r['call_scope'] == scope and not r.get('set_aside') and not r.get('report_class')]   # B-rev6-2 / B-rev8-13: excluded classes
        units = {r['unit'] for r in rr}
        add(scope, 'units', len(units))
        for rc in ('presence_only', 'relocated', 'tandem_unresolved'):
            add(scope, f'rows_reported_separately:{rc}', sum(1 for r in rows if r['call_scope'] == scope and r.get('report_class') == rc))
        add(scope, 'rows_rescued_start_called_intact', sum(1 for r in rr if r.get('rescued_start') and r['status'] == 'intact'))
        add(scope, 'LoF_rows_segregating', sum(1 for r in rr if r['status'] == 'LoF' and not r.get('single_intact_allele')))
        add(scope, 'LoF_rows_single_intact_allele_units(near-fixed; donor is the only intact bicolor allele)', sum(1 for r in rr if r['status'] == 'LoF' and r.get('single_intact_allele')))
        add(scope, 'units_single_intact_allele', len({r['unit'] for r in rr if r.get('single_intact_allele')}))
        add(scope, 'units_set_aside_no_intact_sorghum_allele(B-rev6-2)', len({r['unit'] for r in rows if r['call_scope'] == scope and r.get('set_aside')}))
        for g in GROUPS:
            cc = collections.Counter(r['status'] for r in rr if r['taxon_group'] == g)
            for s in ('intact', 'LoF', 'uncertain'):
                add(scope, f'assembly_calls_{g}_{s}', cc[s])
        add(scope, 'units_with_>=1_LoF_assembly', len({r['unit'] for r in rr if r['status'] == 'LoF'}))
        add(scope, 'units_with_>=1_cultivated_LoF', len({r['unit'] for r in rr if r['status'] == 'LoF' and r['taxon_group'] == 'cultivated'}))
        # B-results-13 (James 2026-10-26): second headline beside the headline: single-assembly LoF calls whose allele is
        # not observed in the resequencing panel (flag single_assembly_unobserved_in_panel) are dropped
        # B-results-34 (wording): the second headline keeps alleles carried by >= 2 assemblies or observed in the panel; it is a
        # visibility filter, not panel confirmation
        if obs is not None:
            SH = 'second_headline(alleles_in_>=2_assemblies_or_observed_in_panel)'
            kept2 = [r for r in rr if r['status'] == 'LoF' and not r.get('single_assembly_unobserved_in_panel')]
            add(scope, f'{SH}:LoF_assembly_calls', len(kept2))
            add(scope, f'{SH}:LoF_assembly_calls_cultivated', sum(1 for r in kept2 if r['taxon_group'] == 'cultivated'))
            add(scope, f'{SH}:units_with_>=1_LoF_assembly', len({r['unit'] for r in kept2}))
            add(scope, f'{SH}:units_with_>=1_cultivated_LoF', len({r['unit'] for r in kept2 if r['taxon_group'] == 'cultivated'}))
            add(scope, f'{SH}:LoF_calls_dropped(single_assembly_unobserved_in_panel)', sum(1 for r in rr if r['status'] == 'LoF' and r.get('single_assembly_unobserved_in_panel')))
            for why in ('no_event', 'no_assay', 'no_usable_kmers', 'testable_not_seen'):
                add(scope, f'{SH}:LoF_calls_dropped_because:{why}', sum(1 for r in rr if r['status'] == 'LoF' and r.get('single_assembly_unobserved_reason') == why))
        add(scope, 'LoF_rows_flag:homopolymer_indel_panel_supported(rescued)', sum(1 for r in rr if r['status'] == 'LoF' and r.get('homopolymer_indel_panel_supported')))
        add(scope, 'LoF_rows_flag:error_prone_indel_panel_supported(rescued)', sum(1 for r in rr if r['status'] == 'LoF' and r.get('error_prone_indel_panel_supported')))
        add(scope, f'LoF_rows_flag:{TANDEM_ARRAY_FLAG}', sum(1 for r in rr if r['status'] == 'LoF' and r.get(TANDEM_ARRAY_FLAG)))
        add(scope, 'LoF_rows_flag:intact_paralog_in_locus', sum(1 for r in rr if r.get('intact_paralog_in_locus')))
        add(scope, 'LoF_rows_flag:downstream_met_keeps_ge70', sum(1 for r in rr if r['status'] == 'LoF' and str(r.get('downstream_met_keeps_ge70', '')) not in ('', 'None')))
        add(scope, 'intact_rows_flag:lesion_upstream_of_rescued_start', sum(1 for r in rr if r['status'] == 'intact' and r.get('lesion_upstream_of_rescued_start')))
        # B-results flags (counts of LoF rows)
        for fl in ('suspicious_no_event', 'rare_absence', 'insertion_full_length_orf', 'tandem_anchor_artifact'):
            add(scope, f'LoF_rows_flag:{fl}', sum(1 for r in rr if r['status'] == 'LoF' and r.get(fl) not in ('', 0, '0', None)))
        add(scope, 'rows_flag:homopolymer_indel_not_scored(any_status)', sum(1 for r in rr if r.get('homopolymer_indel_not_scored')))
        add(scope, 'intact_rows_flag:homopolymer_indel_not_scored', sum(1 for r in rr if r['status'] == 'intact' and r.get('homopolymer_indel_not_scored')))
        add(scope, 'rows_flag:tandem_anchor_artifact(any_status)', sum(1 for r in rr if r.get('tandem_anchor_artifact')))
        add(scope, 'units_with_no_donor', sum(1 for x in units if not meta.get(x, {}).get('donor')))
        add(scope, 'units_fixed_in_cultivated(no_intact,LoF_majority)', sum(1 for f in fixed if f['call_scope'] == scope and f['label'] in ('fixed_in_sampled_cultivated_sorghum', 'lost_in_sampled_cultivated_sorghum')))
        add(scope, 'units_no_intact_cultivated_allele_observed(uncertain>=LoF)', sum(1 for f in fixed if f['call_scope'] == scope and f['label'] == 'no_intact_cultivated_allele_observed'))
        add(scope, 'units_no_intact_cultivated_descriptive_only(no_A_consensus_class)', sum(1 for f in fixed if f['call_scope'] == scope and f['label'].startswith('absence_descriptive')))
        for st_ in ('matches', 'disrupted', 'model_uncertain'):
            sub = [r for r in rr if r['a_status'] == st_]
            if sub:
                cc = collections.Counter(r['status'] for r in sub)
                add(scope, f'A_{st_}:assembly_calls_intact/LoF/uncertain', f"{cc['intact']}/{cc['LoF']}/{cc['uncertain']}")
                add(scope, f'A_{st_}:units_with_>=1_LoF', len({r['unit'] for r in sub if r['status'] == 'LoF'}))
        lt = collections.Counter(t for r in rr if r['status'] == 'LoF' for t in r['lesion_type'].split(',') if t)
        for k, v in sorted(lt.items()):
            add(scope, f'LoF_assembly_calls_with_lesion:{k}', v)
        import re
        ur = collections.Counter(re.sub(r'\d+', 'N', r['status_reason'].split(':')[0].split(';')[0].split('(')[0]) for r in rr if r['status'] == 'uncertain')
        for k, v in ur.most_common(15):
            add(scope, f'uncertain_top_reason:{k}', v)
    # rev 3: separate descriptive row for the no-consensus missing classes; gate release and absence-check counts
    for basis in ('A_missing_in_btx623_consensus', 'missing_no_A_consensus_single_outgroup_ortholog'):
        rr = [r for r in rows if r['template_basis'] == basis]
        cc = collections.Counter((r['taxon_group'], r['status']) for r in rr)
        add('missing_by_basis', f'{basis}:units', len({r['unit'] for r in rr}))
        for g in GROUPS:
            add('missing_by_basis', f'{basis}:{g}_intact/LoF/uncertain', f"{cc[(g,'intact')]}/{cc[(g,'LoF')]}/{cc[(g,'uncertain')]}")
        add('missing_by_basis', f'{basis}:absence_calls(gene_absent_LoF)', sum(1 for r in rr if r['status'] == 'LoF' and 'gene_absent' in r['lesion_type']))
    lofrows = [r for r in rows if r['status'] == 'LoF']
    for scope in ('lof_calls', 'association_unconfirmed', 'shared_model_flagged', 'missing_assembly_only'):
        sub = [r for r in lofrows if r['call_scope'] == scope]
        rel = collections.Counter(g for r in sub for g in r.get('removed_gates_would_fire', '').split(',') if g)
        for g, v in sorted(rel.items()):
            add('rev3_released', f'{scope}:LoF_calls_that_removed_gate_would_have_held:{g}', v)
        add('rev3_released', f'{scope}:LoF_calls_held_by_any_removed_gate', sum(1 for r in sub if r.get('removed_gates_would_fire')))
    for scope in ('lof_calls', 'association_unconfirmed', 'shared_model_flagged', 'missing_assembly_only'):
        add('rev3_absence_check', f'{scope}:absences_moved_to_uncertain(present_elsewhere)', sum(1 for r in rows if r['call_scope'] == scope and r['raw_status'] == 'absent_present_elsewhere'))
        add('rev3_absence_check', f'{scope}:absences_kept_LoF', sum(1 for r in rows if r['call_scope'] == scope and r['status'] == 'LoF' and r['raw_status'] == 'absent'))
    lofe = [e for e in erows if e['lof_class']]
    add('events', 'exact_events_recorded', len(erows)); add('events', 'LoF_class_events', len(lofe))
    # B-results-94: lesions (sites); an allele is a lesion, not an exact sequence
    add('lesions', 'lesions(sites)', len(lrows)); add('lesions', 'LoF_class_lesions', sum(1 for x in lrows if x['lof_class']))
    add('lesions', 'LoF_class_lesions_cited_by_LoF_row', sum(1 for x in lrows if x['lof_class'] and x['n_LoF_rows_citing']))
    if has_panel:
        add('lesions', 'LoF_class_lesions_cited_panel_supported', sum(1 for x in lrows if x['lof_class'] and x['n_LoF_rows_citing'] and x['panel_supported']))
    add('lesions', 'lesions_with_>=2_member_events', sum(1 for x in lrows if x['n_members'] > 1))
    for k, v in sorted(collections.Counter(x['b_class'] for x in lrows).items()):
        add('lesions', f'b_class:{k}', v)
    for k, v in sorted(collections.Counter(x['b_class'] for x in lrows if x['lof_class'] and x['n_LoF_rows_citing']).items()):
        add('lesions', f'cited_LoF_class:{k}', v)
    # B-results-95 (James 2026-10-27): LoF alleles (lesions of an LoF class or gene_absent, cited by a counted LoF row) with no
    # supported panel assay (absence assay for gene_absent) stay in the assembly-level numbers unchanged and are reported here;
    # they are not in the lesion / gene product tables
    if has_panel:
        lbi = {x['lesion_id']: x for x in lrows}
        UG = 'LoF_alleles_detected_from_assemblies_but_not_genotypable_in_panel'
        for scope in ('lof_calls', 'missing_assembly_only', 'association_unconfirmed', 'shared_model_flagged'):
            rr = [r for r in rows if r['call_scope'] == scope and r['status'] == 'LoF' and not r.get('set_aside') and not r.get('report_class')]
            per_unit = collections.defaultdict(set)
            for r in rr:
                for x in filter(None, r['event_ids'].split(',')):
                    l = ev2l.get(x)
                    if l and (lbi[l]['lof_class'] or lbi[l]['b_class'] == 'gene_absent'):
                        per_unit[r['unit']].add(l)
            alls = set().union(*per_unit.values()) if per_unit else set()
            ung = {l for l in alls if not lbi[l]['panel_supported']}
            add(UG, f'{scope}:{UG}', len(ung))
            for k, v in sorted(collections.Counter(lbi[l]['b_class'] for l in ung).items()):
                add(UG, f'{scope}:{UG}:{k}', v)
    for k, v in sorted(collections.Counter(e['b_class'] for e in erows).items()):
        add('events', f'b_class:{k}', v)
    if has_panel:
        ap = ap_rows
        add('panel', 'assays', len(ap)); add('panel', 'assays_supported', sum(x['supported'] == '1' for x in ap))
        abp = run / 'panel/absence_panel.tsv'
        if abp.exists():
            ab = list(csv.DictReader(open(abp), delimiter='\t'))
            add('panel', 'absence_assays(one_sided)', len(ab)); add('panel', 'absence_assays_with_call', sum(x['supported'] == '1' for x in ab))
            for k in ('asm_absent_called_absent', 'asm_absent_called_present', 'asm_intact_called_present', 'asm_intact_called_absent'):
                add('panel', f'absence_calibration:{k}', sum(int(x[k] or 0) for x in ab if x['supported'] == '1'))
        ncp = run / 'panel/absence_negative_control.tsv'
        if ncp.exists():
            nc = [x for x in csv.DictReader(open(ncp), delimiter='\t') if x.get('supported') == '1']
            add('panel', 'absence_negative_control:callable_assays', len(nc))
            add('panel', 'absence_negative_control:false_absent_line_calls(expected~0)', sum(int(x['n_line_absent'] or 0) for x in nc))
            add('panel', 'absence_negative_control:present_line_calls', sum(int(x['n_line_present'] or 0) for x in nc))
        dr = collections.Counter(d for x in ap if x['supported'] != '1' for d in json.loads(x['drop_reasons'].replace("'", '"')) if d) if ap and ap[0]['drop_reasons'].startswith('[') else collections.Counter()
        for k, v in dr.most_common():
            add('panel', f'drop_reason:{k}', v)
        for scope in ('lof_calls', 'association_unconfirmed', 'shared_model_flagged'):
            ps_ = [x for x in psum.values() if T[x['unit']]['call_scope'] == scope]
            add('panel', f'{scope}:units_with_supported_assay', sum(int(x['n_supported_assays']) > 0 for x in ps_))
    write_tsv(out / 'summary_counts.tsv', sc, ['section', 'key', 'value'])
    if all(u.get('template_basis') == 'btx623_baseline' for u in T.values()):
        print('outgroup-template benchmarks skipped for BTx623 baseline')
    else:
        bench(run, out, rows, events, T, meta, erows)
    if compare:
        compare_previous(out, rows, compare)
    not_evaluable_table(out, rows, compare_run)
    print('report written to', out)

def no_intact_table(out, by, T, meta):
    """B-rev6-2: descriptive table of disrupted BTx623 genes with no intact sorghum allele in any assembly (set aside: no LoF,
    no panel, no headline). A's lesion information plus, per taxon group, how many assemblies share BTx623's A-supported
    lesion (same type within +-4 aa and identical bases between unique 40-nt anchors; the former B-16 test)."""
    res = []
    for unit, rr in sorted(by.items()):
        if not any(r.get('set_aside') for r in rr):
            continue
        u = T[unit]; m = meta.get(unit, {}); af = u['a_flags']
        row = dict(unit=unit, gene=u['gene'], call_scope=u['call_scope'], a_status=u['a_status'], template_source=u['template_source'], template_len=u['qlen'],
                   A_lesion_type=af.get('lesion_type', ''), A_break_position_frac=af.get('break_position_frac', ''),
                   BTx623_lesions_matching_A=','.join(f"{x['type']}@aa{x['q']}" for x in m.get('btx623_reference_lesions', [])),
                   BTx623_raw_status=next((r['raw_status'] for r in rr if r['assembly'] == 'BTx623'), ''))
        for g in GROUPS:
            sub = [r for r in rr if r['taxon_group'] == g]
            row[f'{g}_n'] = len(sub)
            row[f'{g}_share_BTx623_A_lesion'] = sum(1 for r in sub if r.get('shares_btx623_A_lesion') not in ('', '0', None))
            row[f'{g}_present_not_sharing'] = sum(1 for r in sub if r.get('shares_btx623_A_lesion') == '0')
            row[f'{g}_absent'] = sum(1 for r in sub if r['raw_status'] == 'absent')
            row[f'{g}_other_not_assessed'] = len(sub) - row[f'{g}_share_BTx623_A_lesion'] - row[f'{g}_present_not_sharing'] - row[f'{g}_absent']
        for k in A_COLS:
            row['A_' + k] = af.get(k, '')
        res.append(row)
    write_tsv(out / 'no_intact_sorghum_allele.tsv', res, list(res[0]) if res else ['unit'])

def error_prone_table(run, out, rows, qc_path=None):
    """B-rev6-3: supplementary table of error-prone assemblies. The flag is the one used by b05 (v4 round-1 frameshift
    rate = fs_genes / n_present > median + 3 MAD over the 108 assemblies); census_frameshift_rate is the same kind of rate
    measured in this run (rows whose template alignment has >= 1 frameshift / rows with an aligned CDS)."""
    import statistics
    qc_path = Path(qc_path or run / 'v4_assembly_stats.tsv')
    if not qc_path.exists():
        print('error-prone table skipped: no', qc_path); return
    qc = list(csv.DictReader(open(qc_path), delimiter='\t'))
    rates = [float(x['fs_rate']) for x in qc]
    med = statistics.median(rates); mad = statistics.median(abs(x - med) for x in rates); thr = C.INDELPRONE_FIXED   # B-results-49
    tax = {}; fs = collections.Counter(); n = collections.Counter()
    for r in rows:
        tax[r['assembly']] = r['taxon_group']
        if r.get('raw_frameshift_ops') not in ('', None):
            n[r['assembly']] += 1; fs[r['assembly']] += int(r['raw_frameshift_ops']) > 0
    res = []
    pf = C.ROOT / 'ref/assembly_long_read_platform.tsv'   # long-read platform where a run table records it (44 of 108, one BioProject)
    plat = {x['assembly']: x['long_read_platform'] for x in csv.DictReader(open(pf), delimiter='\t')} if pf.exists() else {}
    for x in sorted(qc, key=lambda x: -float(x['fs_rate'])):
        a = x['assembly']
        res.append(dict(assembly=a, taxon_group=tax.get(a, ''), sequencing_platform=plat.get(a, 'not_recorded'), frameshift_rate=x['fs_rate'],
                        median=round(med, 4), MAD=round(mad, 4), threshold=round(thr, 4), n_genes_assessed=x['n_present'],
                        error_prone=int(float(x['fs_rate']) > thr), census_frameshift_rate=round(fs[a] / n[a], 4) if n[a] else '',
                        census_rows_assessed=n[a]))
    write_tsv(out / 'supp_error_prone_assemblies.tsv', res, list(res[0]))
    return {x['assembly']: x for x in res}

TANDEM_ARRAY_FLAG = 'tandem_array_005G1926_1932'

def hp_rescue(run, rows, ap_rows=None):
    """B-results-30 (James 2026-10-26): homopolymer panel rescue. A lesion dropped only because its causal edits are
    homopolymer indels (b05 column hp_rescue) is scored when any of its homopolymer events has a SUPPORTED panel assay
    (indel standard: >= 2 strict Illumina carriers, concordance with the matched lines, >= 3 ALT and REF groups;
    b_panel_lib.support hp=True) and the row is eligible (not set aside, not an error-prone assembly, no other gate): the row
    becomes LoF with that lesion, the supported events are added to event_ids, flag homopolymer_indel_panel_supported.
    Also sets the report-level flag tandem_array_005G1926_1932 (B-results-33; disclosure only)."""
    sup = set()
    ap = run / 'panel/assay_panel.tsv'
    n_ep = 0
    if ap_rows is not None:
        for x in ap_rows:
            if x['supported'] == '1':
                sup |= set(json.loads(x['member_event_ids'].replace("'", '"')))
    elif ap.exists():
        for x in csv.DictReader(open(ap), delimiter='\t'):
            if x['supported'] == '1':
                sup |= set(json.loads(x['member_event_ids'].replace("'", '"')))
    else:
        print(f'panel-dependent rescues skipped: {ap} missing', flush=True)
    n = 0
    for r in rows:
        g = r['gene'].split('.')[-1] if r['gene'].startswith('Sobic.') else ''
        r[TANDEM_ARRAY_FLAG] = int('005G192600' <= g <= '005G193260')
        r.setdefault('homopolymer_indel_panel_supported', ''); r.setdefault('homopolymer_indel_event_ids', '')
        r.setdefault('error_prone_indel_panel_supported', ''); r.setdefault('error_prone_indel_event_ids', '')
        if not sup:
            continue
        if r.get('ep_rescue'):
            # B-results-74 (James 2026-10-26): an error-prone-only small indel with a supported assay exists and counts: the
            # row is called with it as a normal lesion (flag error_prone_indel_panel_supported)
            h = json.loads(r['ep_rescue'])
            # B-results-90: per cluster of nearby error-prone-only events, the reading of exactly the supported subset (read
            # together: an in-frame supported set gives no frameshift)
            res = []; evs = set()
            for c in h.get('clusters') or [[e] for x in h.get('lesions', []) for e in x['event_ids']]:
                S = set(c) & sup
                if not S:
                    continue
                cb = next((x for x in h.get('combos', []) if set(x['events']) == S), None)
                # Codex fix: for a multi-edit supported subset (len(S) > 1) without a saved joint combo reading
                # (clusters > 4 edits), do NOT fall back to singleton lesions which could call a compensated frameshift.
                if cb is not None:
                    les_ = cb['lesions']
                elif len(S) == 1:
                    les_ = [x for x in h.get('lesions', []) if set(x['event_ids']) & S]
                else:
                    les_ = []
                if les_:
                    res += les_; evs |= S
            evs = sorted(evs)
            if res and h.get('eligible'):
                r['lesion_type'] = ','.join(sorted(set(filter(None, r['lesion_type'].split(','))) | {x['type'] for x in res}))
                r['lesion_positions_aa'] = ','.join(filter(None, [r['lesion_positions_aa']] + [str(x['q']) for x in res]))
                r['event_ids'] = ','.join(filter(None, [r['event_ids']] + evs))
                if r['status'] != 'LoF':
                    r['verified_by'] = 'whole_allele_vs_donor_' + r['donor'] + '+error_prone_indel_panel_support'
                r['status'] = 'LoF'; r['error_prone_indel_panel_supported'] = ','.join(evs); n_ep += 1
        if not r.get('hp_rescue'):
            continue
        h = json.loads(r['hp_rescue'])
        res = [x for x in h['lesions'] if set(x['event_ids']) & sup]
        if not res or not h.get('eligible'):
            continue
        evs = sorted({e for x in res for e in x['event_ids'] if e in sup})
        r['lesion_type'] = ','.join(sorted(set(filter(None, r['lesion_type'].split(','))) | {x['type'] for x in res}))
        r['lesion_positions_aa'] = ','.join(filter(None, [r['lesion_positions_aa']] + [str(x['q']) for x in res]))
        r['event_ids'] = ','.join(filter(None, [r['event_ids']] + evs))
        if r['status'] != 'LoF':
            r['verified_by'] = 'whole_allele_vs_donor_' + r['donor'] + '+homopolymer_panel_support'
        r['status'] = 'LoF'
        done = {f"{x['type']}@aa{x['q']}" for x in res}
        r['homopolymer_indel_not_scored'] = ','.join(t for t in r.get('homopolymer_indel_not_scored', '').split(',') if t and t not in done)
        r['homopolymer_indel_panel_supported'] = ','.join(evs)
        n += 1
    for r in rows:
        # B-results-77 (James 2026-10-26; flag only): an LoF row whose carrier locus also holds a full-length intact ORF that is
        # not the syntenic copy judged by the allele test (b04: another quick-intact hit, tandem or in the synteny window)
        r['intact_paralog_in_locus'] = int(r['status'] == 'LoF' and (str(r.get('intact_copy_in_locus', '')) == '1' or 'compensating_intact_copy' in (r.get('removed_gates_would_fire') or '')))
    print('homopolymer panel rescue:', n, 'rows; error-prone indel panel rescue:', n_ep, 'rows', flush=True)

def panel_observation(run, ev_by_id, ap_rows=None):
    """B-results-12/13: per event, the rows of the final assay call matrix (panel/assay_calls.npy; -1 NA, 0 REF / present,
    1 ALT strict carrier / absent) of every assay that contains it, plus the panel names and the assembly -> panel map."""
    import numpy as np
    pd_ = run / 'panel'
    if not all((pd_ / name).is_file() for name in ('assay_panel.tsv', 'assay_calls.npy', 'assay_rows.json', 'panel_names.json')):
        return None
    calls = np.load(pd_ / 'assay_calls.npy', mmap_mode='r'); order = json.load(open(pd_ / 'assay_rows.json')); names = json.load(open(pd_ / 'panel_names.json'))
    ri = {a: i for i, a in enumerate(order)}
    ev_rows = collections.defaultdict(list); usable = set()
    for f in ('assay_panel.tsv', 'absence_panel.tsv'):
        if f == 'assay_panel.tsv' and ap_rows is not None:
            it_rows = ap_rows
        elif (pd_ / f).exists():
            it_rows = csv.DictReader(open(pd_ / f), delimiter='\t')
        else:
            continue
        for x in it_rows:
            if x['assay_id'] in ri:
                for e in json.loads(x['member_event_ids'].replace("'", '"')):
                    ev_rows[e].append(ri[x['assay_id']])
                if f == 'assay_panel.tsv':
                    ok = int(x.get('gALT') or 0) >= C.MIN_KMER_GROUPS and int(x.get('gREF') or 0) >= C.MIN_KMER_GROUPS
                else:
                    ok = float(x.get('T') or 0) > 0
                if ok:
                    usable.add(ri[x['assay_id']])
    ni = {n: j for j, n in enumerate(names)}; pairs = {}
    if (pd_ / 'assembly_panel_mapping.tsv').exists():
        for x in csv.DictReader(open(pd_ / 'assembly_panel_mapping.tsv'), delimiter='\t'):
            if x['panel_name'] in ni:
                st = 'mismatched_genotype' if x['assembly'] in C.B_MISMATCHED_PAIRS else x['status']
                pairs[x['assembly']] = dict(col=ni[x['panel_name']], panel_name=x['panel_name'], pair_status=st)
    # Compute per-assay ALT presence once in bounded batches instead of slicing 2D calls[rws] per event
    n_rows = calls.shape[0]
    row_has_alt = np.zeros(n_rows, dtype=bool)
    for r0 in range(0, n_rows, 4096):
        row_has_alt[r0:r0 + 4096] = (calls[r0:r0 + 4096] == 1).any(axis=1)
    observed = {e: any(bool(row_has_alt[i]) for i in rws) for e, rws in ev_rows.items()}
    return dict(calls=calls, ev_rows=ev_rows, observed=observed, pairs=pairs, usable=usable)

def row_flags(rows, ev_by_id, obs, ev2l, lesions):
    """B-results-13/14 row flags: rare_absence (gene absent in 1-2 assemblies of the unit), insertion_full_length_orf
    (insertion_ge50 LoF whose own ORF is >= C.B_FULL_LENGTH_ORF_FRAC of the template), single_assembly_unobserved_in_panel
    (LoF row whose every event is carried by exactly 1 assembly and is not observed in the panel: no line called ALT at
    any assay of it; for an absence, no line called absent). Rows without an event id are never flagged by the last rule."""
    nabs = collections.Counter(r['unit'] for r in rows if r['status'] == 'LoF' and 'gene_absent' in r['lesion_type'].split(','))
    for r in rows:
        lof = r['status'] == 'LoF'; lt = set(r['lesion_type'].split(','))
        r.setdefault('homopolymer_indel_not_scored', ''); r.setdefault('tandem_anchor_artifact', ''); r.setdefault('suspicious_no_event', '')
        r['rare_absence'] = int(lof and 'gene_absent' in lt and nabs[r['unit']] <= C.B_RARE_ABSENCE_MAX)
        try:
            full = float(r['native_len']) >= C.B_FULL_LENGTH_ORF_FRAC * float(r['template_len'])
        except (TypeError, ValueError):
            full = False
        r['insertion_full_length_orf'] = int(lof and 'insertion_ge50' in lt and full)
        evs = [e for e in r['event_ids'].split(',') if e]
        flag = 0; why = ''
        if lof and obs is not None:
            if not evs:
                flag, why = 1, 'no_event'   # coordinator Q4: a row with no event cannot be observed -> dropped
            elif all(e in ev2l for e in evs) and all(lesions[ev2l[e]]['n_carriers'] == 1 and not obs['les_observed'].get(ev2l[e], False) for e in evs):
                # B-results-94: per lesion (site): carriers = union of the member events' carriers; observed = any member's
                # assay has a line called ALT (absence: absent)
                flag = 1
                ls = {ev2l[e] for e in evs}
                # B-results-34: testable (an assay with usable k-mers) but not seen, versus no usable k-mers / no assay
                why = ('testable_not_seen' if any(x in obs['usable'] for l in ls for x in obs['les_rows'].get(l, []))
                       else 'no_usable_kmers' if any(obs['les_rows'].get(l) for l in ls) else 'no_assay')
        r['single_assembly_unobserved_in_panel'] = flag if obs is not None else ''
        r['single_assembly_unobserved_reason'] = why

def confirmation_tables(run, out, rows, ev_by_id, obs, ep, ev2l, lesions):
    """B-results-12 (James 2026-10-26): supplementary resequencing confirmation tables from the final assay calls (scope
    lof_calls). Unit = (LoF event, assembly carrier called LoF with it) where the carrier has a same-named panel line. The
    line's call at the event's assay(s): confirmed (any assay calls it ALT / absent), contradicted (else any REF / present),
    unresolved (all NA); no_assay = no assay design contains the event. Classes by the event's carrier count: single (1),
    multi (>= 2), ge20 (>= C.B_COMMON_CARRIERS, a subset of multi, for the background rate)."""
    if obs is None:
        print('confirmation tables skipped: no panel calls'); return
    calls = obs['calls']; pairs = obs['pairs']
    # B-results-32: classes single (1 carrier, by event id), single_site (1 carrier and no event of any other assembly
    # overlaps the same donor position), multi (>= 2 carriers), ge20 (>= 20, a subset of multi)
    CLS = ('single', 'single_site', 'multi', 'ge20')
    # B-results-94 (James 2026-10-27): the unit is a lesion (site; carriers = union of its member events' carriers), not an
    # exact event. single_site = single lesion and no event outside the lesion carried by another assembly overlaps any
    # member's donor span. Read the line's calls only at assays of events cited by that carrier.
    span = collections.defaultdict(list)
    for e in ev_by_id.values():
        if e.get('chr') != '':
            span[e['unit']].append((e['pos0'], e['pos0'] + max(1, len(e['ref'])), set(e.get('carriers', [])), ev2l[e['event_id']]))
    def single_site(L_):
        if L_['b_class'] == 'gene_absent':
            return True   # whole-gene absence: no site; same as single
        mine = set(L_['carriers'])
        return not any(b0 < a1 and a0 < b1 and (car - mine) for a0, a1 in L_['span'] for b0, b1, car, lid in span[L_['unit']] if lid != L_['lesion_id'])
    seen = set()
    def blank():
        return {c: collections.Counter() for c in CLS}
    by_asm = collections.defaultdict(blank); by_les = collections.defaultdict(blank)
    for r in rows:
        if r['call_scope'] != 'lof_calls' or r['status'] != 'LoF' or r['role'] != 'primary' or r['assembly'] not in pairs:
            continue
        p = pairs[r['assembly']]
        carried = collections.defaultdict(list)
        for e in filter(None, r['event_ids'].split(',')):
            if e in ev2l:
                carried[ev2l[e]].append(e)
        for lid, eids in sorted(carried.items()):
            L_ = lesions[lid]
            if (lid, r['assembly']) in seen:
                continue   # B-results-32/94: each lesion once per matched line
            seen.add((lid, r['assembly']))
            n = L_['n_carriers']
            cl = (['single'] + (['single_site'] if single_site(L_) else [])) if n == 1 else ['multi'] + (['ge20'] if n >= C.B_COMMON_CARRIERS else [])
            rws = sorted({i for e in eids for i in obs['ev_rows'].get(e, [])})
            if not rws:
                res = 'no_assay'
            else:
                # B-results-21 (round-4 reviews): only assays with usable k-mers (>= MIN_KMER_GROUPS ALT AND REF groups;
                # absence: T > 0) are tested, so an assay that can confirm but never contradict does not count
                ok = [x for x in rws if x in obs['usable']]
                if not ok:
                    res = 'no_usable_kmers'
                else:
                    v = calls[ok, p['col']]
                    res = 'confirmed' if (v == 1).any() else 'contradicted' if (v == 0).any() else 'line_not_callable'
            for c in cl:
                by_asm[r['assembly']][c][res] += 1
                if p['pair_status'] == 'matched':
                    by_les[L_['b_class']][c][res] += 1
    def cols(cn):
        o = {}
        for c in CLS:
            x = cn[c]; t = x['confirmed'] + x['contradicted'] + x['line_not_callable']   # B-results-21: tested = usable assay
            o.update({f'{c}_n_tested': t, f'{c}_n_confirmed': x['confirmed'], f'{c}_n_contradicted': x['contradicted'],
                      f'{c}_n_no_usable_kmers': x['no_usable_kmers'], f'{c}_n_line_not_callable': x['line_not_callable'], f'{c}_n_no_assay': x['no_assay'],
                      f'{c}_confirmed_rate': round(x['confirmed'] / (x['confirmed'] + x['contradicted']), 4) if x['confirmed'] + x['contradicted'] else '',
                      f'{c}_usable_assay_fraction': round(t / (t + x['no_usable_kmers'] + x['no_assay']), 4) if t + x['no_usable_kmers'] + x['no_assay'] else ''})
        return o
    tax = {r['assembly']: r['taxon_group'] for r in rows}
    ra = []
    for a in sorted(pairs):
        q = ep.get(a, {}) if ep else {}
        ra.append(dict(assembly=a, panel_name=pairs[a]['panel_name'],
                       pair_status=pairs[a]['pair_status'] + ('(excluded)' if pairs[a]['pair_status'] != 'matched' else ''),
                       taxon_group=tax.get(a, ''), sequencing_platform=q.get('sequencing_platform', ''), census_frameshift_rate=q.get('census_frameshift_rate', ''),
                       error_prone=q.get('error_prone', ''), **cols(by_asm[a])))
    write_tsv(out / 'supp_reseq_confirmation_by_assembly.tsv', ra, list(ra[0]) if ra else ['assembly'])
    rl = [dict(lesion_b_class=k, n_assembly_pairs=sum(1 for a in pairs if pairs[a]['pair_status'] == 'matched'), **cols(v)) for k, v in sorted(by_les.items())]
    tot = blank()
    for v in by_les.values():
        for c in CLS:
            tot[c].update(v[c])
    rl.append(dict(lesion_b_class='all', n_assembly_pairs=rl[0]['n_assembly_pairs'] if rl else 0, **cols(tot)))
    write_tsv(out / 'supp_reseq_confirmation_by_lesion.tsv', rl, list(rl[0]))

# B-rev9-1: per-rule leave-one-out attribution (RULE_NAMES / rule_changes) removed; only compare_previous remains

def not_evaluable_table(out, rows, prev_run=None):
    """B-results-16 (coordinator Q7): rows whose whole-allele test was not evaluable, by cause (allele_not_evaluable_cause;
    earlier runs: the allele test's first issue), now and in an earlier run copy (its calls/*.jsonl.gz)."""
    def cause(r):
        at = json.loads(r.get('allele_test') or '{}')
        if not at or at.get('evaluable', True):
            return None
        return r.get('allele_not_evaluable_cause') or (at.get('issues') or ['unknown'])[0]
    now = collections.Counter((r['call_scope'], cause(r)) for r in rows if cause(r))
    prev = collections.Counter()
    if prev_run:
        for r in it(Path(prev_run), 'calls'):
            c = cause(r)
            if c:
                prev[(r['call_scope'], c)] += 1
    keys = sorted(set(now) | set(prev))
    write_tsv(out / 'allele_not_evaluable_by_cause.tsv', [dict(call_scope=k[0], cause=k[1], n_rows_now=now[k], n_rows_previous=prev[k] if prev_run else '',
                                                              previous_run=str(prev_run or '')) for k in keys],
              ['call_scope', 'cause', 'n_rows_now', 'n_rows_previous', 'previous_run'])

def compare_previous(out, rows, prev):
    """Before/after status table on (unit, assembly) rows present in both this run and an earlier deliverables set."""
    old = {}
    for f in ('assembly_calls.tsv.gz', 'shared_model_flagged_calls.tsv.gz'):
        p = Path(prev) / f
        if p.exists():
            for r in csv.DictReader(gzip.open(p, 'rt'), delimiter='\t'):
                old[(r['unit'], r['assembly'])] = r['status']
    c = collections.Counter((r['call_scope'], old[(r['unit'], r['assembly'])], r['status']) for r in rows if (r['unit'], r['assembly']) in old)
    write_tsv(out / 'compare_previous.tsv', [dict(call_scope=k[0], status_before=k[1], status_now=k[2], n_rows=v, previous=str(prev)) for k, v in sorted(c.items())],
              ['call_scope', 'status_before', 'status_now', 'n_rows', 'previous'])

def bench(run, out, rows, events, T, meta, erows):
    R = collections.defaultdict(dict)
    for r in rows:
        R[r['unit']][r['assembly']] = r
    res = []
    def add(name, verdict, detail):
        res.append(dict(benchmark=name, result=verdict, detail=detail))
    truth = list(csv.DictReader(open(C.V5_LOCAL / 'benchmark/truth_alleles.tsv'), delimiter='\t'))
    tl = {t['allele_name']: [a for a in t['pangenome_assemblies'].split(',') if a] for t in truth}
    # ---- Y1
    y = R['Sobic.001G398100#primary']; ym = meta['Sobic.001G398100#primary']
    b = y['BTx623']
    add('Y1: BTx623 deletion is LoF', 'PASS' if b['status'] == 'LoF' else 'FAIL',
        f"BTx623 {b['status']} lesion={b['lesion_type']} via {b['verified_by']}; reason={b['status_reason'][:200]}; donor={ym['donor']}")
    from Bio import SeqIO
    rec = SeqIO.read(str(C.V5_LOCAL / 'ref/AY860968.1.gb'), 'genbank')
    ay = [f for f in rec.features if f.type == 'CDS'][0].qualifiers['translation'][0]
    # native proteins of intact assemblies from the loci are not in calls; use events-free check from the calls table
    intact = [a for a, r in y.items() if r['status'] == 'intact']
    lens = collections.Counter(r['native_len'] for a, r in y.items() if r['status'] == 'intact')
    nat = {a: r.get('native_prot', '') for a, r in y.items() if r.get('native_prot')}
    ids = {a: round(protein_identity(ay, nat[a]), 4) for a in intact if a in nat}
    full = [a for a in intact if a in nat and len(nat[a]) == 383 and ids[a] >= 0.95]
    func_expected = set(y) - set(tl['y1-ww']) - set(tl['Copia (exon-3 insertion)']) - set(tl['ins7759']) - set(tl['RTx430 haplotype'])
    add('Y1: full-length intact alleles recovered (match AY860968.1, 383 aa)', 'PASS' if full else 'FAIL',
        f"{len(intact)} intact assemblies; native lengths {dict(lens)}; {len(full)} with 383-aa ORF and >=0.95 identity to AAX44239.1; "
        f"identity range {min(ids.values()) if ids else 'NA'}-{max(ids.values()) if ids else 'NA'}; intact among expected-functional assemblies: "
        f"{len(set(intact) & func_expected)}/{len(func_expected)}")
    for name, kinds in (('y1-ww', ('exon_deletion', 'gene_absent', 'start_lost', 'splice_site')), ('Copia (exon-3 insertion)', ('insertion_ge50', 'frameshift', 'stop_gained')),
                        ('ins7759', ('insertion_ge50', 'frameshift', 'stop_gained'))):
        car = [a for a in tl[name] if a in y]
        hit = [a for a in car if y[a]['status'] == 'LoF' and set(y[a]['lesion_type'].split(',')) & set(kinds)]
        st_ = collections.Counter(y[a]['status'] for a in car)
        add(f'Y1: known LoF allele {name} recalled', 'PASS' if car and len(hit) >= 0.5 * len(car) else 'FAIL',
            f"{len(hit)}/{len(car)} carriers called LoF with {kinds}; statuses {dict(st_)}")
    car = tl['RTx430 haplotype']
    add('Y1: RTx430 in-frame haplotype (curated LoF/reduced)', 'REPORT', f"not an LoF lesion class in B by design; statuses {dict(collections.Counter(y[a]['status'] for a in car if a in y))}")
    car = tl['intron-2 deletion']
    add('Y1: intron-2 deletion (functional control)', 'PASS' if not any(y[a]['status'] == 'LoF' for a in car if a in y) else 'FAIL',
        f"statuses {dict(collections.Counter(y[a]['status'] for a in car if a in y))} (must not be LoF)")
    # ---- Tan1
    t = R['Sobic.004G280800#primary']; tm = meta['Sobic.004G280800#primary']
    # B-results-35: the Tan1 truth alleles are checked on their own carriers (>= 50% of the pangenome carriers LoF)
    for t_ in truth:
        if t_['gene_id'] == 'Sobic.004G280800' and t_['is_LoF'] == 'yes':
            car = [a for a in t_['pangenome_assemblies'].split(',') if a in t]
            if car:
                k = sum(1 for a in car if t[a]['status'] == 'LoF')
                add(f"Tan1: known LoF allele {t_['allele_name']} recalled on its carriers", 'PASS' if k >= 0.5 * len(car) else 'FAIL',
                    f"{k}/{len(car)} carriers LoF; statuses {dict(collections.Counter(t[a]['status'] for a in car))}")
    add('Tan1: BTx623 frameshift is LoF', 'PASS' if t['BTx623']['status'] == 'LoF' and 'frameshift' in t['BTx623']['lesion_type'] else 'FAIL',
        f"BTx623 {t['BTx623']['status']} {t['BTx623']['lesion_type']}@{t['BTx623']['lesion_positions_aa']} via {t['BTx623']['verified_by']}; donor={tm['donor']}; reason={t['BTx623']['status_reason'][:150]}")
    tl_ = collections.Counter(r['native_len'] for r in t.values() if r['status'] == 'intact')
    add('Tan1: functional allele is 353 aa, not the 369-aa read-through', 'PASS' if T['Sobic.004G280800#primary']['qlen'] == 353 and tl_ and tl_.most_common(1)[0][0] == 353 else 'FAIL',
        f"template {T['Sobic.004G280800#primary']['qlen']} aa ({T['Sobic.004G280800#primary']['template_source']}); intact native lengths {dict(tl_)}")
    # ---- LAC14
    l = R['Sobic.004G236000#primary']
    cc = collections.Counter(r['status'] for r in l.values())
    add('SbLAC14: intact', 'PASS' if l['BTx623']['status'] == 'intact' else 'FAIL', f"BTx623 {l['BTx623']['status']}; all assemblies {dict(cc)}; template {T['Sobic.004G236000#primary']['template_source']} {T['Sobic.004G236000#primary']['qlen']} aa")
    # ---- F3'H array
    for g in ('004G200744', '004G200833', '004G200788', '004G200900', '004G201100'):
        unit = f'Sobic.{g}#primary'
        rr = R.get(unit, {})
        cc = collections.Counter(r['status'] for r in rr.values())
        b = rr.get('BTx623', {})
        ok = b.get('status') == ('uncertain' if T[unit]['call_scope'] == 'presence_only' else 'intact') and 'not_at_btx623_ortholog_hit' not in b.get('flags', '')
        add(f"F3'H array: Sobic.{g} ({T[unit]['a_status']}, {T[unit]['template_source']})", 'PASS' if ok else 'CHECK',
            f"BTx623 {b.get('status')} flags={b.get('flags')}; assemblies {dict(cc)}; LoF lesions {dict(collections.Counter(r['lesion_type'] for r in rr.values() if r['status']=='LoF'))}")
        su = R.get(f'Sobic.{g}#shared')
        if su:
            add(f"F3'H array: Sobic.{g} shared-model flagged class", 'REPORT', f"{dict(collections.Counter(r['status'] for r in su.values()))}")
    # ---- Tan2, 190200, 190400
    t2 = R['Sobic.002G076600#primary']
    tan2 = [t for t in truth if t['gene_id'] == 'Sobic.002G076600' and t['is_LoF'] == 'yes' and t['n_assemblies'] not in ('0', '')]
    det = []
    for t in tan2:
        car = [a for a in t['pangenome_assemblies'].split(',') if a in t2]
        det.append(f"{t['allele_name']}: {sum(1 for a in car if t2[a]['status']=='LoF')}/{len(car)} LoF ({dict(collections.Counter(t2[a]['status'] for a in car))})")
    n_rec = sum(1 for t in tan2 if [a for a in t['pangenome_assemblies'].split(',') if a in t2] and
                sum(1 for a in t['pangenome_assemblies'].split(',') if a in t2 and t2[a]['status'] == 'LoF') >= 0.5 * len([a for a in t['pangenome_assemblies'].split(',') if a in t2]))
    add('Tan2: tested as btx623_unconfirmed (rev 2); known alleles recovered?', 'REPORT',
        f"call_scope {T['Sobic.002G076600#primary']['call_scope']}, basis {T['Sobic.002G076600#primary']['template_basis']}; BTx623 {t2['BTx623']['status']}; "
        f"{n_rec}/{len(tan2)} assembly-present alleles recovered (>=50% carriers LoF); " + '; '.join(det))
    s = R.get('Sobic.002G190200#shared', {})
    ints = [a for a, r in s.items() if r['status'] == 'intact']
    add('002G190200: in the flagged shared-model class', 'PASS' if ints else 'FAIL',
        f"[reads the #shared unit (shared_model_flagged); truth_recall.tsv reports the better of #primary (presence_only) and #shared] "
        f"shared unit statuses {dict(collections.Counter(r['status'] for r in s.values()))}; intact (>=0.90 of {T['Sobic.002G190200#shared']['qlen']} aa) in {len(ints)}; "
        f"light-haplotype truth carriers called LoF: {sum(1 for a in tl['light (BTx623-type) degraded haplotype'] if a in s and s[a]['status']=='LoF')}/{len([a for a in tl['light (BTx623-type) degraded haplotype'] if a in s])}")
    p4 = R['Sobic.002G190400#primary']
    dk = [a for a in tl['dark haplotype broken copy'] if a in p4]
    add('002G190400: A disrupted, report only', 'REPORT', f"A {T['Sobic.002G190400#primary']['a_status']}; statuses {dict(collections.Counter(r['status'] for r in p4.values()))}; "
        f"dark-haplotype truth carriers LoF {sum(1 for a in dk if p4[a]['status']=='LoF')}/{len(dk)}; donor {meta['Sobic.002G190400#primary']['donor']}")
    # ---- curated truth set recall (historical denominator 27)
    kinds = {'frameshift': ('frameshift', 'insertion_ge50'), 'stop': ('stop_gained',), 'TE insertion': ('insertion_ge50', 'frameshift', 'stop_gained'),
             'splice': ('splice_site', 'exon_deletion'), 'deletion': ('exon_deletion', 'gene_absent', 'start_lost', 'splice_site'),
             'whole-haplotype': ('frameshift', 'stop_gained', 'exon_deletion', 'splice_site', 'insertion_ge50', 'start_lost'), 'other': ()}
    tr = []
    denom = 0; rec_call = 0; rec_seq = 0
    for t in truth:
        g = t['gene_id']; unit = g + '#primary'
        car = [a for a in t['pangenome_assemblies'].split(',') if a and not a.startswith('(')]
        in_den = t['is_LoF'] == 'yes' and t['n_assemblies'] not in ('0', 'NA', '')
        denom += in_den
        row = dict(gene=g, allele=t['allele_name'], is_LoF=t['is_LoF'], lesion_type=t['lesion_type'], n_truth_assemblies=t['n_assemblies'], in_denominator_27=int(in_den))
        units = [x for x in (unit, g + '#shared') if x in R]
        if not units:
            row.update(b_scope='not_tested(no_A_row)' if g not in {u['gene'] for u in T.values()} else 'not_tested', called_LoF_matching_type='', called_LoF_any_type='', seq_event='', recovered_call=0, recovered_sequence=0)
            tr.append(row); continue
        best = None
        for un in units:
            rr = R[un]; ks = kinds.get(t['lesion_type'], ())
            hit = [a for a in car if a in rr and rr[a]['status'] == 'LoF' and set(rr[a]['lesion_type'].split(',')) & set(ks)]
            ev = [e for e in erows if e['unit'] == un and e['b_class'] in ks and car and len(set(e['carriers'].split(',')) & set(car)) >= 0.5 * len(car)]
            cand = dict(b_scope=f"{un}:{T[un]['call_scope']}", called_LoF_matching_type=f"{len(hit)}/{len([a for a in car if a in rr])}",
                        called_LoF_any_type=f"{sum(1 for a in car if a in rr and rr[a]['status'] == 'LoF')}/{len([a for a in car if a in rr])}",
                        statuses=json.dumps(dict(collections.Counter(rr[a]['status'] for a in car if a in rr))),
                        seq_event=','.join(e['event_id'] for e in ev[:3]), recovered_call=int(bool(car) and len(hit) >= 0.5 * len(car)),
                        recovered_sequence=int(bool(ev)))
            if best is None or (cand['recovered_call'], cand['recovered_sequence']) > (best['recovered_call'], best['recovered_sequence']):
                best = cand
        row.update(best)
        if t['is_LoF'] in ('false_lead', 'no'):
            # B-results-76: a false lead is scored on its own allele: a carrier counts only if it is LoF with the lead's lesion
            # kind (e.g. 004G236000 Grassl is LoF on a real Q216* stop, not on the curated homopolymer indel)
            ks_ = kinds.get(t['lesion_type'], ())
            row['false_LoF_calls'] = sum(1 for a in car if a in R[units[0]] and R[units[0]][a]['status'] == 'LoF'
                                         and (not ks_ or set(R[units[0]][a]['lesion_type'].split(',')) & set(ks_)))
        tr.append(row)
        if in_den:
            rec_call += row['recovered_call']; rec_seq += row['recovered_sequence']
    write_tsv(out / 'truth_recall.tsv', tr, ['gene', 'allele', 'is_LoF', 'lesion_type', 'n_truth_assemblies', 'in_denominator_27', 'b_scope', 'called_LoF_matching_type', 'called_LoF_any_type', 'statuses',
                                            'seq_event', 'recovered_call', 'recovered_sequence', 'false_LoF_calls'])
    add('Curated truth set recall (historical denominator 27)', 'REPORT',
        f"assembly-call recall {rec_call}/{denom}; exact-sequence-event recall {rec_seq}/{denom} (v5.4 sequence recall was 13/27 without large insertions, 17/27 with; historical blind v3 15/27)")
    fl = [x for x in tr if x['is_LoF'] in ('false_lead', 'no') and x.get('false_LoF_calls')]
    add('Curated false leads / negative controls not called LoF', 'PASS' if not fl else 'FAIL',
        '; '.join(f"{x['gene']} {x['allele']}: {x['false_LoF_calls']} LoF" for x in fl) or 'none called LoF')
    write_tsv(out / 'benchmark_report.tsv', res, ['benchmark', 'result', 'detail'])
    with open(out / 'benchmark_report.md', 'w') as f:
        f.write('# Workflow B genome-wide run: benchmark report\n\n| Benchmark | Result | Detail |\n|---|---|---|\n')
        for x in res:
            f.write(f"| {x['benchmark']} | {x['result']} | {x['detail'].replace('|', '/')} |\n")

if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('run'); p.add_argument('--out', default=str(C.ROOT / 'pilot'))
    p.add_argument('--compare', help='earlier deliverables directory (e.g. pilot_rev2_snapshot) for a before/after table on shared rows')
    p.add_argument('--compare-run', help='earlier local run copy (its calls/) for allele_not_evaluable_by_cause.tsv (B-results-16)')
    a = p.parse_args(); main(a.run, a.out, a.compare, a.compare_run)
