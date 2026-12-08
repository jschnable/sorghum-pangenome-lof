#!/usr/bin/env python3
"""v3.8: summarize the assembled Workflow A release and check the regression genes.
v3.7 summary (work/step6_v3_7; same 24 regression tests as v3.2, Tan2 expected model_uncertain; V33 column counts).
v3.2 summary (work/step6_v3_2; Tan2 expectation model_uncertain = known benchmark false negative, V32-2; adds outgroup_veto counts).
v3.1 summary (copy of 09_v3_summary.py on work/step6_v3_1; adds the V31 columns and the 002G190200 test).
v3 summary: status / lesion_type / tier counts, transcript-fallback outcomes by category, regression tests."""
import sys, os, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cv6lib as L
import v38_paths
W = v38_paths.in_dir('V38_STEP6_DIR', 'step-6 work dir')   # V38-15 (v3.7: work/step6_v3_7 hardcoded)
release = v38_paths.in_dir('V38_RELEASE_OUT', 'Workflow A release')
st = {r['gene']: r for r in L.read_tsv(release + '/ancestral_structure.tsv')}
gs = {r['gene']: r for r in L.read_tsv(os.environ.get('CV6_STEP5_OUT', L.BASE + '/work/step5') + '/gene_support.tsv')}
print('## status (genes with an ancestral model)')
c = collections.Counter(r['btx623_model_status'] for r in st.values()); [print(f'{k}\t{v}') for k, v in c.most_common()]
print(f"no_ancestral_model\t{len(gs) - len(st)}")
print('\n## Workflow B template eligibility')
for (status, usable), count in sorted(collections.Counter(
        (row['btx623_model_status'], row['b_template_usable']) for row in st.values()).items()):
    print(f'{status}\t{usable}\t{count}')
print('\n## matches sub-columns')
m = [r for r in st.values() if r['btx623_model_status'] == 'matches']
print('annotation_corrected\t', sum(r['btx623_annotation_corrected'] == 'yes' for r in m))
print('minor_disruption\t', sum(bool(r['minor_disruption']) for r in m))
print('transcript_override\t', sum(r['transcript_confirmed'] == 'overridden' for r in m))
print('with equivalent_differences\t', sum(bool(r['equivalent_differences']) for r in m))
print('rescued_microexons\t', sum(bool(r['rescued_microexons']) for r in st.values()), ' unplaceable_microexons\t', sum(bool(r['unplaceable_microexons']) for r in st.values()))
print('\n## v3.1 columns')
print('shared_ancestral_model set\t', sum(bool(r['shared_ancestral_model']) for r in st.values()),
      ' by status', dict(collections.Counter(r['btx623_model_status'] for r in st.values() if r['shared_ancestral_model'])))
print('excluded_species set\t', sum(bool(r['excluded_species']) for r in st.values()))
print('disrupted with threshold_only_with_rice=yes\t', sum(r['threshold_only_with_rice'] == 'yes' for r in st.values()))
print('break_local_identity < 0.4 among disrupted\t', sum(1 for r in st.values() if r['btx623_model_status'] == 'disrupted' and r['break_local_identity'] != '' and float(r['break_local_identity']) < 0.4))
print('partner test computed (array_level_only)\t', sum(r['partner_raw_identity_gap'] != '' for r in st.values()),
      ' raw identity gap >= 0.15 (decision):', sum(1 for r in st.values() if r['partner_raw_identity_gap'] != '' and float(r['partner_raw_identity_gap']) >= 0.15),
      ' identity x coverage gap >= 0.15 (audit only):', sum(1 for r in st.values() if r['partner_identity_gap'] != '' and float(r['partner_identity_gap']) >= 0.15))
print('same_lesion_as set (disrupted)\t', sum(bool(r['same_lesion_as']) for r in st.values()), ' shared_model_low_identity\t', sum(bool(r['shared_model_low_identity']) for r in st.values()), ' shared_model_flag\t', sum(bool(r['shared_model_flag']) for r in st.values()))
print('6c error outcomes\t', sum(1 for r in L.read_tsv(W + '/transcript_fallback.tsv') if r['outcome'] == 'error'))
print('compensating_short_intron\t', sum(bool(r['compensating_short_intron']) for r in st.values()))
print('outgroup_veto column set\t', sum(bool(r['outgroup_veto']) for r in st.values()), dict(collections.Counter(r['outgroup_veto'].split('|')[0] for r in st.values() if r['outgroup_veto'])))
print('disrupted with any rice_needed_for_threshold\t', sum(bool(r['rice_needed_for_threshold']) and r['btx623_model_status'] == 'disrupted' for r in st.values()))
print('\n## lesion_type (disrupted)')
c = collections.Counter(r['lesion_type'] for r in st.values() if r['btx623_model_status'] == 'disrupted'); [print(f'{k}\t{v}') for k, v in c.most_common()]
print('\n## model_uncertain reasons')
c = collections.Counter(r['status_reason'].split('(')[0].split(':')[0] for r in st.values() if r['btx623_model_status'] == 'model_uncertain'); [print(f'{k}\t{v}') for k, v in c.most_common()]
print('\n## tier x status')
tc = collections.Counter((gs[g]['tier'], st[g]['btx623_model_status'] if g in st else 'no_ancestral_model') for g in gs)
tiers = ['conserved', 'andropogoneae_only', 'panicoid_non_andropogoneae', 'weak', 'sorghum_specific']
cols = ['matches', 'disrupted', 'model_uncertain', 'no_ancestral_model']
print('tier\t' + '\t'.join(cols) + '\ttotal')
for t in tiers: print(t + '\t' + '\t'.join(str(tc[(t, c_)]) for c_ in cols) + f"\t{sum(tc[(t, c_)] for c_ in cols)}")
print('\n## transcript fallback outcome by protein-based category')
tf = L.read_tsv(W + '/transcript_fallback.tsv')
cat = lambda r: ('annotation_corrected' if r['annotation_corrected'] == 'yes' and r['protein_status'] == 'matches' else r['protein_status'])
c = collections.Counter((cat(r), r['outcome']) for r in tf)
print('category\toverridden\tyes\tno_evidence\ttotal')
for k in ['disrupted', 'model_uncertain', 'annotation_corrected']:
    print(k + '\t' + '\t'.join(str(c[(k, o)]) for o in ['overridden', 'yes', 'no_evidence']) + f"\t{sum(c[(k, o)] for o in ['overridden', 'yes', 'no_evidence'])}")
les = {r['gene']: r['lesion_type'] for r in st.values()}
c2 = collections.Counter((les.get(r['gene'], ''), r['outcome']) for r in tf if r['protein_status'] == 'disrupted')
print('\n## disrupted fallback by lesion_type'); [print(f'{k[0]}\t{k[1]}\t{v}') for k, v in sorted(c2.items())]
print('\n## regression tests')
T = [('Sobic.002G076600', 'Tan2 (structure uncertain; usable template)', lambda r: r['btx623_model_status'] == 'model_uncertain' and r['b_template_usable'] == 'true'),
     ('Sobic.009G260500', 'microexon', lambda r: r['btx623_model_status'] == 'matches'),
     ('Sobic.010G092750', 'microexon', lambda r: r['btx623_model_status'] == 'matches'),
     ('Sobic.003G027000', 'microexon', lambda r: r['btx623_model_status'] == 'matches'),
     ('Sobic.003G005000', 'microexon', lambda r: r['btx623_model_status'] == 'matches'),
     ('Sobic.008G041100', 'microexon', lambda r: r['btx623_model_status'] == 'matches'),
     ('Sobic.003G005500', 'real disruption (V3-7)', lambda r: r['btx623_model_status'] == 'disrupted'),
     ('Sobic.001G341900', 'override reverted', lambda r: r['btx623_model_status'] == 'disrupted'),
     ('Sobic.002G009900', 'override reverted', lambda r: r['btx623_model_status'] == 'disrupted'),
     ('Sobic.010G173032', 'override reverted', lambda r: r['btx623_model_status'] == 'disrupted'),
     ('Sobic.001G048400', 'false splice', lambda r: r['btx623_model_status'] != 'disrupted'),
     ('Sobic.004G215600', 'false splice', lambda r: r['btx623_model_status'] != 'disrupted'),
     ('Sobic.004G001000', 'false splice', lambda r: r['btx623_model_status'] != 'disrupted'),
     ('Sobic.005G002000', 'false splice', lambda r: r['btx623_model_status'] != 'disrupted'),
     ('Sobic.007G134650', 'false splice', lambda r: r['btx623_model_status'] != 'disrupted'),
     ('Sobic.004G200788', 'F3H fragment', lambda r: r['btx623_model_status'] != 'matches'),
     ('Sobic.007G184600', 'no start lesion on micro-exon', lambda r: 'start' not in r['lesion_type']),
     ('Sobic.001G398100', 'Y1 deletion', lambda r: r['btx623_model_status'] == 'disrupted' and 'deletion' in r['lesion_type']),
     ('Sobic.004G280800', 'Tan1 fs ~0.87', lambda r: r['btx623_model_status'] == 'disrupted' and 'frameshift' in r['lesion_type'] and abs(float(r['break_position_frac'] or 0) - 0.87) < 0.03),
     ('Sobic.008G006900', 'deletion', lambda r: r['btx623_model_status'] == 'disrupted' and 'deletion' in r['lesion_type']),
     ('Sobic.004G200833', '200833 corrected', lambda r: r['btx623_model_status'] == 'matches' and r['btx623_annotation_corrected'] == 'yes'),
     ('Sobic.004G236000', 'SbLAC14', lambda r: r['btx623_model_status'] == 'matches'),
     ('Sobic.005G198150', 'unreliable', lambda r: r['btx623_model_status'] == 'model_uncertain'),
     ('Sobic.002G190200', '190200 uncertain + shared model 190400 (V31-1)', lambda r: r['btx623_model_status'] == 'model_uncertain' and r['shared_ancestral_model'] == 'Sobic.002G190400'),
     ('Sobic.002G190400', '190400 (report)', lambda r: True)]
for g, nm, f in T:
    r = st[g]
    print(f"{nm}\t{g}\t{'PASS' if f(r) else 'FAIL'}\t{r['btx623_model_status']}\ttemplate={r['b_template_usable']}\tlesion={r['lesion_type']}\tpos={r['break_position_frac']}\tsp={r['break_supporting_species']}\tmissing_aa={r['missing_aa']}\tcorrected={r['btx623_annotation_corrected']}\ttranscript={r['transcript_confirmed']}\tshared={r['shared_ancestral_model']}({r['shared_model_len_ratio']})\treason={r['status_reason'][:120]}")
print('tests (excluding report-only):', sum(1 for g, nm, f in T if 'report' not in nm), ' PASS:', sum(1 for g, nm, f in T if 'report' not in nm and f(st[g])))
if any(not check(st[gene]) for gene, name, check in T if 'report' not in name):
    sys.exit('Workflow A regression test failed')
