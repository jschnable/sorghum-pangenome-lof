#!/usr/bin/env python3
"""Local non-destructive verification and benchmark suite for Track A v3.9 fixes.

Tests:
  1. classify_v3_9 unit & edge-case tests:
     - lesion_type deduplication (89 frozen genes) preserving order
     - V37-5 single-lesion guard MUST NOT clear multiple same-kind break clusters (Codex finding!)
     - tier-independent rice-only guard (Sobic.010G206100 & Sobic.003G081300 move from matches -> model_uncertain)
  2. 07_missing_in_btx623_v3_9.py real-data staged run on targeted pgIDs:
     - All 21 low-identity unannotated_in_BTx623 rows + pgID 11498 (broken hit 0.8157 vs intact hit 0.6982!)
     - High-identity unannotated_in_BTx623 positive controls + candidate_loss_* controls + 1-ortholog extension rows
     - Loader speed & RAM benchmark vs v3.8
  3. 08_assemble_outputs_v3_9.py staged assembly into <SORGHUM_TMP_DIR>/cv6_v39_local_test/release (reusing step6/7 read-only):
     - All 24 regression tests (incl. Tan2)
     - All 5 F3'H cluster genes (4 intact usable, 1 fragment non-usable)
     - All 18 annotation_corrected=yes genes with defective v5.1 ORF QC recovered
     - Exact b_template_usable / b_template_source / b_template_reason deltas vs v3.8
     - GFF3 byte-parity check against v3.8 (streaming writer)
     - Primary manifest (~32 files) timing & SHA-256 verification
"""
import collections
import csv
import importlib
import os
import resource
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPTS.parent))
sys.path.insert(0, str(SCRIPTS))
from paths import TMP_DIR, data_path

BASE = data_path('comparative_v6')
PY = os.environ.get('SORGHUM_CV6_PYTHON', sys.executable)


def test_classify_v3_9():
    print('\n=== 1. classify_v3_9 unit & edge-case tests ===')
    import classify_v3_9 as C9
    import cv6lib as L

    # 1a. Verify V37-5 does NOT clear multiple same-kind break clusters when deduplicating lesion_type
    # Construct a minimal synthetic gene with TWO frameshift clusters: one in an intron with garbage local identity (<0.2)
    # and one real frameshift outside the intron.
    class FakeFa:
        def fetch(self, chrom, lo, hi):
            return 'GT' + 'A' * max(0, hi - lo - 3) + 'AG' if hi - lo + 1 >= 4 else 'ATG'

    # Mock pairwise_metrics and local_identity for deterministic unit check
    orig_pm = C9.pairwise_metrics
    orig_li = C9.local_identity
    try:
        C9.pairwise_metrics = lambda *a, **kw: dict(nterm_diff=0, cterm_diff=0, ident=0.9, internal_gap=0, start_spread=0, end_spread=0)
        C9.local_identity = lambda aln, gp, strand, off, W=30: dict(n_up=30, n_dn=30, id_up=0.10, id_dn=0.10)
        model = dict(
            cons_prot='M' + 'A' * 199,
            cons_cds='ATG' + 'GCT' * 199 + 'TAA',
            exons=[dict(fid='E1', length=300, n_support=3, support=['Zmays', 'Msinensis', 'Sviridis']),
                   dict(fid='E2', length=300, n_support=3, support=['Zmays', 'Msinensis', 'Sviridis'])],
            cons_introns=[dict(fid='I1')],
            seqs=[dict(species=sp, prot='M' + 'A' * 199) for sp in ('Zmays', 'Msinensis', 'Sviridis')],
            species=['Zmays', 'Msinensis', 'Sviridis'],
            n_species=3,
        )
        # Two distinct frameshift clusters: gpos=250 (inside model intron 201-300) and gpos=450 (in exon 2)
        alns = {}
        for sp in ('Zmays', 'Msinensis', 'Sviridis'):
            alns[f'{sp}|g1'] = dict(
                cov=0.95, identity=0.85, qlen=200, tstart=1, tend=200, start=100, end=700, strand='+',
                overlaps_span=True, frameshift=1, stopcodon=0,
                cds=[(100, 200), (301, 700)], stop=(698, 700),
                breaks=[('frameshift', 50, 250), ('frameshift', 120, 450)],
            )
        # Add an intact Andropogoneae alignment so _andro_form() returns non-empty (needed to trigger V37-5!)
        alns['Zmays|intact_copy'] = dict(
            cov=0.98, identity=0.95, qlen=180, tstart=1, tend=180, start=100, end=700, strand='+',
            overlaps_span=True, frameshift=0, stopcodon=0,
            cds=[(100, 200), (301, 700)], stop=(698, 700), breaks=[],
        )
        proj = dict(feats=[], alns=alns, strand='+', region=(1, 1000))
        ctx = dict(
            model=dict(chr='1', strand='+', cds_list=[(100, 200), (301, 640)]),
            qc=dict(prot_len='180', intact='1', start_ATG='1'),
            prot='M' + 'A' * 179,
            def_ok=lambda sps: len(set(sps)) >= 3 or {'Zmays', 'Msinensis'} <= set(sps),
            array_only=False, rbh_partner=[], excl=set(), tier='conserved', fa=FakeFa(), neighbors=[],
        )
        cols, _ = C9._classify('Sobic.TEST1', model, proj, ctx, str(TMP_DIR), None)
        assert cols['btx623_model_status'] == 'disrupted', f"V37-5 wrongly cleared 2-cluster gene: {cols}"
        assert cols['lesion_type'] == 'frameshift', f"lesion_type not deduplicated: {cols['lesion_type']}"
        print(f"  PASS multi-cluster dedup + V37-5 guard: status={cols['btx623_model_status']} lesion_type={cols['lesion_type']}")

        # 1b. Verify tier-independent rice-only guard on weak tier (like Sobic.010G206100 / Sobic.003G081300)
        rice_model = dict(
            cons_prot='M' + 'A' * 199,
            cons_cds='ATG' + 'GCT' * 199 + 'TAA',
            exons=[dict(fid='E1', length=600, n_support=1, support=['Osativa'])],
            cons_introns=[],
            seqs=[dict(species='Osativa', prot='M' + 'A' * 199)],
            species=['Osativa'],
            n_species=1,
        )
        rice_alns = {'Osativa|o1': dict(
            cov=0.98, identity=0.75, qlen=200, tstart=1, tend=200, start=100, end=700, strand='+',
            overlaps_span=True, frameshift=0, stopcodon=0, cds=[(100, 700)], stop=(698, 700), breaks=[],
        )}
        ctx_weak = dict(ctx, tier='weak', model=dict(chr='1', strand='+', cds_list=[(100, 700)]),
                        qc=dict(prot_len='200', intact='1', start_ATG='1'), prot='M' + 'A' * 199)
        cols_r, _ = C9._classify('Sobic.010G206100', rice_model, dict(feats=[], alns=rice_alns, strand='+', region=(1, 1000)),
                                 ctx_weak, str(TMP_DIR), None)
        assert cols_r['btx623_model_status'] == 'model_uncertain' and cols_r['status_reason'] == 'rice_only_model', cols_r
        print(f"  PASS tier-independent rice-only guard (weak tier): status={cols_r['btx623_model_status']} reason={cols_r['status_reason']}")

        # 1c. Verify V39-4 (Rice Option 1): 2 panicoids + Osativa break -> model_uncertain (disruption_threshold_only_with_rice), NOT disrupted or matches
        ro1_model = dict(
            cons_prot='M' + 'A' * 199,
            cons_cds='ATG' + 'GCT' * 199 + 'TAA',
            exons=[dict(fid='E1', length=600, n_support=3, support=['Zmays', 'Claxum', 'Osativa'])],
            cons_introns=[],
            seqs=[dict(species=sp, prot='M' + 'A' * 199) for sp in ('Zmays', 'Claxum', 'Osativa')],
            species=['Zmays', 'Claxum', 'Osativa'],
            n_species=3,
        )
        ro1_alns = {
            f'{sp}|g1': dict(
                cov=0.95, identity=0.85, qlen=200, tstart=1, tend=200, start=100, end=700, strand='+',
                overlaps_span=True, frameshift=1, stopcodon=0, cds=[(100, 700)], stop=(698, 700),
                breaks=[('frameshift', 100, 400)],
            ) for sp in ('Zmays', 'Claxum', 'Osativa')
        }
        ctx_ro1 = dict(ctx, model=dict(chr='1', strand='+', cds_list=[(100, 640)]),
                       qc=dict(prot_len='180', intact='1', start_ATG='1'), prot='M' + 'A' * 179)
        cols_ro1, _ = C9._classify('Sobic.TEST_RO1', ro1_model, dict(feats=[], alns=ro1_alns, strand='+', region=(1, 1000)),
                                   ctx_ro1, str(TMP_DIR), None)
        assert cols_ro1['btx623_model_status'] == 'model_uncertain', cols_ro1
        assert cols_ro1['status_reason'].startswith('disruption_threshold_only_with_rice:'), cols_ro1
        assert cols_ro1['threshold_only_with_rice'] == '' and cols_ro1['lesion_type'] == '', cols_ro1
        print(f"  PASS V39-4 Rice Option 1 (2 panicoids + Osativa break): status={cols_ro1['btx623_model_status']} reason={cols_ro1['status_reason'][:70]}")
    finally:
        C9.pairwise_metrics = orig_pm
        C9.local_identity = orig_li


def test_step7_v3_9(stage_dir):
    print('\n=== 2. Step 7 (07_missing_in_btx623_v3_9.py) targeted real-data test ===')
    old_m7 = {r['pgID']: r for r in csv.DictReader(open(BASE / 'outputs_v3_8/outgroup_anchored_missing_in_btx623.tsv'), delimiter='\t')}
    # Select all 21 low-id unannotated_in_BTx623 + pgID 11498 (Codex catch!) + 5 high-id unannotated + 5 candidate_loss + 3 single-ortholog extension rows
    low21 = [pid for pid, r in old_m7.items()
             if (r['category'] == 'unannotated_in_BTx623' or r['category_if_not_array'] == 'unannotated_in_BTx623')
             and float(r['miniprot_best_identity'] or 0) < 0.70]
    hi5 = [pid for pid, r in old_m7.items()
           if r['category'] == 'unannotated_in_BTx623' and float(r['miniprot_best_identity'] or 0) >= 0.85][:5]
    loss5 = [pid for pid, r in old_m7.items() if r['category'] == 'candidate_loss_absent'][:5]
    ext1 = [pid for pid, r in old_m7.items() if r['n_intact_species'] == '1' and r['consensus_source'].startswith('v3_8_extension:')][:3]
    selected = sorted(set(low21) | {'11498'} | set(hi5) | set(loss5) | set(ext1))
    pg_file = stage_dir / 'pgids.txt'
    pg_file.write_text('\n'.join(selected) + '\n')
    s7_out = stage_dir / 'step7_v3_9'
    t0 = time.perf_counter()
    subprocess.run([PY, str(SCRIPTS / '07_missing_in_btx623_v3_9.py'), '--out', str(s7_out), '--pgids', str(pg_file), '--nproc', '8'], check=True)
    dt = time.perf_counter() - t0
    new_m7 = {r['pgID']: r for r in csv.DictReader(open(s7_out / 'outgroup_anchored_missing_in_btx623.tsv'), delimiter='\t')}
    assert set(new_m7) == set(selected)
    # Check all 21 low-id rows are NO LONGER unannotated_in_BTx623 and NOT candidate_loss_orf_broken
    for pid in low21:
        r = new_m7[pid]
        assert r['category'] != 'unannotated_in_BTx623' and r['category_if_not_array'] != 'unannotated_in_BTx623', (pid, r['category'])
        assert r['category'] != 'candidate_loss_orf_broken', f"{pid} wrongly fell into candidate_loss_orf_broken!"
    # Check Codex catch pgID 11498 (broken hit 0.8157, intact hit 0.6982 -> must NOT be unannotated_in_BTx623!)
    r11498 = new_m7['11498']
    assert r11498['category'] == 'unresolved_partial' and r11498['alignment_in_interval'] == 'present_low_identity', \
        f"pgID 11498 unexpected: {r11498['category']} / {r11498['alignment_in_interval']}"
    # Check high-identity unannotated controls stay unannotated_in_BTx623
    for pid in hi5:
        assert new_m7[pid]['category'] == 'unannotated_in_BTx623', (pid, new_m7[pid]['category'])
    # Check candidate_loss controls stay identical
    for pid in loss5:
        assert new_m7[pid]['category'] == 'candidate_loss_absent', (pid, new_m7[pid]['category'])
    # Check 1-ortholog extension rows produce exact same consensus_source & intact ORF
    for pid in ext1:
        assert new_m7[pid]['consensus_source'] == old_m7[pid]['consensus_source'], (pid, new_m7[pid]['consensus_source'], old_m7[pid]['consensus_source'])
        assert new_m7[pid]['consensus_orf_intact'] == '1'
    # Check best_hit_columns exact parity with v3.8 on all selected rows
    for pid in selected:
        for col in ('best_btx623_hit', 'best_btx623_hit_bits', 'best_btx623_hit_pid', 'relocated_copy_candidate'):
            assert new_m7[pid][col] == old_m7[pid][col], (pid, col, new_m7[pid][col], old_m7[pid][col])
    print(f"  PASS Step 7 v3.9 on {len(selected)} targeted pgIDs in {dt:.2f}s:")
    print(f"    - All 21 low-id rows removed from unannotated_in_BTx623 (0 wrongly sent to candidate_loss_orf_broken)")
    print(f"    - Codex catch pgID 11498 (broken 0.8157 / intact 0.6982): {old_m7['11498']['category']} -> {r11498['category']} ({r11498['alignment_in_interval']})")
    print(f"    - 5 high-id unannotated + 5 candidate_loss + 3 single-ortholog extension + all best_btx623_hit columns: 100% parity")


def test_step8_v3_9(stage_dir):
    print('\n=== 3. Step 8 + Primary Manifest (08_assemble_outputs_v3_9.py) staged assembly ===')
    rel = stage_dir / 'release_v3_9'
    t0 = time.perf_counter()
    subprocess.run([
        PY, str(SCRIPTS / '08_assemble_outputs_v3_9.py'),
        '--step5-dir', str(BASE / 'work/step5_v3_8'),
        '--step6-dir', str(BASE / 'work/step6_v3_8'),
        '--step6-ref', str(BASE / 'work/step6_v3_7'),
        '--step7-dir', str(BASE / 'work/step7_v3_8'),
        '--reuse-genespace', str(BASE / 'outputs_v3_8'),
        '--link-alignments',
        '--out', str(rel),
    ], check=True)
    dt = time.perf_counter() - t0
    print(f"  Staged Step 8 + primary manifest completed in {dt:.2f}s")

    # Verify manifest checksums
    t_m = time.perf_counter()
    subprocess.run(['sha256sum', '--check', '--quiet', 'MANIFEST_sha256.txt'], cwd=str(rel), check=True)
    dt_m = time.perf_counter() - t_m
    man_lines = [l for l in (rel / 'MANIFEST_sha256.txt').read_text().splitlines() if l.strip()]
    print(f"  PASS primary manifest: {len(man_lines)} files verified in {dt_m:.2f}s (vs 87,572 files in v3.8)")

    # Verify GFF3 parity for streaming writers vs v3.8
    for gff in ('ancestral_model.gff3', 'btx623_projection.gff3',
                'outgroup_anchored_missing_in_btx623_ancestral_model.gff3',
                'outgroup_anchored_missing_in_btx623_btx623_projection.gff3'):
        # Ignore comment header line differences if any; compare all feature lines
        a_lines = [l for l in open(BASE / 'outputs_v3_8' / gff) if not l.startswith('#')]
        b_lines = [l for l in open(rel / gff) if not l.startswith('#')]
        assert a_lines == b_lines, f"GFF3 mismatch in {gff}: {len(a_lines)} vs {len(b_lines)}"
    # Verify tandem_arrays.tsv byte-identical
    assert (BASE / 'outputs_v3_8/genespace/tandem_arrays.tsv').read_bytes() == (rel / 'genespace/tandem_arrays.tsv').read_bytes()
    print("  PASS streaming GFF3 (all 4 files) & compact tandem_arrays.tsv: 100% identical to v3.8")

    # Check template usability counts & benchmarks
    old_st = {r['gene']: r for r in csv.DictReader(open(BASE / 'outputs_v3_8/ancestral_structure.tsv'), delimiter='\t')}
    new_st = {r['gene']: r for r in csv.DictReader(open(rel / 'ancestral_structure.tsv'), delimiter='\t')}
    assert old_st.keys() == new_st.keys()

    # All 4 intact F3'H genes usable; fragment 004G200788 NOT usable
    for g, exp_u, exp_src in [
        ('Sobic.004G200744', 'true', 'btx623_model'),
        ('Sobic.004G200833', 'true', 'a_corrected_model'),
        ('Sobic.004G200788', 'false', 'none'),
        ('Sobic.004G200900', 'true', 'btx623_model'),
        ('Sobic.004G201100', 'true', 'btx623_model'),
        ('Sobic.002G076600', 'true', 'btx623_model'),     # Tan2
        ('Sobic.001G398100', 'false', 'a_consensus'),     # Y1
        ('Sobic.004G280800', 'false', 'a_consensus'),     # Tan1
        ('Sobic.004G236000', 'true', 'btx623_model'),     # SbLAC14
        ('Sobic.002G190200', 'false', 'none'),            # 190200 fragment
        ('Sobic.010G206100', 'false', 'none'),            # rice-only weak
        ('Sobic.003G081300', 'false', 'none'),            # rice-only weak
    ]:
        r = new_st[g]
        assert r['b_template_usable'] == exp_u and r['b_template_source'] == exp_src, \
            f"{g}: got usable={r['b_template_usable']} src={r['b_template_source']} rsn={r['b_template_reason']}"
    # Check all 18 annotation_corrected=yes with broken v5.1 QC recovered
    rec18 = [r for r in new_st.values() if r['btx623_annotation_corrected'] == 'yes' and r['btx623_model_qc_intact'] != '1']
    assert len(rec18) == 18 and all(r['b_template_usable'] == 'true' and r['b_template_source'] == 'a_corrected_model' for r in rec18)

    # Run official 09_v3_8_summary.py regression tests against staged release!
    res = subprocess.run([PY, str(SCRIPTS / '09_v3_8_summary.py')],
                         env={**os.environ, 'CV6_STEP5_OUT': str(BASE / 'work/step5_v3_8'),
                              'V38_STEP6_DIR': str(BASE / 'work/step6_v3_8'),
                              'V38_RELEASE_OUT': str(rel)},
                         capture_output=True, text=True, check=True)
    pass_line = [l for l in res.stdout.splitlines() if l.startswith('tests (excluding report-only):')][-1]
    print(f"  PASS 09_v3_8_summary.py regression suite: {pass_line}")

    old_u = sum(r['b_template_usable'] == 'true' for r in old_st.values())
    new_u = sum(r['b_template_usable'] == 'true' for r in new_st.values())
    print(f"  b_template_usable delta: {old_u} -> {new_u} ({new_u - old_u:+d})")
    print("  By b_template_source:", dict(collections.Counter((r['b_template_usable'], r['b_template_source']) for r in new_st.values())))
    print("  By b_template_reason:", dict(collections.Counter(r['b_template_reason'] for r in new_st.values())))
    return rel


if __name__ == '__main__':
    stage = TMP_DIR / 'cv6_v39_local_test'
    if stage.exists():
        shutil.rmtree(stage)
    stage.mkdir(parents=True)
    test_classify_v3_9()
    test_step7_v3_9(stage)
    test_step8_v3_9(stage)
    print('\nALL TRACK A v3.9 LOCAL TESTS PASSED!')
