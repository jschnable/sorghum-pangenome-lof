#!/usr/bin/env python3
"""Targeted Step 6 v3.9 rebuild reusing verified work/step6_v3_8 (which overlays work/step6_v3_7).

Recomputes every gene potentially affected by:
  - V39-1: duplicate lesion_type (raw) or V37-5 garbage-window intron readthrough
  - V39-2: rice-only matches (tier-independent)
  - V39-4 (Rice Option 1): any gene with Osativa in support_species and any disruption/lesion,
    rice-dependent break cluster, V31-5 V2-8 check, compensating_short_intron, outgroup_veto,
    fragment_rule, minor_disruption, or absent feature.
Merges patched rows cleanly into work/step6_v3_9 and carries forward v3.8 rebuilt alignments so
work/step6_v3_9/aln overlaid on work/step6_v3_7/aln has 100% latest alignments.
"""
import argparse
import collections
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cv6lib as L


def groups(path, key, header=False):
    records = collections.defaultdict(list)
    with path.open() as f:
        first = f.readline() if header else ''
        gene = ''
        for line in f:
            gene = key(line, gene)
            records[gene].append(line)
    return first, records


def tsv_gene(line, _):
    return line.split('\t', 1)[0]


def fasta_gene(line, previous):
    return line[1:].split()[0].split('_anc')[0].split('.cv6')[0] if line.startswith('>') else previous


def gff_gene(line, _):
    return line.split('ID=', 1)[1].split(';')[0].split('.cv6')[0]


def def_ok_old(S):
    S = set(x for x in S if x)
    return len(S) >= 3 or {'Zmays', 'Msinensis'} <= S


def def_ok_new(S):
    S = set(x for x in S if x) - {L.RICE}
    return len(S) >= 3 or {'Zmays', 'Msinensis'} <= S


def main():
    ap = argparse.ArgumentParser(description='Targeted Step 6 v3.9 rebuild reusing step6_v3_8')
    ap.add_argument('--src', default=L.BASE + '/work/step6_v3_8', help='Verified v3.8 step-6 work dir')
    ap.add_argument('--out', required=True, help='Target v3.9 step-6 work dir')
    ap.add_argument('--step5-dir', default=L.BASE + '/work/step5_v3_8')
    ap.add_argument('--nproc', type=int, default=int(os.environ.get('NPROC', 22)))
    args = ap.parse_args()

    src = Path(args.src).resolve()
    out = Path(args.out).resolve()
    if any(out.name.startswith(p) for p in ('outputs_v3_7', 'outputs_v3_8', 'step6_v3_7', 'step6_v3_8')):
        raise SystemExit(f'Refusing to write into frozen/earlier directory: {out}')
    if out.exists() and any(out.iterdir()):
        raise SystemExit(f'Refusing to write into non-empty directory: {out}')
    out.mkdir(parents=True, exist_ok=True)

    excl_map = collections.defaultdict(set)
    for r in L.read_tsv(L.BASE + '/work/step3/syn_calls.tsv'):
        if r['orthologs'] and r['evidence'].startswith('array_member_via') and 'array_RBH=' not in r['flags']:
            excl_map[r['gene']].add(r['species'])

    old_rows = L.read_tsv(str(src / 'ancestral_structure.tsv'))
    affected = set()
    reasons = collections.Counter()
    for row in old_rows:
        g = row['gene']
        status = row['btx623_model_status']
        if status == 'error':
            raise ValueError(f'Reference {src} contains step-6 error for {g}')
        sps = set(filter(None, row['support_species'].split(',')))
        les = [x for x in row['lesion_type'].split(',') if x]
        hit = []
        if len(les) != len(set(les)):
            hit.append('v39_1_dup_lesion')
        if row['status_reason'].startswith('intron_readthrough_artifact(break_local_identity='):
            hit.append('v37_5_garbage')
        if sps == {L.RICE} and status == 'matches':
            hit.append('v39_2_rice_only_matches')
        if L.RICE in sps:
            if status == 'disrupted' or row['lesion_type']:
                hit.append('rice_disrupted_or_lesion')
            if 'V2-8_not_applied(deficiency_callable_exon)' in row['equivalent_differences']:
                hit.append('rice_v31_5_v28')
            if row['compensating_short_intron']:
                hit.append('rice_comp_short_intron')
            if row['outgroup_veto']:
                hit.append('rice_outgroup_veto')
            if row['fragment_rule']:
                hit.append('rice_fragment_rule')
            if row['minor_disruption']:
                hit.append('rice_minor_disruption')
            if row['absent']:
                hit.append('rice_absent')
            for cl in filter(None, row['break_clusters'].split(';')):
                m = re.search(r'\[([^\]]+)\]', cl)
                if m:
                    s = set(m.group(1).split(',')) - excl_map[g]
                    if def_ok_old(s) != def_ok_new(s):
                        hit.append('rice_break_cluster')
                        break
        if hit:
            affected.add(g)
            for h in hit:
                reasons[h] += 1

    print(f'Recomputing {len(affected)} of {len(old_rows)} genes: {dict(sorted(reasons.items()))}', flush=True)
    if not affected:
        raise ValueError('No affected genes selected')

    with tempfile.TemporaryDirectory(prefix='patch-v39-', dir=out) as tmp:
        patch = Path(tmp)
        selected = patch / 'genes.txt'
        selected.write_text(''.join(f'{g}\n' for g in sorted(affected)))
        env = {
            **os.environ,
            'V39_STEP6_OUT': tmp,
            'CV6_STEP5_OUT': str(Path(args.step5_dir).resolve()),
            'NPROC': str(args.nproc),
            'OPENBLAS_NUM_THREADS': '1',
            'OMP_NUM_THREADS': '1',
            'PYTHONDONTWRITEBYTECODE': '1',
        }
        subprocess.run([sys.executable, str(Path(__file__).with_name('06_ancestral_v3_9.py')), str(selected)],
                       env=env, check=True)
        patch_rows = L.read_tsv(str(patch / 'ancestral_structure.tsv'))
        if {r['gene'] for r in patch_rows} != affected or any(r['btx623_model_status'] == 'error' for r in patch_rows):
            raise ValueError('Incomplete or failed step-6 v3.9 rebuild')

        formats = {
            'ancestral_structure.tsv': (tsv_gene, True),
            'ancestral_model.tsv': (tsv_gene, True),
            'btx623_projection.tsv': (tsv_gene, True),
            'ancestral_consensus_cds.fa': (fasta_gene, False),
            'btx623_corrected_models_cds.fa': (fasta_gene, False),
            'btx623_corrected_models.gff3': (gff_gene, True),
        }
        for name, (key, header) in formats.items():
            hdr, old = groups(src / name, key, header)
            new_hdr, new = groups(patch / name, key, header)
            if hdr != new_hdr:
                raise ValueError(f'Schema changed for {name}')
            with (out / name).open('w') as f:
                f.write(hdr)
                for gene in sorted((old.keys() - affected) | new.keys()):
                    f.writelines(new[gene] if gene in affected else old[gene])

        aln = out / 'aln'
        aln.mkdir()
        # Carry forward v3.8 rebuilt alignments first, then overwrite with v3.9 rebuilt alignments
        if (src / 'aln').is_dir():
            for path in (src / 'aln').iterdir():
                if path.is_file():
                    shutil.copyfile(path, aln / path.name)
        for gene in affected:
            for suffix in ('.codon.fa', '.prot.fa', '.miniprot_to_btx623.tsv'):
                p = patch / 'aln' / (gene + suffix)
                if not p.is_file():
                    raise ValueError(f'Missing rebuilt alignment for {gene}{suffix}')
                shutil.copyfile(p, aln / p.name)
        print(f'Merged step-6 v3.9 outputs into {out} ({len(affected)} rebuilt, {len(old_rows) - len(affected)} reused)', flush=True)


if __name__ == '__main__':
    main()
