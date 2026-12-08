#!/usr/bin/env python3
"""Workflow A Step 8 + Primary Manifest (v3.9): assemble clean canonical release.

Changes from v3.8:
  - Decouples b_template_usable from tier == 'conserved', shared_ancestral_model, array_level_only,
    and cross-clade gene-level gating (keeps tier, rice, shared_ancestral_model, ortholog_assignment
    as metadata columns for Track B).
  - Emits b_template_source ('btx623_model' | 'a_corrected_model' | 'a_consensus' | 'none') and
    joins tier + rice metadata into ancestral_structure.tsv.
  - Checks corrected CDS ORF QC + GFF CDS span sum BEFORE original v5.1 ORF QC when
    btx623_annotation_corrected == 'yes' (recovering all 18 corrected genes with broken v5.1 QC).
  - Relaxes model_uncertain usability to QC-intact, non-rice-only, identity >= 0.75,
    0.75 <= len/anc <= 1.35 on structure_differs_consequential: (no lesion) and vetoed artifacts
    (btx623_has_andropogoneae_form, intron_readthrough_artifact, deletion_without_protein_loss).
  - Drops v38_gzip.py / v38_paths.py / v38_memo.py theater (inline deterministic gzip).
  - Efficiency (Codex-verified):
    * Streaming GFF3 writers (cuts RAM 394 -> ~57 MiB).
    * Compact tandem-array aggregator (cuts RAM 501 -> ~245 MiB).
    * --link-alignments option to symlink immutable alignment dirs (avoids 87,540-file copy).
    * Primary-file MANIFEST_sha256.txt hashing only primary release TSV/GFF3/FASTA/README/genespace
      files (~32 files, ~0.3s, ~21 MiB RSS instead of 87,572 files).
"""
import argparse
import collections
import csv
import gzip
import hashlib
import os
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cv6lib as L

STOPS = {'TAA', 'TAG', 'TGA'}
VETOED_ARTIFACT_REASONS = (
    'btx623_has_andropogoneae_form',
    'intron_readthrough_artifact',
    'deletion_without_protein_loss',
)


def det_gzip(src, dst, compresslevel=6):
    """Deterministic gzip (mtime=0, empty filename) without external helper modules."""
    with open(src, 'rb') as fin, open(dst, 'wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0, compresslevel=compresslevel) as fout:
            shutil.copyfileobj(fin, fout, 1 << 20)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def load_valid_corrected_models(cds_fa, gff_path):
    """Return set of genes whose corrected CDS passes ORF QC and matches GFF3 CDS span sum."""
    cds_by_gene = {}
    for hdr, seq in L.read_fasta(cds_fa).items():
        gene = hdr.split('.cv6corrected')[0]
        cds_by_gene[gene] = seq.upper()
    gff_len = collections.Counter()
    with open(gff_path) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            t = line.rstrip('\n').split('\t')
            if len(t) == 9 and t[2] == 'CDS':
                parent = t[8].split('Parent=', 1)[1].split(';', 1)[0]
                gene = parent.split('.cv6corrected')[0]
                gff_len[gene] += int(t[4]) - int(t[3]) + 1
    valid = set()
    for gene, seq in cds_by_gene.items():
        if len(seq) >= 6 and seq[:3] == 'ATG' and len(seq) % 3 == 0 and 'N' not in seq:
            prot = L.translate(seq)
            if prot.endswith('*') and '*' not in prot[:-1] and gff_len.get(gene) == len(seq):
                valid.add(gene)
    return valid


def template_usability(row, valid_corrected):
    """Assess Track B template usability independently of conservation tier and shared-model flags.

    Returns (usable: bool, source: str, reason: str).
      source in {'btx623_model', 'a_corrected_model', 'a_consensus', 'none'}
    """
    status = row['btx623_model_status']
    if status == 'disrupted':
        return False, 'a_consensus', 'btx623_disrupted'
    if status == 'matches' and row.get('btx623_annotation_corrected') == 'yes':
        if row['gene'] in valid_corrected:
            return True, 'a_corrected_model', 'qc_intact_corrected_match'
        return False, 'none', 'corrected_model_failed_orf_qc'
    if row['btx623_model_qc_intact'] != '1':
        return False, 'none', 'btx623_model_failed_orf_qc'
    sps = set(filter(None, row.get('support_species', '').split(',')))
    if not (sps - {L.RICE}):
        return False, 'none', 'rice_only_model'
    if status == 'matches':
        return True, 'btx623_model', 'qc_intact_match'

    # model_uncertain: clean QC-intact model with high identity and non-fragment length
    sr = row.get('status_reason', '')
    ident = float(row.get('model_vs_consensus_identity') or 0)
    length = int(row.get('btx623_model_prot_len') or 0)
    anc_len = int(row.get('ancestral_prot_len') or 0)
    ratio = (length / anc_len) if anc_len else 0.0
    if sr.startswith('structure_differs_consequential:') and not row.get('lesion_type'):
        if ident >= 0.75 and 0.75 <= ratio <= 1.35:
            return True, 'btx623_model', 'qc_intact_high_identity_structure_divergence'
        return False, 'none', 'divergence_outside_template_criteria'
    if sr.startswith(VETOED_ARTIFACT_REASONS):
        # Codex fix: deletion_without_protein_loss and deletion/splice-only btx623_has_andropogoneae_form
        # retain their vetoed lesion_type in {'', 'deletion', 'splice'} while moving status to model_uncertain.
        les = set(filter(None, row.get('lesion_type', '').split(',')))
        if les <= {'deletion', 'splice'} and ident >= 0.75 and 0.75 <= ratio <= 1.35:
            return True, 'btx623_model', 'qc_intact_vetoed_outgroup_artifact'
        return False, 'none', 'divergence_outside_template_criteria'
    return False, 'none', 'unresolved_model_evidence'


def write_model_gff_streaming(model_tsv, fasta, out):
    """Streaming model GFF3 writer (avoids loading all model rows into RAM)."""
    lens = {k: len(v) for k, v in L.read_fasta(fasta).items()}
    with open(model_tsv, newline='') as src, open(out, 'w') as g:
        g.write('##gff-version 3\n# Gene-relative ancestral models: seqid = <gene>_anc consensus CDS\n')
        for k, n in lens.items():
            g.write(f'##sequence-region {k} 1 {n}\n')
        for r in csv.DictReader(src, delimiter='\t'):
            sid = r['gene'] + '_anc'
            if sid not in lens:
                continue
            att = (f"ID={sid}.{r['feature']};Parent={sid};support_species={r['n_support_species']};"
                   f"species={r['support_species']};deficiency_callable={r['deficiency_callable']};consensus={r['consensus']}")
            if 'category' in r:
                att += f";category={r['category']};consensus_source={r['consensus_source']}"
            typ = r['type']
            if typ == 'exon':
                g.write(f"{sid}\tcv6_ancestral\tCDS\t{r['cons_cds_start']}\t{r['cons_cds_end']}\t.\t+\t.\t{att}\n")
            elif typ == 'intron':
                p = max(1, int(r['cons_cds_start']))
                g.write(f"{sid}\tcv6_ancestral\tintron_position\t{p}\t{p}\t.\t+\t.\t{att};intron_phase={r['phase']};note=intron after consensus CDS position {r['cons_cds_start']}\n")
            elif typ in ('start_codon', 'stop_codon'):
                g.write(f"{sid}\tcv6_ancestral\t{typ}\t{r['cons_cds_start']}\t{r['cons_cds_end']}\t.\t+\t0\t{att}\n")


def write_proj_gff_streaming(proj_tsv, out, summary=None):
    """Streaming projection GFF3 writer (groups contiguous rows per gene; falls back cleanly if non-contiguous)."""
    st = {}
    if summary:
        with open(summary, newline='') as sf:
            for r in csv.DictReader(sf, delimiter='\t'):
                st[r['gene']] = r['btx623_model_status']

    def flush(g, gene, rows):
        pl = [r for r in rows if r['status'] in ('placed', 'placed_defective') and r['start']]
        if not pl:
            return
        lo = min(int(r['start']) for r in pl)
        hi = max(int(r['end']) for r in pl)
        absent = ','.join(f"{r['feature']}:{r['reason'].split(' ')[0]}" for r in rows if r['status'] == 'absent_in_BTx623')
        pid = gene + '_ancproj'
        cat = f";category={rows[0]['category']};consensus_source={rows[0]['consensus_source']}" if 'category' in rows[0] else ''
        g.write(f"{pl[0]['chr']}\tcv6_projection\tgene\t{lo}\t{hi}\t.\t{pl[0]['strand']}\t.\t"
                f"ID={pid};Name={gene};btx623_model_status={st.get(gene, '')};absent_in_BTx623={absent}{cat}\n")
        for r in pl:
            typ = {'exon': 'CDS', 'intron': 'intron', 'start_codon': 'start_codon', 'stop_codon': 'stop_codon'}[r['type']]
            g.write(f"{r['chr']}\tcv6_projection\t{typ}\t{r['start']}\t{r['end']}\t.\t{r['strand']}\t.\t"
                    f"ID={pid}.{r['feature']};Parent={pid};status={r['status']};support_species={r['n_support_species']};"
                    f"placed_by={r['n_species_placed']};btx623_seq={r['btx623_seq']}\n")

    with open(proj_tsv, newline='') as src, open(out, 'w') as g:
        g.write('##gff-version 3\n# Ancestral features projected onto BTx623 v5.1 (placed features only; absent features are in the TSV)\n')
        cur_gene = None
        buf = []
        for r in csv.DictReader(src, delimiter='\t'):
            gene = r['gene']
            if gene != cur_gene:
                if buf:
                    flush(g, cur_gene, buf)
                cur_gene = gene
                buf = [r]
            else:
                buf.append(r)
        if buf:
            flush(g, cur_gene, buf)


def write_tandem_arrays_compact(comb_bed, out):
    """Compact tandem-array aggregator (stores only minimal fields instead of full DictReader rows)."""
    arr = {}
    with open(comb_bed, newline='') as f:
        hdr = f.readline().rstrip('\n').split('\t')
        ig = hdr.index('genome')
        ia = hdr.index('arrayID')
        iid = hdr.index('id')
        irep = hdr.index('isArrayRep')
        ic = hdr.index('chr')
        ist = hdr.index('start')
        ien = hdr.index('end')
        for line in f:
            t = line.rstrip('\n').split('\t')
            key = (t[ig], t[ia])
            st = int(float(t[ist]))
            en = int(float(t[ien]))
            rep = t[iid] if t[irep].upper() == 'TRUE' else ''
            rec = arr.get(key)
            if rec is None:
                arr[key] = [t[ic], st, en, rep, [t[iid]]]
            else:
                if st < rec[1]:
                    rec[1] = st
                if en > rec[2]:
                    rec[2] = en
                if not rec[3] and rep:
                    rec[3] = rep
                rec[4].append(t[iid])
    with open(out, 'w') as fout:
        fout.write('genome\tarrayID\tn_members\trepresentative\tmembers\tchr\tstart\tend\n')
        for (g, a), (ch, st, en, rep, mem) in sorted(arr.items()):
            if len(mem) < 2:
                continue
            fout.write(f"{g}\t{a}\t{len(mem)}\t{rep}\t{','.join(mem)}\t{ch}\t{st}\t{en}\n")


def write_primary_manifest(release_dir):
    """Hash ONLY primary release files (top-level TSV/GFF3/FASTA/README/txt + genespace/*), excluding
    the 87,540 per-gene alignment sidecars under ortholog_alignments/."""
    release = Path(release_dir)
    manifest = release / 'MANIFEST_sha256.txt'
    tmp = release / '.MANIFEST_sha256.txt.tmp'
    paths = []
    for p in sorted(release.iterdir()):
        if p.is_file() and p.name not in (manifest.name, tmp.name):
            paths.append(p)
    gs_dir = release / 'genespace'
    if gs_dir.is_dir():
        for p in sorted(gs_dir.iterdir()):
            if p.is_file():
                paths.append(p)
    with tmp.open('w') as f, ThreadPoolExecutor(max_workers=8) as pool:
        for p, dig in zip(paths, pool.map(sha256_file, paths)):
            f.write(f'{dig}  ./{p.relative_to(release)}\n')
    tmp.replace(manifest)
    return len(paths)


def copy_alignments(sources, destination):
    os.makedirs(destination, exist_ok=True)
    with ThreadPoolExecutor(max_workers=16) as pool:
        for _ in pool.map(lambda name: shutil.copyfile(f'{sources[name]}/{name}', f'{destination}/{name}'), sorted(sources)):
            pass


def main():
    ap = argparse.ArgumentParser(description='Workflow A Step 8 + primary manifest (v3.9)')
    ap.add_argument('--step5-dir', default=L.BASE + '/work/step5_v3_8')
    ap.add_argument('--step6-dir', required=True)
    ap.add_argument('--step6-ref', default='', help='Optional reference step-6 dir for unchanged alignments')
    ap.add_argument('--step7-dir', required=True)
    ap.add_argument('--out', required=True, help='Release output directory (must not exist or be frozen)')
    ap.add_argument('--link-alignments', action='store_true',
                    help='Symlink ortholog_alignments instead of copying 87,540 files (fast local/staged builds)')
    ap.add_argument('--reuse-genespace', default='', help='Optional existing release dir whose genespace/*.gz can be reused')
    args = ap.parse_args()

    out_p = Path(args.out).resolve()
    if any(out_p.name == p for p in ('outputs_v3_7', 'outputs_v3_8')):
        raise SystemExit(f'Refusing to overwrite frozen release directory: {out_p}')
    if out_p.exists() and any(out_p.iterdir()):
        raise SystemExit(f'Refusing to write into non-empty directory: {out_p}')
    O = str(out_p)
    os.makedirs(O + '/genespace', exist_ok=True)

    S5, S6, S7 = args.step5_dir, args.step6_dir, args.step7_dir
    B = L.BASE
    W = B + '/work'

    support = S5 + '/gene_support.tsv'
    shutil.copyfile(support, O + '/gene_support.tsv')
    support_meta = {}
    with open(support, newline='') as sf:
        for r in csv.DictReader(sf, delimiter='\t'):
            support_meta[r['gene']] = (r['tier'], r['rice'])

    corr_fa = S6 + '/btx623_corrected_models_final_cds.fa'
    corr_gff = S6 + '/btx623_corrected_models_final.gff3'
    valid_corrected = load_valid_corrected_models(corr_fa, corr_gff)

    extra_cols = ['tier', 'rice', 'b_template_usable', 'b_template_source', 'b_template_reason']
    with open(S6 + '/ancestral_structure_final.tsv', newline='') as src, \
            open(O + '/ancestral_structure.tsv', 'w', newline='') as dst:
        reader = csv.DictReader(src, delimiter='\t')
        fieldnames = list(reader.fieldnames) + [c for c in extra_cols if c not in reader.fieldnames]
        writer = csv.DictWriter(dst, fieldnames, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in reader:
            tier, rice = support_meta[row['gene']]
            usable, source, reason = template_usability(row, valid_corrected)
            row['tier'] = tier
            row['rice'] = rice
            row['b_template_usable'] = str(usable).lower()
            row['b_template_source'] = source
            row['b_template_reason'] = reason
            writer.writerow(row)

    for src_name, dst_name in [
        ('shared_model_basis.tsv', 'shared_model_basis.tsv'),
        ('ancestral_model.tsv', 'ancestral_model.tsv'),
        ('btx623_projection_final.tsv', 'btx623_projection.tsv'),
        ('transcript_fallback.tsv', 'transcript_fallback.tsv'),
        ('transcript_structures.tsv', 'transcript_structures.tsv'),
        ('btx623_corrected_models_final.gff3', 'btx623_corrected_models.gff3'),
        ('btx623_corrected_models_final_cds.fa', 'btx623_corrected_models_cds.fa'),
        ('ancestral_consensus_cds.fa', 'ancestral_consensus_cds.fa'),
    ]:
        shutil.copyfile(f'{S6}/{src_name}', f'{O}/{dst_name}')
    shutil.copyfile(f'{B}/logs/step1_qc_summary.tsv', f'{O}/cds_qc_summary.tsv')

    has_s7 = os.path.exists(S7 + '/outgroup_anchored_missing_in_btx623.tsv')
    if has_s7:
        for src_name, dst_name in [
            ('outgroup_anchored_missing_in_btx623.tsv', 'outgroup_anchored_missing_in_btx623.tsv'),
            ('missing_ancestral_model.tsv', 'outgroup_anchored_missing_in_btx623_ancestral_model.tsv'),
            ('missing_btx623_projection.tsv', 'outgroup_anchored_missing_in_btx623_btx623_projection.tsv'),
            ('missing_ancestral_consensus_cds.fa', 'outgroup_anchored_missing_in_btx623_consensus_cds.fa'),
        ]:
            shutil.copyfile(f'{S7}/{src_name}', f'{O}/{dst_name}')

    if args.link_alignments:
        # Fast zero-copy alignment link (keeps Track B sidecar lookups working without copying 87,540 files)
        aln_src = Path(args.step6_ref or S6) / 'aln'
        if not args.step6_ref:
            os.symlink(aln_src.resolve(), Path(O) / 'ortholog_alignments')
        else:
            os.makedirs(O + '/ortholog_alignments', exist_ok=True)
            seen = set()
            for name in os.listdir(S6 + '/aln'):
                os.symlink(os.path.abspath(f'{S6}/aln/{name}'), f'{O}/ortholog_alignments/{name}')
                seen.add(name)
            for name in os.listdir(args.step6_ref + '/aln'):
                if name not in seen:
                    os.symlink(os.path.abspath(f'{args.step6_ref}/aln/{name}'), f'{O}/ortholog_alignments/{name}')
            if has_s7 and os.path.isdir(S7 + '/aln'):
                os.symlink(os.path.abspath(S7 + '/aln'), f'{O}/ortholog_alignments/outgroup_anchored')
    else:
        os.makedirs(O + '/ortholog_alignments', exist_ok=True)
        alignments = {}
        if args.step6_ref:
            alignments.update((f, args.step6_ref + '/aln') for f in os.listdir(args.step6_ref + '/aln'))
        alignments.update((f, S6 + '/aln') for f in os.listdir(S6 + '/aln'))
        copy_alignments(alignments, O + '/ortholog_alignments')
        if has_s7 and os.path.isdir(S7 + '/aln'):
            copy_alignments({f: S7 + '/aln' for f in os.listdir(S7 + '/aln')},
                            O + '/ortholog_alignments/outgroup_anchored')

    # GENESPACE products
    G = W + '/genespace'
    reuse_gs = Path(args.reuse_genespace) / 'genespace' if args.reuse_genespace else None
    for f in ['results/combBed.txt', 'results/syntenicBlock_coordinates.csv', 'results/syntenicRegion_coordinates.csv',
              'results/Orthogroups.tsv', 'results/N0.tsv', 'results/SpeciesTree_rooted.txt',
              'pangenes/Sbicolor_pangenes.txt.gz', 'pangenes/Sbicolor_integratedSynPos.txt']:
        base = os.path.basename(f)
        if f.endswith(('.txt', '.csv', '.tsv')):
            dst = f'{O}/genespace/{base}.gz'
            if reuse_gs and (reuse_gs / f'{base}.gz').is_file():
                shutil.copyfile(reuse_gs / f'{base}.gz', dst)
            else:
                det_gzip(f'{G}/{f}', dst)
        else:
            shutil.copyfile(f'{G}/{f}', f'{O}/genespace/{base}')
    shutil.copyfile(f'{W}/step3/blocks.tsv', f'{O}/genespace/sorghum_blocks_with_anchor_counts.tsv')
    write_tandem_arrays_compact(f'{G}/results/combBed.txt', f'{O}/genespace/tandem_arrays.tsv')

    # Streaming GFF3s
    write_model_gff_streaming(O + '/ancestral_model.tsv', O + '/ancestral_consensus_cds.fa', O + '/ancestral_model.gff3')
    write_proj_gff_streaming(O + '/btx623_projection.tsv', O + '/btx623_projection.gff3', O + '/ancestral_structure.tsv')
    if has_s7:
        write_model_gff_streaming(O + '/outgroup_anchored_missing_in_btx623_ancestral_model.tsv',
                                  O + '/outgroup_anchored_missing_in_btx623_consensus_cds.fa',
                                  O + '/outgroup_anchored_missing_in_btx623_ancestral_model.gff3')
        write_proj_gff_streaming(O + '/outgroup_anchored_missing_in_btx623_btx623_projection.tsv',
                                 O + '/outgroup_anchored_missing_in_btx623_btx623_projection.gff3')

    with open(B + '/outputs_v3_8/README.md') as a, open(O + '/README.md', 'w') as b:
        b.write(a.read())
        b.write('\n\n## v3.9 canonical cleanup\n'
                '- Decoupled b_template_usable from tier==conserved and shared_ancestral_model; emits b_template_source, tier, rice.\n'
                '- Corrected CDS QC verified before original v5.1 QC (recovers 18 annotation-corrected genes).\n'
                '- Relaxed model_uncertain usability to QC-intact, non-rice-only, ident>=0.75, len ratio 0.75-1.35.\n'
                '- Deduplicated lesion_type after V37-5 single-lesion check; tier-independent rice-only guard.\n'
                '- Rice Option 1 (V39-4): Osativa excluded from disruption/deficiency quorum (len(S - {Osativa}) >= 3 or {Zmays,Msinensis} <= S) while kept in alignments and rice metadata; rice-only-quorum disruptions move to model_uncertain (disruption_threshold_only_with_rice).\n'
                '- Step 7 unannotated_in_BTx623 requires >=1 intact full-length hit with identity >= 0.70 on the same hit.\n'
                '- Primary-file MANIFEST_sha256.txt hashes only primary release tables/GFF3/FASTA/genespace files.\n')

    n_man = write_primary_manifest(O)
    print(f'assembled v3.9 release in {O} (manifest entries: {n_man})')


if __name__ == '__main__':
    main()
