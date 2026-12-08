#!/usr/bin/env python3
"""Filter homopolymer k-mers prior to peak calling and report mutually exclusive mapping outcomes.

Applies k-mer-level homopolymer filtering (max_hp < 9, dropping k-mers matching
A{9}|C{9}|G{9}|T{9}) BEFORE 1 Mb peak calling at the 7.79e-9 (0.05 / 6,422,916)
marker-Bonferroni reference threshold.

Use --log with archived aggregate counts. For exact Bowtie2-only and unmapped
counts, supply both --gam (original Giraffe GAM) and --sam (all surjections).
Supply --assoc (GEMMA phenotype_value.assoc.txt.gz) to recompute total/unmapped
significant k-mer counts at 7.79e-9.
"""
import argparse
import csv
import gzip
import json
from pathlib import Path
import re
import subprocess

BONF = 7.79e-9  # marker-Bonferroni reference (0.05 / 6,422,916)
MAX_HP_ALLOWED = 8  # retain k-mers with max_hp < 9 (drop A{9}|C{9}|G{9}|T{9})
MERGE_DISTANCE = 1_000_000
HOMOPOLYMER_RE = re.compile(r'A{9}|C{9}|G{9}|T{9}')
RUN_RE = re.compile(r'(.)\1*')

PEAK_COLUMNS = [
    'peak_id',
    'chromosome',
    'start',
    'end',
    'most_significant_p',
    'most_significant_pos',
    'most_significant_kmer_sequence',
    'most_significant_is_rescued',
    'total_kmers_in_peak',
    'rescued_kmers_in_peak',
    'max_homopolymer_run',
    'filtered_homopolymer_kmers',
    'passes_snp_bonf_7.79e-9',
]


def max_homopolymer_run(seq: str) -> int:
    return max((len(m.group(0)) for m in RUN_RE.finditer(seq)), default=0)


def cluster_kmers(rows, merge_distance=MERGE_DISTANCE):
    by_chr = {}
    for row in rows:
        by_chr.setdefault(row['ref_chr'], []).append(row)
    clusters = []
    for chrom, ch_rows in by_chr.items():
        ch_rows.sort(key=lambda r: (int(r['ref_pos']), float(r['p_value']), r['kmer_id']))
        current = [ch_rows[0]]
        for row in ch_rows[1:]:
            if int(row['ref_pos']) - int(current[-1]['ref_pos']) <= merge_distance:
                current.append(row)
            else:
                clusters.append((chrom, current))
                current = [row]
        clusters.append((chrom, current))
    return clusters


def call_filtered_peaks(directory: Path, name: str):
    sig_path = directory / f'{name}_significant_kmers.tsv'
    with sig_path.open(newline='') as stream:
        all_sig = [row for row in csv.DictReader(stream, delimiter='\t')
                   if float(row['p_value']) < BONF]

    pre_clusters = cluster_kmers(all_sig)
    clean_rows = []
    hp_rows = []
    for row in all_sig:
        seq = row.get('kmer_sequence') or row['kmer_id'].split('_')[0]
        row['kmer_sequence'] = seq
        if HOMOPOLYMER_RE.search(seq):
            hp_rows.append(row)
        else:
            clean_rows.append(row)

    clean_clusters = cluster_kmers(clean_rows)
    peaks = []
    for chrom, grp in clean_clusters:
        start = min(int(r['ref_pos']) for r in grp)
        end = max(int(r['ref_pos']) for r in grp)
        lead = min(grp, key=lambda r: (float(r['p_value']), int(r['ref_pos']), r['kmer_id']))
        hp_in_peak = sum(
            1 for r in hp_rows
            if r['ref_chr'] == chrom and start - MERGE_DISTANCE <= int(r['ref_pos']) <= end + MERGE_DISTANCE
        )
        peaks.append({
            'chromosome': chrom,
            'start': start,
            'end': end,
            'most_significant_p': float(lead['p_value']),
            'most_significant_pos': int(lead['ref_pos']),
            'most_significant_kmer_sequence': lead['kmer_sequence'],
            'most_significant_is_rescued': lead['method'] == 'rescued',
            'total_kmers_in_peak': len(grp),
            'rescued_kmers_in_peak': sum(1 for r in grp if r['method'] == 'rescued'),
            'max_homopolymer_run': max(max_homopolymer_run(r['kmer_sequence']) for r in grp),
            'filtered_homopolymer_kmers': hp_in_peak,
            'passes_snp_bonf_7.79e-9': float(lead['p_value']) < BONF,
        })

    peaks.sort(key=lambda r: (r['most_significant_p'], str(r['chromosome']), r['start']))
    out_rows = []
    for idx, peak in enumerate(peaks, start=1):
        out_rows.append({
            'peak_id': idx,
            'chromosome': peak['chromosome'],
            'start': peak['start'],
            'end': peak['end'],
            'most_significant_p': f"{peak['most_significant_p']:.6e}",
            'most_significant_pos': peak['most_significant_pos'],
            'most_significant_kmer_sequence': peak['most_significant_kmer_sequence'],
            'most_significant_is_rescued': peak['most_significant_is_rescued'],
            'total_kmers_in_peak': peak['total_kmers_in_peak'],
            'rescued_kmers_in_peak': peak['rescued_kmers_in_peak'],
            'max_homopolymer_run': peak['max_homopolymer_run'],
            'filtered_homopolymer_kmers': peak['filtered_homopolymer_kmers'],
            'passes_snp_bonf_7.79e-9': peak['passes_snp_bonf_7.79e-9'],
        })

    peaks_path = directory / f'{name}_peaks.csv'
    with peaks_path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=PEAK_COLUMNS)
        writer.writeheader()
        writer.writerows(out_rows)

    hp_only_peaks = len(pre_clusters) - len(clean_clusters)
    stats = {
        'mapped_sig_total': len(all_sig),
        'mapped_sig_bowtie2': sum(1 for r in all_sig if r['method'] == 'bowtie2'),
        'mapped_sig_rescued': sum(1 for r in all_sig if r['method'] == 'rescued'),
        'filtered_homopolymer_kmers': len(hp_rows),
        'clean_sig_total': len(clean_rows),
        'clean_sig_bowtie2': sum(1 for r in clean_rows if r['method'] == 'bowtie2'),
        'clean_sig_rescued': sum(1 for r in clean_rows if r['method'] == 'rescued'),
        'n_peaks_prefilter': len(pre_clusters),
        'n_peaks': len(out_rows),
        'hp_only_peaks_removed': hp_only_peaks,
        'max_homopolymer_run_retained': max((p['max_homopolymer_run'] for p in peaks), default=0),
    }
    print(f"{peaks_path.name}: {stats['n_peaks']} peaks "
          f"(removed {hp_only_peaks} homopolymer-only artifact peaks, "
          f"filtered {stats['filtered_homopolymer_kmers']}/{stats['mapped_sig_total']} mapped sig k-mers)")
    return stats


def count_assoc_significant(assoc_path: Path):
    total_sig = 0
    total_hp = 0
    with gzip.open(assoc_path, 'rt') as stream:
        header = stream.readline().strip().split('\t')
        p_idx = header.index('p_lrt') if 'p_lrt' in header else len(header) - 1
        rs_idx = header.index('rs') if 'rs' in header else 1
        for line in stream:
            parts = line.rstrip('\n').split('\t')
            if float(parts[p_idx]) < BONF:
                total_sig += 1
                seq = parts[rs_idx].split('_')[0]
                if HOMOPOLYMER_RE.search(seq):
                    total_hp += 1
    return total_sig, total_hp


def exact_counts(gam, sam, mapped, total):
    with subprocess.Popen(['vg', 'view', '-aj', str(gam)], stdout=subprocess.PIPE, text=True) as proc:
        aligned = set()
        for line in proc.stdout:
            record = json.loads(line)
            if record.get('path', {}).get('mapping'):
                aligned.add(record['name'])
        if proc.wait():
            raise subprocess.CalledProcessError(proc.returncode, proc.args)
    high, low = set(), set()
    with sam.open() as stream:
        for line in stream:
            if line.startswith('@'):
                continue
            name, flag, _, _, mapq, *_ = line.split('\t')
            if not int(flag) & 4:
                (high if int(mapq) >= 30 else low).add(name)
    low -= high
    if not (high | low) <= aligned:
        raise ValueError('Surjected IDs must be present among GAM alignments')
    with mapped.open(newline='') as stream:
        bowtie, rescued = set(), set()
        for row in csv.DictReader(stream, delimiter='\t'):
            (bowtie if row['method'] == 'bowtie2' else rescued).add(row['kmer_id'])
    if not rescued <= high:
        raise ValueError('The mapped TSV and surjection SAM use different IDs or filters')
    gam_only = aligned - high - low
    bowtie_only = bowtie - aligned
    unmapped = total - len(aligned | bowtie)
    if unmapped < 0:
        raise ValueError('Mapping IDs exceed total k-mers')
    return len(high), len(low), len(gam_only), len(bowtie_only), unmapped


def summarize(directory: Path, log=None, gam=None, sam=None, assoc=None):
    name = directory.name.removeprefix('kmer_results_')
    summary = directory / f'{name}_summary.txt'
    original = summary.read_text()
    total = int(re.search(r'Total k-mers: ([\d,]+)', original)[1].replace(',', ''))
    assoc_line = re.search(r'^Association file: .*$', original, flags=re.MULTILINE)
    assoc_header = assoc_line.group(0) if assoc_line else f'Association file: {assoc or "unknown"}'

    if gam is not None:
        high, low, gam_only, bowtie, unmapped = exact_counts(
            gam, sam, directory / f'{name}_all_mapped_kmers.tsv', total)
        assert high + low + gam_only + bowtie + unmapped == total
        last = f'Bowtie2-only: {bowtie:,}\nUnmapped by both: {unmapped:,}'
    else:
        log_text = log.read_text()
        def count(label):
            return int(re.search(re.escape(label) + r'\s*([\d,]+)', log_text)[1].replace(',', ''))
        high = count('Surjected, MAPQ >= 30:')
        low = count('Surjected, MAPQ < 30:')
        aligned = count('GAM aligned:')
        gam_only = aligned - high - low
        remaining = total - aligned
        assert gam_only >= 0 and remaining >= 0
        last = (f'Bowtie2-only: unavailable (0–{remaining:,})\n'
                f'Unmapped by both: unavailable (0–{remaining:,})\n'
                f'Bowtie2-only + unmapped by both: {remaining:,}\n'
                'The archived log contains alignment totals. Per-k-mer GAM/SAM outcomes '
                'are required to split this remainder.')

    overall_block = (
        f'Total k-mers: {total:,}\n'
        f'Surjected, MAPQ >= 30: {high:,}\n'
        f'Surjected, MAPQ < 30: {low:,}\n'
        f'Aligned in GAM and not surjected: {gam_only:,}\n'
        f'{last}\n'
        'Graph outcomes take precedence over Bowtie2 in this partition.\n'
    )

    peak_stats = call_filtered_peaks(directory, name)

    if assoc is not None:
        tot_sig, tot_hp = count_assoc_significant(assoc)
        tot_clean = tot_sig - tot_hp
        unmapped_all = tot_sig - peak_stats['mapped_sig_total']
        unmapped_hp = tot_hp - peak_stats['filtered_homopolymer_kmers']
        unmapped_clean = tot_clean - peak_stats['clean_sig_total']
        sig_block = (
            f'SIGNIFICANT K-MERS (p < {BONF:.2e}, marker-Bonferroni 0.05 / 6,422,916)\n'
            '----------------------------------------\n'
            f'Total significant (pre-filter): {tot_sig:,} ({100.0 * tot_sig / total:.2f}%)\n'
            f'  Mapped by Bowtie2: {peak_stats["mapped_sig_bowtie2"]:,} ({100.0 * peak_stats["mapped_sig_bowtie2"] / tot_sig:.1f}%)\n'
            f'  Pangenome-rescued: {peak_stats["mapped_sig_rescued"]:,} ({100.0 * peak_stats["mapped_sig_rescued"] / tot_sig:.1f}%)\n'
            f'  Unmapped by either: {unmapped_all:,} ({100.0 * unmapped_all / tot_sig:.1f}%)\n'
            f'Filtered homopolymer k-mers (max_hp >= 9): {tot_hp:,} '
            f'(mapped: {peak_stats["filtered_homopolymer_kmers"]:,}, unmapped: {unmapped_hp:,})\n'
            f'Retained clean significant k-mers (max_hp < 9): {tot_clean:,} ({100.0 * tot_clean / total:.2f}%)\n'
            f'  Mapped by Bowtie2: {peak_stats["clean_sig_bowtie2"]:,} ({100.0 * peak_stats["clean_sig_bowtie2"] / tot_clean:.1f}%)\n'
            f'  Pangenome-rescued: {peak_stats["clean_sig_rescued"]:,} ({100.0 * peak_stats["clean_sig_rescued"] / tot_clean:.1f}%)\n'
            f'  Unmapped by either: {unmapped_clean:,} ({100.0 * unmapped_clean / tot_clean:.1f}%)\n'
        )
    else:
        sig_block = (
            f'SIGNIFICANT K-MERS (p < {BONF:.2e}, marker-Bonferroni 0.05 / 6,422,916)\n'
            '----------------------------------------\n'
            f'Mapped significant (pre-filter): {peak_stats["mapped_sig_total"]:,}\n'
            f'  Mapped by Bowtie2: {peak_stats["mapped_sig_bowtie2"]:,}\n'
            f'  Pangenome-rescued: {peak_stats["mapped_sig_rescued"]:,}\n'
            f'Filtered homopolymer k-mers (max_hp >= 9, mapped): {peak_stats["filtered_homopolymer_kmers"]:,}\n'
            f'Retained clean mapped significant k-mers (max_hp < 9): {peak_stats["clean_sig_total"]:,}\n'
            f'  Mapped by Bowtie2: {peak_stats["clean_sig_bowtie2"]:,}\n'
            f'  Pangenome-rescued: {peak_stats["clean_sig_rescued"]:,}\n'
        )

    out_text = (
        f'K-mer Pangenome Mapping Summary: {name}\n'
        '============================================================\n\n'
        f'{assoc_header}\n'
        f'Significance threshold: {BONF:.2e} (marker-Bonferroni reference: 0.05 / 6,422,916)\n'
        'Homopolymer filter: max_hp < 9 (drop k-mers matching A{9}|C{9}|G{9}|T{9}) prior to peak calling\n'
        'Bowtie2 params: --very-sensitive --end-to-end --no-unal -k 10\n'
        'Bowtie2 filter: NM:i:0 (perfect match), unique location only\n'
        'Giraffe filter: MAPQ >= 30\n'
        f'Peak merge distance: {MERGE_DISTANCE:,} bp\n\n'
        'OVERALL MAPPING\n'
        '----------------------------------------\n'
        f'{overall_block}\n'
        f'{sig_block}\n'
        'PEAKS (merge distance: 1 Mb, homopolymer-filtered max_hp < 9)\n'
        '----------------------------------------\n'
        f'Number of peaks: {peak_stats["n_peaks"]}\n'
        f'Peaks passing marker-Bonferroni reference ({BONF:.2e}): {peak_stats["n_peaks"]}\n'
        f'Max homopolymer run among retained peak k-mers: {peak_stats["max_homopolymer_run_retained"]}\n'
        f'Filtered homopolymer k-mers (mapped significant, max_hp >= 9): {peak_stats["filtered_homopolymer_kmers"]:,}\n'
        f'Homopolymer-only artifact peaks removed: {peak_stats["hp_only_peaks_removed"]}\n'
    )
    summary.write_text(out_text)
    print(name, overall_block, sep='\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('--log', type=Path)
    parser.add_argument('--gam', type=Path)
    parser.add_argument('--sam', type=Path)
    parser.add_argument('--assoc', type=Path)
    args = parser.parse_args()
    if not (args.log or (args.gam and args.sam)) or bool(args.gam) != bool(args.sam):
        parser.error('provide --log or both --gam and --sam')
    summarize(args.directory, args.log, args.gam, args.sam, args.assoc)


if __name__ == '__main__':
    main()
