#!/usr/bin/env python3
"""
VCF Indel Filter Script
-----------------------
Filters an indel VCF file with the following criteria:
1. Retains only GT (genotype) field, removing all other FORMAT fields
2. Retains only biallelic indels (no multi-allelic sites)
3. Excludes markers called in fewer than X% of samples (default 30%)
4. Excludes markers with MAF < threshold (default 0.025)
5. Excludes markers where heterozygote frequency > het_ratio * homozygous minor allele frequency
   (This catches likely paralogs or mapping artifacts)

Usage:
    zcat input.vcf.gz | python filter_indels.py | bgzip > output.vcf.gz

Author: Generated for sorghum VCF filtering
"""

import sys
import argparse

# Lookup sets for genotype classification (avoids per-call string operations)
_REF_HOM = frozenset(('0/0', '0|0'))
_ALT_HOM = frozenset(('1/1', '1|1'))
_HET = frozenset(('0/1', '1/0', '0|1', '1|0'))
_MISSING = frozenset(('./.', '.|.', '.'))

def parse_args():
    parser = argparse.ArgumentParser(
        description='Filter indel VCF: keep only GT, apply MAF filter, and het/hom ratio filter'
    )
    parser.add_argument('--maf', type=float, default=0.025,
                        help='Minimum minor allele frequency (default: 0.025)')
    parser.add_argument('--het-ratio', type=float, default=0.5,
                        help='Max ratio of het freq to minor hom freq (default: 0.5)')
    parser.add_argument('--min-call-rate', type=float, default=0.30,
                        help='Minimum proportion of samples with called genotypes (default: 0.30)')
    parser.add_argument('--stats', type=str, default=None,
                        help='Output file for filtering statistics')
    return parser.parse_args()

def process_vcf(maf_threshold, het_ratio, min_call_rate, stats_file):
    """Process VCF from stdin, write filtered VCF to stdout."""

    # Statistics counters
    total_variants = 0
    passed_variants = 0
    failed_multiallelic = 0
    failed_call_rate = 0
    failed_maf = 0
    failed_het = 0
    failed_other = 0

    n_samples = None
    min_called = None  # Precomputed minimum called count

    # Local references for hot-path performance
    ref_hom_set = _REF_HOM
    alt_hom_set = _ALT_HOM
    het_set = _HET
    missing_set = _MISSING
    stdout_write = sys.stdout.write
    stderr_write = sys.stderr.write

    for line in sys.stdin:
        # Handle header lines
        if line.startswith('##'):
            if line.startswith('##FORMAT=') and 'ID=GT' not in line:
                continue
            stdout_write(line)
            continue

        if line.startswith('#CHROM'):
            stdout_write(line)
            header_fields = line.rstrip('\n').split('\t')
            n_samples = len(header_fields) - 9
            min_called = int(n_samples * min_call_rate)
            stderr_write(f"Detected {n_samples} samples\n")
            stderr_write(f"Min call rate: {min_call_rate} ({min_called} samples)\n")
            continue

        # Data line
        total_variants += 1

        fields = line.rstrip('\n').split('\t')
        if len(fields) < 10:
            continue

        chrom, pos, id_, ref, alt, qual, filt, info, fmt = fields[:9]

        # Filter 1: biallelic check
        if ',' in alt or '*' in alt or alt == '.' or alt == '':
            failed_multiallelic += 1
            continue

        # Determine GT extraction strategy based on FORMAT field
        # GT is almost always the first field; use fast path when it is
        if fmt == 'GT':
            # Only GT present — samples are the genotypes directly
            gt_list = fields[9:]
        elif fmt.startswith('GT:'):
            # GT is first field — split only once on first colon
            gt_list = [s.split(':', 1)[0] for s in fields[9:]]
        else:
            fmt_fields = fmt.split(':')
            try:
                gt_index = fmt_fields.index('GT')
            except ValueError:
                failed_other += 1
                continue
            gt_list = [s.split(':')[gt_index] if ':' in s else s for s in fields[9:]]

        # Single-pass GT extraction + counting
        n_ref_hom = 0
        n_het = 0
        n_alt_hom = 0
        n_missing = 0

        for gt in gt_list:
            if gt in ref_hom_set:
                n_ref_hom += 1
            elif gt in het_set:
                n_het += 1
            elif gt in alt_hom_set:
                n_alt_hom += 1
            else:
                n_missing += 1

        n_total_called = n_ref_hom + n_het + n_alt_hom

        # Filter 2: Call rate
        if n_total_called < min_called:
            failed_call_rate += 1
            continue

        # Calculate MAF
        total_alleles = 2 * n_total_called
        alt_alleles = 2 * n_alt_hom + n_het
        alt_freq = alt_alleles / total_alleles

        if alt_freq <= 0.5:
            maf = alt_freq
            minor_hom = n_alt_hom
        else:
            maf = 1.0 - alt_freq
            minor_hom = n_ref_hom

        # Filter 3: MAF
        if maf < maf_threshold:
            failed_maf += 1
            continue

        # Filter 4: Het/hom ratio
        if minor_hom == 0:
            if n_het > 0:
                failed_het += 1
                continue
        elif n_het > het_ratio * minor_hom:
            failed_het += 1
            continue

        # Passed all filters — output with only GT field
        passed_variants += 1
        out_fields = [chrom, pos, id_, ref, alt, qual, filt, '.', 'GT'] + gt_list
        stdout_write('\t'.join(out_fields) + '\n')

        if total_variants % 1000000 == 0:
            stderr_write(f"Processed {total_variants:,} variants, passed {passed_variants:,}\n")

    # Write final statistics
    sys.stderr.write(f"\n=== Filtering Statistics ===\n")
    sys.stderr.write(f"Total variants processed: {total_variants:,}\n")
    sys.stderr.write(f"Passed all filters: {passed_variants:,}\n")
    sys.stderr.write(f"Failed biallelic filter: {failed_multiallelic:,}\n")
    sys.stderr.write(f"Failed call rate filter (<{min_call_rate:.0%}): {failed_call_rate:,}\n")
    sys.stderr.write(f"Failed MAF filter (<{maf_threshold}): {failed_maf:,}\n")
    sys.stderr.write(f"Failed het ratio filter (>{het_ratio}): {failed_het:,}\n")
    sys.stderr.write(f"Failed other: {failed_other:,}\n")

    if stats_file:
        with open(stats_file, 'w') as f:
            f.write(f"total_variants\t{total_variants}\n")
            f.write(f"passed_variants\t{passed_variants}\n")
            f.write(f"failed_multiallelic\t{failed_multiallelic}\n")
            f.write(f"failed_call_rate\t{failed_call_rate}\n")
            f.write(f"failed_maf\t{failed_maf}\n")
            f.write(f"failed_het_ratio\t{failed_het}\n")
            f.write(f"failed_other\t{failed_other}\n")
            f.write(f"maf_threshold\t{maf_threshold}\n")
            f.write(f"het_ratio_threshold\t{het_ratio}\n")
            f.write(f"min_call_rate\t{min_call_rate}\n")

def main():
    args = parse_args()
    process_vcf(args.maf, args.het_ratio, args.min_call_rate, args.stats)

if __name__ == '__main__':
    main()
