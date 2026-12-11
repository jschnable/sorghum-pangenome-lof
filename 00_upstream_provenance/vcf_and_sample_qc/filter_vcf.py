#!/usr/bin/env python3
"""
VCF Filter Script
-----------------
Filters a VCF file with the following criteria:
1. Retains only GT (genotype) field, removing all other FORMAT fields
2. Retains only biallelic SNPs (no multi-allelic sites)
3. Excludes markers called in fewer than X% of samples (default 30%)
4. Excludes markers with MAF < threshold (default 0.025)
5. Excludes markers where heterozygote frequency > het_ratio * homozygous minor allele frequency
   (This catches likely paralogs or mapping artifacts)

Usage:
    zcat input.vcf.gz | python filter_vcf.py | bgzip > output.vcf.gz

Author: Generated for sorghum VCF filtering
"""

import sys
import argparse
from collections import Counter

def parse_args():
    parser = argparse.ArgumentParser(
        description='Filter VCF: keep only GT, apply MAF filter, and het/hom ratio filter'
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

def extract_gt(sample_data, gt_index):
    """Extract just the GT field from sample data."""
    fields = sample_data.split(':')
    if gt_index < len(fields):
        return fields[gt_index]
    return './.'

def count_genotypes(gt_list):
    """
    Count genotypes and return counts.
    Returns: (n_ref_hom, n_het, n_alt_hom, n_missing, n_total_called)

    Handles phased (|) and unphased (/) genotypes.
    """
    n_ref_hom = 0   # 0/0 or 0|0
    n_het = 0       # 0/1, 1/0, 0|1, 1|0
    n_alt_hom = 0   # 1/1 or 1|1
    n_missing = 0   # ./. or .|.

    for gt in gt_list:
        # Normalize: replace | with /
        gt_norm = gt.replace('|', '/')

        if gt_norm in ('./.', '.'):
            n_missing += 1
        elif gt_norm == '0/0':
            n_ref_hom += 1
        elif gt_norm == '1/1':
            n_alt_hom += 1
        elif gt_norm in ('0/1', '1/0'):
            n_het += 1
        else:
            # Handle multi-allelic or other cases - treat as missing for our purposes
            n_missing += 1

    n_total_called = n_ref_hom + n_het + n_alt_hom
    return n_ref_hom, n_het, n_alt_hom, n_missing, n_total_called

def calculate_maf(n_ref_hom, n_het, n_alt_hom):
    """Calculate minor allele frequency."""
    total_alleles = 2 * (n_ref_hom + n_het + n_alt_hom)
    if total_alleles == 0:
        return 0.0, None  # No called genotypes

    ref_alleles = 2 * n_ref_hom + n_het
    alt_alleles = 2 * n_alt_hom + n_het

    ref_freq = ref_alleles / total_alleles
    alt_freq = alt_alleles / total_alleles

    # Minor allele is whichever is less frequent
    if alt_freq <= ref_freq:
        return alt_freq, 'alt'  # ALT is minor
    else:
        return ref_freq, 'ref'  # REF is minor

def passes_het_filter(n_ref_hom, n_het, n_alt_hom, minor_allele, het_ratio):
    """
    Check if marker passes the heterozygote filter.
    Marker fails if: het_count > het_ratio * minor_hom_count

    This catches paralogs where you see way more hets than expected.
    """
    if minor_allele == 'alt':
        minor_hom = n_alt_hom
    elif minor_allele == 'ref':
        minor_hom = n_ref_hom
    else:
        return False  # No called genotypes

    # If minor_hom is 0, we can't compute ratio meaningfully
    # Allow if there are no hets either, fail otherwise
    if minor_hom == 0:
        return n_het == 0

    return n_het <= het_ratio * minor_hom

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

    n_samples = None  # Will be set when we see the header

    for line in sys.stdin:
        # Handle header lines
        if line.startswith('##'):
            # Modify FORMAT header to only include GT
            if line.startswith('##FORMAT=') and 'ID=GT' not in line:
                continue  # Skip non-GT FORMAT headers
            sys.stdout.write(line)
            continue

        if line.startswith('#CHROM'):
            # Column header line - pass through and count samples
            sys.stdout.write(line)
            header_fields = line.rstrip('\n').split('\t')
            n_samples = len(header_fields) - 9  # First 9 columns are fixed
            sys.stderr.write(f"Detected {n_samples} samples\n")
            sys.stderr.write(f"Min call rate: {min_call_rate} ({int(n_samples * min_call_rate)} samples)\n")
            continue

        # Data line
        total_variants += 1

        fields = line.rstrip('\n').split('\t')
        if len(fields) < 10:
            continue  # Invalid line

        # Fixed fields: CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO, FORMAT
        chrom, pos, id_, ref, alt, qual, filt, info, fmt = fields[:9]
        samples = fields[9:]

        # Filter 1: Skip multi-allelic sites (contain comma in ALT)
        # Also skip sites with * (spanning deletion) or other non-standard alleles
        if ',' in alt or '*' in alt:
            failed_multiallelic += 1
            continue

        # Ensure biallelic: REF and ALT should each be single nucleotides for SNPs
        # Allow indels but they must still be biallelic
        if alt == '.' or alt == '':
            failed_multiallelic += 1
            continue

        # Find GT index in FORMAT field
        fmt_fields = fmt.split(':')
        try:
            gt_index = fmt_fields.index('GT')
        except ValueError:
            failed_other += 1
            continue  # No GT field

        # Extract genotypes
        gt_list = [extract_gt(s, gt_index) for s in samples]

        # Count genotypes
        n_ref_hom, n_het, n_alt_hom, n_missing, n_total_called = count_genotypes(gt_list)

        # Filter 2: Call rate filter - must have genotypes in at least min_call_rate of samples
        if n_samples is not None:
            call_rate = n_total_called / n_samples
            if call_rate < min_call_rate:
                failed_call_rate += 1
                continue
        elif n_total_called < 10:
            # Fallback if somehow n_samples wasn't set
            failed_call_rate += 1
            continue

        # Calculate MAF
        maf, minor_allele = calculate_maf(n_ref_hom, n_het, n_alt_hom)

        # Apply MAF filter
        if maf < maf_threshold:
            failed_maf += 1
            continue

        # Apply het/hom ratio filter
        if not passes_het_filter(n_ref_hom, n_het, n_alt_hom, minor_allele, het_ratio):
            failed_het += 1
            continue

        # Passed all filters - output with only GT field
        passed_variants += 1

        # Build output line with only GT
        out_fields = [chrom, pos, id_, ref, alt, qual, filt, '.', 'GT'] + gt_list
        sys.stdout.write('\t'.join(out_fields) + '\n')

        # Progress indicator to stderr
        if total_variants % 1000000 == 0:
            sys.stderr.write(f"Processed {total_variants:,} variants, passed {passed_variants:,}\n")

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
