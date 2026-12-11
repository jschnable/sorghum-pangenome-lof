#!/usr/bin/env python3
"""
Compare RNA-seq genotypes to WGS genotypes.
For each RNA-seq sample, find its matched WGS sample from the name mapping,
then compute percent agreement at called sites.
"""

import os as _os
_ENV_ROOTS = {
    "SORGHUM_HPC_DIR": _os.environ.get("SORGHUM_HPC_DIR", "data/hpc"),
    "SORGHUM_PANGENOME_DIR": _os.environ.get("SORGHUM_PANGENOME_DIR", "data/Common_Data/SorghumPanGenome"),
    "SORGHUM_RNASEQ_QC_DIR": _os.environ.get("SORGHUM_RNASEQ_QC_DIR", "data/hpc/Sorghum_RNAseq_QC"),
    "SORGHUM_VCF_FILTER_DIR": _os.environ.get("SORGHUM_VCF_FILTER_DIR", "data/hpc/sorghum_vcf_filter"),
    "SORGHUM_ULTIMA_DIR": _os.environ.get("SORGHUM_ULTIMA_DIR", "data/hpc/sorghum_ultima"),
    "SORGHUM_EXPRESSION_DIR": _os.environ.get("SORGHUM_EXPRESSION_DIR", "data/Common_Data/Expression/Sorghum"),
    "SORGHUM_HPC_ROOT": _os.environ.get("SORGHUM_HPC_ROOT", "data/hpc"),
    "SORGHUM_ARCHIVE_ROOT": _os.environ.get("SORGHUM_ARCHIVE_ROOT", "data/archive"),
    "SORGHUM_KGWAS_DIR": _os.environ.get("SORGHUM_KGWAS_DIR", "data/hpc/kgwas_sorghum_merged"),
    "SORGHUM_KMER_COUNT_DIR": _os.environ.get("SORGHUM_KMER_COUNT_DIR", "data/hpc/kmer_counting"),
    "SORGHUM_CONDA_ENV": _os.environ.get("SORGHUM_CONDA_ENV", "conda_env"),
    "SORGHUM_SNP_CALLING_DIR": _os.environ.get("SORGHUM_SNP_CALLING_DIR", "data/hpc/snp_calling"),
    "SORGHUM_KGWAS_PAPER_DIR": _os.environ.get("SORGHUM_KGWAS_PAPER_DIR", "data/hpc/kgwas_paper"),
    "SORGHUM_COLLAB_HPC_ROOT": _os.environ.get("SORGHUM_COLLAB_HPC_ROOT", "data/hpc"),
    "SORGHUM_JOINTCALL_DIR": _os.environ.get("SORGHUM_JOINTCALL_DIR", "data/hpc/jointcall"),
    "CONDA_ROOT": _os.environ.get("CONDA_ROOT", "/opt/conda"),
    "SORGHUM_DATA_DIR": _os.environ.get("SORGHUM_DATA_DIR", "data"),
    "SORGHUM_COMMON_DATA_DIR": _os.environ.get("SORGHUM_COMMON_DATA_DIR", "data/Common_Data"),
    "SORGHUM_KMERQC_DIR": _os.environ.get("SORGHUM_KMERQC_DIR", "data/hpc/kmerqc"),
    "HOME": _os.environ.get("HOME", "."),
}
def _p(s: str) -> str:
    return s.format(**_ENV_ROOTS)


import subprocess
import os
import re
import sys
from collections import defaultdict

WORKDIR = _p("/lustre{SORGHUM_RNASEQ_QC_DIR}")

EXPERIMENT_PREFIXES = ["SG2021", "SG2023"]
WGS_VCF = f"{WORKDIR}/wgs_selected_sites.vcf.gz"
RNASEQ_VCF_DIR = f"{WORKDIR}/vcf_rnaseq"
RNASEQ_MERGED_VCF = f"{WORKDIR}/rnaseq_all_samples.vcf.gz"
MAPPING_FILE = f"{WORKDIR}/name_mapping.tsv"
RESULTS_DIR = f"{WORKDIR}/results"
LOG_DIR = f"{WORKDIR}/logs"

def parse_hisat2_log(log_path):
    """Parse a HISAT2 log file for total reads and overall alignment rate.
    Returns (total_reads, alignment_rate_pct) or (None, None) if not found."""
    if not os.path.isfile(log_path):
        return None, None
    try:
        with open(log_path) as f:
            text = f.read()
        # Total reads: first line e.g. "20000000 reads; of these:"
        m = re.search(r'^(\d+) reads; of these:', text, re.MULTILINE)
        total_reads = int(m.group(1)) if m else None
        # Overall alignment rate: last line e.g. "95.00% overall alignment rate"
        m = re.search(r'([\d.]+)% overall alignment rate', text)
        align_rate = float(m.group(1)) if m else None
        return total_reads, align_rate
    except Exception:
        return None, None

def load_alignment_stats(sample_list_path):
    """Parse all HISAT2 logs and return dict of (exp, sample) -> (total_reads, align_rate)."""
    stats = {}
    with open(sample_list_path) as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) < 2:
                continue
            exp, sample = parts[0], parts[1]
            log_path = os.path.join(LOG_DIR, f"hisat2_{exp}_{sample}.log")
            total_reads, align_rate = parse_hisat2_log(log_path)
            stats[(exp, sample)] = (total_reads, align_rate)
    return stats

def load_mapping():
    """Load the name mapping: (experiment, rna_sample) -> list of vcf_samples.
    A single RNA-seq sample may map to multiple WGS samples (original + _2)."""
    mapping = {}
    with open(MAPPING_FILE) as f:
        header = f.readline()
        for line in f:
            parts = line.strip().split('\t')
            exp, rna_sample, genotype, vcf_match = parts[0], parts[1], parts[2], parts[3]
            if vcf_match != "NO_MATCH":
                mapping.setdefault((exp, rna_sample), []).append(vcf_match)
    return mapping

def get_vcf_samples(vcf_path):
    """Get sample names from a VCF file."""
    result = subprocess.run(
        ["bcftools", "query", "-l", vcf_path],
        capture_output=True, text=True
    )
    return result.stdout.strip().split('\n')

def extract_genotypes(vcf_path, sample):
    """Extract genotypes for a single sample from VCF. Returns dict of (chrom, pos) -> GT."""
    result = subprocess.run(
        ["bcftools", "query", "-s", sample, "-f", "%CHROM\t%POS\t[%GT]\n", vcf_path],
        capture_output=True, text=True
    )
    genos = {}
    for line in result.stdout.strip().split('\n'):
        if not line:
            continue
        parts = line.split('\t')
        if len(parts) == 3:
            chrom, pos, gt = parts
            if gt not in ('./.', '.', './0', '0/.'):
                genos[(chrom, pos)] = gt
    return genos


def extract_genotypes_batch(vcf_path, sample_list):
    """Extract genotypes for all samples in one bcftools call.
    Returns dict of sample -> {(chrom, pos): GT}."""
    if not sample_list:
        return {}
    samples_str = ",".join(sample_list)
    result = subprocess.run(
        ["bcftools", "query", "-s", samples_str, "-f", "%CHROM\t%POS\t[%GT\t]\n", vcf_path],
        capture_output=True, text=True
    )
    all_genos = {s: {} for s in sample_list}
    missing = {'./.', '.', './0', '0/.'}
    for line in result.stdout.strip().split('\n'):
        if not line:
            continue
        parts = line.split('\t')
        chrom, pos = parts[0], parts[1]
        site = (chrom, pos)
        for i, s in enumerate(sample_list):
            gt = parts[2 + i] if (2 + i) < len(parts) else '.'
            if gt not in missing:
                all_genos[s][site] = gt
    return all_genos

def normalize_gt(gt):
    """Normalize genotype string for comparison."""
    if gt in ('./.', '.', ''):
        return None
    # Split and sort alleles for unphased comparison
    alleles = gt.replace('|', '/').split('/')
    try:
        alleles = sorted([int(a) for a in alleles])
        return tuple(alleles)
    except ValueError:
        return None

def compare_sample(wgs_genos, rna_genos):
    """Compare genotypes between WGS and RNA-seq for one sample.
    Returns (n_compared, n_agree, n_disagree)."""
    n_compared = 0
    n_agree = 0

    for site, rna_gt in rna_genos.items():
        rna_norm = normalize_gt(rna_gt)
        if rna_norm is None:
            continue

        if site in wgs_genos:
            wgs_norm = normalize_gt(wgs_genos[site])
            if wgs_norm is None:
                continue

            n_compared += 1
            # For RNA-seq het calls, also accept if the RNA shows one of the two WGS alleles
            # (due to allele-specific expression or low coverage)
            # But for a clean comparison, require exact match
            if rna_norm == wgs_norm:
                n_agree += 1
            # Partial match: RNA-seq shows hom for one allele of a WGS het
            elif len(wgs_norm) == 2 and len(rna_norm) == 2:
                if rna_norm[0] == rna_norm[1] and rna_norm[0] in wgs_norm:
                    # RNA shows homozygous for one allele of WGS het - partial
                    # Count as 0.5 agreement (ASE or low coverage)
                    n_agree += 0.5

    return n_compared, n_agree

def main():
    os.makedirs(RESULTS_DIR, exist_ok=True)

    print("Loading name mapping...")
    mapping = load_mapping()
    print(f"  {len(mapping)} RNA-seq samples mapped to WGS")

    print("Loading alignment stats from HISAT2 logs...")
    sample_list = os.path.join(WORKDIR, "all_samples.tsv")
    align_stats = load_alignment_stats(sample_list)
    n_with_logs = sum(1 for v in align_stats.values() if v[0] is not None)
    print(f"  {n_with_logs}/{len(align_stats)} samples have HISAT2 logs")

    print("Loading WGS sample list...")
    wgs_samples = set(get_vcf_samples(WGS_VCF))
    print(f"  {len(wgs_samples)} WGS samples available")

    # Determine which WGS samples we actually need
    needed_wgs = set()
    for wgs_list in mapping.values():
        for w in wgs_list:
            if w in wgs_samples:
                needed_wgs.add(w)
    print(f"  {len(needed_wgs)} WGS samples needed for comparisons")

    # Batch-load all needed WGS genotypes in one bcftools call
    print("  Extracting all WGS genotypes in one batch...")
    wgs_cache = extract_genotypes_batch(WGS_VCF, sorted(needed_wgs))
    print(f"  Done ({len(wgs_cache)} samples loaded)")

    # Build list of RNA-seq sample names from merged VCF
    # Sample names in merged VCF are: EXP_SAMPLE (with parens sanitized)
    print("Loading RNA-seq sample list from merged VCF...")
    available_rna = set(get_vcf_samples(RNASEQ_MERGED_VCF))
    print(f"  {len(available_rna)} RNA-seq samples in merged VCF")

    # Build mapping from (exp, sample) -> merged VCF sample name
    rna_vcf_names = {}
    all_sample_keys = []
    with open(os.path.join(WORKDIR, "all_samples.tsv")) as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 2:
                exp, sample = parts[0], parts[1]
                safe_name = f"{exp}_{sample}".replace('(', '_').replace(')', '_')
                if safe_name in available_rna:
                    rna_vcf_names[(exp, sample)] = safe_name
                    all_sample_keys.append((exp, sample))

    # Batch-load all RNA-seq genotypes from merged VCF
    rna_names_to_load = sorted(set(rna_vcf_names.values()))
    print(f"  Extracting {len(rna_names_to_load)} RNA-seq genotypes in one batch...")
    rna_cache = extract_genotypes_batch(RNASEQ_MERGED_VCF, rna_names_to_load)
    print(f"  Done")

    # Process each RNA-seq sample
    results = []
    print(f"Comparing {len(all_sample_keys)} RNA-seq samples...")

    for i, (exp, sample) in enumerate(all_sample_keys):
        if (i + 1) % 500 == 0:
            print(f"  Processed {i+1}/{len(all_sample_keys)}...")

        key = (exp, sample)
        total_reads, align_rate = align_stats.get(key, (None, None))

        if key not in mapping:
            results.append((exp, sample, "NO_VCF_MATCH", total_reads, align_rate, 0, 0, 0))
            continue

        wgs_matches = mapping[key]
        safe_name = rna_vcf_names.get(key)
        if safe_name is None or safe_name not in rna_cache:
            results.append((exp, sample, "NO_VCF_MATCH", total_reads, align_rate, 0, 0, 0))
            continue

        rna_genos = rna_cache[safe_name]

        # Compare against each matching WGS sample
        for wgs_sample in wgs_matches:
            if wgs_sample not in wgs_cache:
                results.append((exp, sample, wgs_sample, total_reads, align_rate, 0, 0, 0))
                continue

            n_compared, n_agree = compare_sample(wgs_cache[wgs_sample], rna_genos)
            pct = (n_agree / n_compared * 100) if n_compared > 0 else 0
            results.append((exp, sample, wgs_sample, total_reads, align_rate, n_compared, n_agree, pct))

    # Write results
    outfile = os.path.join(RESULTS_DIR, "genotype_agreement.tsv")
    with open(outfile, 'w') as f:
        f.write("experiment\trna_sample\twgs_sample\ttotal_reads\talign_rate\tsites_compared\tsites_agree\tpct_agreement\n")
        for exp, sample, wgs, treads, arate, n_comp, n_agree, pct in sorted(results):
            treads_str = str(treads) if treads is not None else "NA"
            arate_str = f"{arate:.2f}" if arate is not None else "NA"
            f.write(f"{exp}\t{sample}\t{wgs}\t{treads_str}\t{arate_str}\t{n_comp}\t{n_agree:.1f}\t{pct:.2f}\n")

    print(f"\nResults written to {outfile}")

    # Summary statistics
    matched_results = [r for r in results if r[5] > 0]  # sites_compared > 0
    if matched_results:
        pcts = [r[7] for r in matched_results]
        print(f"\nSummary ({len(matched_results)} samples with comparisons):")
        print(f"  Mean agreement: {sum(pcts)/len(pcts):.2f}%")
        print(f"  Min agreement:  {min(pcts):.2f}%")
        print(f"  Max agreement:  {max(pcts):.2f}%")

    # Alignment stats summary
    all_reads = [r[3] for r in results if r[3] is not None]
    all_rates = [r[4] for r in results if r[4] is not None]
    if all_reads:
        print(f"\nAlignment stats ({len(all_reads)} samples):")
        print(f"  Median reads: {sorted(all_reads)[len(all_reads)//2]:,}")
        print(f"  Min reads:    {min(all_reads):,}")
        print(f"  Mean align rate: {sum(all_rates)/len(all_rates):.2f}%")

    # Flag problematic samples
    flag_file = os.path.join(RESULTS_DIR, "flagged_samples.tsv")
    flagged = []
    for r in results:
        exp, sample, wgs, treads, arate, n_comp, n_agree, pct = r
        flags = []
        if treads is not None and treads < 500000:
            flags.append("low_reads")
        if arate is not None and arate < 50:
            flags.append("low_alignment")
        if n_comp > 0 and pct < 80:
            flags.append("genotype_mismatch")
        if flags:
            flagged.append((r, flags))

    with open(flag_file, 'w') as f:
        f.write("experiment\trna_sample\twgs_sample\ttotal_reads\talign_rate\tsites_compared\tpct_agreement\tflags\n")
        for r, flags in sorted(flagged, key=lambda x: x[0][0:2]):
            exp, sample, wgs, treads, arate, n_comp, n_agree, pct = r
            treads_str = str(treads) if treads is not None else "NA"
            arate_str = f"{arate:.2f}" if arate is not None else "NA"
            f.write(f"{exp}\t{sample}\t{wgs}\t{treads_str}\t{arate_str}\t{n_comp}\t{pct:.2f}\t{','.join(flags)}\n")

    if flagged:
        print(f"\n  WARNING: {len(flagged)} samples flagged:")
        flag_counts = defaultdict(int)
        for _, flags in flagged:
            for fl in flags:
                flag_counts[fl] += 1
        for fl, ct in sorted(flag_counts.items()):
            print(f"    {fl}: {ct}")
        print(f"  Details in {flag_file}")
    else:
        print("\n  No samples flagged.")

if __name__ == '__main__':
    main()
