#!/usr/bin/env python3
"""
Triangulate genotype identity using multiple independent evidence sources.

For each genotype, we may have:
  - 1+ RNA-seq samples (from SG2021, SG2023 leaf, SG2023 root)
  - 1-2 WGS samples (original + _2 re-sequenced)

When a genotype has 3+ independent samples, we can determine which sample
is the outlier when two disagree:
  - If 2 agree and 1 disagrees -> the 1 is the problem
  - If all disagree -> seed stock confusion or all different

Also computes WGS-vs-WGS agreement for genotypes with both original and _2.

Reads: results/genotype_agreement.tsv (RNA-seq vs each WGS match)
Writes: results/triangulation.tsv, results/triangulation_summary.txt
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


import csv
import subprocess
import os
from collections import defaultdict
from itertools import combinations

WORKDIR = _p("/lustre{SORGHUM_RNASEQ_QC_DIR}")
AGREEMENT_TSV = f"{WORKDIR}/results/genotype_agreement.tsv"
WGS_VCF = f"{WORKDIR}/wgs_selected_sites.vcf.gz"
RNASEQ_VCF_DIR = f"{WORKDIR}/vcf_rnaseq"
MAPPING_FILE = f"{WORKDIR}/name_mapping.tsv"
OUT_TSV = f"{WORKDIR}/results/triangulation.tsv"
OUT_SUMMARY = f"{WORKDIR}/results/triangulation_summary.txt"
OUT_WGS_WGS = f"{WORKDIR}/results/wgs_vs_wgs.tsv"

AGREE_THRESHOLD = 95.0   # above this = same identity
DISAGREE_THRESHOLD = 87.0  # below this = different identity

EXPERIMENT_PREFIXES = ["SG2021", "SG2023"]


def normalize_gt(gt):
    if gt in ('./.', '.', ''):
        return None
    alleles = gt.replace('|', '/').split('/')
    try:
        return tuple(sorted(int(a) for a in alleles))
    except ValueError:
        return None


def extract_genotypes_batch(vcf_path, sample_list):
    """Extract genotypes for all samples in one bcftools call.
    Returns dict of sample -> {(chrom, pos): GT}."""
    samples_str = ",".join(sample_list)
    # Format: CHROM\tPOS\tGT1\tGT2\t...  (one GT column per sample)
    fmt = "%CHROM\t%POS" + "\t[%GT]" * len(sample_list) + "\n"
    # Actually bcftools expands [%GT] across all queried samples automatically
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


def compare_genotypes(genos_a, genos_b):
    n_compared = 0
    n_agree = 0
    for site, gt_a in genos_a.items():
        norm_a = normalize_gt(gt_a)
        if norm_a is None:
            continue
        if site in genos_b:
            norm_b = normalize_gt(genos_b[site])
            if norm_b is None:
                continue
            n_compared += 1
            if norm_a == norm_b:
                n_agree += 1
            elif len(norm_a) == 2 and len(norm_b) == 2:
                if norm_a[0] == norm_a[1] and norm_a[0] in norm_b:
                    n_agree += 0.5
                elif norm_b[0] == norm_b[1] and norm_b[0] in norm_a:
                    n_agree += 0.5
    pct = (n_agree / n_compared * 100) if n_compared > 0 else 0
    return n_compared, n_agree, pct


def main():
    os.makedirs(os.path.dirname(OUT_TSV), exist_ok=True)

    # ---- Load RNA-seq vs WGS agreement (one row per RNA x WGS pair) ----
    rna_wgs_agree = []  # (exp, rna_sample, wgs_sample, pct)
    with open(AGREEMENT_TSV) as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            if int(row['sites_compared']) > 0:
                rna_wgs_agree.append({
                    'exp': row['experiment'],
                    'rna_sample': row['rna_sample'],
                    'wgs_sample': row['wgs_sample'],
                    'pct': float(row['pct_agreement']),
                    'sites': int(row['sites_compared']),
                })

    # ---- Load mapping to get genotype base name per RNA-seq sample ----
    rna_to_genotype = {}  # (exp, rna_sample) -> genotype_name
    rna_to_wgs_list = defaultdict(list)
    with open(MAPPING_FILE) as f:
        header = f.readline()
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 4:
                exp, rna, geno, vcf_match = parts[0], parts[1], parts[2], parts[3]
                rna_to_genotype[(exp, rna)] = geno
                if vcf_match != "NO_MATCH":
                    rna_to_wgs_list[(exp, rna)].append(vcf_match)

    # ---- Group by base genotype name ----
    # For each genotype, collect all RNA-seq sample IDs and all WGS sample IDs
    geno_rna = defaultdict(list)     # genotype -> [(exp, rna_sample), ...]
    geno_wgs = defaultdict(set)      # genotype -> {wgs_sample, ...}
    for (exp, rna), geno in rna_to_genotype.items():
        geno_rna[geno].append((exp, rna))
        for w in rna_to_wgs_list.get((exp, rna), []):
            # Base genotype from WGS name: strip _2 suffix
            geno_wgs[geno].add(w)

    # ---- Build RNA-seq vs WGS agreement lookup ----
    agree_lookup = {}  # (exp, rna_sample, wgs_sample) -> pct
    for rec in rna_wgs_agree:
        agree_lookup[(rec['exp'], rec['rna_sample'], rec['wgs_sample'])] = rec['pct']

    # ---- Compute WGS vs WGS for genotypes with both original and _2 ----
    print("Computing WGS vs WGS agreement for re-sequenced genotypes...")

    # Collect all WGS samples that need comparison
    wgs_pairs = []
    all_needed_wgs = set()
    for geno, wgs_set in sorted(geno_wgs.items()):
        wgs_list = sorted(wgs_set)
        if len(wgs_list) < 2:
            continue
        for w1, w2 in combinations(wgs_list, 2):
            wgs_pairs.append((geno, w1, w2))
            all_needed_wgs.add(w1)
            all_needed_wgs.add(w2)

    # Single bcftools call to extract all needed WGS genotypes
    wgs_cache = {}
    if all_needed_wgs:
        print(f"  Extracting {len(all_needed_wgs)} WGS samples in one batch...")
        wgs_cache = extract_genotypes_batch(WGS_VCF, sorted(all_needed_wgs))

    wgs_wgs_results = []
    for geno, w1, w2 in wgs_pairs:
        n_comp, n_agree, pct = compare_genotypes(wgs_cache[w1], wgs_cache[w2])
        wgs_wgs_results.append((geno, w1, w2, n_comp, pct))
        print(f"  {w1} vs {w2}: {pct:.1f}% ({n_comp} sites)")

    with open(OUT_WGS_WGS, 'w') as f:
        f.write("genotype\twgs_sample_1\twgs_sample_2\tsites_compared\tpct_agreement\n")
        for geno, w1, w2, n_comp, pct in wgs_wgs_results:
            f.write(f"{geno}\t{w1}\t{w2}\t{n_comp}\t{pct:.2f}\n")

    wgs_wgs_lookup = {}
    for geno, w1, w2, n_comp, pct in wgs_wgs_results:
        wgs_wgs_lookup[(w1, w2)] = pct
        wgs_wgs_lookup[(w2, w1)] = pct

    # ---- Triangulate ----
    print("\nTriangulating...")
    tri_results = []

    for geno in sorted(geno_rna.keys()):
        rna_list = geno_rna[geno]
        wgs_list = sorted(geno_wgs.get(geno, set()))

        # Count total independent evidence sources
        n_rna = len(rna_list)
        n_wgs = len(wgs_list)
        n_total = n_rna + n_wgs

        if n_total < 2 or n_wgs == 0:
            continue

        # Build sample labels and pairwise agreement matrix
        # Labels: "RNA:exp/sample" or "WGS:sample"
        samples = []
        for exp, rna in sorted(rna_list):
            samples.append(('rna', exp, rna))
        for w in wgs_list:
            samples.append(('wgs', '', w))

        # Pairwise agreement
        pairwise = {}
        for i, s1 in enumerate(samples):
            for j, s2 in enumerate(samples):
                if i >= j:
                    continue
                t1, e1, n1 = s1
                t2, e2, n2 = s2
                pct = None
                if t1 == 'rna' and t2 == 'wgs':
                    pct = agree_lookup.get((e1, n1, n2))
                elif t1 == 'wgs' and t2 == 'rna':
                    pct = agree_lookup.get((e2, n2, n1))
                elif t1 == 'wgs' and t2 == 'wgs':
                    pct = wgs_wgs_lookup.get((n1, n2))
                # RNA vs RNA: we don't compute directly, but can infer
                # from their agreement with the same WGS
                if pct is not None:
                    pairwise[(i, j)] = pct

        # Determine verdict for each sample
        # For each sample, compute average agreement with all others
        sample_avg = {}
        for i, s in enumerate(samples):
            agreements = []
            for j, s2 in enumerate(samples):
                if i == j:
                    continue
                key = (min(i, j), max(i, j))
                if key in pairwise:
                    agreements.append(pairwise[key])
            sample_avg[i] = sum(agreements) / len(agreements) if agreements else None

        # Identify outliers: if n_total >= 3, check if one sample has
        # low agreement with all others while the rest agree
        verdict = {}
        if n_total >= 3:
            good_samples = [i for i, avg in sample_avg.items() if avg is not None and avg >= AGREE_THRESHOLD]
            bad_samples = [i for i, avg in sample_avg.items() if avg is not None and avg < DISAGREE_THRESHOLD]

            if len(good_samples) >= 2 and bad_samples:
                for i in bad_samples:
                    stype, _, sname = samples[i]
                    verdict[i] = f"OUTLIER_{stype.upper()}"
                for i in good_samples:
                    verdict[i] = "CONFIRMED_OK"
            elif len(good_samples) >= 2:
                for i in good_samples:
                    verdict[i] = "CONFIRMED_OK"
        elif n_total == 2:
            # Just two samples: can only say match or mismatch
            keys = list(pairwise.keys())
            if keys:
                pct = pairwise[keys[0]]
                if pct >= AGREE_THRESHOLD:
                    for i in range(len(samples)):
                        verdict[i] = "PAIR_MATCH"
                elif pct < DISAGREE_THRESHOLD:
                    for i in range(len(samples)):
                        verdict[i] = "PAIR_MISMATCH"

        for i, (stype, exp, name) in enumerate(samples):
            avg = sample_avg.get(i)
            v = verdict.get(i, "UNRESOLVED")
            label = f"{exp}/{name}" if stype == 'rna' else name
            tri_results.append({
                'genotype': geno,
                'sample_type': stype.upper(),
                'sample_label': label,
                'n_evidence': n_total,
                'avg_agreement': avg,
                'verdict': v,
            })

    # ---- Write results ----
    with open(OUT_TSV, 'w') as f:
        f.write("genotype\tsample_type\tsample_label\tn_evidence\tavg_agreement\tverdict\n")
        for r in tri_results:
            avg_str = f"{r['avg_agreement']:.2f}" if r['avg_agreement'] is not None else "NA"
            f.write(f"{r['genotype']}\t{r['sample_type']}\t{r['sample_label']}\t"
                    f"{r['n_evidence']}\t{avg_str}\t{r['verdict']}\n")

    # ---- Summary ----
    lines = []
    verdicts = defaultdict(int)
    for r in tri_results:
        verdicts[r['verdict']] += 1

    lines.append("=== Triangulation Summary ===")
    lines.append(f"Total sample-level records: {len(tri_results)}")
    lines.append("")
    for v in sorted(verdicts.keys()):
        lines.append(f"  {v}: {verdicts[v]}")

    # Count resolved vs unresolved genotypes
    geno_verdicts = defaultdict(set)
    for r in tri_results:
        geno_verdicts[r['genotype']].add(r['verdict'])

    n_confirmed = sum(1 for vs in geno_verdicts.values() if 'CONFIRMED_OK' in vs)
    n_outlier_rna = sum(1 for r in tri_results if r['verdict'] == 'OUTLIER_RNA')
    n_outlier_wgs = sum(1 for r in tri_results if r['verdict'] == 'OUTLIER_WGS')
    n_unresolved = sum(1 for vs in geno_verdicts.values()
                       if 'UNRESOLVED' in vs and 'CONFIRMED_OK' not in vs)

    lines.append("")
    lines.append(f"Genotypes with confirmed identity: {n_confirmed}")
    lines.append(f"Outlier RNA-seq samples: {n_outlier_rna}")
    lines.append(f"Outlier WGS samples: {n_outlier_wgs}")
    lines.append(f"Genotypes unresolved: {n_unresolved}")

    # Detail outliers
    outlier_records = [r for r in tri_results if 'OUTLIER' in r['verdict']]
    if outlier_records:
        lines.append("")
        lines.append("=== Outlier Details ===")
        for r in sorted(outlier_records, key=lambda x: (x['genotype'], x['sample_label'])):
            avg_str = f"{r['avg_agreement']:.1f}%" if r['avg_agreement'] is not None else "NA"
            lines.append(f"  {r['genotype']}: {r['verdict']} - {r['sample_label']} "
                          f"(avg agreement: {avg_str}, n_evidence: {r['n_evidence']})")

    # Detail WGS vs WGS disagreements
    wgs_disagree = [(g, w1, w2, n, p) for g, w1, w2, n, p in wgs_wgs_results if p < AGREE_THRESHOLD]
    if wgs_disagree:
        lines.append("")
        lines.append("=== WGS vs WGS Disagreements (<95%) ===")
        for g, w1, w2, n, p in sorted(wgs_disagree, key=lambda x: x[4]):
            lines.append(f"  {g}: {w1} vs {w2} = {p:.1f}% ({n} sites)")

    summary_text = '\n'.join(lines)
    with open(OUT_SUMMARY, 'w') as f:
        f.write(summary_text + '\n')

    print(summary_text)


if __name__ == '__main__':
    main()
