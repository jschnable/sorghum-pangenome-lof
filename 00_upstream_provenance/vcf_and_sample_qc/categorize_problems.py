#!/usr/bin/env python3
"""
Categorize problematic samples into groups, incorporating triangulation
results when available to resolve ambiguities.

Categories:
1) WGS problem: WGS het >3% AND avg agreement <95%
   -> confirmed if triangulation shows OUTLIER_WGS
1R) WGS resolved: was cat 1 with old WGS, but _2 resequencing agrees with RNA-seq

2) RNA-seq het problem: RNA-seq het >5% AND agreement <95%
   -> confirmed if triangulation shows OUTLIER_RNA

3) Agreement <87% with best-matching WGS, not in categories 1 or 2:
   3A) Wrong plot: single RNA-seq occurrence, or triangulation confirms OUTLIER_RNA
   3B) Wrong seed stock: repeated across RNA-seq samples
   3R) Resolved by resequencing: _2 WGS agrees with RNA-seq (original WGS was wrong)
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
import os
from collections import defaultdict

WORKDIR = _p("/lustre{SORGHUM_RNASEQ_QC_DIR}")
HET_TSV = f"{WORKDIR}/results/het_vs_agreement.tsv"
RESULTS_TSV = f"{WORKDIR}/results/genotype_agreement.tsv"
TRI_TSV = f"{WORKDIR}/results/triangulation.tsv"
WGS_WGS_TSV = f"{WORKDIR}/results/wgs_vs_wgs.tsv"
OUT_TSV = f"{WORKDIR}/results/categorized_problems.tsv"
OUT_SUMMARY = f"{WORKDIR}/results/categorized_summary.txt"


def load_het_data():
    records = []
    with open(HET_TSV) as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            records.append({
                'exp': row['experiment'],
                'rna_sample': row['rna_sample'],
                'wgs_sample': row['wgs_sample'],
                'pct_agreement': float(row['pct_agreement']),
                'rna_het_pct': float(row['rna_het_pct']),
                'wgs_het_pct': float(row['wgs_het_pct']),
                'rna_n_het': int(row['rna_n_het']),
                'rna_n_called': int(row['rna_n_called']),
                'wgs_n_het': int(row['wgs_n_het']),
                'wgs_n_called': int(row['wgs_n_called']),
            })
    return records


def load_agreement():
    """Load all RNA-seq vs WGS agreement (may have multiple WGS per RNA-seq)."""
    rows = []
    with open(RESULTS_TSV) as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            if int(row['sites_compared']) > 0:
                rows.append({
                    'exp': row['experiment'],
                    'rna_sample': row['rna_sample'],
                    'wgs_sample': row['wgs_sample'],
                    'pct': float(row['pct_agreement']),
                })
    return rows


def load_triangulation():
    """Load triangulation verdicts."""
    tri = {}
    if not os.path.exists(TRI_TSV):
        return tri
    with open(TRI_TSV) as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            key = (row['sample_type'], row['sample_label'])
            tri[key] = row['verdict']
    return tri


def load_wgs_wgs():
    """Load WGS vs WGS agreement."""
    results = {}
    if not os.path.exists(WGS_WGS_TSV):
        return results
    with open(WGS_WGS_TSV) as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            results[(row['wgs_sample_1'], row['wgs_sample_2'])] = float(row['pct_agreement'])
            results[(row['wgs_sample_2'], row['wgs_sample_1'])] = float(row['pct_agreement'])
    return results


def main():
    all_het_records = load_het_data()
    all_agree = load_agreement()
    tri = load_triangulation()
    wgs_wgs = load_wgs_wgs()

    # Build lookup: for each (exp, rna_sample), what's the best WGS agreement?
    all_wgs_agree = defaultdict(dict)  # (exp, rna_sample) -> {wgs_sample: pct}
    for row in all_agree:
        key = (row['exp'], row['rna_sample'])
        all_wgs_agree[key][row['wgs_sample']] = row['pct']

    # Deduplicate het records: keep one row per (exp, rna_sample) using the
    # primary (non-_2) WGS. The _2 rows are used for resolution checks only.
    seen = set()
    records = []
    for r in all_het_records:
        key = (r['exp'], r['rna_sample'])
        if r['wgs_sample'].endswith('_2'):
            continue  # skip _2 rows; we'll check them via all_wgs_agree
        if key in seen:
            continue
        seen.add(key)

        # Attach best WGS match info
        wgs_agrees = all_wgs_agree.get(key, {})
        if wgs_agrees:
            best_wgs_sample = max(wgs_agrees, key=wgs_agrees.get)
            r['best_wgs'] = best_wgs_sample
            r['best_pct'] = wgs_agrees[best_wgs_sample]
        else:
            r['best_wgs'] = r['wgs_sample']
            r['best_pct'] = r['pct_agreement']
        records.append(r)

    # ---- Category 1: WGS-level problems ----
    # Group by primary WGS sample
    wgs_groups = defaultdict(list)
    for r in records:
        wgs_groups[r['wgs_sample']].append(r)

    cat1_wgs = set()
    wgs_stats = {}
    for wgs_sample, group in wgs_groups.items():
        avg_agree = sum(r['pct_agreement'] for r in group) / len(group)
        wgs_het = group[0]['wgs_het_pct']
        wgs_stats[wgs_sample] = (avg_agree, wgs_het, len(group))
        if avg_agree < 95 and wgs_het > 3:
            cat1_wgs.add(wgs_sample)

    # Check if cat1 WGS problems are resolved by _2 resequencing
    cat1_resolved = set()
    for wgs_sample in list(cat1_wgs):
        wgs2 = wgs_sample + '_2'
        group = wgs_groups[wgs_sample]
        resolved = True
        for r in group:
            key = (r['exp'], r['rna_sample'])
            pct_with_2 = all_wgs_agree.get(key, {}).get(wgs2)
            if pct_with_2 is None or pct_with_2 < 95:
                resolved = False
                break
        if resolved:
            cat1_resolved.add(wgs_sample)

    cat1_keys = set()
    cat1r_keys = set()
    for r in records:
        key = (r['exp'], r['rna_sample'])
        if r['wgs_sample'] in cat1_wgs:
            if r['wgs_sample'] in cat1_resolved:
                cat1r_keys.add(key)
            else:
                cat1_keys.add(key)

    # ---- Category 2: RNA-seq het >5% and agreement <95% with ALL WGS (not in cat 1) ----
    cat2_keys = set()
    for r in records:
        key = (r['exp'], r['rna_sample'])
        if key in cat1_keys or key in cat1r_keys:
            continue
        # Only flag if het is high AND no WGS version agrees well
        if r['rna_het_pct'] > 5 and r['best_pct'] < 95:
            cat2_keys.add(key)

    # ---- Category 3: primary WGS agreement <87%, not in categories 1 or 2 ----
    # Flag based on primary (non-_2) WGS agreement, then check if _2 resolves it
    cat3_candidates = []
    for r in records:
        key = (r['exp'], r['rna_sample'])
        if key in cat1_keys or key in cat1r_keys or key in cat2_keys:
            continue
        if r['pct_agreement'] < 87:
            cat3_candidates.append(r)

    # Check if _2 WGS resolves the mismatch
    cat3_resolved = []
    cat3_unresolved = []
    for r in cat3_candidates:
        key = (r['exp'], r['rna_sample'])
        # Check all _2 variants of this genotype's WGS
        wgs2 = r['wgs_sample'] + '_2'
        pct_with_2 = all_wgs_agree.get(key, {}).get(wgs2)
        if pct_with_2 is not None and pct_with_2 >= 95:
            r['best_wgs'] = wgs2
            r['best_pct'] = pct_with_2
            cat3_resolved.append(r)
        else:
            cat3_unresolved.append(r)

    # Split unresolved into 3A/3B by genotype count
    cat3_genotype_counts = defaultdict(int)
    for r in cat3_unresolved:
        cat3_genotype_counts[r['wgs_sample']] += 1

    cat3a_keys = set()
    cat3b_keys = set()
    cat3r_keys = set()
    for r in cat3_resolved:
        cat3r_keys.add((r['exp'], r['rna_sample']))
    for r in cat3_unresolved:
        key = (r['exp'], r['rna_sample'])
        if cat3_genotype_counts[r['wgs_sample']] == 1:
            cat3a_keys.add(key)
        else:
            cat3b_keys.add(key)

    # ---- Assign categories ----
    def get_category(r):
        key = (r['exp'], r['rna_sample'])
        if key in cat1_keys:
            return "1_wgs_problem"
        if key in cat1r_keys:
            return "1R_wgs_resolved"
        if key in cat2_keys:
            return "2_rnaseq_het"
        if key in cat3r_keys:
            return "3R_resolved_by_reseq"
        if key in cat3a_keys:
            return "3A_wrong_plot"
        if key in cat3b_keys:
            return "3B_wrong_stock"
        return "OK"

    # ---- Write results (one row per flagged RNA-seq sample) ----
    with open(OUT_TSV, 'w') as f:
        f.write("category\texperiment\trna_sample\twgs_sample\tpct_agreement\t"
                "best_wgs\tbest_pct\trna_het_pct\twgs_het_pct\t"
                "wgs_avg_agreement\twgs_n_rnaseq_samples\n")
        for r in sorted(records, key=lambda x: (get_category(x), x['exp'], x['rna_sample'])):
            cat = get_category(r)
            if cat == "OK":
                continue
            avg_ag, wgs_het, n_rna = wgs_stats.get(r['wgs_sample'], (0, 0, 0))
            f.write(f"{cat}\t{r['exp']}\t{r['rna_sample']}\t{r['wgs_sample']}\t"
                    f"{r['pct_agreement']:.2f}\t{r['best_wgs']}\t{r['best_pct']:.2f}\t"
                    f"{r['rna_het_pct']:.2f}\t{r['wgs_het_pct']:.2f}\t"
                    f"{avg_ag:.2f}\t{n_rna}\n")

    # ---- Summary ----
    lines = []
    all_flagged = cat1_keys | cat1r_keys | cat2_keys | cat3a_keys | cat3b_keys | cat3r_keys
    total_samples = len(records)
    still_bad = cat1_keys | cat2_keys | cat3a_keys | cat3b_keys

    lines.append(f"Total samples: {total_samples}")
    lines.append(f"Total flagged: {len(all_flagged)} ({len(all_flagged)/total_samples*100:.1f}%)")
    lines.append(f"  Still problematic: {len(still_bad)}")
    lines.append(f"  Resolved by resequencing: {len(cat1r_keys | cat3r_keys)}")
    lines.append("")

    lines.append(f"Category 1 - WGS problem (het >3%, avg agreement <95%): "
                  f"{len(cat1_keys)} samples across {len(cat1_wgs - cat1_resolved)} WGS genotypes")
    for wgs in sorted(cat1_wgs - cat1_resolved):
        avg_ag, wgs_het, n_rna = wgs_stats[wgs]
        lines.append(f"  {wgs}: het={wgs_het:.1f}%, avg_agree={avg_ag:.1f}%, n_rnaseq={n_rna}")

    lines.append("")
    lines.append(f"Category 1R - WGS resolved (resequenced _2 agrees with RNA-seq): "
                  f"{len(cat1r_keys)} samples across {len(cat1_resolved)} WGS genotypes")
    for wgs in sorted(cat1_resolved):
        avg_ag, wgs_het, n_rna = wgs_stats[wgs]
        lines.append(f"  {wgs}: old_het={wgs_het:.1f}%, old_avg_agree={avg_ag:.1f}%")

    lines.append("")
    lines.append(f"Category 2 - RNA-seq het problem (het >5%, best agreement <95%): "
                  f"{len(cat2_keys)} samples")

    lines.append("")
    lines.append(f"Category 3R - Resolved by resequencing (old WGS mismatch, _2 matches): "
                  f"{len(cat3r_keys)} samples")
    if cat3r_keys:
        resolved_genos = defaultdict(list)
        for r in cat3_resolved:
            resolved_genos[r['wgs_sample']].append(
                f"{r['exp']}/{r['rna_sample']} (orig={r['pct_agreement']:.1f}%, _2={r['best_pct']:.1f}%)")
        for geno in sorted(resolved_genos):
            avg_ag, wgs_het, n_rna = wgs_stats.get(geno, (0, 0, 0))
            lines.append(f"  {geno} -> {geno}_2:")
            for s in resolved_genos[geno]:
                lines.append(f"    {s}")

    lines.append("")
    lines.append(f"Category 3A - Wrong plot (agreement <87%, single occurrence): "
                  f"{len(cat3a_keys)} samples")

    lines.append("")
    genos_3b = set(r['wgs_sample'] for r in cat3_unresolved
                   if (r['exp'], r['rna_sample']) in cat3b_keys)
    lines.append(f"Category 3B - Wrong seed stock (agreement <87%, repeated): "
                  f"{len(cat3b_keys)} samples across {len(genos_3b)} genotypes")
    if cat3b_keys:
        repeated_genos = defaultdict(list)
        for r in cat3_unresolved:
            key = (r['exp'], r['rna_sample'])
            if key in cat3b_keys:
                repeated_genos[r['wgs_sample']].append(
                    f"{r['exp']}/{r['rna_sample']} ({r['best_pct']:.1f}%)")
        for geno in sorted(repeated_genos):
            avg_ag, wgs_het, n_rna = wgs_stats.get(geno, (0, 0, 0))
            lines.append(f"  {geno} (wgs_het={wgs_het:.1f}%):")
            for s in repeated_genos[geno]:
                lines.append(f"    {s}")

    summary_text = '\n'.join(lines)
    with open(OUT_SUMMARY, 'w') as f:
        f.write(summary_text + '\n')

    print(summary_text)


if __name__ == '__main__':
    main()
