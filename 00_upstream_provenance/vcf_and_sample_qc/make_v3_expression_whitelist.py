#!/usr/bin/env python3
"""Build RNA-seq whitelist for expression matrices using v3 VCF sample choices.

Rules:
- If the RNA-seq genotype is in the final v3 VCF, compare it to the WGS source
  sample selected for v3 (_2 source when that source is renamed in v3).
  Keep samples with RNA-seq heterozygosity <= 5% and agreement >= 92%.
- If the RNA-seq genotype is not in the final v3 VCF, keep it without a WGS
  agreement requirement and mark it as retained_no_v3_wgs.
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
from pathlib import Path

WORKDIR = Path(_p("/lustre{SORGHUM_RNASEQ_QC_DIR}"))
MIN_AGREEMENT = 92.0
MAX_RNA_HET = 5.0

ALL_SAMPLES = WORKDIR / "all_samples.tsv"
HET_TSV = WORKDIR / "results" / "het_vs_agreement.tsv"
V3_INCLUDE = WORKDIR / "v3_samples_include.txt"
V3_RENAME = WORKDIR / "v3_rename_map.txt"
OUT_WHITELIST = WORKDIR / "results" / "sample_whitelist.tsv"
OUT_AUDIT = WORKDIR / "results" / "sample_whitelist_v3_audit.tsv"


def parse_genotype(experiment, rna_sample):
    if experiment == "SG2021":
        genotype = rna_sample.split("_", 1)[1] if "_" in rna_sample else rna_sample
    elif experiment == "SG2023":
        genotype = rna_sample.rsplit("_", 1)[1] if "_" in rna_sample else rna_sample
    else:
        genotype = rna_sample.rsplit("_", 1)[-1]

    # Replicate suffixes are RNA-seq sample labels, not genotype names.
    if genotype.endswith("_R2"):
        genotype = genotype[:-3]
    return genotype


def load_v3_sources():
    rename_src_to_final = {}
    with open(V3_RENAME) as f:
        for line in f:
            if line.strip():
                source, final = line.split()
                rename_src_to_final[source] = final

    source_by_final = {}
    with open(V3_INCLUDE) as f:
        for line in f:
            source = line.strip()
            if not source:
                continue
            final = rename_src_to_final.get(source, source)
            source_by_final[final] = source
    return source_by_final


def load_agreement_rows():
    rows = {}
    with open(HET_TSV) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            key = (row["experiment"], row["rna_sample"], row["wgs_sample"])
            rows[key] = row
    return rows


def main():
    source_by_final = load_v3_sources()
    v3_final_samples = set(source_by_final)
    agreement_rows = load_agreement_rows()

    kept = []
    audit = []

    with open(ALL_SAMPLES) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            experiment, rna_sample, fastq1, fastq2 = parts[:4]
            genotype = parse_genotype(experiment, rna_sample)

            selected_wgs = source_by_final.get(genotype, "")
            pct_agreement = "NA"
            rna_het_pct = "NA"
            decision = "EXCLUDE"
            reason = ""

            if genotype not in v3_final_samples:
                decision = "KEEP"
                reason = "retained_no_v3_wgs"
            else:
                row = agreement_rows.get((experiment, rna_sample, selected_wgs))
                if row is None:
                    reason = "no_comparison_to_v3_selected_wgs"
                else:
                    pct = float(row["pct_agreement"])
                    het = float(row["rna_het_pct"])
                    pct_agreement = f"{pct:.2f}"
                    rna_het_pct = f"{het:.2f}"
                    if het > MAX_RNA_HET:
                        reason = "high_rna_het"
                    elif pct < MIN_AGREEMENT:
                        reason = "low_agreement_to_v3_selected_wgs"
                    else:
                        decision = "KEEP"
                        reason = "passes_v3_selected_wgs_qc"

            audit.append({
                "decision": decision,
                "reason": reason,
                "experiment": experiment,
                "genotype_id": genotype,
                "rna_sample": rna_sample,
                "v3_selected_wgs": selected_wgs,
                "pct_agreement": pct_agreement,
                "rna_het_pct": rna_het_pct,
                "forward_reads": fastq1,
                "reverse_reads": fastq2,
            })

            if decision == "KEEP":
                kept.append((experiment, genotype, rna_sample, fastq1, fastq2))

    with open(OUT_WHITELIST, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["experiment", "genotype_id", "rna_sample", "forward_reads", "reverse_reads"])
        writer.writerows(kept)

    audit_fields = [
        "decision", "reason", "experiment", "genotype_id", "rna_sample",
        "v3_selected_wgs", "pct_agreement", "rna_het_pct", "forward_reads", "reverse_reads",
    ]
    with open(OUT_AUDIT, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=audit_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(audit)

    counts = {}
    for row in audit:
        key = (row["decision"], row["reason"])
        counts[key] = counts.get(key, 0) + 1

    print(f"Wrote {len(kept)} kept samples to {OUT_WHITELIST}")
    print(f"Wrote audit table to {OUT_AUDIT}")
    for (decision, reason), count in sorted(counts.items()):
        print(f"{decision}\t{reason}\t{count}")


if __name__ == "__main__":
    main()
