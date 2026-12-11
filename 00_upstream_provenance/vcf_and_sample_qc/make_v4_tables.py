"""Turn the agreed panel decisions into the explicit tables the v4 build reads.

Run locally with the system python3; it only reads inputs and writes into this directory.
Inputs:
  ../ultima_qc_scan/inputs/rnaseq/v3_samples_include.txt   1031-VCF columns used by v3 (925)
  ../ultima_qc_scan/inputs/rnaseq/v3_rename_map.txt        1031 column -> v3 name (34)
The decisions themselves are written out below, one line each, so that the review compares
them against ../ultima_qc_panel_decisions.tsv directly.
Outputs (this directory):
  v4_samples.tsv       one row per v4 sample: v4_name, source (vcf1031 column or gvcf), edit, reason
  v4_include_1031.txt  1031-VCF columns to select
  v4_rename_map.txt    1031 column -> v4 name, for the columns whose name changes
  v4_gvcf_samples.tsv  samples genotyped from a gVCF: v4_name, gvcf path, role
  v4_edits.tsv         v4_name, edit (recode | blank), genotype source for read counts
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

from pathlib import Path

HERE = Path(__file__).resolve().parent
INP = HERE.parent / "ultima_qc_scan" / "inputs" / "rnaseq"
GVCF_DIR = _p("{SORGHUM_JOINTCALL_DIR}/BQSR/gvcf")

DROP = {
    "PI533772": "mixed seedling pool (off-type plant, minor share 0.24)",
    "SC0412": "several genotypes in the seedling pool",
    "PI534166": "DNA is PI534058's seed lot",
    "PI576366": "DNA is SC0631's seed lot",
    "PI533780": "two DNA libraries and RNA-seq are three different genotypes",
    "SC0615": "two DNA libraries and RNA-seq are three different genotypes",
    "PI533952": "mixed pool; the alternative library is PI534054",
    "PI601552": "ex-PVP Illumina entry is an F1 hybrid plant (26.5% het)",
    "PI533819": "40% of the genome het, near 50:50; only library",
}
# v4 name -> 1031 column to use instead of v3's (None: genotype from the 2025 gVCF)
SWAP_1031 = {
    "PI576385": ("PI576385", "original Boatwright Illumina; v3's 2026 P1F09 is PI561072"),
    "PI576335": ("PI576335_2", "2026 P1B07; v3's CD_Pool_173 is segregating"),
    "PI533859": ("PI533859", "2025 AB_Pool_65, clean; v3's 2026 P1D06 is 37% het"),
}
SWAP_GVCF = {
    "PI534087": "2025 EF_Pool_192 (16% het vs P1F01 35%); not in the 1031 VCF",
    "SC0249": "2025 CD_Pool_29 (minor share 0.18 vs P1H01 0.28); not in the 1031 VCF",
}
RECODE = ["SC0249", "SC1024", "PI605724", "PI534093", "PI576378", "PI574397", "PI534130"]
BLANK = ["PI534087", "PI534084", "SC0400", "PI153846", "SC0266", "PI554646"]
# recode needs read counts; this 1031 column (old 888-sample panel) has none, so they come
# from the sample's own gVCF
AD_FROM_GVCF = {"PI576378"}


def main():
    include = [x.strip() for x in open(INP / "v3_samples_include.txt") if x.strip()]
    rename = dict(x.split() for x in open(INP / "v3_rename_map.txt") if x.strip())
    v3 = [(col, rename.get(col, col)) for col in include]  # (1031 column, v3 name)
    names = [n for _, n in v3]
    assert len(set(names)) == len(names) == 925, "v3 names not unique / not 925"
    for k in list(DROP) + list(SWAP_1031) + list(SWAP_GVCF) + RECODE + BLANK:
        assert k in names, f"{k} not a v3 sample"
    assert not set(DROP) & (set(SWAP_1031) | set(SWAP_GVCF) | set(RECODE) | set(BLANK))

    rows = []
    for col, name in v3:
        if name in DROP:
            continue
        reason = []
        if name in SWAP_1031:
            col, why = SWAP_1031[name]
            src, reason = ("vcf1031", col), [f"swap: {why}"]
        elif name in SWAP_GVCF:
            src, reason = ("gvcf", f"{GVCF_DIR}/{name}.g.vcf.gz"), [f"swap: {SWAP_GVCF[name]}"]
        else:
            src = ("vcf1031", col)
        edit = "recode" if name in RECODE else "blank" if name in BLANK else "none"
        if edit != "none":
            reason.append(f"{edit} het calls")
        rows.append((name, src[0], src[1], edit, "; ".join(reason)))
    assert len(rows) == 925 - len(DROP)

    with open(HERE / "v4_samples.tsv", "w") as f:
        f.write("v4_name\tsource_type\tsource\tedit\treason\n")
        for r in rows:
            f.write("\t".join(r) + "\n")
    cols = [r[2] for r in rows if r[1] == "vcf1031"]
    assert len(set(cols)) == len(cols)
    with open(HERE / "v4_include_1031.txt", "w") as f:
        f.write("\n".join(cols) + "\n")
    with open(HERE / "v4_rename_map.txt", "w") as f:
        for r in rows:
            if r[1] == "vcf1031" and r[2] != r[0]:
                f.write(f"{r[2]} {r[0]}\n")
    with open(HERE / "v4_gvcf_samples.tsv", "w") as f:
        f.write("v4_name\tgvcf\trole\n")
        for name in SWAP_GVCF:
            f.write(f"{name}\t{GVCF_DIR}/{name}.g.vcf.gz\tgenotypes\n")
        for name in sorted(AD_FROM_GVCF):
            f.write(f"{name}\t{GVCF_DIR}/{name}.g.vcf.gz\tread_counts\n")
    with open(HERE / "v4_edits.tsv", "w") as f:
        f.write("v4_name\tedit\tread_counts_from\n")
        for name in RECODE + BLANK:
            rc = "gvcf" if (name in AD_FROM_GVCF or name in SWAP_GVCF) else "vcf1031"
            f.write(f"{name}\t{'recode' if name in RECODE else 'blank'}\t{rc if name in RECODE else '-'}\n")
    print(f"{len(rows)} v4 samples: {len(cols)} from the 1031 VCF, {len(SWAP_GVCF)} from gVCFs; "
          f"{len(RECODE)} recode, {len(BLANK)} blank; {len(DROP)} dropped")


if __name__ == "__main__":
    main()
