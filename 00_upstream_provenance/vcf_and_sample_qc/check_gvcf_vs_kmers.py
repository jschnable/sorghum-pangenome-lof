"""Library identity of the gVCF genotypes, against the k-mer counts of the candidate libraries.

Run locally after genotype_gvcfs.slurm (step 2), with the kmerqc venv python, on copies of
gvcf_genotypes/<name>.v3sites.vcf.gz, before the build (step 3):
    {SORGHUM_KMERQC_DIR}/.venv/bin/python check_gvcf_vs_kmers.py <dir with the copies>

The date and seed-lot checks cannot tell one library of an accession from another; the k-mer
scan read each library's own reads, so it can. For each gVCF, homozygous calls are compared at
the k-mer marker SNPs with the homozygous k-mer calls of the intended library and of the other
library of the same accession. Pass: agreement with the intended library >= MIN_SAME and
higher than with the other one. Same-library VCF vs k-mer agreement is ~0.998-1.000 (v3 calls
vs the k-mer scan of their own reads, 1st percentile 0.9984); EF_Pool_192 vs P1F01 agree at
0.989 and CD_Pool_29 vs P1H01 at 0.996 by k-mers, so the intended library should win by about
0.01 and 0.004.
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

import gzip
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SCAN = HERE.parent / "ultima_qc_scan"
MIN_SAME = 0.99
MIN_SITES = 50_000  # markers callable in the gVCF and in both libraries
HOM_FRAC = 0.10
N_MARKERS = None
CHECKS = {  # gVCF sample: (intended library, other library of the accession)
    "PI534087": ("EF_Pool_192", "P1F01"),
    "SC0249": ("CD_Pool_29", "P1H01"),
    "PI576378": ("CD_Pool_54", None),
}


def kmer_calls(tag):
    sid = next(p.name for p in (SCAN / "wd").iterdir() if f"-{tag}-" in p.name)
    c = np.load(SCAN / "wd" / sid / "counts" / f"{sid}.npz")["counts"].astype(np.int64)
    if len(c) != N_MARKERS:
        sys.exit(f"{sid}: {len(c)} k-mer counts, markers.tsv has {N_MARKERS}")
    d = c.sum(1)
    mu = d.mean()
    w = (d >= max(4, 0.5 * mu)) & (d <= 2 * mu)
    af = c[:, 1] / np.maximum(d, 1)
    g = np.full(len(d), -1, np.int8)
    g[w & (af <= HOM_FRAC)] = 0
    g[w & (af >= 1 - HOM_FRAC)] = 2
    return g


def gvcf_calls(path, markers):
    """Homozygous gVCF calls at the marker SNPs, coded 0 (marker REF) / 2 (marker ALT). Where
    several gVCF records share a marker position, a record for the marker's own variant (its ALT
    is the marker ALT) wins over a non-variant record; other records are ignored."""
    key = {(c, p): i for i, (c, p) in enumerate(zip(markers.contig, markers.pos))}
    g = np.full(len(markers), -1, np.int8)
    rank = np.full(len(markers), 9, np.int8)  # 0 same variant, 1 non-variant; lower wins
    q = subprocess.run(["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n", str(path)],
                       capture_output=True, text=True, check=True)
    for line in q.stdout.splitlines():
        c, p, ref, alt, gt = line.split("\t")
        i = key.get((c, int(p)))
        if i is None or ref != markers.ref.iat[i]:
            continue
        alts = [x for x in alt.split(",") if x not in (".", "<NON_REF>")]
        r = 0 if markers.alt.iat[i] in alts else 1 if not alts else None
        if r is None or r >= rank[i]:
            continue
        a = gt.replace("|", "/").split("/")
        if len(a) != 2 or "." in a or a[0] != a[1]:
            continue
        allele = ([ref] + alts)[int(a[0])]
        if allele == markers.ref.iat[i]:
            g[i], rank[i] = 0, r
        elif allele == markers.alt.iat[i]:
            g[i], rank[i] = 2, r
    return g


def agree(a, b):
    m = (a >= 0) & (b >= 0)
    return (a[m] == b[m]).mean() if m.any() else float("nan"), int(m.sum())


def main():
    d = Path(sys.argv[1])
    global N_MARKERS
    markers = pd.read_csv(SCAN / "markers" / "markers.tsv", sep="\t", dtype={"contig": str})
    N_MARKERS = len(markers)
    failed = False
    for name, (want, other) in CHECKS.items():
        path = d / f"{name}.v3sites.vcf.gz"
        if not path.exists():
            print(f"{name}: {path} missing")
            failed = True
            continue
        g = gvcf_calls(path, markers)
        kw = kmer_calls(want)
        ko = kmer_calls(other) if other else None
        if ko is not None:
            # compare both libraries on the same markers, callable in all three
            shared = (g >= 0) & (kw >= 0) & (ko >= 0)
            g = np.where(shared, g, -1)
        a_want, n_want = agree(g, kw)
        line = f"{name}: vs {want} {a_want:.4f} ({n_want} sites)"
        ok = a_want >= MIN_SAME and n_want >= MIN_SITES
        if ko is not None:
            a_other, n_other = agree(g, ko)
            line += f"; vs {other} {a_other:.4f} ({n_other} sites)"
            ok = ok and a_want > a_other
        print(line + ("  OK" if ok else "  FAIL: not clearly the intended library"))
        failed |= not ok
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
