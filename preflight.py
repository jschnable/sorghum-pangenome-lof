#!/usr/bin/env python3
"""Preflight environment and input-data checker for sorghum-pangenome-lof.

Verifies Python packages, R packages, CLI bioinformatics tools, and expected
input files under SORGHUM_DATA_DIR / SORGHUM_COMMON_DATA_DIR before running
analysis or manuscript table/figure pipelines.

Usage:
  python3 preflight.py [--mode all|tables|figures|gwas|ancestral|census|skato] [--strict]
"""

from __future__ import annotations

import argparse
import importlib
import shutil
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import paths  # noqa: E402


MODE_PY_DEPS: dict[str, list[str]] = {
    "tables": ["numpy", "pandas", "scipy"],
    "figures": ["numpy", "pandas", "scipy", "matplotlib"],
    "gwas": ["numpy", "pandas", "scipy", "panicle"],
    "ancestral": ["numpy", "pandas"],
    "census": ["numpy", "pandas", "Bio"],
    "skato": ["numpy", "pandas", "scipy"],
}

MODE_R_DEPS: dict[str, list[str]] = {
    "tables": [],
    "figures": [],
    "gwas": ["data.table", "SpATS"],
    "ancestral": ["GENESPACE"],
    "census": [],
    "skato": ["data.table", "SKAT"],
}

MODE_CLI_DEPS: dict[str, list[str]] = {
    "tables": [],
    "figures": [],
    "gwas": ["bcftools", "minimap2"],
    "ancestral": ["miniprot"],
    "census": ["miniprot", "samtools"],
    "skato": ["bcftools", "Rscript"],
}


def mode_input_paths(mode: str) -> list[tuple[str, Path]]:
    """Return representative required input files/dirs for a given pipeline mode."""
    checks: dict[str, list[tuple[str, Path]]] = {
        "tables": [
            ("v5 k-mer loci summary", paths.data_path("v5_downstream", "kmer_summary", "kmer_loci_v5.tsv")),
            ("v5 seed-color GWAS dir", paths.data_path("gwas_panicle_lab_v24_20261114", "gemma_layout")),
            ("37-trait SKAT-O summary", paths.data_path("rv_clean_20261207", "skat", "summary", "skato_trait_summary.tsv")),
        ],
        "figures": [
            ("accessions & PCs table", paths.data_path("Supplementary_Data_2_accessions_phenotypes_PCs_v5.csv")),
            ("downstream analyses dir", paths.DOWNSTREAM_DIR),
            ("figure inputs dir", paths.PAPER_FIGS_DIR),
            ("SKAT-O outputs dir", paths.SKATO_DIR),
        ],
        "gwas": [
            ("916-line filtered VCF", paths.VCF_916),
            ("v2.4 per-location phenotypes", paths.PHENO_V24_DIR),
        ],
        "ancestral": [
            ("ancestral models root", paths.ANCESTRAL_DIR),
            ("Sbicolor v5.1 reference FASTA", paths.REF_FASTA),
        ],
        "census": [
            ("LoF census root", paths.LOF_CENSUS_DIR),
            ("truth benchmark TSV", paths.repo_path("03_lof_census", "benchmark", "truth_alleles.tsv")),
        ],
        "skato": [
            ("SKAT-O inputs dir", paths.data_path("rv_clean_20261207", "inputs")),
            ("Sbicolor v5.1 GFF3", paths.REF_GFF3),
        ],
    }
    return checks[mode]


def check_r_packages(pkgs: list[str]) -> dict[str, bool]:
    if not pkgs:
        return {}
    if shutil.which("Rscript") is None:
        return {p: False for p in pkgs}
    expr = "; ".join(f'cat("{p}", requireNamespace("{p}", quietly=TRUE), "\\n", sep="\\t")' for p in pkgs)
    res = subprocess.run(["Rscript", "-e", expr], capture_output=True, text=True)
    found: dict[str, bool] = {p: False for p in pkgs}
    for line in res.stdout.splitlines():
        parts = line.split("\t")
        if len(parts) == 2 and parts[0] in found:
            found[parts[0]] = parts[1].strip().upper() == "TRUE"
    return found


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--mode",
        choices=["all", "tables", "figures", "gwas", "ancestral", "census", "skato"],
        default="all",
        help="Which workflow stage to validate (default: all)",
    )
    ap.add_argument("--strict", action="store_true", help="Exit non-zero if any required tool or input is missing")
    args = ap.parse_args()

    modes = ["tables", "figures", "gwas", "ancestral", "census", "skato"] if args.mode == "all" else [args.mode]

    print("=== sorghum-pangenome-lof preflight ===")
    print(f"REPO_ROOT        : {paths.REPO_ROOT}")
    print(f"DATA_DIR         : {paths.DATA_DIR} (exists={paths.DATA_DIR.exists()})")
    print(f"DATA_LAYOUT      : {paths.DATA_LAYOUT}")
    print(f"COMMON_DATA_DIR  : {paths.COMMON_DATA_DIR} (exists={paths.COMMON_DATA_DIR.exists()})")
    print(f"FIGURES_DIR      : {paths.FIGURES_DIR}")
    print(f"TABLES_DIR       : {paths.TABLES_DIR}")

    py_pkgs = sorted({p for m in modes for p in MODE_PY_DEPS[m]})
    r_pkgs = sorted({p for m in modes for p in MODE_R_DEPS[m]})
    cli_bins = sorted({b for m in modes for b in MODE_CLI_DEPS[m]})

    missing_items: list[str] = []

    print("\n--- Python packages ---")
    for pkg in py_pkgs:
        try:
            importlib.import_module(pkg)
            print(f"  [OK]   {pkg}")
        except ImportError:
            print(f"  [MISS] {pkg}")
            missing_items.append(f"python:{pkg}")

    if r_pkgs:
        print("\n--- R packages ---")
        r_status = check_r_packages(r_pkgs)
        for pkg, ok in r_status.items():
            tag = "OK" if ok else "MISS"
            print(f"  [{tag:4s}] {pkg}")
            if not ok:
                missing_items.append(f"R:{pkg}")

    if cli_bins:
        print("\n--- CLI tools ---")
        for b in cli_bins:
            resolved = shutil.which(b)
            if resolved:
                print(f"  [OK]   {b} ({resolved})")
            else:
                print(f"  [MISS] {b}")
                missing_items.append(f"cli:{b}")

    print(f"\n--- Input paths (mode={args.mode}) ---")
    seen: set[Path] = set()
    for m in modes:
        for label, p in mode_input_paths(m):
            if p in seen:
                continue
            seen.add(p)
            if p.exists():
                print(f"  [OK]   {label}: {p}")
            else:
                print(f"  [MISS] {label}: {p}")
                missing_items.append(f"path:{p}")

    print(f"\nSummary: {len(missing_items)} missing item(s) for mode={args.mode}.")
    if missing_items and args.strict:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
