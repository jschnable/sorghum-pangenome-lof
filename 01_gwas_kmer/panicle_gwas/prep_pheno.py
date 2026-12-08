#!/usr/bin/env python3
"""Prepare phenotype matrices for PANICLE GWAS (6 CIELAB color traits and 37 SKAT-O traits).

Usage:
  python prep_pheno.py [--mode all|lab6|traits37]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import VCF_916_SAMPLES, data_path


def prep_lab6() -> None:
    out_dir = data_path("gwas_panicle_lab_v24_20261114")
    out_dir.mkdir(parents=True, exist_ok=True)
    samples = pd.read_csv(VCF_916_SAMPLES, sep="\t").v4_name
    a = pd.read_csv(data_path("blues_seed_traits", "NE2021_Lab", "NE2021_seed_Lab_BLUEs.tsv"), sep="\t").set_index("genotype")
    b = pd.read_csv(data_path("blues_v24", "lab", "NE2025_seed_Lab_BLUEs.tsv"), sep="\t").set_index("genotype")
    p = a.join(b, how="outer").reindex(samples)
    p.index.name = "genotype"
    out = out_dir / "pheno_lab6_v24.tsv"
    p.dropna(how="all").to_csv(out, sep="\t")
    print("Wrote", out, "shape:", p.dropna(how="all").shape)


def prep_traits37() -> None:
    out_dir = data_path("gwas_panicle_v24_20261114")
    out_dir.mkdir(parents=True, exist_ok=True)
    ph = pd.read_csv(data_path("rv_rerun_v24_20261114", "skat", "pheno_int.tsv"), sep="\t")
    ph["leaf_number_NE2025"] = ph["leaf_number_NE2025_QC"]
    ph = ph.drop(columns=["leaf_number_NE2025_QC", "leaf_thickness_mm_NE2025"])
    out = out_dir / "pheno_37traits_v24.tsv"
    ph.to_csv(out, sep="\t", index=False, na_rep="NA")
    print("Wrote", out, ph.shape[1] - 1, "traits", len(ph), "lines")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=["all", "lab6", "traits37"], default="all")
    args = parser.parse_args()
    if args.mode in ("all", "lab6"):
        prep_lab6()
    if args.mode in ("all", "traits37"):
        prep_traits37()


if __name__ == "__main__":
    main()
