#!/usr/bin/env python3
"""Evaluate GWAS detection across curated prior sorghum seed-color literature loci.

Consolidates:
  - extract: Extract minimum PANICLE p_lrt per locus window across L*, a*, b* (2021 & 2025)
  - detect:  Classify detection status (Bonferroni < 0.05/6,422,916; suggestive < 1e-6)
             and compare v4 vs v5 across all 900 loci and the 20 repeated seed-color loci

Usage:
  python literature_overlap.py [--step all|extract|detect]
"""

from __future__ import annotations

import argparse
import collections
import sys
from pathlib import Path

import numpy as np
import pandas as pd

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path

DEFAULT_WORK = data_path("v5_downstream", "literature", "prior_gwas")


def run_extract(windows_path: Path, out_tsv: Path) -> None:
    gwas_dir = data_path("gwas_panicle_lab_v24_20261114", "gemma_layout")
    windows = collections.defaultdict(list)
    with open(windows_path) as fh:
        for line in fh:
            lid, c, s, e = line.split()
            windows[c].append((int(s), int(e), lid))

    best = {}
    for yr in ("NE2025", "NE2021"):
        for tr in "Lab":
            t = f"seed_{tr}_{yr}"
            df = pd.read_csv(
                gwas_dir / f"{t}.assoc.txt.gz",
                sep="\t",
                usecols=["chr", "ps", "af", "beta", "p_lrt"],
                dtype={"chr": str, "ps": np.int64, "af": str, "beta": str, "p_lrt": float},
            ).dropna(subset=["p_lrt"])
            for c, ws in windows.items():
                dc = df[df.chr == c]
                ps = dc.ps.values
                for s, e, lid in sorted(ws):
                    i0, i1 = np.searchsorted(ps, s, "left"), np.searchsorted(ps, e, "right")
                    if i1 <= i0:
                        continue
                    r = dc.iloc[i0 + int(np.argmin(dc.p_lrt.values[i0:i1]))]
                    best[(lid, yr, tr)] = (r.p_lrt, int(r.ps), r.af, r.beta)

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_tsv, "w") as o:
        o.write("locus_id\tyear\ttrait\tbest_p_lrt\tpos\taf\tbeta\n")
        for (lid, yr, tr), (p, pos, af, b) in sorted(best.items()):
            o.write(f"{lid}\t{yr}\t{tr}\t{p:.3e}\t{pos}\t{af}\t{b}\n")
    print("Wrote", out_tsv)


def run_detect(work_dir: Path) -> None:
    v4_dir = data_path("v4_downstream", "literature", "prior_gwas")
    prior_dir = data_path("literature", "prior_gwas")
    synth = pd.read_csv(prior_dir / "locus_synthesis.tsv", sep="\t")

    def det(path: Path, bonf: float) -> pd.DataFrame:
        d = pd.read_csv(path, sep="\t")
        g = d.loc[d.groupby("locus_id").best_p_lrt.idxmin()].set_index("locus_id")
        y = d.loc[d.groupby(["locus_id", "year"]).best_p_lrt.idxmin()].pivot(index="locus_id", columns="year", values="best_p_lrt")
        lab = g.best_p_lrt.apply(
            lambda p: "detected (Bonferroni)" if p < bonf else ("suggestive (p<1e-6)" if p < 1e-6 else "not detected")
        )
        return pd.DataFrame({
            "status": lab, "best_p": g.best_p_lrt, "trait": g.trait, "year": g.year,
            "pos": g.pos, "p_NE2025": y.get("NE2025"), "p_NE2021": y.get("NE2021"),
        })

    bonf = 0.05 / 6422916
    v4 = det(v4_dir / "ld" / "our_p_in_loci_v4.tsv", bonf)
    v5 = det(work_dir / "ld" / "our_p_in_loci_v5.tsv", bonf)
    tbl = (
        synth[[
            "locus_id", "chr", "start_v5", "end_v5", "seed_colour_status",
            "seed_colour_category", "n_indep_seed_colour", "seed_colour_datasets",
            "gene_or_candidate", "our_detection",
        ]]
        .set_index("locus_id")
        .join(v4.add_suffix("_v4"))
        .join(v5.add_suffix("_v5"))
    )
    tbl.to_csv(work_dir / "locus_detection_v4v5.tsv", sep="\t")
    rep = tbl[tbl.seed_colour_status == "repeated for seed colour"]
    rep.to_csv(work_dir / "repeated_seed_colour_20_v5.tsv", sep="\t")
    print("Repeated seed-color loci status counts (v5):", rep.status_v5.value_counts().to_dict())


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--step", choices=["all", "extract", "detect"], default="all")
    parser.add_argument("--workdir", type=Path, default=DEFAULT_WORK)
    parser.add_argument("--windows", type=Path, default=None)
    args = parser.parse_args()
    windows = args.windows or (args.workdir / "ld" / "locus_windows.tsv")
    out_p = args.workdir / "ld" / "our_p_in_loci_v5.tsv"
    if args.step in ("all", "extract"):
        run_extract(windows, out_p)
    if args.step in ("all", "detect"):
        run_detect(args.workdir)


if __name__ == "__main__":
    main()
