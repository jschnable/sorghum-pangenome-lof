#!/usr/bin/env python3
"""Convert NE2021 plot-level flatbed sRGB means to CIE L*a*b* (D65) for SpATS BLUE fitting."""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from paths import PHENO_V24_DIR, data_path  # noqa: E402
from lab_conv import rgb2lab  # noqa: E402


def main() -> None:
    in_path = PHENO_V24_DIR / "NE2021.tsv"
    out_dir = data_path("blues_seed_traits", "NE2021_Lab")
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "NE2021_plots_Lab.tsv"

    cols = ["seed_red_intensity", "seed_green_intensity", "seed_blue_intensity"]
    d = pd.read_csv(in_path, sep="\t")
    print("plots with RGB by treatment:", d.dropna(subset=cols).treatment.value_counts().to_dict())
    lab = rgb2lab(d[cols].values)
    d["seed_L"], d["seed_a"], d["seed_b"] = lab[:, 0], lab[:, 1], lab[:, 2]

    s = d[d.treatment == "Sufficient"].dropna(subset=["seed_L"])
    print("sufficient-N plots", len(s), "genotypes", s.genotype.nunique())
    for c in ["seed_L", "seed_a", "seed_b"]:
        v = s[c]
        med = v.median()
        mad = 1.4826 * (v - med).abs().median()
        print(
            c, "q0/1/50/99/100", v.quantile([0, 0.01, 0.5, 0.99, 1]).round(2).tolist(),
            "beyond 4 MAD:", int(((v - med).abs() > 4 * mad).sum()),
        )
        w = s.groupby(["genotype", "rep"])[c].mean().unstack()
        reps = list(w.columns)
        pairs = {
            f"{a}-{b}": round(w[[a, b]].dropna().corr().iloc[0, 1], 3)
            for i, a in enumerate(reps)
            for b in reps[i + 1:]
            if w[[a, b]].dropna().shape[0] > 30
        }
        print("   rep pairs r:", pairs)
    d.to_csv(out_path, sep="\t", index=False)
    print("Wrote", out_path)


if __name__ == "__main__":
    main()
