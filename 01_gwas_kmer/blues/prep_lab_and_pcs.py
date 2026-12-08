#!/usr/bin/env python3
"""Prepare NE2025 plot-level CIELAB values and seed-color PC1/HSV from v2.4 RGB BLUEs.

Consolidates:
  - lab_prep: Median SDSU VIBE scan Lab values per plot merged with NE2025 plot metadata
  - pc25:     Seed color PC1 and HSV derived from NE2025 RGB BLUEs

Usage:
  python prep_lab_and_pcs.py [--step all|lab_prep|pc25]
"""

from __future__ import annotations

import argparse
import colorsys
import sys
from pathlib import Path

import numpy as np
import pandas as pd

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import PHENO_V24_DIR, data_path


def run_lab_prep() -> None:
    lab_dir = data_path("blues_v24", "lab")
    m = pd.read_csv(lab_dir / "ne2025_vibe_scan_mapping_qc_v2.4.tsv", sep="\t", low_memory=False)
    m = m[m._mapped_plot_id.notna()].copy()
    m["plot_id"] = m._mapped_plot_id.astype(int)
    m["pos"] = pd.to_numeric(m.Weight, errors="coerce") > 0
    rows = []
    for pid, g in m.groupby("plot_id"):
        s = g[g.pos] if g.pos.any() else g
        rows.append(dict(plot_id=pid, seed_L=s.Average_L.median(), seed_a=s.Average_a.median(),
                         seed_b=s.Average_b.median(), R=s.Average_R.median()))
    lab = pd.DataFrame(rows)
    p = pd.read_csv(PHENO_V24_DIR / "NE2025.tsv", sep="\t")
    x = p[["env_id", "plot_id", "rep", "row", "col", "genotype", "seed_red_intensity"]].merge(lab, on="plot_id", how="inner")
    chk = x.dropna(subset=["R"])
    same = np.isclose(chk.seed_red_intensity, chk.R, atol=0.01)
    print("plots with Lab", len(x), "; RGB reproduces v2.4 red:", same.sum(), "of", len(chk))
    x.drop(columns=["R", "seed_red_intensity"]).to_csv(lab_dir / "NE2025_seed_plots_for_BLUEs_Lab_v24.tsv", sep="\t", index=False)


def run_pc25() -> None:
    lab_dir = data_path("blues_v24", "lab")
    b = pd.read_csv(data_path("blues_v24", "BLUEs_v24.tsv"), sep="\t").set_index("genotype")
    cols = ["seed_red_intensity_NE2025", "seed_green_intensity_NE2025", "seed_blue_intensity_NE2025"]
    x_df = b[cols].dropna()
    z = (x_df - x_df.mean()) / x_df.std()
    _u, s, vt = np.linalg.svd(z.values, full_matrices=False)
    l = vt[0] * np.sign(vt[0].sum())
    pc = pd.Series(z.values @ l, x_df.index)
    print("loadings", np.round(l, 3), "var expl", np.round(s ** 2 / np.sum(s ** 2), 3), "n", len(pc))
    hsv = pd.DataFrame([colorsys.rgb_to_hsv(*(np.clip(r, 0, 255) / 255)) for r in x_df.values],
                       index=x_df.index, columns=["H", "S", "V"])
    hsv["H_deg"] = hsv.H * 360
    out = pd.DataFrame({"seed_color_PC1_NE2025": pc}).join(hsv[["H_deg", "S", "V"]].add_suffix("_NE2025"))
    out.rename_axis("genotype").to_csv(lab_dir / "NE2025_seed_color_PC1_HSV_v24.tsv", sep="\t", float_format="%.5g")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--step", choices=["all", "lab_prep", "pc25"], default="all")
    args = parser.parse_args()
    if args.step in ("all", "lab_prep"):
        run_lab_prep()
    if args.step in ("all", "pc25"):
        run_pc25()


if __name__ == "__main__":
    main()
