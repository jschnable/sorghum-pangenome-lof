#!/usr/bin/env python3
"""Line-mean H2 (genotype random, rep fixed; vg/(vg+ve/rbar)) and marker h2 (REML on rep-adjusted
line means with PANICLE full-genome VanRaden kinship) for seed L*, a*, b* in NE2025 (VIBE) and
NE2021 (sufficient-N sRGB -> CIELAB) across the v5 GWAS line sets (879 in 2025, 797 in 2021)."""

from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.optimize import minimize_scalar

warnings.filterwarnings("ignore")

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
sys.path.insert(0, str(_REPO_ROOT / "04_downstream_and_figures" / "lib"))

from paths import data_path  # noqa: E402
import lmm_panicle as LP  # noqa: E402


def reml_h2(y: np.ndarray, K: np.ndarray) -> float:
    s, U = np.linalg.eigh(K)
    s = np.clip(s, 0, None)
    yt = U.T @ y
    Xt = U.T @ np.ones(len(y))
    n = len(y)

    def nll(h: float) -> float:
        v = h * s + (1.0 - h)
        w = 1.0 / v
        xwx = (Xt * Xt * w).sum()
        b = (Xt * yt * w).sum() / xwx
        r = yt - Xt * b
        return 0.5 * (np.log(v).sum() + np.log(xwx) + (n - 1) * np.log((r * r * w).sum()))

    return float(minimize_scalar(nll, bounds=(0.0, 0.9999), method="bounded").x)


def panicle_full_K(trait: str):
    ids, _, _, _ = LP.load(trait, 1)
    return ids, np.asarray(LP._trait[(LP.LAB, trait, ())][3].get_full()._data, dtype=float)


def main() -> None:
    P = {
        "2025": pd.read_csv(data_path("blues_v24", "lab", "NE2025_seed_plots_for_BLUEs_Lab_v24.tsv"), sep="\t"),
        "2021": pd.read_csv(data_path("blues_seed_traits", "NE2021_Lab", "NE2021_plots_Lab.tsv"), sep="\t").query(
            'treatment == "Sufficient"'
        ),
    }
    rows = []
    for yr, p0 in P.items():
        for t in ("seed_L", "seed_a", "seed_b"):
            ids, K = panicle_full_K(f"{t}_NE{yr}")
            idx = {s: i for i, s in enumerate(ids)}
            assert K.shape[0] == len(ids)
            p = p0[p0.genotype.isin(idx)]
            d = p[["genotype", "rep", t]].dropna().rename(columns={t: "value"})
            d["rep"] = d.rep.astype(str)
            nreps = d.groupby("genotype").size()
            m = smf.mixedlm("value ~ C(rep)", d, groups=d.genotype).fit(reml=True)
            vg, ve = float(m.cov_re.iloc[0, 0]), float(m.scale)
            rbar = len(nreps) / np.sum(1.0 / nreps)
            w = d.groupby(["genotype", "rep"]).value.mean().unstack()
            reps = sorted(w.columns)
            rr = w[reps[:2]].dropna().corr().iloc[0, 1] if len(reps) >= 2 else np.nan
            fe = smf.ols("value ~ C(rep)", d).fit()
            d["adj"] = d.value - (fe.fittedvalues - fe.params["Intercept"])
            lm = d.groupby("genotype").adj.mean()
            ii = [idx[g] for g in lm.index]
            h = reml_h2((lm.values - lm.mean()) / lm.std(), K[np.ix_(ii, ii)])
            rows.append(
                dict(
                    set="v5", year=yr, trait=t, plots=len(d), lines=len(nreps),
                    lines_2plus=int((nreps >= 2).sum()), reps=len(reps),
                    rep_r=round(rr, 3), mean_plots=round(rbar, 2),
                    H2_line_mean=round(vg / (vg + ve / rbar), 3), h2_markers=round(h, 3),
                )
            )
            print(t, yr, "K mean diag", round(float(np.diag(K).mean()), 3), file=sys.stderr)
    out = data_path("v5_downstream", "methods_facts", "h2_seed_Lab_v5.tsv")
    out.parent.mkdir(parents=True, exist_ok=True)
    r = pd.DataFrame(rows)
    print(r.to_string(index=False))
    r.to_csv(out, sep="\t", index=False)


if __name__ == "__main__":
    main()
