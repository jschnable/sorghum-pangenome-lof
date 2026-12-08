#!/usr/bin/env python3
"""Scale-dependence and Box-Cox epistasis analysis for Y1 x SbLAC14 and core loci.

Consolidates:
  - transforms:     Plot-level seed color transforms across optical/Box-Cox scales
                    (run blues_scales.R between transforms and interaction)
  - interaction:    Y1 x SbLAC14 interaction across 21 scales, Box-Cox profile ML,
                    Y1 x other core loci, and per-allele / sensitivity tests
  - simple_effects: Re-parameterized simple effects and Box-Cox grid for Y1 x all core loci
  - figure_data:    Export compact TSVs for fig_E1..E4

Usage:
  python epistasis_scales.py [--step all|transforms|interaction|simple_effects|figure_data]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2, norm, rankdata

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import PHENO_V24_DIR, data_path, ensure_lib_on_path

ensure_lib_on_path()
import lmm_panicle as LP

DEFAULT_WORK = data_path("v5_downstream", "paper_figures", "section5_multilocus", "epistasis")
CORE = ["Y1", "SbLAC14", "chr2_58.92", "SbF3'H3_chr4_57.74", "chr1_67.95", "chr8_64.44"]
LEAD = {
    "Y1": "1:72543914:G:A", "SbLAC14": "4:60898448:A:T", "chr2_58.92": "2:58919706:G:C",
    "SbF3'H3_chr4_57.74": "4:57737075:C:T", "chr1_67.95": "1:67968090:G:A", "chr8_64.44": "8:64345868:T:C",
}
YEARS = ["2025", "2021"]
SCALES = [
    ("seed_L", "L* (CIELAB lightness; as published)", "lightness"),
    ("Y", "Y relative luminance (linear light, reflectance)", "lightness"),
    ("logY", "ln Y", "lightness"), ("logitY", "logit Y", "lightness"),
    ("KS", "Kubelka-Munk K/S of Y (absorber amount)", "lightness"), ("logKS", "ln K/S", "lightness"),
    ("rint_L", "rank-inverse-normal of L* BLUEs", "lightness"), ("rint_Y", "rank-inverse-normal of Y BLUEs", "lightness"),
    ("Rlin", "linear red channel", "channel"), ("Glin", "linear green channel", "channel"), ("Blin", "linear blue channel", "channel"),
    ("ODR", "optical density red (-ln Rlin)", "channel"), ("ODG", "optical density green (-ln Glin)", "channel"), ("ODB", "optical density blue (-ln Blin)", "channel"),
    ("seed_a", "a* (redness)", "colour"), ("rint_a", "rank-inverse-normal of a* BLUEs", "colour"), ("logRG", "ln(Rlin/Glin) (linear-light redness ratio)", "colour"),
    ("seed_b", "b* (yellowness)", "colour"), ("rint_b", "rank-inverse-normal of b* BLUEs", "colour"),
    ("Cab", "chroma C*ab", "colour"), ("hab", "hue angle h_ab (deg; lower = redder)", "colour"),
]


def rgb2lab(rgb255):
    """sRGB (0-255) -> CIE L*a*b*, D65 white."""
    c = np.asarray(rgb255, float) / 255.0
    c = np.where(c > 0.04045, ((c + 0.055) / 1.055) ** 2.4, c / 12.92)
    m = np.array([[0.412453, 0.357580, 0.180423], [0.212671, 0.715160, 0.072169], [0.019334, 0.119193, 0.950227]])
    xyz = c @ m.T / np.array([0.95047, 1.0, 1.08883])
    f = np.where(xyz > 0.008856, np.cbrt(xyz), 7.787 * xyz + 16.0 / 116.0)
    return np.c_[116 * f[:, 1] - 16, 500 * (f[:, 0] - f[:, 1]), 200 * (f[:, 1] - f[:, 2])]


class _EpistasisLMM:
    def __init__(self, k_mat):
        self.S, self.U = np.linalg.eigh(k_mat)

    def fit(self, y, x_mat):
        (ll, beta, info, s2), _ = LP.fit(y, x_mat, self.S, self.U)
        return dict(ll=ll, beta=beta, se=np.sqrt(np.diag(np.linalg.inv(info)) * s2))


def _load_core():
    gt = data_path("v4_downstream", "paper_figures", "section5_multilocus", "data", "lead_markers_GT.tsv")
    s3 = data_path("v5_downstream", "paper_figures", "section3", "results_v5", "allele_indicators_916.tsv")
    with open(gt) as fh:
        g = [l.rstrip("\n").split("\t") for l in fh]
    samples = g[0][1:]
    sidx = {s: i for i, s in enumerate(samples)}
    dos = {}
    for r in g[1:]:
        v = np.full(len(samples), np.nan)
        for i, x in enumerate(r[1:]):
            a = x.replace("|", "/").split("/")
            if "." not in a:
                v[i] = sum(int(t) for t in a)
        dos[r[0]] = v
    ind = pd.read_csv(s3, sep="\t").set_index("line").loc[samples]
    laccols = [c for c in ind.columns if c.startswith("lac14_") and c != "lac14_anyLoF"]
    ind["lac_allele"] = ind[laccols].idxmax(axis=1).str.replace("lac14_", "").where(ind[laccols].sum(1) > 0, "none")
    cls01 = {"Y1": ind.y1_anyLoF.values.astype(float), "SbLAC14": ind.lac14_anyLoF.values.astype(float)}

    def locus_vec(locus):
        return cls01[locus] if locus in cls01 else LP.impute_panel_dosage(dos[LEAD[locus]])

    def load_base(year):
        ids, _, w_mat, k_mat = LP.load_cached_lab(f"seed_L_NE{year}", 1)
        return ids, w_mat, k_mat, np.array([sidx[s] for s in ids])

    return ind, cls01, locus_vec, load_base


def step_transforms(work_dir: Path) -> None:
    out = work_dir / "data"
    out.mkdir(parents=True, exist_ok=True)
    lams = [-2, -1.5, -1, -0.75, -0.5, -0.25, 0, 0.25, 1 / 3, 0.5, 0.75, 1, 1.5, 2]
    lamname = lambda l: "bc_" + ("1o3" if abs(l - 1 / 3) < 1e-9 else f"{l:+.2f}".replace("+", "p").replace("-", "m").replace(".", "_"))
    ch = ["seed_red_intensity", "seed_green_intensity", "seed_blue_intensity"]

    a = pd.read_csv(data_path("blues_seed_traits", "NE2021_Lab", "NE2021_plots_Lab.tsv"), sep="\t")
    a = a[a.treatment == "Sufficient"].dropna(subset=ch + ["row", "col", "rep"])
    scans = pd.read_csv(data_path("blues_v24", "lab", "ne2025_vibe_scan_mapping_qc_v2.4.tsv"), sep="\t", low_memory=False).dropna(subset=["_mapped_plot_id"])
    scans["_mapped_plot_id"] = scans["_mapped_plot_id"].astype(int)
    positive = pd.to_numeric(scans.Weight, errors="coerce").gt(0)
    scans = scans[positive | ~positive.groupby(scans["_mapped_plot_id"]).transform("any")]
    colors = dict(zip(["Average_R", "Average_G", "Average_B", "Average_L", "Average_a", "Average_b"], ch + ["seed_L", "seed_a", "seed_b"]))
    medians = scans.groupby("_mapped_plot_id")[list(colors)].median().rename(columns=colors)
    medians.index.name = "plot_id"
    meta = ["env_id", "plot_id", "rep", "row", "col", "genotype"]
    b = pd.read_csv(PHENO_V24_DIR / "NE2025.tsv", sep="\t", usecols=meta + ch)
    b = b.merge(medians, on="plot_id", validate="one_to_one", suffixes=("_release", ""))
    for channel in ch:
        np.testing.assert_allclose(b[channel], b[channel + "_release"], atol=0.01, rtol=0)
    b = b.dropna(subset=ch + ["seed_L", "row", "col"])

    for yr, d in (("2021", a), ("2025", b)):
        rgb = d[ch].values / 255.0
        lin = np.where(rgb > 0.04045, ((rgb + 0.055) / 1.055) ** 2.4, rgb / 12.92)
        y_lum = lin @ np.array([0.212671, 0.715160, 0.072169])
        o = d[["env_id", "plot_id", "rep", "row", "col", "genotype", "seed_L", "seed_a", "seed_b"]].copy()
        o["Lrgb"] = rgb2lab(d[ch].values)[:, 0]
        o["Y"], o["Rlin"], o["Glin"], o["Blin"] = y_lum, lin[:, 0], lin[:, 1], lin[:, 2]
        o["logY"], o["logitY"] = np.log(y_lum), np.log(y_lum / (1 - y_lum))
        o["KS"] = (1 - y_lum) ** 2 / (2 * y_lum); o["logKS"] = np.log(o["KS"])
        o["ODR"], o["ODG"], o["ODB"] = -np.log(lin[:, 0]), -np.log(lin[:, 1]), -np.log(lin[:, 2])
        o["logRG"] = np.log(lin[:, 0] / lin[:, 1])
        o["Cab"] = np.hypot(o.seed_a, o.seed_b); o["hab"] = np.degrees(np.arctan2(o.seed_b, o.seed_a))
        for l in lams:
            o[lamname(l)] = np.log(y_lum) if l == 0 else (y_lum ** l - 1) / l
        o.to_csv(out / f"NE{yr}_plots_scales.tsv", sep="\t", index=False)
    with open(out / "boxcox_lambdas.tsv", "w") as f:
        f.write("trait\tlambda\n")
        for l in lams:
            f.write(f"{lamname(l)}\t{l:.6g}\n")


def step_interaction(work_dir: Path) -> None:
    ind, cls01, locus_vec, load_base = _load_core()
    out = work_dir / "results"
    out.mkdir(parents=True, exist_ok=True)
    rint = lambda v: norm.ppf((rankdata(v) - 0.5) / len(v))

    base = {}
    for yr in YEARS:
        ids, w_mat, k_mat, rows = load_base(yr)
        b_df = pd.read_csv(work_dir / "data" / f"NE{yr}_BLUEs_scales.tsv", sep="\t").set_index("genotype").loc[ids]
        assert b_df.notna().all().all(), "missing BLUE"
        for c in ("L", "Y", "a", "b"):
            b_df["rint_" + c] = rint(b_df["seed_" + c if c in "Lab" else c].values)
        base[yr] = dict(ids=ids, W=w_mat, K=k_mat, rows=rows, B=b_df, m=_EpistasisLMM(k_mat))

    def design(yr, loci, inter_pairs=()):
        rows = base[yr]["rows"]
        x_mat = np.column_stack([locus_vec(l)[rows] for l in loci])
        names = list(loci)
        for a, b in inter_pairs:
            x_mat = np.column_stack([x_mat, x_mat[:, loci.index(a)] * x_mat[:, loci.index(b)]])
            names.append(f"{a}x{b}")
        return x_mat, names

    def fit_int(yr, y, loci=CORE, pair=("Y1", "SbLAC14"), extra_x=None):
        w_mat, m = base[yr]["W"], base[yr]["m"]
        x_mat, names = design(yr, loci, [pair])
        if extra_x is not None:
            x_mat = np.column_stack([extra_x, x_mat])
        full = np.column_stack([w_mat, x_mat])
        f1, f0 = m.fit(y, full), m.fit(y, full[:, :-1])
        lrt = 2 * (f1["ll"] - f0["ll"])
        k0 = w_mat.shape[1] + (0 if extra_x is None else extra_x.shape[1])
        bi = {n: (f1["beta"][k0 + j], f1["se"][k0 + j]) for j, n in enumerate(names)}
        return dict(lrt=lrt, p=chi2.sf(lrt, 1), b=bi, ll1=f1["ll"], ll0=f0["ll"])

    rows_out, cells = [], []
    y1, lac = cls01["Y1"], cls01["SbLAC14"]
    for yr in YEARS:
        b_df, r = base[yr]["B"], base[yr]["rows"]
        for col, lab, fam in SCALES:
            y = b_df[col].values.astype(float)
            f = fit_int(yr, y)
            b_l, _ = f["b"]["SbLAC14"]; b_i, s_i = f["b"]["Y1xSbLAC14"]
            cm = {}
            for a in (0, 1):
                for k in (0, 1):
                    v = y[(y1[r] == a) & (lac[r] == k)]
                    cm[(a, k)] = v.mean()
                    cells.append([col, yr, ["Y1 functional", "Y1 LoF"][a], ["SbLAC14 intact", "SbLAC14 knockout"][k],
                                  len(v), f"{v.mean():.5g}", f"{v.std(ddof=1) / np.sqrt(len(v)):.3g}"])
            kof, kol = cm[(0, 1)] - cm[(0, 0)], cm[(1, 1)] - cm[(1, 0)]
            y1i, y1k = cm[(1, 0)] - cm[(0, 0)], cm[(1, 1)] - cm[(0, 1)]
            crossing = "crossing" if (np.sign(kof) != np.sign(kol)) or (np.sign(y1i) != np.sign(y1k)) else "non-crossing"
            sd = y.std(ddof=1)
            rows_out.append([col, lab, fam, yr, len(y), f"{b_l:.4g}", f"{b_l + b_i:.4g}", f"{(b_l + b_i) / b_l:.3g}",
                             f"{b_i:.4g}", f"{s_i:.3g}", f"{b_i / sd:.3g}", f"{b_i / s_i:.2f}", f"{f['lrt']:.2f}", f"{f['p']:.3g}",
                             f"{kof:.4g}", f"{kol:.4g}", f"{y1i:.4g}", f"{y1k:.4g}", crossing])
    pd.DataFrame(rows_out, columns=[
        "scale", "description", "family", "year", "n", "KO_effect_in_Y1func_LMM", "KO_effect_in_Y1LoF_LMM",
        "ratio_LoF_over_func_LMM", "beta_int", "se_int", "beta_int_per_SD", "t_int", "LRT_int", "p_int",
        "KO_effect_func_raw", "KO_effect_LoF_raw", "Y1_effect_LACintact_raw", "Y1_effect_LACko_raw", "cell_pattern",
    ]).to_csv(out / "interaction_by_scale.tsv", sep="\t", index=False)
    pd.DataFrame(cells, columns=["scale", "year", "y1_class", "lac14_class", "n", "mean", "se"]).to_csv(out / "cell_means_by_scale.tsv", sep="\t", index=False)

    lams = np.round(np.arange(-3, 2.0001, 0.05), 4)
    bc_rows = []
    for yr in YEARS:
        y_lum = base[yr]["B"]["Y"].values.astype(float)
        assert (y_lum > 0).all()
        log_y = np.log(y_lum)
        for lam in lams:
            z = np.log(y_lum) if abs(lam) < 1e-9 else (y_lum ** lam - 1) / lam
            f = fit_int(yr, z)
            log_deriv = (lam - 1) * log_y
            log_jac = log_deriv.sum() + np.log(np.exp(-log_deriv).mean())
            b_l, _ = f["b"]["SbLAC14"]; b_i, s_i = f["b"]["Y1xSbLAC14"]
            bc_rows.append([yr, lam, f"{b_i / s_i:.4f}", f"{f['p']:.4g}", f"{(b_l + b_i) / b_l:.4f}",
                            f"{f['ll0'] + log_jac:.3f}", f"{f['ll1'] + log_jac:.3f}"])
    bc = pd.DataFrame(bc_rows, columns=["year", "lambda", "t_int", "p_int", "KO_ratio_LoF_over_func",
                                        "profile_ll_additive_model", "profile_ll_with_interaction"])
    bc.to_csv(out / "boxcox_grid.tsv", sep="\t", index=False)

    lams_df = pd.read_csv(work_dir / "data" / "boxcox_lambdas.tsv", sep="\t")
    chk = []
    for yr in YEARS:
        for _, rr in lams_df.iterrows():
            f = fit_int(yr, base[yr]["B"][rr.trait].values.astype(float))
            b_l, _ = f["b"]["SbLAC14"]; b_i, s_i = f["b"]["Y1xSbLAC14"]
            chk.append([yr, rr.trait, rr["lambda"], f"{b_i / s_i:.4f}", f"{f['p']:.4g}", f"{(b_l + b_i) / b_l:.4f}"])
    pd.DataFrame(chk, columns=["year", "trait", "lambda", "t_int", "p_int", "KO_ratio_LoF_over_func"]).to_csv(out / "boxcox_plotlevel_check.tsv", sep="\t", index=False)

    oth, lam_star = [], {}
    for yr in YEARS:
        s = bc[bc.year == yr]; t = s.t_int.astype(float).values; lv = s["lambda"].values
        lam_star[yr] = [lv[i] - t[i] * (lv[i + 1] - lv[i]) / (t[i + 1] - t[i]) for i in range(len(t) - 1) if np.sign(t[i]) != np.sign(t[i + 1])]
    for yr in YEARS:
        b_df = base[yr]["B"]; y_lum = b_df["Y"].values
        sc = [("seed_L", b_df.seed_L.values), ("Y", y_lum), ("logY", np.log(y_lum)), ("seed_a", b_df.seed_a.values)]
        if lam_star[yr]:
            ls = lam_star[yr][0]; sc.append((f"BoxCoxY_lambda{ls:.2f}_(interaction-removing)", (y_lum ** ls - 1) / ls))
        for nm, y in sc:
            for p in [("Y1", l) for l in CORE[1:]] + [("SbLAC14", l) for l in CORE[2:]]:
                f = fit_int(yr, y, pair=p)
                b0, _ = f["b"][p[1]]; b_i, s_i = f["b"][f"{p[0]}x{p[1]}"]
                oth.append([yr, nm, p[0], p[1], f"{b0:.4g}", f"{b0 + b_i:.4g}", f"{b_i:.4g}", f"{s_i:.3g}", f"{b_i / s_i:.2f}", f"{f['p']:.3g}"])
    pd.DataFrame(oth, columns=["year", "scale", "background_locus", "locus", "locus_effect_bg0_per_ALT_or_carrier",
                               "locus_effect_bg1", "beta_int", "se_int", "t_int", "p_int"]).to_csv(out / "y1_x_other_loci.tsv", sep="\t", index=False)

    pa, y1c = [], ind.y1_class_v2.values
    lof_classes = ["y1ww", "copia", "rtx430", "acc41del+ins7759"]
    for yr in YEARS:
        b_df, r, w_mat, m = base[yr]["B"], base[yr]["rows"], base[yr]["W"], base[yr]["m"]
        cls = np.where(np.isin(y1c[r], ["acc41del", "ins7759"]), "acc41del+ins7759", y1c[r])
        lacv = lac[r]; others = np.column_stack([locus_vec(l)[r] for l in CORE[2:]])
        for col in ("seed_L", "Y", "logY", "seed_a", "seed_b"):
            y = b_df[col].values.astype(float)
            d_cols = [(cls == c).astype(float) for c in lof_classes]
            i_cols = [(cls == c) * lacv for c in lof_classes]
            f = m.fit(y, np.column_stack([w_mat, others] + d_cols + [lacv] + i_cols))
            k = w_mat.shape[1] + others.shape[1]
            b_ko = f["beta"][k + 4]
            for j, c in enumerate(lof_classes):
                nko = int(((cls == c) & (lacv == 1)).sum())
                bi, si = f["beta"][k + 5 + j], f["se"][k + 5 + j]
                raw_ko = y[(cls == c) & (lacv == 1)].mean() - y[(cls == c) & (lacv == 0)].mean() if nko else np.nan
                pa.append([yr, col, "Y1 class", c, nko, int(((cls == c) & (lacv == 0)).sum()), f"{b_ko + bi:.4g}", f"{bi:.4g}", f"{si:.3g}", f"{2 * norm.sf(abs(bi / si)):.3g}", f"{raw_ko:.4g}"])
            fn = ~np.isin(cls, lof_classes)
            pa.append([yr, col, "Y1 class", "functional (ref)", int((fn & (lacv == 1)).sum()), int((fn & (lacv == 0)).sum()),
                       f"{b_ko:.4g}", "", "", "", f"{y[fn & (lacv == 1)].mean() - y[fn & (lacv == 0)].mean():.4g}"])
            fp = m.fit(y, np.column_stack([w_mat, others] + d_cols + [lacv, np.isin(cls, lof_classes) * lacv]))
            pa.append([yr, col, "heterogeneity among Y1 LoF classes (3 df)", "", "", "", "", "", "", f"{chi2.sf(2 * (f['ll'] - fp['ll']), 3):.3g}", ""])
            la = ind.lac_allele.values[r]
            q = (la == "Q216").astype(float); o = ((la != "Q216") & (la != "none")).astype(float); y1v = y1[r]
            x2 = np.column_stack([w_mat, others, y1v, q, o, y1v * lacv])
            f2, f20 = m.fit(y, x2), m.fit(y, x2[:, :-1])
            k2 = w_mat.shape[1] + others.shape[1]
            pa.append([yr, col, "allele-specific KO mains (Q216*, other) + pooled Y1xKO", "Y1xKO", int((y1v * lacv).sum()), "",
                       f"Q216 {f2['beta'][k2 + 1]:.3g}; other {f2['beta'][k2 + 2]:.3g}", f"{f2['beta'][k2 + 3]:.4g}", f"{f2['se'][k2 + 3]:.3g}", f"{chi2.sf(2 * (f2['ll'] - f20['ll']), 1):.3g}", ""])
            keep = o == 0
            mk = _EpistasisLMM(base[yr]["K"][np.ix_(keep, keep)])
            x3 = np.column_stack([w_mat, others, y1v, q, y1v * q])[keep]
            f3, f30 = mk.fit(y[keep], x3), mk.fit(y[keep], x3[:, :-1])
            pa.append([yr, col, "Q216* only (other KO lines dropped)", "Y1xQ216", int((y1v * q).sum()), int((q * (1 - y1v)).sum()),
                       f"{f3['beta'][-2]:.4g}", f"{f3['beta'][-1]:.4g}", f"{f3['se'][-1]:.3g}", f"{chi2.sf(2 * (f3['ll'] - f30['ll']), 1):.3g}", ""])
            keep = cls != "ambiguous"
            mk = _EpistasisLMM(base[yr]["K"][np.ix_(keep, keep)])
            x4 = np.column_stack([w_mat, others, y1v, lacv, y1v * lacv])[keep]
            f4, f40 = mk.fit(y[keep], x4), mk.fit(y[keep], x4[:, :-1])
            pa.append([yr, col, "ambiguous Y1 lines dropped", "Y1xKO", int((y1v * lacv)[keep].sum()), int(((1 - y1v) * lacv)[keep].sum()),
                       f"{f4['beta'][-2]:.4g}", f"{f4['beta'][-1]:.4g}", f"{f4['se'][-1]:.3g}", f"{chi2.sf(2 * (f4['ll'] - f40['ll']), 1):.3g}", ""])
    pd.DataFrame(pa, columns=["year", "scale", "analysis", "group", "n_KO_in_group", "n_intact_in_group",
                              "KO_effect_in_group_LMM", "diff_vs_functional_or_beta_int", "se", "p", "KO_effect_raw"]).to_csv(out / "per_allele.tsv", sep="\t", index=False)


def step_simple_effects(work_dir: Path) -> None:
    _ind, cls01, locus_vec, load_base = _load_core()
    out = work_dir / "results"
    out.mkdir(parents=True, exist_ok=True)
    se_rows, grid = [], []
    for yr in YEARS:
        ids, w_mat, k_mat, rows = load_base(yr)
        m = _EpistasisLMM(k_mat)
        b_df = pd.read_csv(work_dir / "data" / f"NE{yr}_BLUEs_scales.tsv", sep="\t").set_index("genotype").loc[ids]
        y1, lac = cls01["Y1"][rows], cls01["SbLAC14"][rows]
        oth = np.column_stack([locus_vec(l)[rows] for l in CORE[2:]])
        for col in ("seed_L", "Y", "logY", "KS", "seed_a", "seed_b", "Cab", "hab"):
            y = b_df[col].values.astype(float)
            for nm, a, b in (("KO effect | Y1 functional", lac, y1), ("KO effect | Y1 LoF", lac, 1 - y1),
                             ("Y1-LoF effect | SbLAC14 intact", y1, lac), ("Y1-LoF effect | SbLAC14 KO", y1, 1 - lac)):
                f = m.fit(y, np.column_stack([w_mat, oth, a, b, a * b]))
                k = w_mat.shape[1] + oth.shape[1]
                be, s = f["beta"][k], f["se"][k]
                se_rows.append([yr, col, nm, f"{be:.4g}", f"{s:.3g}", f"{be - 1.96 * s:.4g}", f"{be + 1.96 * s:.4g}", f"{2 * norm.sf(abs(be / s)):.3g}"])
        y_lum = b_df["Y"].values.astype(float)
        xl = np.column_stack([locus_vec(l)[rows] for l in CORE])
        for lam in np.round(np.arange(-3, 2.0001, 0.05), 4):
            z = np.log(y_lum) if abs(lam) < 1e-9 else (y_lum ** lam - 1) / lam
            for loc in CORE[1:]:
                full = np.column_stack([w_mat, xl, xl[:, 0] * xl[:, CORE.index(loc)]])
                f1, f0 = m.fit(z, full), m.fit(z, full[:, :-1])
                grid.append([yr, lam, f"Y1x{loc}", f"{f1['beta'][-1] / f1['se'][-1]:.4f}", f"{chi2.sf(2 * (f1['ll'] - f0['ll']), 1):.4g}"])
    pd.DataFrame(se_rows, columns=["year", "scale", "simple_effect", "estimate", "se", "ci95_lo", "ci95_hi", "p"]).to_csv(out / "simple_effects.tsv", sep="\t", index=False)
    pd.DataFrame(grid, columns=["year", "lambda", "interaction", "t_int", "p_int"]).to_csv(out / "boxcox_grid_other_loci.tsv", sep="\t", index=False)


def step_figure_data(work_dir: Path) -> None:
    res, fd = work_dir / "results", work_dir / "figures" / "data"
    fd.mkdir(parents=True, exist_ok=True)
    bc = pd.read_csv(res / "boxcox_grid.tsv", sep="\t")
    g_df = pd.read_csv(res / "boxcox_grid_other_loci.tsv", sep="\t")
    g = g_df[g_df.interaction.isin(["Y1xSbLAC14", "Y1xchr2_58.92", "Y1xchr8_64.44"])].copy()
    ml = []
    for yr in (2025, 2021):
        s = bc[bc.year == yr]; ll = s.profile_ll_additive_model.values; lam = s["lambda"].values; i = int(np.argmax(ll))
        ci = lam[ll > ll[i] - chi2.ppf(0.95, 1) / 2]
        ml.append(dict(year=yr, interaction="ML_lambda_additive_model", **{"lambda": lam[i]}, t_int=np.nan, p_int=np.nan, ci_lo=ci.min(), ci_hi=ci.max()))
    pd.concat([g, pd.DataFrame(ml)]).to_csv(fd / "fig_E1_boxcox_lambda.tsv", sep="\t", index=False)
    pd.read_csv(res / "interaction_by_scale.tsv", sep="\t")[
        ["scale", "description", "family", "year", "ratio_LoF_over_func_LMM", "t_int", "p_int", "cell_pattern"]
    ].to_csv(fd / "fig_E2_t_by_scale.tsv", sep="\t", index=False)
    c_df = pd.read_csv(res / "cell_means_by_scale.tsv", sep="\t")
    c_df[c_df.scale.isin(["seed_L", "Y", "logY", "KS", "seed_a", "seed_b"])].to_csv(fd / "fig_E3_cells.tsv", sep="\t", index=False)
    p_df = pd.read_csv(res / "per_allele.tsv", sep="\t")
    p_df[(p_df.analysis == "Y1 class") & p_df.scale.isin(["seed_L", "seed_a"])].to_csv(fd / "fig_E4_per_y1_allele.tsv", sep="\t", index=False)


STEPS = {
    "transforms": step_transforms,
    "interaction": step_interaction,
    "simple_effects": step_simple_effects,
    "figure_data": step_figure_data,
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--step", choices=["all", *STEPS.keys()], default="all")
    parser.add_argument("--workdir", type=Path, default=DEFAULT_WORK)
    args = parser.parse_args()
    selected = list(STEPS.keys()) if args.step == "all" else [args.step]
    for name in selected:
        STEPS[name](args.workdir)


if __name__ == "__main__":
    main()
