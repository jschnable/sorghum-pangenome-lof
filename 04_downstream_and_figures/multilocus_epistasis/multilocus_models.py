#!/usr/bin/env python3
"""Section 5: joint variance explained by replicating seed-color loci (codings A and B).

Coding A ("allele classes"): Y1 = any of 5 LoF alleles; SbLAC14 = any of 7 knockouts;
  other loci = lead marker.
Coding B ("lead markers"): every locus = its fixed 2025 GWAS lead marker.

Also exports the compact Section 5 figure-data tables (fig_C1..C3).
Importable by tannin_models.py (provides LMM, load_trait, lmm, locus_vec, ols_rss, etc.).

Usage:
  python multilocus_models.py [--step all|models|fig_data] [--workdir PATH]
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path, ensure_lib_on_path

ensure_lib_on_path()
import lmm_panicle as LP

DEFAULT_WORK = data_path("v5_downstream", "paper_figures", "section5_multilocus")

CORE = ["Y1", "SbLAC14", "chr2_58.92", "SbF3'H3_chr4_57.74", "chr1_67.95", "chr8_64.44"]
EXTRA = ["chr8_65.1", "chr4_60.47", "chr1_26.1"]
LEAD = {
    "Y1": "1:72543914:G:A", "SbLAC14": "4:60898448:A:T", "chr2_58.92": "2:58919706:G:C",
    "SbF3'H3_chr4_57.74": "4:57737075:C:T", "chr1_67.95": "1:67968090:G:A", "chr8_64.44": "8:64345868:T:C",
    "chr8_65.1": "8:65105121:C:CT", "chr4_60.47": "4:60475486:T:C", "chr1_26.1": "1:26105319:G:A",
}
if os.environ.get("LEADSET") == "v3":
    LEAD.update({"chr1_67.95": "1:67951113:G:A", "chr8_64.44": "8:64437921:C:G", "chr4_60.47": "4:60467051:C:T"})

CHR = {
    "Y1": 1, "SbLAC14": 4, "chr2_58.92": 2, "SbF3'H3_chr4_57.74": 4,
    "chr1_67.95": 1, "chr8_64.44": 8, "chr8_65.1": 8, "chr4_60.47": 4,
    "chr1_26.1": 1, "Y1xSbLAC14": 1,
}
FOCAL = 1
TRAITS = ["L", "a", "b"]
YEARS = ["2025", "2021"]


class LMM:
    def __init__(self, k_mat):
        self.S, self.U = np.linalg.eigh(k_mat)

    def fit(self, y, x_mat, *, method: str = "conditional"):
        (ll, beta, info, s2), logd = LP.fit(y, x_mat, self.S, self.U, method=method)
        se = np.sqrt(np.diag(np.linalg.inv(info)) * s2)
        return dict(ll=ll, beta=beta, se=se, lam=np.exp(-logd))


def ols_rss(y, x_mat):
    b, *_ = np.linalg.lstsq(x_mat, y, rcond=None)
    r = y - x_mat @ b
    return r @ r, r


class Section5Context:
    """Lazy-loaded genotype, allele-indicator, and kinship context for Section 5 models."""

    def __init__(self, work_dir: Path = DEFAULT_WORK):
        self.work_dir = work_dir
        s3 = work_dir.parent / "section3" / "results_v5" / "allele_indicators_916.tsv"
        gt = data_path("v4_downstream", "paper_figures", "section5_multilocus", "data", "lead_markers_GT.tsv")
        chr1fill = data_path("v4_downstream", "candidate_followup", "chr1_6795", "markers_v4.tsv")

        with open(gt) as fh:
            g = [l.rstrip("\n").split("\t") for l in fh]
        self.samples = g[0][1:]
        self.sidx = {s: i for i, s in enumerate(self.samples)}
        self.dos = {}
        for r in g[1:]:
            v = np.full(len(self.samples), np.nan)
            for i, x in enumerate(r[1:]):
                a = x.replace("|", "/").split("/")
                if "." not in a:
                    v[i] = sum(int(t) for t in a)
            self.dos[r[0]] = v
        self.dos_imputed = {k: LP.impute_panel_dosage(v) for k, v in self.dos.items()}

        with open(s3) as fh:
            ind_rows = [l.rstrip("\n").split("\t") for l in fh]
        ind = {r[0]: dict(zip(ind_rows[0], r)) for r in ind_rows[1:]}
        assert set(ind) == set(self.samples)
        self.cls = {
            "Y1": np.array([2.0 * int(ind[s]["y1_anyLoF"]) for s in self.samples]),
            "SbLAC14": np.array([2.0 * int(ind[s]["lac14_anyLoF"]) for s in self.samples]),
        }
        with open(chr1fill) as fh:
            fill_rows = [l.rstrip("\n").split("\t") for l in fh]
        fill = {r[0]: dict(zip(fill_rows[0], r)) for r in fill_rows[1:]}
        self.chr1filled = np.array([float(fill[s]["lead_filled_by_ins"]) for s in self.samples])
        self.kin = {}
        self._lmm = {}

    def locus_vec(self, locus: str, coding: str, chr1filled: bool = False):
        if coding == "A" and locus in self.cls:
            return self.cls[locus]
        if locus == "chr1_67.95" and chr1filled:
            return LP.impute_panel_dosage(self.chr1filled)
        return self.dos_imputed[LEAD[locus]]

    def load_trait(self, trait: str, year: str, chrom: int = FOCAL):
        ids, y, w_mat, k_mat = LP.load_cached_lab(f"seed_{trait}_NE{year}", chrom)
        self.kin[(trait, year, chrom)] = k_mat
        return ids, y, w_mat

    def lmm(self, tr: str, yr: str, chrom: int) -> LMM:
        if (tr, yr, chrom) not in self._lmm:
            self.load_trait(tr, yr, chrom)
            self._lmm[(tr, yr, chrom)] = LMM(self.kin[(tr, yr, chrom)])
        return self._lmm[(tr, yr, chrom)]

    def design(self, loci, coding: str, rows, inter: bool = False, chr1filled: bool = False):
        cols = [self.locus_vec(l, coding, chr1filled)[rows] for l in loci]
        x_mat = np.column_stack(cols) if cols else np.zeros((len(rows), 0))
        names = list(loci)
        if inter:
            iy, il = loci.index("Y1"), loci.index("SbLAC14")
            x_mat = np.column_stack([x_mat, (x_mat[:, iy] / 2) * (x_mat[:, il] / 2)])
            names.append("Y1xSbLAC14")
        return x_mat, names


def run_models(work_dir: Path) -> None:
    ctx = Section5Context(work_dir)
    out = work_dir / ("results" + os.environ.get("OUTSUFFIX", ""))
    out.mkdir(parents=True, exist_ok=True)

    models = [("bg", [], False, "background only"), ("Y1", ["Y1"], False, "Y1 alone")]
    cum = ["Y1"]
    for l in CORE[1:]:
        cum = cum + [l]
        models.append(("cum_" + str(len(cum)), list(cum), False, "Y1 + " + " + ".join(cum[1:])))
    for l in CORE[1:]:
        models.append(("pair_" + l, ["Y1", l], False, "Y1 + " + l))
    models += [
        ("core6", list(CORE), False, "all 6 core loci"),
        ("core5_noY1", CORE[1:], False, "5 core loci without Y1"),
        ("Y1+LAC14+int", ["Y1", "SbLAC14"], True, "Y1 + SbLAC14 + Y1 x SbLAC14"),
        ("core6+int", list(CORE), True, "all 6 core + Y1 x SbLAC14"),
        ("ext9", CORE + EXTRA, False, "6 core + chr8 65.1, chr4 60.47, chr1 26.1"),
        ("core6_chr1filled", list(CORE), False, "all 6 core; chr1 67.95 lead filled from 13.4-kb LTR k-mer"),
    ]
    for l in CORE[1:]:
        models.append(("single_" + l, [l], False, l + " alone"))

    model_chrom = lambda key, loci: CHR[loci[0]] if key.startswith("single_") else FOCAL

    cache = {}
    for tr in TRAITS:
        for yr in YEARS:
            ids, y, w_mat = ctx.load_trait(tr, yr)
            rows = np.array([ctx.sidx[s] for s in ids])
            cache[(tr, yr)] = (ids, y, w_mat, rows, ctx.lmm(tr, yr, FOCAL))

    # Validation against v5 reference p-values
    expect = [
        ("L", "2025", "B", "Y1"), ("a", "2025", "B", "Y1"), ("L", "2025", "B", "SbLAC14"),
        ("L", "2025", "B", "chr8_64.44"), ("L", "2025", "B", "chr2_58.92"),
        ("a", "2021", "B", "SbF3'H3_chr4_57.74"), ("a", "2025", "B", "chr1_67.95"),
        ("L", "2025", "A", "Y1"), ("a", "2025", "A", "SbLAC14"), ("L", "2021", "A", "Y1"),
    ]
    windows = pd.read_csv(data_path("v5_downstream", "gwas_tables", "windows_v5.tsv"), sep="\t", dtype={"year": str})
    pooled = pd.read_csv(work_dir.parent / "section3" / "results_v5" / "pooled_lmm_panicle_all.tsv", sep="\t")
    centers = {"Y1": 72543914, "SbLAC14": 60898448, "chr2_58.92": 58919706, "SbF3'H3_chr4_57.74": 57737075, "chr1_67.95": 67960000, "chr8_64.44": 64390000}

    def validation_p(model, y, w_mat, x, method):
        l0 = model.fit(y, w_mat, method=method)["ll"]
        l1 = model.fit(y, np.column_stack([w_mat, x]), method=method)["ll"]
        return chi2.sf(max(2 * (l1 - l0), 0), 1)

    val = []
    for tr, yr, cod, loc in expect:
        ids, y, w_mat, rows, _ = cache[(tr, yr)]
        model = ctx.lmm(tr, yr, CHR[loc])
        if cod == "A":
            name = "Y1" if loc == "Y1" else "LAC14"
            match = pooled[(pooled.iloc[:, 0] == name) & (pooled.iloc[:, 1] == f"{tr}_{yr}") &
                           (pooled.iloc[:, 2] == "all") & (pooled.iloc[:, 3] == "anyLoF")]
            x = ctx.cls[loc][rows]
            val.append([tr, yr, cod, loc, float(match.iloc[0, 11]), validation_p(model, y, w_mat, x, "conditional"),
                        "pooled", "", 0, validation_p(model, y, w_mat, x, "panicle"), np.nan])
            continue
        locus = "SbF3'H3" if loc.startswith("SbF3") else loc
        window = windows[(windows.trait == tr) & (windows.year == yr) & (windows.locus == locus)]
        best = window[(window.pos - centers[loc]).abs() <= 250_000].sort_values("p_lrt").iloc[0]
        for label, key in [("fixed_v4" if os.environ.get("LEADSET") != "v3" else "fixed_v3", LEAD[loc]), ("best_v5_250kb", best.rs)]:
            reference = float(window.loc[window.rs == key, "p_lrt"].iloc[0])
            if key in ctx.dos:
                raw = ctx.dos[key]
            else:
                values, samples = LP.called_marker(key)
                raw = pd.Series(values, index=samples).loc[ctx.samples].to_numpy()
            x = LP.impute_panel_dosage(raw)[rows]
            called = raw[rows]
            missing = np.isnan(called)
            mean_v = np.where(missing, np.nanmean(called), called)
            val.append([tr, yr, cod, loc, reference, validation_p(model, y, w_mat, x, "conditional"),
                        label, key, missing.sum(), validation_p(model, y, w_mat, x, "panicle"),
                        validation_p(model, y, w_mat, mean_v, "panicle")])
    pd.DataFrame(val, columns=[
        "trait", "year", "coding", "locus", "v5_reference_p", "this_script_p",
        "lead_set", "marker", "n_missing", "p_discovery_ml_panel_modal", "p_discovery_ml_trait_mean",
    ]).to_csv(out / "validation_vs_gemma.tsv", sep="\t", index=False, float_format="%.8g")

    # In-sample models
    ins, eff = [], []
    for cod in ("A", "B"):
        for tr in TRAITS:
            for yr in YEARS:
                ids, y, w_mat, rows, _ = cache[(tr, yr)]
                n = len(y)
                f0c = {}

                def bg_ll(ch):
                    if ch not in f0c:
                        f0c[ch] = ctx.lmm(tr, yr, ch).fit(y, w_mat)["ll"]
                    return f0c[ch]

                rss0, _ = ols_rss(y, w_mat)
                res = {}
                for key, loci, inter, lab in models:
                    if key == "bg":
                        res[key] = (bg_ll(FOCAL), rss0, 0, FOCAL)
                        continue
                    x_mat, names = ctx.design(loci, cod, rows, inter, chr1filled=(key == "core6_chr1filled"))
                    full = np.column_stack([w_mat, x_mat])
                    ch = model_chrom(key, loci)
                    f1 = ctx.lmm(tr, yr, ch).fit(y, full)
                    rss1, _ = ols_rss(y, full)
                    res[key] = (f1["ll"], rss1, x_mat.shape[1], ch)
                    if key in ("core6", "core6+int", "ext9"):
                        for j, nm in enumerate(names):
                            mj = ctx.lmm(tr, yr, CHR[nm])
                            fj = mj.fit(y, full)
                            keep = [c for c in range(full.shape[1]) if c != w_mat.shape[1] + j]
                            fd = mj.fit(y, full[:, keep])
                            lrt = 2 * (fj["ll"] - fd["ll"])
                            eff.append([cod, tr, yr, key, nm, n, f"{fj['beta'][w_mat.shape[1] + j]:.4g}",
                                        f"{fj['se'][w_mat.shape[1] + j]:.3g}", f"{lrt:.2f}", f"{chi2.sf(lrt, 1):.3g}", f"{1 - np.exp(-lrt / n):.4f}"])
                ly1, ry1 = res["Y1"][0], res["Y1"][1]
                for key, loci, _inter, lab in models:
                    ll, rss, k, ch = res[key]
                    lrt = 2 * (ll - bg_ll(ch))
                    r2 = 1 - np.exp(-lrt / n)
                    r2ols = (rss0 - rss) / rss0
                    if "Y1" in loci and key != "Y1":
                        dl = 2 * (ll - ly1); b_r2 = 1 - np.exp(-dl / n); b_ols = (ry1 - rss) / rss0; pb = chi2.sf(dl, k - 1)
                    else:
                        b_r2 = b_ols = pb = np.nan
                    ins.append([cod, tr, yr, key, lab, n, k, f"{lrt:.2f}", f"{chi2.sf(lrt, k) if k else 1:.3g}",
                                f"{r2:.4f}", f"{r2ols:.4f}", f"{b_r2:.4f}", f"{pb:.3g}", f"{b_ols:.4f}"])
    with open(out / "insample_models.tsv", "w") as f:
        f.write("coding\ttrait\tyear\tmodel\tdescription\tn_lines\tdf\tLRT_vs_bg\tp_vs_bg\tR2_LR\tR2_OLS_partial\tR2_LR_partial_beyond_Y1\tp_beyond_Y1\tR2_OLS_added_beyond_Y1\n")
        for r in ins:
            f.write("\t".join(map(str, r)) + "\n")
    with open(out / "joint_model_effects.tsv", "w") as f:
        f.write("coding\ttrait\tyear\tmodel\tterm\tn_lines\tbeta_per_ALT_or_carrier_dose\tse\tLRT_drop_one\tp_drop_one\tR2_LR_drop_one\n")
        for r in eff:
            f.write("\t".join(map(str, r)) + "\n")

    # Cross-year prediction
    pr = lambda a, b: np.corrcoef(a, b)[0, 1]
    cy, eigcv = [], {}
    for cod in ("A", "B"):
        for tr in TRAITS:
            for tx, ty in (("2025", "2021"), ("2021", "2025")):
                idx_, yx, wx, rx, _ = cache[(tr, tx)]
                idy, yy, wy, _ry, _ = cache[(tr, ty)]
                posy = {s: i for i, s in enumerate(idy)}
                shared = [i for i, s in enumerate(idx_) if s in posy]
                sh_y = np.array([posy[idx_[i]] for i in shared])
                yobs, wobs = yy[sh_y], wy[sh_y]
                _, yres = ols_rss(yobs, wobs)
                folds = np.random.default_rng(20261023 + TRAITS.index(tr) * 10 + int(tx == "2021")).permutation(len(shared)) % 10
                for key, loci, inter, lab in models:
                    if key == "bg":
                        continue
                    x_mat, _ = ctx.design(loci, cod, rx, inter, chr1filled=(key == "core6_chr1filled"))
                    ch = model_chrom(key, loci)
                    f1 = ctx.lmm(tr, tx, ch).fit(yx, np.column_stack([wx, x_mat]))
                    pred = x_mat[shared] @ f1["beta"][wx.shape[1]:]
                    _, pres = ols_rss(pred, wobs)
                    r, rp = pr(pred, yobs), pr(pres, yres)
                    pcv = np.zeros(len(shared))
                    for fo in range(10):
                        test = np.array(shared)[folds == fo]
                        tr_rows = np.setdiff1d(np.arange(len(yx)), test)
                        ck = (tr, tx, fo, ch)
                        if ck not in eigcv:
                            eigcv[ck] = LMM(ctx.kin[(tr, tx, ch)][np.ix_(tr_rows, tr_rows)])
                        xall = np.column_stack([ctx.locus_vec(l, cod, key == "core6_chr1filled")[rx] for l in loci])
                        xtr, xte = xall[tr_rows], xall[test]
                        if inter:
                            iy, il = loci.index("Y1"), loci.index("SbLAC14")
                            xtr = np.column_stack([xtr, xtr[:, iy] / 2 * xtr[:, il] / 2])
                            xte = np.column_stack([xte, xte[:, iy] / 2 * xte[:, il] / 2])
                        fcv = eigcv[ck].fit(yx[tr_rows], np.column_stack([wx[tr_rows], xtr]))
                        pcv[folds == fo] = xte @ fcv["beta"][wx.shape[1]:]
                    _, pcres = ols_rss(pcv, wobs)
                    rc, rcp = pr(pcv, yobs), pr(pcres, yres)
                    cy.append([cod, tr, tx, ty, key, lab, len(shared), f"{r:.4f}", f"{r * r:.4f}", f"{rp * rp:.4f}",
                               f"{rc:.4f}", f"{rc * rc:.4f}", f"{rcp * rcp:.4f}"])
    with open(out / "crossyear_prediction.tsv", "w") as f:
        f.write("coding\ttrait\ttrain_year\ttest_year\tmodel\tdescription\tn_shared_lines\tr\tr2\tr2_partial_PCs\tcv10_r\tcv10_r2\tcv10_r2_partial_PCs\n")
        for r in cy:
            f.write("\t".join(map(str, r)) + "\n")

    with open(out / "locus_codings.tsv", "w") as f:
        f.write("locus\tcoding_A\tcoding_B\tlines_925_carriers_A\tlines_925_carriers_B(ALT hom/het)\tmissing_B\n")
        for l in CORE + EXTRA:
            va, vb = ctx.locus_vec(l, "A"), ctx.locus_vec(l, "B")
            f.write(f"{l}\t{'pooled class (any LoF/knockout)' if l in ctx.cls else 'lead ' + LEAD[l]}\tlead {LEAD[l]}\t"
                    f"{int((va > 0).sum()) if l in ctx.cls else int((vb == 2).sum())}\t{int((vb == 2).sum())}/{int((vb == 1).sum())}\t{int(np.isnan(ctx.dos[LEAD[l]]).sum())}\n")


def run_fig_data(work_dir: Path) -> None:
    res_dir = Path(os.environ.get("RESDIR", str(work_dir / "results")))
    fd = Path(os.environ.get("FIGDATA", str(work_dir / "figures" / "data")))
    fd.mkdir(parents=True, exist_ok=True)
    ins = pd.read_csv(res_dir / "insample_models.tsv", sep="\t")
    cy = pd.read_csv(res_dir / "crossyear_prediction.tsv", sep="\t")
    steps = [
        ("Y1", "Y1"), ("cum_2", "+ SbLAC14"), ("cum_3", "+ chr2 58.92"), ("cum_4", "+ SbF3'H3"),
        ("cum_5", "+ chr1 67.95"), ("cum_6", "+ chr8 64.44"), ("core6+int", "+ Y1 x SbLAC14"), ("ext9", "+ 3 more loci"),
    ]
    rows = []
    for i, (k, lab) in enumerate(steps, 1):
        for _, r in ins[ins.model == k].iterrows():
            rows.append(["in-sample R2_LR", r.trait, r.year, r.year, r.coding, i, lab, r.R2_LR])
        for _, r in cy[cy.model == k].iterrows():
            rows.append(["cross-year r2", r.trait, r.test_year, r.train_year, r.coding, i, lab, r.r2])
    pd.DataFrame(rows, columns=["metric", "trait", "year_predicted", "year_fitted", "coding", "step", "step_label", "value"]).to_csv(
        fd / "fig_C1_cumulative.tsv", sep="\t", index=False, float_format="%.4f"
    )
    rows = []
    for metric, df, yc, vc in (("in-sample R2_LR", ins, "year", "R2_LR"), ("in-sample OLS partial R2", ins, "year", "R2_OLS_partial"),
                               ("cross-year r2", cy, "test_year", "r2")):
        for (cod, tr, yr), g in df.groupby(["coding", "trait", yc]):
            y1 = g[g.model == "Y1"][vc].iloc[0]; c6 = g[g.model == "core6"][vc].iloc[0]
            rows.append([metric, tr, yr, cod, y1, c6, c6 - y1])
    pd.DataFrame(rows, columns=["metric", "trait", "year", "coding", "Y1_alone", "all6", "beyond_Y1"]).to_csv(
        fd / "fig_C2_total_beyond_Y1.tsv", sep="\t", index=False, float_format="%.4f"
    )
    ind = pd.read_csv(work_dir.parent / "section3" / "results_v5" / "allele_indicators_916.tsv", sep="\t").set_index("line")
    pheno_path = data_path("gwas_panicle_lab_v24_20261114", "pheno_lab6_v24.tsv")
    rows = []
    for tr in "Lab":
        for yr in ("2025", "2021"):
            ph = pd.read_csv(pheno_path, sep="\t")
            ph = ph[ph.genotype.isin(ind.index)][["genotype", f"seed_{tr}_NE{yr}"]].dropna().rename(columns={"genotype": "line", f"seed_{tr}_NE{yr}": "y"}).set_index("line")
            ph["y"] -= ph.y.mean()
            d = ph.join(ind)
            for y1 in (0, 1):
                for lac in (0, 1):
                    v = d[(d.y1_anyLoF == y1) & (d.lac14_anyLoF == lac)].y
                    rows.append([tr, yr, "Y1 LoF" if y1 else "Y1 functional", "SbLAC14 knockout" if lac else "SbLAC14 intact",
                                 len(v), v.mean(), v.std(ddof=1) / np.sqrt(len(v))])
    pd.DataFrame(rows, columns=["trait", "year", "y1_class", "lac14_class", "n", "mean_centred_BLUE", "se"]).to_csv(
        fd / "fig_C3_Y1xLAC14_cells.tsv", sep="\t", index=False, float_format="%.3f"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--step", choices=["all", "models", "fig_data"], default="all")
    parser.add_argument("--workdir", type=Path, default=DEFAULT_WORK)
    args = parser.parse_args()
    if args.step in ("all", "models"):
        run_models(args.workdir)
    if args.step in ("all", "fig_data"):
        run_fig_data(args.workdir)


if __name__ == "__main__":
    main()
