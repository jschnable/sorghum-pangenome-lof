#!/usr/bin/env python3
"""Section 5 add-on: multi-locus color model including Tan1/Tan2 tannin genotypes.

Reuses Section5Context directly from multilocus_models.py (no exec() hack) and
also exports compact figure-data tables for fig_W1..W3.

Usage:
  python tannin_models.py [--step all|models|fig_data] [--workdir PATH]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

_HERE = Path(__file__).resolve().parent
_REPO_ROOT = _HERE.parents[1]
for p in (str(_REPO_ROOT), str(_HERE)):
    if p not in sys.path:
        sys.path.insert(0, p)

from paths import data_path
from multilocus_models import CHR, CORE, DEFAULT_WORK, EXTRA, FOCAL, TRAITS, YEARS, Section5Context, ols_rss


def run_models(work_dir: Path) -> None:
    ctx = Section5Context(work_dir)
    w5 = work_dir / "with_tannin"
    out = w5 / "results"
    out.mkdir(parents=True, exist_ok=True)

    tan_dir = work_dir.parent / "section3" / "tan1_tan2" / "results_v5"
    with open(tan_dir / "tan_calls_916.tsv") as fh:
        tc_rows = [l.rstrip("\n").split("\t") for l in fh]
    tc = {r[0]: dict(zip(tc_rows[0], r)) for r in tc_rows[1:]}
    assert set(tc) == set(ctx.samples)
    st = lambda v: 1.0 if v == "LoF" else (0.0 if v == "functional" else np.nan)
    t1 = np.array([st(tc[s]["Tan1_status"]) for s in ctx.samples])
    t2 = np.array([st(tc[s]["Tan2_status"]) for s in ctx.samples])
    null_v = np.where((t1 == 1) | (t2 == 1), 1.0, np.where((t1 == 0) & (t2 == 0), 0.0, np.nan))

    v4w5 = data_path("v4_downstream", "paper_figures", "section5_multilocus", "with_tannin")
    with open(v4w5 / "data" / "tan_window_snps_GT.tsv") as fh:
        g = [l.rstrip("\n").split("\t") for l in fh]
    v5add = w5 / "data" / "tan_window_snps_GT_v5add.tsv"
    if v5add.exists():
        with open(v5add) as fh:
            ga = [l.rstrip("\n").split("\t") for l in fh]
        assert ga[0] == g[0]
        g += ga[1:]
    tsnp = {}
    for r in g[1:]:
        assert g[0][1:] == ctx.samples
        v = np.full(len(ctx.samples), np.nan)
        for i, x in enumerate(r[1:]):
            a = x.replace("|", "/").split("/")
            if "." not in a:
                v[i] = sum(int(t) for t in a) / 2.0
        tsnp[r[0]] = v

    fix = ("4:64847001:C:T", "2:7859793:C:T")
    sel = {}
    with open(tan_dir / "best_snps.tsv") as fh:
        for line in list(fh)[1:]:
            gene, tr, win, snp, _p = line.split()
            if win == "250kb":
                sel.setdefault(tr, {})[gene] = snp
    tancod = {"A_int": "A", "A_null": "A", "B": "B", "B_int": "B", "B_sel": "B"}

    def colmean_impute(v, rows):
        v = v[rows].astype(float).copy()
        m = np.isnan(v)
        if m.any():
            v[m] = np.nanmean(v[~m])
        return v

    def build(terms, cod, rows, trait_year):
        base = tancod[cod]
        cols, names, cache = [], [], {}

        def get(nm):
            if nm not in cache:
                if nm == "Tan1":
                    cache[nm] = colmean_impute(t1, rows)
                elif nm == "Tan2":
                    cache[nm] = colmean_impute(t2, rows)
                elif nm == "TanNull":
                    cache[nm] = colmean_impute(null_v, rows)
                elif nm in ("T1snp", "T2snp"):
                    snp = sel[trait_year]["Tan1" if nm == "T1snp" else "Tan2"] if cod == "B_sel" else fix[0 if nm == "T1snp" else 1]
                    cache[nm] = colmean_impute(tsnp[snp], rows)
                else:
                    cache[nm] = colmean_impute(ctx.locus_vec(nm, base) / 2.0, rows)
            return cache[nm]

        tanmain = {"A_int": ["Tan1", "Tan2"], "A_null": ["TanNull"], "B": ["T1snp", "T2snp"], "B_int": ["T1snp", "T2snp"], "B_sel": ["T1snp", "T2snp"]}[cod]
        for t in terms:
            if t == "Tan":
                for m in tanmain:
                    cols.append(get(m)); names.append(m)
                if cod in ("A_int", "B_int"):
                    cols.append(get(tanmain[0]) * get(tanmain[1])); names.append("TanxTan")
            elif t == "Y1xLAC14":
                cols.append(get("Y1") * get("SbLAC14")); names.append(t)
            elif t == "Y1xTan":
                for m in (["TanNull"] if base == "A" else tanmain):
                    cols.append(get("Y1") * get(m)); names.append("Y1x" + m)
            elif t == "LAC14xTan":
                for m in (["TanNull"] if base == "A" else tanmain):
                    cols.append(get("SbLAC14") * get(m)); names.append("LAC14x" + m)
            elif t == "Y1xLAC14xTan":
                for m in (["TanNull"] if base == "A" else tanmain):
                    cols.append(get("Y1") * get("SbLAC14") * get(m)); names.append("Y1xLAC14x" + m)
            else:
                cols.append(get(t)); names.append(t)
        return (np.column_stack(cols) if cols else np.zeros((len(rows), 0))), names

    models = [
        ("Y1", ["Y1"], "Y1"), ("Tan", ["Tan"], "tannin genotype alone"),
        ("Y1+Tan", ["Y1", "Tan"], "Y1 + Tan"), ("Y1+LAC14", ["Y1", "SbLAC14"], "Y1 + SbLAC14"),
        ("Y1+LAC14+Tan", ["Y1", "SbLAC14", "Tan"], "Y1 + SbLAC14 + Tan"),
        ("core6", list(CORE), "6 core loci"), ("core6+Tan", list(CORE) + ["Tan"], "6 core loci + Tan"),
        ("core6+Tan+Y1xLAC14", list(CORE) + ["Tan", "Y1xLAC14"], "+ Y1 x SbLAC14"),
        ("core6+Tan+Y1xLAC14+Y1xTan", list(CORE) + ["Tan", "Y1xLAC14", "Y1xTan"], "+ Y1 x SbLAC14 + Y1 x Tan"),
        ("core6+Tan+3way", list(CORE) + ["Tan", "Y1xLAC14", "Y1xTan", "LAC14xTan", "Y1xLAC14xTan"], "+ all Y1/SbLAC14/Tan interactions incl. 3-way"),
        ("core6+Y1xLAC14", list(CORE) + ["Y1xLAC14"], "6 core + Y1 x SbLAC14 (no Tan)"),
        ("ext9+Tan", list(CORE) + EXTRA + ["Tan"], "6 core + 3 extended loci + Tan"),
    ]
    path = [["Y1"], ["Y1", "SbLAC14"], ["Y1", "SbLAC14", "Tan"]]
    for l in CORE[2:]:
        path.append(path[-1] + [l])
    for i, p in enumerate(path, 1):
        models.append((f"path_{i}", p, "path: " + " + ".join(p)))

    drop_set = {"core6", "core6+Tan", "core6+Tan+Y1xLAC14+Y1xTan", "core6+Tan+3way", "core6+Y1xLAC14", "core6+Tan+Y1xLAC14"}
    cods = ["A_int", "A_null", "B", "B_int", "B_sel"]
    data = {}
    for tr in TRAITS:
        for yr in YEARS:
            ids, y, w_mat = ctx.load_trait(tr, yr)
            data[(tr, yr)] = (ids, y, w_mat, np.array([ctx.sidx[s] for s in ids]))
    tchr = dict(CHR, Tan=4, Y1xTan=1, LAC14xTan=4, Y1xLAC14xTan=1, Y1xLAC14=1)
    mchr = lambda key: 4 if key == "Tan" else FOCAL

    ins, eff = [], []
    for cod in cods:
        for tr in TRAITS:
            for yr in YEARS:
                ids, y, w_mat, rows = data[(tr, yr)]
                n, ty = len(y), f"{tr}_{yr}"
                f0c = {}

                def bg_ll(ch):
                    if ch not in f0c:
                        f0c[ch] = ctx.lmm(tr, yr, ch).fit(y, w_mat)["ll"]
                    return f0c[ch]

                rss0, _ = ols_rss(y, w_mat)
                res = {}
                for key, terms, desc in models:
                    x_mat, _ = build(terms, cod, rows, ty)
                    full = np.column_stack([w_mat, x_mat])
                    try:
                        f1 = ctx.lmm(tr, yr, mchr(key)).fit(y, full)
                    except np.linalg.LinAlgError:
                        res[key] = (np.nan, np.nan, x_mat.shape[1], terms)
                        continue
                    rss1, _ = ols_rss(y, full)
                    res[key] = (f1["ll"], rss1, x_mat.shape[1], terms)
                    if key in drop_set:
                        col, spans = w_mat.shape[1], []
                        for t in terms:
                            xt, nt = build([t], cod, rows, ty)
                            spans.append((t, list(range(col, col + xt.shape[1])), nt))
                            col += xt.shape[1]
                        for t, idx_cols, nt in spans:
                            mt = ctx.lmm(tr, yr, tchr[t])
                            ft = mt.fit(y, full)
                            keep = [c for c in range(full.shape[1]) if c not in idx_cols]
                            fd = mt.fit(y, full[:, keep])
                            lrt = 2 * (ft["ll"] - fd["ll"])
                            eff.append([cod, tr, yr, key, t, ",".join(nt), len(idx_cols), n,
                                        ";".join(f"{ft['beta'][c]:.3g}" for c in idx_cols), f"{lrt:.2f}",
                                        f"{chi2.sf(lrt, len(idx_cols)):.3g}", f"{1 - np.exp(-lrt / n):.4f}"])
                for key, terms, desc in models:
                    ll, rss, k, _ = res[key]
                    lrt = 2 * (ll - bg_ll(mchr(key)))

                    def beyond(ref):
                        if ref not in res or ref == key:
                            return np.nan, np.nan
                        d = 2 * (ll - res[ref][0]); dk = k - res[ref][2]
                        return (1 - np.exp(-lrt / n)) - (1 - np.exp(-2 * (res[ref][0] - bg_ll(mchr(ref))) / n)), (chi2.sf(d, dk) if dk > 0 else np.nan)

                    by1 = beyond("Y1") if set(res["Y1"][3]) <= set(terms) else (np.nan, np.nan)
                    byl = beyond("Y1+LAC14") if {"Y1", "SbLAC14"} <= set(terms) else (np.nan, np.nan)
                    ins.append([cod, tr, yr, key, desc, n, k, f"{lrt:.2f}", f"{chi2.sf(lrt, k):.3g}", f"{1 - np.exp(-lrt / n):.4f}",
                                f"{(rss0 - rss) / rss0:.4f}", f"{by1[0]:.4f}", f"{by1[1]:.3g}", f"{byl[0]:.4f}", f"{byl[1]:.3g}"])

    with open(out / "insample_with_tannin.tsv", "w") as f:
        f.write("coding\ttrait\tyear\tmodel\tdescription\tn_lines\tdf_loci\tLRT_vs_bg\tp_vs_bg\tR2_LR\tR2_OLS_partial\tR2_LR_added_beyond_Y1\tp_beyond_Y1\tR2_LR_added_beyond_Y1+LAC14\tp_beyond_Y1+LAC14\n")
        for r in ins:
            f.write("\t".join(map(str, r)) + "\n")
    with open(out / "drop_one_terms.tsv", "w") as f:
        f.write("coding\ttrait\tyear\tmodel\tterm\tcolumns\tdf\tn_lines\tbeta(per carrier / per ALT hom)\tLRT\tp\tR2_LR_drop_one\n")
        for r in eff:
            f.write("\t".join(map(str, r)) + "\n")

    cy = []
    for cod in cods:
        for tr in TRAITS:
            for tx, tyy in (("2025", "2021"), ("2021", "2025")):
                idx_, yx, wx, rx = data[(tr, tx)]
                idy, yy, wy, _ry = data[(tr, tyy)]
                posy = {s: i for i, s in enumerate(idy)}
                shared = [i for i, s in enumerate(idx_) if s in posy]
                yobs = yy[[posy[idx_[i]] for i in shared]]
                wobs = wy[[posy[idx_[i]] for i in shared]]
                _, yres = ols_rss(yobs, wobs)
                for key, terms, desc in models:
                    x_mat, _ = build(terms, cod, rx, f"{tr}_{tx}")
                    try:
                        f1 = ctx.lmm(tr, tx, mchr(key)).fit(yx, np.column_stack([wx, x_mat]))
                    except np.linalg.LinAlgError:
                        cy.append([cod, tr, tx, tyy, key, desc, len(shared), "nan", "nan", "nan"])
                        continue
                    pred = x_mat[shared] @ f1["beta"][wx.shape[1]:]
                    _, pres = ols_rss(pred, wobs)
                    r = np.corrcoef(pred, yobs)[0, 1]; rp = np.corrcoef(pres, yres)[0, 1]
                    cy.append([cod, tr, tx, tyy, key, desc, len(shared), f"{r:.4f}", f"{r * r:.4f}", f"{rp * rp:.4f}"])
    with open(out / "crossyear_with_tannin.tsv", "w") as f:
        f.write("coding\ttrait\ttrain_year\ttest_year\tmodel\tdescription\tn_shared_lines\tr\tr2\tr2_partial_PCs\n")
        for r in cy:
            f.write("\t".join(map(str, r)) + "\n")

    with open(out / "tannin_coding_counts.tsv", "w") as f:
        f.write("variable\tcarriers_925\tnoncarriers_925\tNA_925\n")
        for nm, v in [("Tan1_LoF", t1), ("Tan2_LoF", t2), ("tannin_null", null_v)] + [(s, tsnp[s]) for s in tsnp]:
            f.write(f"{nm}\t{int((v > 0).sum())}\t{int((v == 0).sum())}\t{int(np.isnan(v).sum())}\n")
        y1 = ctx.locus_vec("Y1", "A") > 0
        for nm, v in [("tannin_null among Y1-LoF", null_v[y1]), ("tannin_null among Y1-functional", null_v[~y1])]:
            f.write(f"{nm}\t{int((v > 0).sum())}\t{int((v == 0).sum())}\t{int(np.isnan(v).sum())}\n")


def run_fig_data(work_dir: Path) -> None:
    w5 = work_dir / "with_tannin"
    res, fd = w5 / "results", w5 / "figures" / "data"
    fd.mkdir(parents=True, exist_ok=True)
    ins = pd.read_csv(res / "insample_with_tannin.tsv", sep="\t")
    cy = pd.read_csv(res / "crossyear_with_tannin.tsv", sep="\t")
    dr = pd.read_csv(res / "drop_one_terms.tsv", sep="\t")
    seg = [("path_1", "Y1"), ("path_2", "SbLAC14"), ("path_3", "Tan1/Tan2"), ("path_7", "chr2, SbF3'H3, chr1, chr8")]
    rows = []
    for metric, df, yc, vc in (("in-sample R2_LR", ins, "year", "R2_LR"), ("cross-year r2", cy, "test_year", "r2")):
        for cod in ["A_null", "A_int", "B"]:
            for tr in "Lab":
                for yr in (2025, 2021):
                    g = df[(df.coding == cod) & (df.trait == tr) & (df[yc] == yr)].set_index("model")[vc]
                    prev = 0.0
                    for k, lab in seg:
                        rows.append([metric, cod, tr, yr, lab, g[k] - prev, g[k]])
                        prev = g[k]
                    rows.append([metric, cod, tr, yr, "total without Tan (core6)", np.nan, g["core6"]])
    pd.DataFrame(rows, columns=["metric", "coding", "trait", "year", "segment", "increment", "cumulative"]).to_csv(
        fd / "fig_W1_decomposition.tsv", sep="\t", index=False, float_format="%.4f"
    )
    dr[dr.model.isin(["core6", "core6+Tan"]) & dr.coding.isin(["A_null", "B"])][
        ["coding", "trait", "year", "model", "term", "df", "p", "R2_LR_drop_one"]
    ].to_csv(fd / "fig_W2_drop_one.tsv", sep="\t", index=False)

    sets = [
        ("core6+Y1xLAC14", "Y1xLAC14", "Y1×SbLAC14 | core6"),
        ("core6+Tan+Y1xLAC14", "Y1xLAC14", "Y1×SbLAC14 | core6 + Tan"),
        ("core6+Tan+Y1xLAC14+Y1xTan", "Y1xLAC14", "Y1×SbLAC14 | + Y1×Tan"),
        ("core6+Tan+3way", "Y1xLAC14", "Y1×SbLAC14 | all interactions"),
        ("core6+Tan+Y1xLAC14+Y1xTan", "Y1xTan", "Y1×Tan | core6 + Tan + Y1×SbLAC14"),
        ("core6+Tan+3way", "LAC14xTan", "SbLAC14×Tan | all interactions"),
        ("core6+Tan+3way", "Y1xLAC14xTan", "Y1×SbLAC14×Tan (3-way)"),
    ]
    rows = []
    for i, (m, t, lab) in enumerate(sets, 1):
        for _, r in dr[(dr.model == m) & (dr.term == t) & dr.coding.isin(["A_null", "B"])].iterrows():
            rows.append([i, lab, r.coding, r.trait, r.year, r.df, r.p])
    pd.DataFrame(rows, columns=["order", "test", "coding", "trait", "year", "df", "p"]).to_csv(
        fd / "fig_W3_interactions.tsv", sep="\t", index=False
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
