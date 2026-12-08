#!/usr/bin/env python3
"""Section 3 pooled-LoF LMM tests and summary/figure tables for Tan1 and Tan2.

Consolidates:
  - lmm:    PANICLE LOCO-ML LMM pooled, per-allele, cumulative, conditional, and
            tannin-genotype tests for Tan1 (Sobic.004G280800) and Tan2 (Sobic.002G076600)
  - tables: Summary tables (table1..4) and figure data TSVs (fig_T1..T3)

Usage:
  python tan1_tan2_analysis.py [--step all|lmm|tables] [--outdir PATH]
"""

from __future__ import annotations

import argparse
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

DEFAULT_OUT = data_path("v5_downstream", "paper_figures", "section3", "tan1_tan2")


def run_lmm(out_dir: Path) -> None:
    """Run all PANICLE LOCO-ML LMM tests for Tan1, Tan2, and the composite tannin genotype."""
    gw = data_path("gwas_panicle_lab_v24_20261114", "gemma_layout")
    calls_path = data_path("v4_downstream", "paper_figures", "section3", "tan1_tan2", "results_v4", "tan_calls_916.tsv")
    res_dir = out_dir / "results_v5"
    res_dir.mkdir(parents=True, exist_ok=True)

    traits = {}
    for tr in "Lab":
        traits[f"{tr}_2025"] = f"seed_{tr}_NE2025"
        traits[f"{tr}_2021"] = f"seed_{tr}_NE2021"
    win = {"Tan1": (4, 64_600_000, 65_100_000), "Tan2": (2, 7_760_000, 8_270_000)}
    win1m = {"Tan1": (4, 63_850_000, 65_850_000), "Tan2": (2, 7_020_000, 9_020_000)}
    fixed = {"Tan1": "4:64848274:G:T", "Tan2": "2:8022887:G:GCCCTC"}

    with open(calls_path) as fh:
        raw = [l.rstrip("\n").split("\t") for l in fh]
    h, rows = raw[0], [dict(zip(raw[0], r)) for r in raw[1:]]
    lines = [r["line"] for r in rows]
    idx = {s: i for i, s in enumerate(lines)}
    nl = len(lines)

    def allele(a):
        return np.array([2.0 if r[a] == "carrier" else 0.0 if r[a] in ("noncarrier", "unresolved_rare") else np.nan for r in rows])

    def status(col):
        return np.array([2.0 if r[col] == "LoF" else 0.0 if r[col] == "functional" else np.nan for r in rows])

    order = {
        "Tan1": ["tan1-a", "tan1-c", "tan1-b", "tan1-dZL"],
        "Tan2": ["tan2-a", "tan2-ex1del415", "tan2-LTR1417", "tan2-b"],
    }
    al = {a: allele(a) for g in order for a in order[g]}
    al["tan2-g"] = allele("tan2-g")
    st = {"Tan1": status("Tan1_status"), "Tan2": status("Tan2_status"), "Tan2_incl_g": status("Tan2_status_incl_tan2g")}
    rare = {
        "Tan1": np.array([r["Tan1_rare_unresolved"] == "1" for r in rows]),
        "Tan2": np.array([r["Tan2_rare_unresolved"] == "1" for r in rows]),
    }
    t1, t2 = st["Tan1"], st["Tan2"]
    null = np.where((t1 == 2) | (t2 == 2), 2.0, np.where((t1 == 0) & (t2 == 0), 0.0, np.nan))
    both = np.where((t1 == 2) & (t2 == 2), 2.0, np.where(np.isnan(t1) | np.isnan(t2), np.nan, 0.0))
    t2ex = np.where(al["tan2-ex1del415"] == 2, np.nan, t2)

    best = {}
    for t, tn in traits.items():
        g = pd.read_csv(gw / f"{tn}.assoc.txt.gz", sep="\t", usecols=["chr", "rs", "ps", "p_lrt"])
        for gname in win:
            for lab, wmap in (("250kb", win), ("1Mb", win1m)):
                c, a, b = wmap[gname]
                s = g[(g.chr.astype(str) == str(c)) & (g.ps >= a) & (g.ps <= b) & g.p_lrt.notna()]
                i = s.p_lrt.values.argmin()
                best[(gname, t, lab)] = (s.rs.values[i], float(s.p_lrt.values[i]))

    snps = sorted({v[0] for v in best.values()} | set(fixed.values()))
    pipe = LP._pipeline(LP.LAB)
    gm = pipe.geno_map.to_dataframe()
    gids = [str(v) for v in pipe.individual_ids]
    snp_map = {}
    for rs in snps:
        hit = np.flatnonzero(gm.MARKER.values == rs)
        assert len(hit) == 1, rs
        gv = np.asarray(pipe.genotype_matrix[:, int(hit[0])], dtype=float).ravel()
        v = np.full(nl, np.nan)
        for j, s in enumerate(gids):
            if s in idx:
                v[idx[s]] = gv[j]
        snp_map[rs] = v

    with open(res_dir / "best_snps.tsv", "w") as g:
        g.write("gene\ttrait\twindow\tbest_snp\tgwas_p_lrt\n")
        for (gn, t, lab), (rs, p) in sorted(best.items()):
            g.write(f"{gn}\t{t}\t{lab}\t{rs}\t{p:.3g}\n")

    def runs_for(gene, t):
        runs = []
        allm = np.ones(nl, bool)
        ord_g = order[gene]
        lof = {a: al[a] == 2 for a in ord_g}
        anyv = st[gene]
        vmap = {"anyLoF": anyv}
        for a in ord_g:
            vmap[f"{a}_vsAll"] = al[a]
        for i in range(1, len(ord_g) + 1):
            vmap[f"cum{i}_vsAll"] = np.where(np.any([lof[a] for a in ord_g[:i]], axis=0), 2.0, np.where(np.isnan(anyv), np.nan, 0.0))
        if gene == "Tan2":
            vmap["anyLoF_incl_tan2g"] = st["Tan2_incl_g"]
            vmap["tan2-g_vsAll"] = al["tan2-g"]
        for lab in ("250kb", "1Mb"):
            bs = best[(gene, t, lab)][0]
            vmap[f"SNP_best{lab}_{bs}"] = snp_map[bs]
        vmap["SNP_fixed_" + fixed[gene]] = snp_map[fixed[gene]]
        runs.append(("all", vmap, allm, {}))
        for a in ord_g:
            other = np.any([lof[j] for j in ord_g if j != a], axis=0) & ~lof[a]
            runs.append((f"vsFunc_{a}", {f"{a}_vsFunc": al[a]}, ~other, {}))
        for i in range(1, len(ord_g) + 1):
            added = np.any([lof[j] for j in ord_g[:i]], axis=0)
            notyet = np.any([lof[j] for j in ord_g[i:]], axis=0) & ~added if i < len(ord_g) else np.zeros(nl, bool)
            runs.append((f"cumFunc{i}", {f"cum{i}_vsFunc": np.where(added, 2.0, np.where(np.isnan(anyv), np.nan, 0.0))}, ~notyet, {}))
        runs.append(("noRareUnresolved", {"anyLoF": anyv}, ~rare[gene], {}))
        if gene == "Tan2":
            runs.append(("drop_ex1del415", {"anyLoF_no_ex1del415": t2ex}, al["tan2-ex1del415"] != 2, {}))
        bs = best[(gene, t, "250kb")][0]
        runs.append(("cond_bestSNP", {"anyLoF": anyv}, allm, {"best": snp_map[bs]}))
        runs.append(("cond_anyLoF", {f"SNP_best250kb_{bs}": snp_map[bs]}, allm, {"anyLoF": anyv}))
        og = "Tan2" if gene == "Tan1" else "Tan1"
        runs.append((f"cond_{og}", {"anyLoF": anyv}, allm, {og: st[og]}))
        return runs

    def runs_tannin():
        allm = np.ones(nl, bool)
        return [
            ("tannin", {"tannin_null": null, "Tan1_anyLoF": t1, "Tan2_anyLoF": t2}, allm, {}),
            ("tannin_noRare", {"tannin_null": null}, ~(rare["Tan1"] | rare["Tan2"]), {}),
            ("interaction", {"Tan1xTan2_bothLoF": both}, allm, {"Tan1": t1, "Tan2": t2}),
            ("Tan1_given_Tan2", {"Tan1_anyLoF": t1}, allm, {"Tan2": t2}),
            ("Tan2_given_Tan1", {"Tan2_anyLoF": t2}, allm, {"Tan1": t1}),
            ("tannin_null_given_Tan1", {"tannin_null": null}, allm, {"Tan1": t1}),
            ("Tan1_in_Tan2func", {"Tan1_anyLoF": t1}, t2 == 0, {}),
            ("Tan1_in_Tan2LoF", {"Tan1_anyLoF": t1}, t2 == 2, {}),
            ("Tan2_in_Tan1func", {"Tan2_anyLoF": t2}, t1 == 0, {}),
            ("Tan2_in_Tan1LoF", {"Tan2_anyLoF": t2}, t1 == 2, {}),
        ]

    def chrom_of(gene, var):
        if var.startswith("SNP_"):
            return int(var.split("_", 2)[2].split(":")[0])
        if gene in ("Tan1", "Tan2"):
            return 4 if gene == "Tan1" else 2
        return 2 if var.startswith("Tan2") else 4

    with open(res_dir / "tan_lmm_panicle_all.tsv", "w") as out:
        out.write("gene\ttrait\tscenario\tvariable\tcovariate_extra\tn_pheno\tn_carriers\tn_miss_geno\tbeta\tse\tcarrier_effect_2beta\tp_lrt\tLRT\tR2_LR\tPVE_beta\n")
        for t, tn in traits.items():
            tids, ty, _, _ = LP.load(tn, 4)
            tpos = {s: i for i, s in enumerate(tids)}
            jobs = [(g, sc, vmap, m, cv) for g in ("Tan1", "Tan2") for sc, vmap, m, cv in runs_for(g, t)]
            jobs += [("Tannin", sc, vmap, m, cv) for sc, vmap, m, cv in runs_tannin()]
            for gene, sc, vmap, m, cv in jobs:
                sel = [i for i, s in enumerate(lines) if m[i] and s in tpos]
                ids_x = [lines[i] for i in sel]
                y = ty[[tpos[s] for s in ids_x]]
                cmat = np.column_stack([v[sel] for v in cv.values()]) if cv else None
                for k, vec in vmap.items():
                    v = vec[sel]
                    ch = chrom_of(gene, k)
                    if np.nanstd(v) == 0:
                        continue
                    npheno, beta, se, p, _ = LP.test(tn, v, ids_x, ch, covar=cmat)
                    assert npheno == len(sel)
                    l_stat = chi2.isf(p, 1) if p > 0 else np.inf
                    r2 = 1 - np.exp(-l_stat / npheno)
                    vv = np.where(np.isnan(v), np.nanmean(v), v)
                    pve = beta ** 2 * np.var(vv) / np.nanvar(y)
                    ncar = int((v == 2).sum()) if not k.startswith("SNP_") else int((v >= 1).sum())
                    out.write(f"{gene}\t{t}\t{sc}\t{k}\t{','.join(cv) or '-'}\t{npheno}\t{ncar}\t{int(np.isnan(v).sum())}\t{beta:.4g}\t{se:.4g}\t{2*beta:.4g}\t{p:.3g}\t{l_stat:.2f}\t{r2:.4f}\t{pve:.4f}\n")
                out.flush()
            print("done", t, flush=True)


def run_tables(out_dir: Path) -> None:
    """Build Tan1/Tan2 summary tables and figure-data TSVs from LMM outputs."""
    res_dir = out_dir / "results_v5"
    fig_data = out_dir / "figures_v5" / "data"
    fig_data.mkdir(parents=True, exist_ok=True)

    g_df = pd.read_csv(res_dir / "tan_lmm_panicle_all.tsv", sep="\t")
    g_df["tr"] = g_df.trait.str.split("_").str[0]
    g_df["year"] = g_df.trait.str.split("_").str[1]
    calls = pd.read_csv(res_dir / "tan_calls_916.tsv", sep="\t")
    tr_list = [("L", "2025"), ("L", "2021"), ("a", "2025"), ("a", "2021"), ("b", "2025"), ("b", "2021")]

    def get(gene, sc, var, tr, yr, startswith=False):
        s = g_df[(g_df.gene == gene) & (g_df.scenario == sc) & (g_df.tr == tr) & (g_df.year == yr)]
        s = s[s.variable.str.startswith(var)] if startswith else s[s.variable == var]
        return s.iloc[0]

    t1, f1 = [], []
    for gene, pooled in (("Tan1", ("Tan1", "anyLoF")), ("Tan2", ("Tan2", "anyLoF")), ("Tannin", ("Tannin", "tannin_null"))):
        for tr, yr in tr_list:
            p_row = get(pooled[0], "all" if gene != "Tannin" else "tannin", pooled[1], tr, yr)
            if gene == "Tannin":
                c1 = get("Tan1", "all", "SNP_best250kb", tr, yr, True)
                c2 = get("Tan2", "all", "SNP_best250kb", tr, yr, True)
                s_row = c1 if c1.p_lrt <= c2.p_lrt else c2
            else:
                s_row = get(gene, "all", "SNP_best250kb", tr, yr, True)
            s1_row = get("Tan1" if gene != "Tan2" else "Tan2", "all", "SNP_best1Mb", tr, yr, True)
            t1.append(dict(
                gene=gene, trait=tr, year=yr, pooled=pooled[1], n=p_row.n_pheno, carriers=p_row.n_carriers,
                effect_carrier=p_row.carrier_effect_2beta, p_pooled=p_row.p_lrt, R2_pooled=p_row.R2_LR,
                best_snp_250kb=s_row.variable.split("_", 2)[2], p_snp=s_row.p_lrt, R2_snp=s_row.R2_LR,
                R2_ratio=round(p_row.R2_LR / s_row.R2_LR, 2) if s_row.R2_LR > 0 else np.nan,
                best_snp_1Mb=s1_row.variable.split("_", 2)[2], p_snp_1Mb=s1_row.p_lrt, R2_snp_1Mb=s1_row.R2_LR,
                pooled_below_bonferroni=bool(p_row.p_lrt < 7.8e-9),
            ))
            f1.append(dict(gene=gene, trait=tr, year=yr, model="pooled", label=pooled[1], n_carriers=p_row.n_carriers, R2_LR=p_row.R2_LR, p_lrt=p_row.p_lrt))
            f1.append(dict(gene=gene, trait=tr, year=yr, model="best_snp", label=s_row.variable.split("_", 2)[2], n_carriers=s_row.n_carriers, R2_LR=s_row.R2_LR, p_lrt=s_row.p_lrt))
            singles = (
                [("Tan1", "Tan1_anyLoF"), ("Tan2", "Tan2_anyLoF")] if gene == "Tannin"
                else [(gene, a + "_vsAll") for a in (["tan1-a", "tan1-c", "tan1-b", "tan1-dZL"] if gene == "Tan1"
                                                    else ["tan2-a", "tan2-ex1del415", "tan2-LTR1417", "tan2-b"])]
            )
            for gg, v in singles:
                r = get("Tannin", "tannin", v, tr, yr) if gene == "Tannin" else get(gg, "all", v, tr, yr)
                f1.append(dict(gene=gene, trait=tr, year=yr, model="single_allele", label=v.replace("_vsAll", ""), n_carriers=r.n_carriers, R2_LR=r.R2_LR, p_lrt=r.p_lrt))
    pd.DataFrame(t1).to_csv(res_dir / "table1_pooled_vs_snp.tsv", sep="\t", index=False)
    pd.DataFrame(f1).to_csv(fig_data / "fig_T1_pooled_vs_snp.tsv", sep="\t", index=False)

    t2 = []
    for gene, als in (("Tan1", ["tan1-a", "tan1-b", "tan1-c", "tan1-dZL"]), ("Tan2", ["tan2-a", "tan2-b", "tan2-ex1del415", "tan2-LTR1417", "tan2-g"])):
        for a in als:
            for tr, yr in tr_list:
                a_row = get(gene, "all", a + "_vsAll", tr, yr)
                f_df = g_df[(g_df.gene == gene) & (g_df.scenario == f"vsFunc_{a}") & (g_df.tr == tr) & (g_df.year == yr)]
                t2.append(dict(
                    gene=gene, allele=a, trait=tr, year=yr, carriers=a_row.n_carriers,
                    effect_vsAll=a_row.carrier_effect_2beta, p_vsAll=a_row.p_lrt, R2_vsAll=a_row.R2_LR,
                    effect_vsFunc=f_df.carrier_effect_2beta.iloc[0] if len(f_df) else np.nan,
                    p_vsFunc=f_df.p_lrt.iloc[0] if len(f_df) else np.nan,
                    R2_vsFunc=f_df.R2_LR.iloc[0] if len(f_df) else np.nan,
                ))
    pd.DataFrame(t2).to_csv(res_dir / "table2_per_allele.tsv", sep="\t", index=False)

    t3 = []
    for gene, als in (("Tan1", ["tan1-a", "tan1-c", "tan1-b", "tan1-dZL"]), ("Tan2", ["tan2-a", "tan2-ex1del415", "tan2-LTR1417", "tan2-b"])):
        for i, a in enumerate(als, 1):
            for tr, yr in tr_list:
                a_row = get(gene, "all", f"cum{i}_vsAll", tr, yr)
                f_row = get(gene, f"cumFunc{i}", f"cum{i}_vsFunc", tr, yr)
                s_row = get(gene, "all", "SNP_best250kb", tr, yr, True)
                t3.append(dict(
                    gene=gene, step=i, step_label=("+" if i > 1 else "") + a, trait=tr, year=yr,
                    n_carriers=a_row.n_carriers, R2_LR_vsAll=a_row.R2_LR, p_vsAll=a_row.p_lrt,
                    R2_LR_vsFunc=f_row.R2_LR, p_vsFunc=f_row.p_lrt,
                    R2_LR_bestSNP=s_row.R2_LR, p_bestSNP=s_row.p_lrt, bestSNP=s_row.variable.split("_", 2)[2],
                ))
    pd.DataFrame(t3).to_csv(res_dir / "table3_cumulative.tsv", sep="\t", index=False)
    pd.DataFrame(t3).to_csv(fig_data / "fig_T2_cumulative.tsv", sep="\t", index=False)

    t4 = g_df[g_df.gene == "Tannin"][["trait", "scenario", "variable", "covariate_extra", "n_pheno", "n_carriers", "carrier_effect_2beta", "p_lrt", "R2_LR"]]
    t4.to_csv(res_dir / "table4_tannin_genotype.tsv", sep="\t", index=False)

    bl = {
        "2025": pd.read_csv(data_path("blues_v24", "lab", "NE2025_seed_Lab_BLUEs.tsv"), sep="\t"),
        "2021": pd.read_csv(data_path("blues_seed_traits", "NE2021_Lab", "NE2021_seed_Lab_BLUEs.tsv"), sep="\t"),
    }
    cells = []
    c = calls.set_index("line")
    for yr, b in bl.items():
        for line, row in b.set_index("genotype").iterrows():
            if line not in c.index:
                continue
            cells.append(dict(year=yr, line=line, Tan1=c.loc[line, "Tan1_status"], Tan2=c.loc[line, "Tan2_status"],
                              L=row[f"seed_L_NE{yr}"], a=row[f"seed_a_NE{yr}"], b=row[f"seed_b_NE{yr}"]))
    pd.DataFrame(cells).to_csv(fig_data / "fig_T3_tannin_cells.tsv", sep="\t", index=False)
    pd.read_csv(res_dir / "grin_testa_prediction.tsv", sep="\t").to_csv(fig_data / "fig_T3_grin.tsv", sep="\t", index=False)
    print("Wrote Tan1/Tan2 summary tables and figure data to", out_dir)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--step", choices=["all", "lmm", "tables"], default="all")
    parser.add_argument("--outdir", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    if args.step in ("all", "lmm"):
        run_lmm(args.outdir)
    if args.step in ("all", "tables"):
        run_tables(args.outdir)


if __name__ == "__main__":
    main()
