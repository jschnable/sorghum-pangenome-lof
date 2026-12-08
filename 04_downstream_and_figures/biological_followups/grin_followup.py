#!/usr/bin/env python3
"""GRIN seed descriptor assembly, PANICLE LMM tests, follow-ups, and plot-data export.

Consolidates:
  - build_table: Build 916-line GRIN descriptor + genotype + Lab BLUE table
  - build_model: Build PANICLE VanRaden K_full / K_LOCO + 5 PCs cohort model
  - stats:       Fisher, PC-logistic, and PANICLE LMM genotype vs descriptor & BLUE tests
  - followup:    Stratified LAC14 x Y1, genotype x testa, and chr2 x mesocarp follow-ups
  - plot_data:   Export compact TSVs for grin_descriptors.pdf

Usage:
  python grin_followup.py [--step all|build_table|build_model|stats|followup|plot_data]
"""

from __future__ import annotations

import argparse
from functools import lru_cache
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.proportion import proportion_confint

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path, ensure_lib_on_path

ensure_lib_on_path()
from lmm_panicle import lmm_lrt, save_cohort_model

DEFAULT_WORK = data_path("v5_downstream", "candidate_followup", "grin_descriptors")
PC = [f"gPC{i}" for i in range(1, 6)]
CHROM = {
    "Y1_LoF": 1, "chr2_dark_hom": 2, "Tan2_fs_8022887": 2,
    "LAC14_anyLoF": 4, "LAC14_effective_LoF": 4, "LAC14_Q216": 4, "LAC14_otherLoF": 4,
    "Tan1_best_marker": 4, "Tan1_64848274_GT": 4,
}


@lru_cache
def _model_array(model_npz: str, key: str):
    with np.load(model_npz) as model:
        return model[key]


def _pcs(work_dir: Path) -> pd.DataFrame:
    npz = str(work_dir / "data" / "panicle_model.npz")
    return pd.DataFrame(_model_array(npz, "pcs"), index=_model_array(npz, "ids"), columns=PC)


def _kinship(work_dir: Path, lines, focal=None):
    npz = str(work_dir / "data" / "panicle_model.npz")
    key = "K_full" if focal is None else f"K_{CHROM[focal]}"
    rows = pd.Index(_model_array(npz, "ids")).get_indexer(lines)
    if (rows < 0).any():
        raise ValueError("GRIN test contains lines outside the PANICLE cohort")
    return _model_array(npz, key)[np.ix_(rows, rows)]


def step_build_table(work_dir: Path) -> None:
    obs = pd.read_csv(work_dir / "data" / "grin_observations_long.tsv", sep="\t", dtype=str)
    pp = pd.read_csv(data_path("v4_downstream", "paper_figures", "section3", "origins", "results", "passport_916.tsv"), sep="\t", dtype=str)
    ind = pd.read_csv(data_path("v4_downstream", "paper_figures", "section3", "results_v4", "allele_indicators_916.tsv"), sep="\t")
    desc = {
        "Testa": "testa", "Mesocarp": "mesocarp", "Pericarp Color": "pericarp_color",
        "Kernel Color": "kernel_color", "Glume Color": "glume_color",
        "Endosperm Color": "endosperm_color", "Grain Weathering": "grain_weathering",
    }
    drop_vals = {"Segregating", "Mixed"}
    obs = obs[obs.descriptor.isin(desc)].copy()
    obs["val"] = obs.value.str.split(" - ", n=1).str[1]

    def consensus(acc):
        out = {}
        s = obs[obs.accession == acc]
        for d, col in desc.items():
            v = s.loc[s.descriptor == d, "val"].dropna().unique()
            if len(v):
                out[col] = v[0] if len(v) == 1 else "conflict"
                out[col + "_nstudies"] = int((s.descriptor == d).sum())
        return out

    rows = []
    for _, r in pp.iterrows():
        own = r.grin_accession if isinstance(r.grin_accession, str) else r.sc_grin_converted
        pre = r.grin_preconverted_accession if isinstance(r.grin_preconverted_accession, str) else r.sc_grin_preconverted
        co = consensus(own) if isinstance(own, str) else {}
        cp = consensus(pre) if isinstance(pre, str) else {}
        rec = {"line": r.line, "grin_own": own, "grin_precon": pre}
        for col in desc.values():
            a, b = co.get(col), cp.get(col)
            if a is not None:
                rec[col], rec[col + "_src"] = a, "G"
            elif b is not None:
                rec[col], rec[col + "_src"] = b, "Gp"
            else:
                rec[col], rec[col + "_src"] = np.nan, ""
            rec[col + "_own_vs_precon"] = f"{a}|{b}" if (a is not None and b is not None) else ""
        rows.append(rec)

    t = pd.DataFrame(rows)
    for col in desc.values():
        t[col + "_clean"] = t[col].where(~t[col].isin(drop_vals | {"conflict"}))
    t["testa_present"] = t.testa_clean.map({"Yes": 1, "No": 0})
    t["mesocarp_thick"] = t.mesocarp_clean.map({"Thick": 1, "Thin": 0})
    t["pericarp_red"] = t.pericarp_color_clean.map({"Red": 1, "White": 0, "Lemon yellow": 0})
    t["pericarp_white"] = t.pericarp_color_clean.map({"Red": 0, "White": 1, "Lemon yellow": 0})
    t["kernel_brown"] = t.kernel_color_clean.map({"Brown": 1, "White": 0, "Yellow": 0, "Red": 0, "Buff": 0})
    t["kernel_white"] = t.kernel_color_clean.map({"Brown": 0, "White": 1, "Yellow": 0, "Red": 0, "Buff": 0})

    t = t.merge(ind, on="line", how="left")
    samples = (work_dir / "data" / "vcf_samples.txt").read_text().split()
    g = pd.read_csv(work_dir / "data" / "geno_targets.tsv", sep="\t", header=None, dtype=str)
    g.columns = ["chr", "pos", "ref", "alt"] + samples
    g["id"] = g.chr + ":" + g.pos + ":" + g.ref + ":" + g.alt
    code = {"0/0": 0, "1/1": 2, "0/1": 1, "1/0": 1, "0|0": 0, "1|1": 2, "0|1": 1, "1|0": 1}
    gd = g.set_index("id")[samples].T.apply(lambda c: c.map(code))
    gd.index.name = "line"
    gd.reset_index().to_csv(work_dir / "data" / "geno_targets_dosage.tsv", sep="\t", index=False)
    t["chr2_lead_dosage"] = t.line.map(gd["2:58919706:G:C"])
    t["chr2_dark"] = t.chr2_lead_dosage.map({0: 0, 2: 1})
    t["tan2_fs_8022887"] = t.line.map(gd["2:8022887:G:GCCCTC"]).map({0: 0, 2: 1})
    for rel in (
        ("blues_v24", "lab", "NE2025_seed_Lab_BLUEs.tsv"),
        ("blues_seed_traits", "NE2021_Lab", "NE2021_seed_Lab_BLUEs.tsv"),
    ):
        b = pd.read_csv(data_path(*rel), sep="\t").rename(columns={"genotype": "line"})
        t = t.merge(b, on="line", how="left")
    t.to_csv(work_dir / "data" / "line_descriptors_genotypes.tsv", sep="\t", index=False)


def step_build_model(work_dir: Path) -> None:
    lines = pd.read_csv(work_dir / "data" / "line_descriptors_genotypes.tsv", sep="\t", usecols=["line"])
    cohort = work_dir / "data" / "panicle_cohort.tsv"
    lines.rename(columns={"line": "genotype"}).assign(cohort=1).to_csv(cohort, sep="\t", index=False)
    save_cohort_model(cohort, work_dir / "data" / "panicle_model.npz")


def step_stats(work_dir: Path) -> None:
    warnings.filterwarnings("ignore")
    (work_dir / "results").mkdir(parents=True, exist_ok=True)
    t = pd.read_csv(work_dir / "data" / "line_descriptors_genotypes.tsv", sep="\t").join(_pcs(work_dir), on="line")
    t["LAC14_anyLoF"] = t.lac14_anyLoF
    t["LAC14_Q216"] = np.where(t.lac14_Q216 == 1, 1, np.where(t.lac14_anyLoF == 0, 0, np.nan))
    t["LAC14_otherLoF"] = np.where((t.lac14_anyLoF == 1) & (t.lac14_Q216 == 0), 1, np.where(t.lac14_anyLoF == 0, 0, np.nan))
    t["LAC14_effective_LoF"] = np.where(t.lac14_Q459 == 1, np.nan, t.lac14_anyLoF)
    t["Y1_LoF"] = np.where(t.y1_anyLoF == 1, 1, np.where(t.y1_class_v2.isin(["intact", "intron2_del"]), 0, np.nan))
    t["chr2_dark_hom"] = t.chr2_dark
    t["Tan2_fs_8022887"] = t.tan2_fs_8022887
    gd = pd.read_csv(work_dir / "data" / "geno_targets_dosage.tsv", sep="\t").set_index("line")

    tan1 = [c for c in gd.columns if c.startswith("4:")]
    scan, s_sub = [], t[t.testa_present.notna()].set_index("line")
    for c in tan1:
        g = gd.loc[s_sub.index, c].map({0: 0, 2: 1})
        ok = g.notna()
        if g[ok].sum() < 5 or (1 - g[ok]).sum() < 5:
            continue
        tab = pd.crosstab(g[ok], s_sub.testa_present[ok]).reindex(index=[0, 1], columns=[0, 1], fill_value=0)
        _, p = stats.fisher_exact(tab.values)
        scan.append([c, int(ok.sum()), int(g[ok].sum()), tab.loc[1, 1], tab.loc[1, 0], tab.loc[0, 1], tab.loc[0, 0], p])
    scan_df = pd.DataFrame(scan, columns=["marker", "n", "n_alt", "alt_testaYes", "alt_testaNo", "ref_testaYes", "ref_testaNo", "p_fisher"]).sort_values("p_fisher")
    scan_df.to_csv(work_dir / "results" / "tan1_window_testa_scan.tsv", sep="\t", index=False)
    t["Tan1_best_marker"] = t.line.map(gd[scan_df.marker.iloc[0]].map({0: 0, 2: 1}))
    t["Tan1_64848274_GT"] = t.line.map(gd["4:64848274:G:T"].map({0: 0, 2: 1}))

    genos = ["LAC14_anyLoF", "LAC14_effective_LoF", "LAC14_Q216", "LAC14_otherLoF", "chr2_dark_hom", "Y1_LoF", "Tan1_best_marker", "Tan1_64848274_GT", "Tan2_fs_8022887"]
    outs = ["testa_present", "mesocarp_thick", "pericarp_red", "pericarp_white", "kernel_brown", "kernel_white"]

    def woolf(a, b, c, d):
        if min(a, b, c, d) == 0:
            a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
        lo = np.log(a * d / (b * c))
        se = np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
        return np.exp(lo), np.exp(lo - 1.96 * se), np.exp(lo + 1.96 * se)

    res = []
    for gname in genos:
        for o in outs:
            s = t[t[gname].notna() & t[o].notna() & t.gPC1.notna()].copy()
            n1, n0 = int((s[gname] == 1).sum()), int((s[gname] == 0).sum())
            if n1 == 0 or n0 == 0:
                continue
            a = int(((s[gname] == 1) & (s[o] == 1)).sum()); b = n1 - a
            c = int(((s[gname] == 0) & (s[o] == 1)).sum()); d = n0 - c
            _, pf = stats.fisher_exact([[a, b], [c, d]])
            orr, lo, hi = woolf(a, b, c, d)
            try:
                m = sm.Logit(s[o].values, sm.add_constant(s[PC + [gname]].values)).fit(disp=0, maxiter=200)
                lb, lp = (np.nan, np.nan) if abs(m.params[-1]) > 10 else (m.params[-1], m.pvalues[-1])
            except Exception:
                lb, lp = np.nan, np.nan
            x_mat = np.column_stack([np.ones(len(s)), s[PC].values, s[gname].values])
            bl, pl, h2 = lmm_lrt(s[o].values.astype(float), x_mat, _kinship(work_dir, s.line, gname))
            res.append(dict(
                genotype=gname, descriptor=o, n=len(s), n_carrier=n1, n_noncarrier=n0,
                carrier_frac_yes=a / n1, noncarrier_frac_yes=c / n0, carrier_yes=a, carrier_no=b, non_yes=c, non_no=d,
                OR=orr, OR_lo=lo, OR_hi=hi, p_fisher=pf, logit_beta_PC=lb, p_logit_PC=lp,
                lmm_diff_K=bl, p_lmm_K=pl, lmm_h2=h2,
            ))
    pd.DataFrame(res).to_csv(work_dir / "results" / "genotype_vs_descriptor_tests.tsv", sep="\t", index=False, float_format="%.4g")

    cnt = []
    for gname in genos:
        for col in ["testa", "mesocarp", "pericarp_color", "kernel_color", "glume_color", "endosperm_color"]:
            ct = pd.crosstab(t[gname].map({1: "carrier", 0: "non-carrier"}).fillna("excluded/NA"), t[col].fillna("no GRIN record"))
            for g_, row in ct.iterrows():
                for lev, v in row.items():
                    cnt.append([gname, col, g_, lev, v])
    pd.DataFrame(cnt, columns=["genotype", "descriptor", "class", "level", "n_lines"]).to_csv(work_dir / "results" / "descriptor_counts_by_class.tsv", sep="\t", index=False)

    br = []
    for o in outs:
        for tr in ["seed_L_NE2025", "seed_a_NE2025", "seed_b_NE2025", "seed_L_NE2021", "seed_a_NE2021", "seed_b_NE2021"]:
            s = t[t[o].notna() & t[tr].notna() & t.gPC1.notna()]
            y1, y0 = s.loc[s[o] == 1, tr], s.loc[s[o] == 0, tr]
            pm = stats.mannwhitneyu(y1, y0).pvalue
            x_mat = np.column_stack([np.ones(len(s)), s[PC].values, s[o].values])
            bl, pl, _ = lmm_lrt(s[tr].values, x_mat, _kinship(work_dir, s.line))
            br.append(dict(descriptor=o, trait=tr, n_yes=len(y1), n_no=len(y0), median_yes=y1.median(), median_no=y0.median(),
                           diff_median=y1.median() - y0.median(), p_mwu=pm, lmm_beta_K=bl, p_lmm_K=pl))
    pd.DataFrame(br).to_csv(work_dir / "results" / "descriptor_vs_blues.tsv", sep="\t", index=False, float_format="%.4g")

    st_rows = []
    for gname, adj in [
        ("LAC14_anyLoF", "testa_present"), ("LAC14_effective_LoF", "testa_present"),
        ("chr2_dark_hom", "mesocarp_thick"), ("chr2_dark_hom", "testa_present"),
        ("LAC14_effective_LoF", "mesocarp_thick"), ("Y1_LoF", "testa_present"),
    ]:
        for tr in ["seed_L_NE2025", "seed_a_NE2025", "seed_L_NE2021", "seed_a_NE2021"]:
            s = t[t[gname].notna() & t[adj].notna() & t[tr].notna() & t.gPC1.notna()]
            ks = _kinship(work_dir, s.line, gname)
            b0, p0, _ = lmm_lrt(s[tr].values, np.column_stack([np.ones(len(s)), s[PC].values, s[gname].values]), ks)
            b1, p1, _ = lmm_lrt(s[tr].values, np.column_stack([np.ones(len(s)), s[PC].values, s[adj].values, s[gname].values]), ks)
            rec = dict(genotype=gname, adjust_for=adj, trait=tr, n=len(s), n_carrier=int(s[gname].sum()),
                       beta_unadj=b0, p_unadj=p0, beta_adj=b1, p_adj=p1)
            for lev in (0, 1):
                ss = s[s[adj] == lev]
                c1, c0 = ss.loc[ss[gname] == 1, tr], ss.loc[ss[gname] == 0, tr]
                rec[f"stratum{lev}_n_carrier"] = len(c1); rec[f"stratum{lev}_n_non"] = len(c0)
                rec[f"stratum{lev}_median_diff"] = c1.median() - c0.median() if len(c1) and len(c0) else np.nan
                rec[f"stratum{lev}_p_mwu"] = stats.mannwhitneyu(c1, c0).pvalue if len(c1) >= 2 and len(c0) >= 2 else np.nan
            st_rows.append(rec)
    pd.DataFrame(st_rows).to_csv(work_dir / "results" / "genotype_effect_adjusted_for_descriptor.tsv", sep="\t", index=False, float_format="%.4g")
    t.to_csv(work_dir / "data" / "analysis_table.tsv", sep="\t", index=False)


def step_followup(work_dir: Path) -> None:
    warnings.filterwarnings("ignore")
    t = pd.read_csv(work_dir / "data" / "analysis_table.tsv", sep="\t").drop(columns=PC).join(_pcs(work_dir), on="line").dropna(subset=PC)
    t["tan1_proxy_testa"] = 1 - t.Tan1_64848274_GT

    def lm(s, cols, y, focal=None):
        x_mat = np.column_stack([np.ones(len(s)), s[PC].values] + [s[c].values for c in cols])
        return lmm_lrt(s[y].values.astype(float), x_mat, _kinship(work_dir, s.line, focal))

    out = []
    for y1 in (0, 1):
        for o in ["pericarp_red", "pericarp_white", "kernel_white", "testa_present"]:
            s = t[(t.Y1_LoF == y1) & t.LAC14_effective_LoF.notna() & t[o].notna()]
            a, c = s[s.LAC14_effective_LoF == 1][o], s[s.LAC14_effective_LoF == 0][o]
            if len(a) == 0:
                continue
            orr, p = stats.fisher_exact([[a.sum(), len(a) - a.sum()], [c.sum(), len(c) - c.sum()]])
            b, pl, _ = lm(s, ["LAC14_effective_LoF"], o, "LAC14_effective_LoF")
            out.append(dict(test="LAC14_effLoF within Y1 class", stratum=f"Y1_LoF={y1}", outcome=o,
                            n_carrier=len(a), n_non=len(c), carrier_frac=a.mean(), non_frac=c.mean(), OR=orr, p_fisher=p, lmm_beta=b, p_lmm=pl))
    for g in ["LAC14_effective_LoF", "chr2_dark_hom", "Y1_LoF"]:
        for mod in ["testa_present", "tan1_proxy_testa"]:
            for tr in ["seed_L_NE2025", "seed_a_NE2025", "seed_b_NE2025", "seed_L_NE2021", "seed_a_NE2021", "seed_b_NE2021"]:
                s = t[t[g].notna() & t[mod].notna() & t[tr].notna()].copy()
                s["gxm"] = s[g] * s[mod]
                b_i, p_i, _ = lm(s, [g, mod, "gxm"], tr, g)
                rec = dict(test=f"{g} x {mod}", stratum="all", outcome=tr, n=len(s), interaction_beta=b_i, p_interaction=p_i)
                for lev in (0, 1):
                    ss = s[s[mod] == lev]
                    b, p, _ = lm(ss, [g], tr, g)
                    rec[f"{mod}={lev}_n_carrier"] = int((ss[g] == 1).sum()); rec[f"{mod}={lev}_n_non"] = int((ss[g] == 0).sum())
                    rec[f"{mod}={lev}_median_diff"] = ss.loc[ss[g] == 1, tr].median() - ss.loc[ss[g] == 0, tr].median()
                    rec[f"{mod}={lev}_lmm_beta"] = b; rec[f"{mod}={lev}_p_lmm"] = p
                out.append(rec)
    for tr in ["seed_L_NE2025", "seed_a_NE2025", "seed_L_NE2021", "seed_a_NE2021"]:
        s = t[(t.testa_present == 1) & t.chr2_dark_hom.notna() & t.mesocarp_thick.notna() & t[tr].notna()]
        b_m, p_m, _ = lm(s, ["mesocarp_thick"], tr)
        b_c, p_c, _ = lm(s, ["chr2_dark_hom"], tr, "chr2_dark_hom")
        b_ca, p_ca, _ = lm(s, ["mesocarp_thick", "chr2_dark_hom"], tr, "chr2_dark_hom")
        b_ma, p_ma, _ = lm(s, ["chr2_dark_hom", "mesocarp_thick"], tr, "chr2_dark_hom")
        med = s.groupby(["chr2_dark_hom", "mesocarp_thick"])[tr].agg(["median", "size"])
        out.append(dict(
            test="testa-present lines: chr2 and mesocarp", stratum="testa=1", outcome=tr, n=len(s),
            mesocarp_beta=b_m, p_mesocarp=p_m, mesocarp_beta_adj_chr2=b_ma, p_mesocarp_adj_chr2=p_ma,
            chr2_beta=b_c, p_chr2=p_c, chr2_beta_adj_mesocarp=b_ca, p_chr2_adj_mesocarp=p_ca,
            cells="; ".join(f'dark={int(i[0])},thick={int(i[1])}: n={int(r["size"])} med={r["median"]:.1f}' for i, r in med.iterrows()),
        ))
    pd.DataFrame(out).to_csv(work_dir / "results" / "followup_tests.tsv", sep="\t", index=False, float_format="%.4g")


def step_plot_data(work_dir: Path) -> None:
    t = pd.read_csv(work_dir / "data" / "analysis_table.tsv", sep="\t")
    m = pd.read_csv(work_dir / "results" / "genotype_vs_descriptor_tests.tsv", sep="\t")
    g_spec = [
        ("Tan1_64848274_GT", "Tan1 marker (tan1-type)"), ("Y1_LoF", "Y1 loss of function"),
        ("LAC14_anyLoF", "SbLAC14 knockout"), ("chr2_dark_hom", "chr2 58.92 dark allele"),
    ]
    o_spec = [
        ("testa_present", "Pigmented testa"), ("pericarp_red", "Pericarp red"),
        ("pericarp_white", "Pericarp white"), ("mesocarp_thick", "Thick mesocarp"),
    ]
    rows = []
    for g, gl in g_spec:
        for o, ol in o_spec:
            mm = m[(m.genotype == g) & (m.descriptor == o)].iloc[0]
            for cls, k, n in [("carrier", mm.carrier_yes, mm.n_carrier), ("non-carrier", mm.non_yes, mm.n_noncarrier)]:
                lo, hi = proportion_confint(k, n, method="wilson")
                rows.append(dict(genotype=g, genotype_label=gl, descriptor=o, descriptor_label=ol, cls=cls,
                                 k=int(k), n=int(n), frac=k / n, lo=lo, hi=hi, OR=mm.OR, p_fisher=mm.p_fisher, p_lmm_K=mm.p_lmm_K))
    pd.DataFrame(rows).to_csv(work_dir / "data" / "plot_proportions.tsv", sep="\t", index=False, float_format="%.4g")
    keep = ["line", "LAC14_anyLoF", "chr2_dark_hom", "testa_present", "mesocarp_thick", "seed_L_NE2025", "seed_a_NE2025", "seed_L_NE2021", "seed_a_NE2021"]
    t[t.testa_present.notna()][keep].to_csv(work_dir / "data" / "plot_points_testa.tsv", sep="\t", index=False, float_format="%.3f")
    f = pd.read_csv(work_dir / "results" / "followup_tests.tsv", sep="\t")
    f[f.test.isin(["LAC14_effective_LoF x testa_present", "chr2_dark_hom x testa_present"])].dropna(axis=1, how="all").to_csv(
        work_dir / "data" / "plot_interaction_stats.tsv", sep="\t", index=False, float_format="%.4g"
    )


STEPS = {
    "build_table": step_build_table,
    "build_model": step_build_model,
    "stats": step_stats,
    "followup": step_followup,
    "plot_data": step_plot_data,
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
