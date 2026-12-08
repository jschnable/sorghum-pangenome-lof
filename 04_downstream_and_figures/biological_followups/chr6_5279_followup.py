#!/usr/bin/env python3
"""Chromosome 6 (52.79 Mb) haplotype, LD, carrier cluster, PAV, SV, and lesion follow-up tests.

Consolidates 10 staged chr6_5279 scripts into a single parameterized CLI:
  - ld_block:       LD block around 6:52,792,553 and gene window r^2
  - carriers:       Carrier kinship clusters, metadata enrichment, drop-cluster sensitivity
  - context:        Conditional & stratified models with Y1, Tan1, Tan2, SbLAC14, race/origin
  - peak_structure: Joint/conditional tests across 52.79, 52.81, 52.88 Mb + conditional scan
  - lesions:        k-mer typing and LMM tests of candidate coding lesions
  - distal:         Proximal vs distal recombinant haplotype decomposition
  - svs:            k-mer typing and LMM tests of ALT-specific SVs
  - pav:            52.79 segment PAV k-mer typing, assembly validation, 3-state LMM tests
  - ins:            Carrier-haplotype insertion typing and conditional LMM tests

Usage:
  python chr6_5279_followup.py [--step all|ld_block|carriers|context|peak_structure|lesions|distal|svs|pav|ins]
"""

from __future__ import annotations

import argparse
import collections
import gc
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2, fisher_exact

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import MA10_METADATA, REF_GFF3_GZ, data_path, ensure_lib_on_path

ensure_lib_on_path()
import lmm_panicle

DEFAULT_WORK = data_path("v5_downstream", "candidate_followup", "chr6_5279")
CHROM = 6


def _align(ids, mat, ids_m, keep):
    pos = {s: i for i, s in enumerate(ids_m)}
    mat = np.asarray(mat, float)
    mat = mat[:, None] if mat.ndim == 1 else mat
    out = mat[[pos[ids[i]] for i in keep]].copy()
    for j in range(out.shape[1]):
        m = np.isnan(out[:, j])
        if m.any():
            out[m, j] = np.nanmean(out[~m, j])
    return out


def test_chr6(trait: str, year: int, x, ids_x, cov=None, cov_ids=None, drop=(), keep=None):
    """PANICLE chr6-LOCO ML LMM with optional extra fixed covariates and subsetting."""
    ids, y, w_mat, k_mat = lmm_panicle.load(f"seed_{trait}_NE{year}", CHROM, drop=tuple(drop))
    sx, dr = set(ids_x), set(drop)
    kk = [
        i for i, s in enumerate(ids)
        if s in sx and s not in dr and (keep is None or s in keep) and (cov_ids is None or s in set(cov_ids))
    ]
    x_mat = _align(ids, x, ids_x, kk)
    ww = w_mat[kk]
    if cov is not None:
        c_mat = _align(ids, cov, cov_ids, kk)
        c_mat = c_mat[:, c_mat.std(0) > 0]
        ww = np.column_stack([ww, c_mat])
    yy, kk_mat = y[kk], k_mat[np.ix_(kk, kk)]
    s_eig, u_eig = np.linalg.eigh(kk_mat)
    s_eig = np.clip(s_eig, 0, None)
    (l0, *_), _ = lmm_panicle.fit(yy, ww, s_eig, u_eig)
    if x_mat[:, 0].std() == 0:
        return len(kk), np.nan, np.nan, np.nan, int((x_mat[:, 0] > 0.5).sum())
    (l1, b, xtx, s2), _ = lmm_panicle.fit(yy, np.column_stack([ww, x_mat]), s_eig, u_eig)
    se = np.sqrt(s2 * np.linalg.inv(xtx)[ww.shape[1], ww.shape[1]])
    return len(kk), b[ww.shape[1]], se, chi2.sf(max(2 * (l1 - l0), 0), x_mat.shape[1]), int((x_mat[:, 0] > 0.5).sum())


def step_ld_block(d_dir: Path) -> None:
    d = np.load(d_dir / "data" / "region.npz")
    g_mat, ids, pos, samples = d["G"], list(d["ids"]), d["pos"], list(d["samples"])
    a, b = g_mat[ids.index("6:52792553:C:T")], g_mat[ids.index("6:52790818:T:C")]
    h_vec = np.full(len(samples), np.nan)
    h_vec[(a == 0) | (b == 0)] = 0
    h_vec[(a == 2) | (b == 2)] = 1
    assert not (((a == 2) & (b == 0)) | ((a == 0) & (b == 2))).any()
    with open(d_dir / "data" / "H_calls.tsv", "w") as o:
        o.write("line\tlead_52792553\tproxy_52790818\tH\n")
        for i, s in enumerate(samples):
            o.write(f"{s}\t{a[i]}\t{b[i]}\t{h_vec[i]}\n")

    gp = collections.defaultdict(dict)
    with gzip.open(d_dir / "data" / "panicle_chr6_51.5_54.5.tsv.gz", "rt") as fh:
        for line in fh:
            t = line.split("\t")
            if t[0] != "trait" and t[12].strip() not in ("", "NA"):
                gp[t[0]][t[2]] = float(t[12])

    r2, dd = np.full(len(ids), np.nan), np.full(len(ids), np.nan)
    for j in range(len(ids)):
        g = g_mat[j]
        m = ~np.isnan(g) & ~np.isnan(h_vec)
        if m.sum() < 50:
            continue
        x, y = g[m], h_vec[m]
        if x.std() == 0:
            continue
        r = np.corrcoef(x, y)[0, 1]
        r2[j], dd[j] = r * r, np.sign(r)

    (d_dir / "results").mkdir(parents=True, exist_ok=True)
    with gzip.open(d_dir / "results" / "ld_with_H.tsv.gz", "wt") as o:
        o.write("id\tpos\tr2_H\tsign\tmiss\tp_a21\tp_a25\tp_L21\tp_L25\tp_b21\tp_b25\n")
        for j, i in enumerate(ids):
            ps_str = "\t".join(f"{gp[t].get(i, np.nan):.3g}" for t in ["seed_a_NE2021", "seed_a_NE2025", "seed_L_NE2021", "seed_L_NE2025", "seed_b_NE2021", "seed_b_NE2025"])
            o.write(f"{i}\t{pos[j]}\t{r2[j]:.3f}\t{dd[j]:.0f}\t{int(np.isnan(g_mat[j]).sum())}\t{ps_str}\n")

    with open(d_dir / "results" / "ld_block_summary.txt", "w") as out:
        for thr in (0.9, 0.8, 0.6, 0.5, 0.3):
            k = np.where(r2 >= thr)[0]
            out.write(f"r2>={thr}: n={len(k)} span {pos[k].min()}-{pos[k].max()}; 5-95% quantile {np.percentile(pos[k], 5):.0f}-{np.percentile(pos[k], 95):.0f}\n")
        for lo in range(52300000, 53400000, 50000):
            k = (pos >= lo) & (pos < lo + 50000)
            out.write(f"{lo}\tnvar {k.sum()}\tmax r2 {np.nanmax(r2[k]) if k.any() else 0:.2f}\tn>=0.8 {(r2[k] >= 0.8).sum()}\tn>=0.5 {(r2[k] >= 0.5).sum()}\n")

    genes = []
    with gzip.open(REF_GFF3_GZ, "rt") as fh:
        for line in fh:
            t = line.split("\t")
            if len(t) > 8 and t[0] == "Chr06" and t[2] == "gene" and int(t[4]) > 52200000 and int(t[3]) < 53400000:
                genes.append((t[8].split("Name=")[1].split(";")[0].strip(), int(t[3]), int(t[4]), t[6]))
    with open(d_dir / "results" / "genes_window_r2.tsv", "w") as o:
        o.write("gene\tstart\tend\tstrand\tdist_to_lead\tn_var\tmax_r2_H\tbest_var\tmin_p_a21_in_gene\n")
        for g, s, e, st in genes:
            k = np.where((pos >= s - 2000) & (pos <= e + 2000))[0]
            mr = np.nanmax(r2[k]) if len(k) and not np.all(np.isnan(r2[k])) else np.nan
            bv = ids[k[np.nanargmax(r2[k])]] if not np.isnan(mr) else "-"
            mp = min([gp["seed_a_NE2021"].get(ids[j], 1) for j in k] or [1])
            dist = 0 if s <= 52792553 <= e else min(abs(s - 52792553), abs(e - 52792553))
            o.write(f"{g}\t{s}\t{e}\t{st}\t{dist}\t{len(k)}\t{mr:.2f}\t{bv}\t{mp:.2g}\n")


def step_carriers(d_dir: Path) -> None:
    nov_data = data_path("v4_downstream", "literature", "novelty", "data")
    fam = [l.split()[1] for l in open(nov_data / "maf05.fam")]
    k_df = pd.DataFrame(np.loadtxt(nov_data / "kin916.cXX.txt"), index=fam, columns=fam)
    h_df = pd.read_csv(d_dir / "data" / "H_calls.tsv", sep="\t", index_col=0)
    sd = pd.read_csv(data_path("Supplementary_Data_2_accessions_phenotypes_PCs_v5.csv"), dtype=str, keep_default_na=False)
    sd = sd[sd.in_v4_916 == "True"].set_index("vcf_sample_id") if "True" in set(sd.in_v4_916) else sd.set_index("vcf_sample_id")
    race = pd.read_csv(MA10_METADATA, dtype=str, keep_default_na=False).drop_duplicates("Genotype").set_index("Genotype")
    cols = ["accession", "seed_L_NE2021_BLUE", "seed_a_NE2021_BLUE", "seed_b_NE2021_BLUE", "seed_L_NE2025_BLUE", "seed_a_NE2025_BLUE",
            "seed_b_NE2025_BLUE", "Y1_allele_class", "Y1_anyLoF", "SbLAC14_anyLoF", "Tan1_status", "Tan2_status"]
    t_df = h_df.join(sd[cols], how="left").join(race[["Race", "Country", "Regions"]], how="left")
    car = [s for s in fam if h_df.H.get(s) == 1]

    kc = k_df.loc[car, car].values
    n = len(car)
    lab = list(range(n))

    def find(i):
        while lab[i] != i:
            i = lab[i]
        return i

    for i in range(n):
        for j in range(i + 1, n):
            if kc[i, j] >= 0.20:
                lab[find(i)] = find(j)
    cl = {}
    for i in range(n):
        cl.setdefault(find(i), []).append(car[i])
    clusters = sorted(cl.values(), key=len, reverse=True)
    cid = {s: f"C{k + 1}" if len(c) > 1 else "single" for k, c in enumerate(clusters) for s in c}
    t_df["cluster"] = [cid.get(s, "") for s in t_df.index]
    t_df["mean_kin_to_other_carriers"] = [k_df.loc[s, [c for c in car if c != s]].mean() if s in car else np.nan for s in t_df.index]
    t_df.loc[car].sort_values(["cluster", "accession"]).to_csv(d_dir / "results" / "carriers_table.tsv", sep="\t")

    with open(d_dir / "results" / "carrier_clusters.txt", "w") as o:
        off = kc[np.triu_indices(n, 1)]
        allo = k_df.values[np.triu_indices(len(fam), 1)]
        rng = np.random.default_rng(1)
        perm = [k_df.values[np.ix_(r, r)][np.triu_indices(n, 1)].mean() for r in (rng.choice(len(fam), n, replace=False) for _ in range(5000))]
        o.write(f"carriers {n}; mean pairwise kinship {off.mean():.3f} (random sets of {n}: {np.mean(perm):.3f}, 99.9th pct {np.percentile(perm, 99.9):.3f}; perm p < {max(1, (np.array(perm) >= off.mean()).sum()) / 5000:.4f})\n")
        o.write(f"pairs >= 0.2: {(off >= 0.2).sum()} of {len(off)}; panel-wide fraction of pairs >= 0.2: {(allo >= 0.2).mean():.4f}\n")
        for k, c in enumerate(clusters):
            if len(c) >= 2:
                sub = k_df.loc[c, c].values[np.triu_indices(len(c), 1)]
                o.write(f"C{k + 1} n={len(c)} mean kin {sub.mean():.2f}: " + ", ".join(f"{s}({t_df.Race.get(s, '')}/{t_df.Country.get(s, '')}; a21 {t_df.seed_a_NE2021_BLUE.get(s, '')})" for s in c) + "\n")
        o.write("singletons: " + ", ".join(c[0] for c in clusters if len(c) == 1) + "\n")

    rows = []
    non = [s for s in fam if h_df.H.get(s) == 0]
    for col in ["Race", "Country", "Regions", "Y1_allele_class", "Y1_anyLoF", "Tan1_status", "Tan2_status", "SbLAC14_anyLoF"]:
        v = t_df[col].replace("", np.nan)
        for lev in v.dropna().unique():
            a = int((v.loc[car] == lev).sum()); b = int(v.loc[car].notna().sum()) - a
            c = int((v.loc[non] == lev).sum()); d = int(v.loc[non].notna().sum()) - c
            if a + c >= 3:
                orr, p = fisher_exact([[a, b], [c, d]])
                rows.append(dict(variable=col, level=lev, carriers=a, carriers_known=a + b, noncarriers=c, noncarriers_known=c + d, OR=orr, p=p))
    pd.DataFrame(rows).sort_values("p").to_csv(d_dir / "results" / "carrier_enrichment.tsv", sep="\t", index=False, float_format="%.3g")

    ids, x = list(h_df.index), h_df["H"].values
    big = [c for c in clusters if len(c) >= 2]
    drops = {"none": [], **{f"C{k + 1}(n={len(c)})": c for k, c in enumerate(clusters) if len(c) >= 2},
             "all_clusters": [s for c in big for s in c], "keep_one_per_cluster": [s for c in big for s in c[1:]]}
    res = []
    for name, dl in drops.items():
        for t, y in [("a", 2021), ("a", 2025), ("L", 2021), ("L", 2025), ("b", 2021), ("b", 2025)]:
            nn, b, se, p, nc = lmm_panicle.test(f"seed_{t}_NE{y}", x, ids, chrom=6, drop=dl)
            res.append(dict(drop=name, n_dropped=len(dl), trait=f"{t}*{y}", n=nn, n_carriers_pheno=nc, beta=b, se=se, p=p))
            for k in [k for k in lmm_panicle._pipes if k != lmm_panicle.LAB]:
                lmm_panicle._pipes.pop(k)
            gc.collect()
    pd.DataFrame(res).to_csv(d_dir / "results" / "drop_cluster_tests.tsv", sep="\t", index=False, float_format="%.3g")


def step_context(d_dir: Path) -> None:
    h_df = pd.read_csv(d_dir / "data" / "H_calls.tsv", sep="\t", index_col=0)
    ind = pd.read_csv(data_path("v4_lof_calls", "combined", "results", "allele_indicators_916.tsv"), sep="\t", index_col=0)
    tan = pd.read_csv(data_path("v4_downstream", "paper_figures", "section3", "tan1_tan2", "results_v4", "tan_calls_916.tsv"), sep="\t", index_col=0, keep_default_na=False)
    race = pd.read_csv(MA10_METADATA, dtype=str, keep_default_na=False).drop_duplicates("Genotype").set_index("Genotype")
    ids = list(h_df.index)
    f = lambda s, m: s.reindex(ids).map(m).astype(float)
    v_df = pd.DataFrame(index=ids)
    v_df["H"] = h_df.H
    v_df["Y1_LoF"] = ind.y1_anyLoF.reindex(ids).astype(float)
    v_df["Tan1_LoF"] = f(tan.Tan1_status, {"LoF": 1, "functional": 0})
    v_df["Tan2_LoF"] = f(tan.Tan2_status, {"LoF": 1, "functional": 0})
    v_df["LAC14_LoF"] = ind.lac14_anyLoF.reindex(ids).astype(float)
    v_df["tannin"] = ((v_df.Tan1_LoF == 0) & (v_df.Tan2_LoF == 0)).astype(float)
    v_df.loc[v_df.Tan1_LoF.isna() | v_df.Tan2_LoF.isna(), "tannin"] = np.nan
    v_df.loc[(v_df.Tan1_LoF == 1) | (v_df.Tan2_LoF == 1), "tannin"] = 0
    v_df["Guinea"] = race.Race.reindex(ids).map(lambda r: np.nan if pd.isna(r) or r in ("", "nan") else float(r == "Guinea"))
    v_df["Nigeria"] = race.Country.reindex(ids).map(lambda r: np.nan if pd.isna(r) or r in ("", "nan") else float(r == "Nigeria"))
    v_df.to_csv(d_dir / "data" / "context_covariates.tsv", sep="\t")

    tr_list = [("a", 2021), ("a", 2025), ("L", 2021), ("L", 2025), ("b", 2021), ("b", 2025)]
    models = {
        "none": [], "Y1": ["Y1_LoF"], "Tan1+Tan2": ["Tan1_LoF", "Tan2_LoF"], "tannin": ["tannin"],
        "Y1+Tan1+Tan2": ["Y1_LoF", "Tan1_LoF", "Tan2_LoF"],
        "Y1+Tan1+Tan2+LAC14": ["Y1_LoF", "Tan1_LoF", "Tan2_LoF", "LAC14_LoF"],
        "Guinea": ["Guinea"], "Nigeria": ["Nigeria"],
        "Y1+Tan1+Tan2+LAC14+Guinea": ["Y1_LoF", "Tan1_LoF", "Tan2_LoF", "LAC14_LoF", "Guinea"],
    }
    rows = []
    for mn, cv in models.items():
        for t, y in tr_list:
            n, b, se, p, nc = test_chr6(t, y, v_df.H.values, ids, cov=v_df[cv].values if cv else None, cov_ids=ids if cv else None)
            rows.append(dict(covariates=mn, trait=f"{t}*{y}", n=n, n_carriers=nc, beta=b, se=se, p=p))
    pd.DataFrame(rows).to_csv(d_dir / "results" / "context_conditional.tsv", sep="\t", index=False, float_format="%.3g")

    rows = []
    for st in ["Y1_LoF", "tannin", "Tan2_LoF"]:
        for lev in (0, 1):
            keep = set(v_df.index[v_df[st] == lev])
            for t, y in tr_list:
                n, b, se, p, nc = test_chr6(t, y, v_df.H.values, ids, keep=keep)
                rows.append(dict(stratum=f"{st}={lev}", trait=f"{t}*{y}", n=n, n_carriers=nc, beta=b, se=se, p=p))
        inter = (v_df.H * v_df[st]).values
        for t, y in tr_list:
            n, b, se, p, nc = test_chr6(t, y, inter, ids, cov=v_df[["H", st]].values, cov_ids=ids)
            rows.append(dict(stratum=f"H x {st} (interaction)", trait=f"{t}*{y}", n=n, n_carriers=nc, beta=b, se=se, p=p))
    pd.DataFrame(rows).to_csv(d_dir / "results" / "context_stratified.tsv", sep="\t", index=False, float_format="%.3g")

    sd = pd.read_csv(data_path("Supplementary_Data_2_accessions_phenotypes_PCs_v5.csv"), dtype=str, keep_default_na=False).set_index("vcf_sample_id")
    rows = []
    for st in ["Y1_LoF", "tannin"]:
        for lev in (0, 1):
            for h in (0, 1):
                ss = v_df.index[(v_df[st] == lev) & (v_df.H == h)]
                r = dict(stratum=f"{st}={lev}", H=h, n=len(ss))
                for c in ["seed_L_NE2021_BLUE", "seed_a_NE2021_BLUE", "seed_b_NE2021_BLUE", "seed_L_NE2025_BLUE", "seed_a_NE2025_BLUE", "seed_b_NE2025_BLUE"]:
                    r[c.replace("_BLUE", "").replace("seed_", "")] = pd.to_numeric(sd.loc[ss, c], errors="coerce").median()
                rows.append(r)
    pd.DataFrame(rows).to_csv(d_dir / "results" / "context_medians.tsv", sep="\t", index=False, float_format="%.2f")


def step_peak_structure(d_dir: Path) -> None:
    d = np.load(d_dir / "data" / "region.npz")
    g_mat, ids, pos, samples = d["G"], list(d["ids"]), d["pos"], list(d["samples"])
    h_vec = pd.read_csv(d_dir / "data" / "H_calls.tsv", sep="\t", index_col=0)["H"].reindex(samples).values
    mk = {k: g_mat[ids.index(k)] / 2 for k in ["6:52808866:G:A", "6:52876228:G:GA", "6:52792553:C:T"]}
    tr_list = [("a", 2021), ("a", 2025), ("L", 2021), ("L", 2025), ("b", 2025)]
    tests = [
        ("H", h_vec, None), ("52808866", mk["6:52808866:G:A"], None), ("52876228", mk["6:52876228:G:GA"], None),
        ("H | 52808866", h_vec, mk["6:52808866:G:A"]), ("52808866 | H", mk["6:52808866:G:A"], h_vec),
        ("H | 52876228", h_vec, mk["6:52876228:G:GA"]), ("52876228 | H", mk["6:52876228:G:GA"], h_vec),
    ]
    rows = []
    for name, x, c in tests:
        for t, y in tr_list:
            n, b, se, p, _ = test_chr6(t, y, x, samples, cov=c, cov_ids=samples if c is not None else None)
            rows.append(dict(test=name, trait=f"{t}*{y}", n=n, beta=b, se=se, p=p))
    pd.DataFrame(rows).to_csv(d_dir / "results" / "peak_structure.tsv", sep="\t", index=False, float_format="%.3g")

    sel = np.where((pos >= 52500000) & (pos <= 53100000))[0]
    with gzip.open(d_dir / "results" / "cond_scan_given_H.tsv.gz", "wt") as out:
        out.write("id\tpos\ttrait\tbeta\tp_given_H\n")
        for j in sel:
            g = g_mat[j] / 2
            if np.nansum(g > 0.5) < 10 or np.nansum(g < 0.5) < 10:
                continue
            for t, y in [("a", 2021), ("a", 2025), ("L", 2021)]:
                _, b, _, p, _ = test_chr6(t, y, g, samples, cov=h_vec, cov_ids=samples)
                out.write(f"{ids[j]}\t{pos[j]}\t{t}*{y}\t{b:.3g}\t{p:.3g}\n")


def step_lesions(d_dir: Path) -> None:
    p_df = pd.read_csv(d_dir / "kmer" / "kmer_presence.tsv", sep="\t", dtype={"presence": str})
    samples = [l.strip() for l in open(d_dir / "kmer" / "kmer_presence.tsv.names") if l.strip()]
    p_df = p_df[p_df.in_table == 1]
    mat = np.array([[c == "1" for c in s] for s in p_df.presence], bool)
    calls = pd.DataFrame(index=samples)
    for grp in p_df.group.unique():
        g = p_df.group.values == grp
        a, r = mat[g & (p_df.allele.values == "ALT")], mat[g & (p_df.allele.values == "REF")]
        if grp.startswith("L:"):
            if len(a) == 0:
                continue
            fa, fr = a.mean(0), (r.mean(0) if len(r) else np.zeros(len(samples)))
            c = np.full(len(samples), np.nan)
            c[(fa >= 0.5) & (fr < 0.5)] = 1; c[(fa < 0.2) & (fr >= 0.5)] = 0
            calls[grp[2:]] = c; calls[grp[2:] + "_fracALT"] = fa; calls[grp[2:] + "_fracREF"] = fr
        elif grp.startswith("TAG"):
            t = mat[g].mean(0)
            c = np.full(len(samples), np.nan)
            c[t >= 0.5] = 1; c[t <= 0.1] = 0
            calls["H_tag"] = c; calls["H_tag_frac"] = t
        elif grp == "LEAD":
            calls["lead_kmer"] = mat[g][0].astype(float)
    h_df = pd.read_csv(d_dir / "data" / "H_calls.tsv", sep="\t", index_col=0)["H"]
    calls["H_vcf"] = h_df.reindex(samples)
    calls["H_best"] = calls.H_vcf.fillna(calls.H_tag)
    calls.to_csv(d_dir / "data" / "lesion_calls_916.tsv", sep="\t", float_format="%.3g")

    with open(d_dir / "results" / "H_vs_tag_calls.txt", "w") as o:
        o.write(pd.crosstab(calls.H_vcf.fillna(-1), calls.H_tag.fillna(-1)).to_string() + "\n")
        o.write("lead k-mer vs H_vcf\n" + pd.crosstab(calls.H_vcf.fillna(-1), calls.lead_kmer).to_string() + "\n")
        o.write(f"H_best carriers {int((calls.H_best == 1).sum())}, non {int((calls.H_best == 0).sum())}, NA {int(calls.H_best.isna().sum())}\n")

    les = [c for c in calls.columns if "@" in c and not c.endswith(("_fracALT", "_fracREF"))]
    gene_of = {
        "PI554646_del1@52787795": "Sobic.006G153700 (NIT4) frameshift",
        "del1@52793661": "Sobic.006G153900 frameshift (stop 79 aa)",
        "ins8@52641696": "Sobic.006G151600 C-terminal frameshift (on 4/5 ALT assemblies)",
    }
    tr_list = [("a", 2021), ("a", 2025), ("L", 2021), ("L", 2025), ("b", 2021), ("b", 2025)]
    rows, h = [], calls.H_best.values
    for c in les:
        x = calls[c].values
        for t, y in tr_list:
            n, b, se, p, nc = test_chr6(t, y, x, samples)
            rows.append(dict(test=f"{c} alone", what=gene_of.get(c, ""), trait=f"{t}*{y}", n=n, n_carriers=nc, beta=b, se=se, p=p))
            n, b, se, p, nc = test_chr6(t, y, x, samples, cov=h, cov_ids=samples)
            rows.append(dict(test=f"{c} | H", what=gene_of.get(c, ""), trait=f"{t}*{y}", n=n, n_carriers=nc, beta=b, se=se, p=p))
            n, b, se, p, nc = test_chr6(t, y, h, samples, cov=x, cov_ids=samples)
            rows.append(dict(test=f"H | {c}", what="", trait=f"{t}*{y}", n=n, n_carriers=nc, beta=b, se=se, p=p))
    for t, y in tr_list:
        n, b, se, p, nc = test_chr6(t, y, h, samples)
        rows.append(dict(test="H_best (VCF, tag-filled)", what="", trait=f"{t}*{y}", n=n, n_carriers=nc, beta=b, se=se, p=p))
    pd.DataFrame(rows).to_csv(d_dir / "results" / "lesion_tests.tsv", sep="\t", index=False, float_format="%.3g")


def step_distal(d_dir: Path) -> None:
    d = np.load(d_dir / "data" / "region.npz")
    g_mat, ids, samples = d["G"], list(d["ids"]), list(d["samples"])
    h = pd.read_csv(d_dir / "data" / "lesion_calls_916.tsv", sep="\t", index_col=0).H_best.reindex(samples).values
    m08, m76 = g_mat[ids.index("6:52808866:G:A")] / 2, g_mat[ids.index("6:52876228:G:GA")] / 2
    rec, full = ((h == 1) & (m08 == 0)).astype(float), ((h == 1) & (m08 == 1)).astype(float)
    tr_list = [("a", 2021), ("a", 2025), ("L", 2021), ("L", 2025), ("b", 2025)]
    rows = []
    for name, x, cov in [
        ("full-haplotype carriers (H & 52808866 ALT)", full, None),
        ("recombinant carriers (H, 52808866 REF)", rec, None),
        ("recombinant carriers | full", rec, full),
        ("52808866 | 52876228", m08, m76),
        ("52876228 | 52808866", m76, m08),
        ("52876228 | 52808866 + H", m76, np.column_stack([m08, h])),
    ]:
        for t, y in tr_list:
            n, b, se, p, nc = test_chr6(t, y, x, samples, cov=cov, cov_ids=samples if cov is not None else None)
            rows.append(dict(test=name, trait=f"{t}*{y}", n=n, n_carriers=nc, beta=b, se=se, p=p))
    pd.DataFrame(rows).to_csv(d_dir / "results" / "distal_vs_proximal.tsv", sep="\t", index=False, float_format="%.3g")

    mk = [
        "6:52707018:C:G", "6:52747050:A:G", "6:52783689:G:A", "6:52789392:C:T", "6:52790818:T:C",
        "6:52792553:C:T", "6:52796046:C:G", "6:52806809:C:T", "6:52808779:C:G", "6:52808866:G:A",
        "6:52809343:G:T", "6:52832661:C:A", "6:52844056:C:T", "6:52876228:G:GA", "6:52893722:G:A",
    ]
    sd = pd.read_csv(data_path("Supplementary_Data_2_accessions_phenotypes_PCs_v5.csv"), dtype=str, keep_default_na=False).set_index("vcf_sample_id")
    car = [s for s, hv in zip(samples, h) if hv == 1]
    code = {0: "0", 1: "h", 2: "2"}
    t_df = pd.DataFrame({"string": ["".join(code.get(g_mat[ids.index(k)][samples.index(s)], ".") for k in mk) for s in car]}, index=car)
    for c in ["seed_a_NE2021_BLUE", "seed_a_NE2025_BLUE", "seed_L_NE2021_BLUE", "Y1_allele_class"]:
        t_df[c] = sd.loc[car, c]
    t_df["class"] = ["recombinant" if rec[samples.index(s)] else ("full" if full[samples.index(s)] else "NA@52808866") for s in car]
    t_df.sort_values(["class", "string"]).to_csv(d_dir / "results" / "H_carriers_marker_strings.tsv", sep="\t")


def step_svs(d_dir: Path) -> None:
    p_df = pd.read_csv(d_dir / "kmer" / "kmer_presence_sv.tsv", sep="\t", dtype={"presence": str})
    p_df = p_df[p_df.in_table == 1]
    samples = [l.strip() for l in open(d_dir / "kmer" / "kmer_presence_sv.tsv.names") if l.strip()]
    mat = np.array([[c == "1" for c in s] for s in p_df.presence], bool)
    c_df = pd.read_csv(d_dir / "data" / "lesion_calls_916.tsv", sep="\t", index_col=0).reindex(samples)
    out = pd.DataFrame(index=samples)
    out["H_best"] = c_df.H_best
    for grp in p_df.group.unique():
        g = p_df.group.values == grp
        a, r = mat[g & (p_df.allele.values == "ALT")].mean(0), mat[g & (p_df.allele.values == "REF")].mean(0)
        c = np.full(len(samples), np.nan)
        c[(a >= 0.5) & (r < 0.5)] = 1; c[(a < 0.2) & (r >= 0.5)] = 0
        out[grp[2:]] = c; out[grp[2:] + "_fracALT"] = a; out[grp[2:] + "_fracREF"] = r
    out.to_csv(d_dir / "data" / "sv_calls_916.tsv", sep="\t", float_format="%.3g")

    tr_list = [("a", 2021), ("a", 2025), ("L", 2021), ("L", 2025), ("b", 2025)]
    rows, h = [], out.H_best.values
    for sv in [c for c in out.columns if "@" in c and "frac" not in c]:
        x = out[sv].values
        for nm, xx, cv in [(f"{sv} alone", x, None), (f"{sv} | H", x, h), (f"H | {sv}", h, x)]:
            for t, y in tr_list:
                n, b, se, p, nc = test_chr6(t, y, xx, samples, cov=cv, cov_ids=samples if cv is not None else None)
                rows.append(dict(test=nm, trait=f"{t}*{y}", n=n, n_carriers=nc, beta=b, se=se, p=p))
    pd.DataFrame(rows).to_csv(d_dir / "results" / "sv_tests.tsv", sep="\t", index=False, float_format="%.3g")


def step_pav(d_dir: Path) -> None:
    p_df = pd.read_csv(d_dir / "kmer" / "pav_presence.tsv", sep="\t", dtype={"presence": str})
    p_df = p_df[p_df.in_table == 1]
    samples = [l.strip() for l in open(d_dir / "kmer" / "pav_presence.tsv.names") if l.strip()]
    mat = np.array([[c == "1" for c in s] for s in p_df.presence], bool)
    g, kk = p_df.group.values, p_df.kmer.values
    pres_rows = ((g == "PRES_LJ") | (g == "PRES_RJ")) & (p_df.n_pres_asm.values >= 60)
    a235 = (g == "ABS_J") & np.array(["GTCAGTTAAC" in k for k in kk])
    a231 = (g == "ABS_J") & np.array(["GTCAGTAAAC" in k for k in kk])
    fp, fa = mat[pres_rows].mean(0), np.maximum(mat[a235].mean(0), mat[a231].mean(0))
    call = np.full(len(samples), np.nan)
    call[(fp >= 0.5) & (fa < 0.2)] = 1; call[(fa >= 0.5) & (fp < 0.2)] = 0
    c_df = pd.DataFrame({"frac_present_kmers": fp, "frac_absent_junction": fa, "PAV_present": call}, index=samples)
    c_df["n_pres_kmers"] = int(pres_rows.sum()); c_df["n_abs_kmers"] = int((a235 | a231).sum())
    l_df = pd.read_csv(d_dir / "data" / "lesion_calls_916.tsv", sep="\t", index_col=0).reindex(samples)
    c_df["H"] = l_df.H_best
    d = np.load(d_dir / "data" / "region.npz")
    g_mat, ids, samp = d["G"], list(d["ids"]), list(d["samples"])
    lead = g_mat[ids.index("6:52792553:C:T")][[samp.index(s) for s in samples]]
    miss3 = np.isnan(np.vstack([g_mat[ids.index(k)][[samp.index(s) for s in samples]] for k in ["6:52792525:C:T", "6:52792553:C:T", "6:52792568:T:C"]])).all(0)
    c_df["lead_gt"] = lead; c_df["vcf_missing_all3"] = miss3
    c_df["state3"] = np.where(c_df.PAV_present == 0, "absent", np.where(c_df.PAV_present == 1, np.where(c_df.H == 1, "present_H", np.where(c_df.H == 0, "present_nonH", "NA")), "NA"))
    c_df.to_csv(d_dir / "data" / "pav_calls_916.tsv", sep="\t", float_format="%.3g")

    t_df = pd.read_csv(d_dir / "q1" / "segment_classes.tsv", sep="\t", keep_default_na=False).set_index("assembly")
    v = c_df.join(t_df[["seg"]], how="inner")
    with open(d_dir / "results" / "q1_pav_validation.txt", "w") as o:
        o.write(f"k-mers in table: present-allele {int(pres_rows.sum())}, absent-junction {int((a235 | a231).sum())} (del235 bg {int(a235.sum())}, del231 bg {int(a231.sum())})\n")
        o.write("calls: " + c_df.PAV_present.value_counts(dropna=False).to_string() + "\n\n")
        o.write("assembly class (rows) vs k-mer call of the same-named panel line (cols)\n" + pd.crosstab(v.seg, v.PAV_present.fillna(-1)).to_string() + "\n\n")
        o.write("VCF: all 3 lead SNPs missing (rows) vs PAV call (cols)\n" + pd.crosstab(c_df.vcf_missing_all3, c_df.PAV_present.fillna(-1)).to_string() + "\n\n")
        o.write("lead genotype (rows; NaN=missing) vs PAV call\n" + pd.crosstab(c_df.lead_gt.fillna(-1), c_df.PAV_present.fillna(-1)).to_string() + "\n\n")
        o.write("state3 counts\n" + c_df.state3.value_counts().to_string() + "\n")
        mism = v[(v.seg.isin(["present", "del231", "del235"])) & (v.PAV_present.notna()) & ((v.seg == "present") != (v.PAV_present == 1))]
        o.write("\nmismatches: " + ", ".join(f"{s}({r.seg}; fp {r.frac_present_kmers:.2f}, fa {r.frac_absent_junction:.2f})" for s, r in mism.iterrows()) + "\n")

    tr_list = [("a", 2021), ("a", 2025), ("L", 2021), ("L", 2025), ("b", 2021), ("b", 2025)]
    pav, h = c_df.PAV_present.values, c_df.H.values
    ph_ind = (c_df.state3 == "present_H").astype(float).values
    pn_ind = (c_df.state3 == "present_nonH").astype(float).values
    na3 = (c_df.state3 == "NA").values
    ph_ind[na3] = np.nan; pn_ind[na3] = np.nan
    lead0 = np.where(c_df.PAV_present.values == 0, 0, lead / 2)
    rows = []
    for name, x, cov, keep in [
        ("PAV present (alone)", pav, None, None), ("PAV | H", pav, h, None), ("H | PAV", h, pav, None),
        ("3-state: present_nonH vs absent | present_H", pn_ind, ph_ind, None),
        ("3-state: present_H vs absent | present_nonH", ph_ind, pn_ind, None),
        ("3-state joint (2 df)", np.column_stack([pn_ind, ph_ind]), None, None),
        ("present_nonH vs absent (H carriers dropped)", pn_ind, None, set(np.array(samples)[c_df.state3.isin(["absent", "present_nonH"]).values])),
        ("lead 52792553 VCF, mean-imputed (as GEMMA)", lead / 2, None, None),
        ("lead 52792553, PAV-absent lines coded REF", lead0, None, None),
        ("H (reference)", h, None, None),
    ]:
        for t, y in tr_list:
            n, b, se, p, nc = test_chr6(t, y, x, samples, cov=cov, cov_ids=samples if cov is not None else None, keep=keep)
            rows.append(dict(test=name, trait=f"{t}*{y}", n=n, n_x1=nc, beta=b, se=se, p=p))
    pd.DataFrame(rows).to_csv(d_dir / "results" / "q1_pav_tests.tsv", sep="\t", index=False, float_format="%.3g")


def step_ins(d_dir: Path) -> None:
    p_df = pd.read_csv(d_dir / "kmer" / "q2_ins_presence.tsv", sep="\t", dtype={"presence": str})
    p_df = p_df[p_df.in_table == 1]
    samples = [l.strip() for l in open(d_dir / "kmer" / "q2_ins_presence.tsv.names") if l.strip()]
    h = pd.read_csv(d_dir / "data" / "lesion_calls_916.tsv", sep="\t", index_col=0).H_best.reindex(samples)
    out = pd.DataFrame(index=samples); out["H"] = h
    for grp in p_df.group.unique():
        sub = p_df[(p_df.group == grp) & (p_df.allele == "ALT") & (p_df.n_lines_present.between(5, 600))]
        if len(sub) < 3:
            continue
        mat = np.array([[c == "1" for c in s] for s in sub.presence], float)
        ref = mat[np.argsort(mat.sum(1))[len(mat) // 2]]
        keep = np.array([np.corrcoef(r, ref)[0, 1] >= 0.8 if r.std() > 0 else False for r in mat])
        f = mat[keep].mean(0)
        c = np.full(len(samples), np.nan)
        c[f >= 0.5] = 1; c[f <= 0.1] = 0
        out[grp[2:]] = c
    out.to_csv(d_dir / "data" / "q2_ins_calls_916.tsv", sep="\t")

    tr_list = [("a", 2021), ("a", 2025), ("L", 2021), ("L", 2025)]
    rows = []
    for nm in [c for c in out.columns if c != "H"]:
        x = out[nm].values
        for lab, xx, cv in [(f"{nm} alone", x, None), (f"{nm} | H", x, out.H.values), (f"H | {nm}", out.H.values, x)]:
            for t, y in tr_list:
                n, b, se, p, nc = test_chr6(t, y, xx, samples, cov=cv, cov_ids=samples if cv is not None else None)
                rows.append(dict(test=lab, trait=f"{t}*{y}", n=n, n_x1=nc, beta=b, se=se, p=p))
    pd.DataFrame(rows).to_csv(d_dir / "results" / "q2_ins_tests.tsv", sep="\t", index=False, float_format="%.3g")


STEPS = {
    "ld_block": step_ld_block,
    "carriers": step_carriers,
    "context": step_context,
    "peak_structure": step_peak_structure,
    "lesions": step_lesions,
    "distal": step_distal,
    "svs": step_svs,
    "pav": step_pav,
    "ins": step_ins,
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
