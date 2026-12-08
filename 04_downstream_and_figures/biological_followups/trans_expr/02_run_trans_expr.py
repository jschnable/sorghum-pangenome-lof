#!/usr/bin/env python3
"""Run trans-expression scans, gene-set permutations, local-eQTL conditioning, and Y1 conditioning.

Consolidates:
  - scan:       Genome-wide per-gene REML LMM + split-half robustness for an analysis ID
  - setperm:    Signed threshold-free gene-set permutation test (free & stratified)
  - cond_local: Condition primary trans BH hits on top local (+-1 Mb) VCF cis-eQTL SNP
  - y1cond:     Sensitivity scan + set test conditioned on Y1 allele class

Usage:
  python 02_run_trans_expr.py scan <analysis_id> [--n-splits 5]
  python 02_run_trans_expr.py setperm <analysis_id> [--n-perm 10000]
  python 02_run_trans_expr.py cond_local
  python 02_run_trans_expr.py y1cond <analysis_id> [--n-perm 10000]
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import linalg, special, stats
from scipy.cluster.vq import kmeans2

_HERE = Path(__file__).resolve().parent
_REPO_ROOT = _HERE.parents[2]
for p in (str(_REPO_ROOT), str(_HERE)):
    if p not in sys.path:
        sys.path.insert(0, p)

from paths import VCF_916
import transexpr_lib as T


def cmd_scan(aid: str, ns: int) -> None:
    a_cfg, cfg, ds = T.analysis(aid), T.cfg(), "SG2021_leaf"
    os.makedirs(f"{T.W}/results/scan", exist_ok=True)
    os.makedirs(f"{T.W}/results/split", exist_ok=True)
    shared = T.shared()
    li, x, y_mat, cfull, e_data = T.design(aid, ds, 10)
    genes = pd.Index(e_data["genes"])
    pf = e_data["pass_filter"].astype(bool)
    kg = T.kinship(aid, li)
    n0, n1, nh = int((x == 0).sum()), int((x == 1).sum()), int((x == 0.5).sum())
    log = dict(analysis=aid, dataset=ds, n=len(li), n_ref_or_WT=n0, n_het=nh, n_alt_or_LoF=n1, genes_tested=int(pf.sum()))
    if min(n0, n1) < cfg["min_minor_class_n"]:
        log["status"] = "untestable (minor class < %d)" % cfg["min_minor_class_n"]
        with open(f"{T.W}/results/scan/{aid}.log.json", "w") as fh:
            json.dump(log, fh, indent=1)
        return
    epc = cfull[:, 6:]
    log["ePC_r_with_predictor"] = [round(float(np.corrcoef(epc[:, k], x)[0, 1]), 3) for k in range(10)]

    gi = shared["genes"].reindex(genes)
    mid = (gi.start + gi.end) / 2
    dist = np.where(gi.chr.values == float(a_cfg["chr"]), np.abs(mid - a_cfg["pos"]), np.nan)
    out = pd.DataFrame(index=genes)
    out["preferred_name"] = gi.preferred_name.values; out["function"] = gi.function_phrase.values
    out["chr"] = gi.chr.values; out["start"] = gi.start.values; out["end"] = gi.end.values
    out["dist_to_locus_bp"] = dist
    out["cis"] = np.where(np.isnan(dist), False, dist <= cfg["cis_window_bp"])
    out["pass_filter"] = pf; out["mean_tpm"] = e_data["mean_tpm"]
    out["focal"] = genes.isin(a_cfg["focal_genes"])
    out["mean_log2_class0"] = y_mat[x == 0].mean(0); out["mean_log2_class1"] = y_mat[x == 1].mean(0)
    out["n"] = len(li); out["n_class0"] = n0; out["n_het"] = nh; out["n_class1"] = n1

    def run_model(model, yv, cv, kv, xv):
        if model == "ols_pc5":
            x_mat = np.column_stack([xv, cv]); n, p = x_mat.shape
            xtxi = np.linalg.pinv(x_mat.T @ x_mat); b_mat = xtxi @ x_mat.T @ yv; r_mat = yv - x_mat @ b_mat
            se = np.sqrt((r_mat ** 2).sum(0) / (n - p) * xtxi[0, 0])
            return b_mat[0], se, 2 * stats.t.sf(np.abs(b_mat[0] / se), n - p), np.full(yv.shape[1], np.nan)
        return T.lmm(yv, xv, cv, kv)

    for model in ["lmm_e10", "lmm_e0", "lmm_e10_int", "ols_pc5"]:
        k = 10 if model.startswith("lmm_e10") else 0
        yv = T.int_transform(y_mat) if model.endswith("int") else y_mat
        b, se, p, h2 = run_model(model, yv, cfull[:, :6 + k], kg, x)
        q = np.full(len(p), np.nan); q[pf] = T.bh(p[pf])
        out[f"beta_{model}"] = b; out[f"se_{model}"] = se; out[f"p_{model}"] = p; out[f"q_{model}"] = q
        if model.startswith("lmm"):
            out[f"h2_{model}"] = h2
        chi = stats.chi2.isf(p[pf], 1)
        log[f"lambda_{model}"] = round(float(np.median(chi) / stats.chi2.ppf(0.5, 1)), 3)
        log[f"nFDR05_cis_{model}"] = int(((q < 0.05) & out.cis.values).sum())
        log[f"nFDR05_trans_{model}"] = int(((q < 0.05) & ~out.cis.values).sum())

    prim = "lmm_e10"
    out[f"ci95_lo_{prim}"] = out[f"beta_{prim}"] - 1.96 * out[f"se_{prim}"]
    out[f"ci95_hi_{prim}"] = out[f"beta_{prim}"] + 1.96 * out[f"se_{prim}"]
    log["median_se_primary"] = float(np.median(out.loc[pf, f"se_{prim}"]))
    z_gw = stats.norm.isf(0.05 / pf.sum() / 2)
    log["mde_log2_80pct_bonferroni"] = round(float((z_gw + 0.84) * log["median_se_primary"]), 3)
    log["mde_log2_80pct_p05"] = round(float((1.96 + 0.84) * log["median_se_primary"]), 3)

    rng = np.random.default_rng(20261023)
    split_rows, gene_rows = [], []
    focus = np.where(pf & (out[f"p_{prim}"].values < 1e-3))[0]
    for s in range(ns):
        half = np.zeros(len(li), bool)
        for v in np.unique(x):
            w = np.where(x == v)[0]
            half[rng.permutation(w)[:len(w) // 2]] = True
        res = {}
        for h, m in (("A", half), ("B", ~half)):
            ys = y_mat[m]; zs = ys[:, pf]; zs = (zs - zs.mean(0)) / np.where(zs.std(0) > 0, zs.std(0), 1)
            zs -= zs.mean(0)
            evals, evecs = linalg.eigh(zs @ zs.T, subset_by_index=(len(zs) - 10, len(zs) - 1))
            epcs = evecs[:, ::-1] * np.sqrt(np.maximum(evals[::-1], 0))
            cs = np.column_stack([np.ones(m.sum()), shared["pcs"].loc[li[m]].values, epcs])
            b, se, p, _ = T.lmm(ys, x[m], cs, kg[np.ix_(m, m)])
            q = np.full(len(p), np.nan); q[pf] = T.bh(p[pf]); res[h] = (b, p, q)
        ba, pa, qa = res["A"]; bb, pb, qb = res["B"]
        tr = pf & ~out.cis.values
        base = float((np.sign(ba[tr]) == np.sign(bb[tr])).mean())
        hits_a = np.where(tr & (qa < 0.05))[0]
        top = np.where(tr)[0][np.argsort(pa[tr])[:200]]
        split_rows.append(dict(
            split=s, nA=int(half.sum()), nB=int((~half).sum()),
            carriersA=int((x[half] == 1).sum()), carriersB=int((x[~half] == 1).sum()),
            trans_FDR_hits_A=len(hits_a), trans_FDR_hits_B=int((tr & (qb < 0.05)).sum()),
            hitsA_same_sign_B=float((np.sign(ba[hits_a]) == np.sign(bb[hits_a])).mean()) if len(hits_a) else np.nan,
            hitsA_same_sign_p05_B=float(((np.sign(ba[hits_a]) == np.sign(bb[hits_a])) & (pb[hits_a] < 0.05)).mean()) if len(hits_a) else np.nan,
            top200A_same_sign_B=float((np.sign(ba[top]) == np.sign(bb[top])).mean()),
            top200A_same_sign_p05_B=float(((np.sign(ba[top]) == np.sign(bb[top])) & (pb[top] < 0.05)).mean()),
            baseline_same_sign_all_trans=base,
            binom_p_top200=float(stats.binomtest(int((np.sign(ba[top]) == np.sign(bb[top])).sum()), 200, base, alternative="greater").pvalue),
        ))
        for j in focus:
            gene_rows.append(dict(gene=genes[j], split=s, beta_A=ba[j], p_A=pa[j], beta_B=bb[j], p_B=pb[j]))
    sr_df = pd.DataFrame(split_rows); sr_df.to_csv(f"{T.W}/results/split/{aid}_splits.tsv", sep="\t", index=False, float_format="%.4g")
    gr_df = pd.DataFrame(gene_rows); gr_df.to_csv(f"{T.W}/results/split/{aid}_genes.tsv.gz", sep="\t", index=False, float_format="%.4g")
    if len(gr_df):
        g = gr_df.assign(same=np.sign(gr_df.beta_A) == np.sign(gr_df.beta_B),
                         both05=(np.sign(gr_df.beta_A) == np.sign(gr_df.beta_B)) & (gr_df.p_A < 0.05) & (gr_df.p_B < 0.05))
        out = out.join(g.groupby("gene").agg(split_same_sign_frac=("same", "mean"), split_both_p05_frac=("both05", "mean")))
    log["split_summary"] = {c: float(sr_df[c].mean()) for c in sr_df.columns if c != "split"}
    log["status"] = "ok"
    out.index.name = "gene"
    out.to_csv(f"{T.W}/results/scan/{aid}.tsv.gz", sep="\t", float_format="%.5g")
    with open(f"{T.W}/results/scan/{aid}.log.json", "w") as fh:
        json.dump(log, fh, indent=1, default=float)


def cmd_setperm(aid: str, n_perm: int) -> None:
    with open(f"{T.W}/results/scan/{aid}.log.json") as stream:
        if json.load(stream)["status"] != "ok":
            return
    ds, shared = "SG2021_leaf", T.shared()
    od = f"{T.W}/results/setperm"
    os.makedirs(od, exist_ok=True)
    gs = pd.read_csv(f"{T.W}/config/gene_sets.tsv", sep="\t")
    sets = {s: set(d.gene) for s, d in gs.groupby("set")}
    scan = pd.read_csv(f"{T.W}/results/scan/{aid}.tsv.gz", sep="\t", index_col=0)
    li, x, y_mat, cfull, e_data = T.design(aid, ds, 10)
    genes = pd.Index(e_data["genes"]); pf = e_data["pass_filter"].astype(bool)
    trans = pf & ~scan.loc[genes, "cis"].values.astype(bool)
    yt, gt = y_mat[:, trans], genes[trans]
    kg = T.kinship(aid, li)
    si = {s: np.array([g in v for g in gt]) for s, v in sets.items()}
    n = len(li)
    x0 = shared["pcs"].loc[li].values; x0 = (x0 - x0.mean(0)) / x0.std(0)
    np.random.seed(1); _, lab = kmeans2(x0, 8, minit="++")
    rows, setgenes, calib, permq = [], [], [], []
    ch = 500
    for model, k in (("lmm_e10", 10), ("lmm_e0", 0)):
        em = T.Emmax(yt, cfull[:, :6 + k], kg)
        b0, z0 = em.z(x[:, None]); b0, z0 = b0[:, 0], z0[:, 0]
        full = scan.loc[gt]
        zf = np.sign(full[f"beta_{model}"]) * stats.norm.isf(full[f"p_{model}"] / 2)
        chk = dict(r_z_emmax_vs_reml=float(np.corrcoef(zf, z0)[0, 1]), same_sign=float((np.sign(zf) == np.sign(z0)).mean()))
        p_obs = 2 * stats.norm.sf(np.abs(z0)); q_obs = T.bh(p_obs)
        thr = p_obs[q_obs < 0.05].max() if (q_obs < 0.05).any() else 0.05 / len(p_obs)
        nobs = int((p_obs <= thr).sum())
        topn = 500; otop = np.argsort(p_obs)[:topn]; thr_top = p_obs[otop]
        for g in np.where(np.isin(gt, list(set().union(*sets.values()))))[0]:
            setgenes.append(dict(model=model, gene=gt[g], sets=",".join(s for s, v in sets.items() if gt[g] in v),
                                 beta=b0[g], z=z0[g], p=p_obs[g], mean_tpm=float(full.mean_tpm.iloc[g])))
        for scheme in ("free", "strat"):
            rng = np.random.default_rng(20261023 + (scheme == "strat"))
            null_s = {s: np.empty(n_perm) for s in sets}
            null_c = {s: np.empty(n_perm) for s in sets}
            null_b = {s: np.empty(n_perm) for s in sets}
            nhits, minp, nullall, cnt_top = np.empty(n_perm), np.empty(n_perm), np.empty(n_perm), np.zeros(topn)
            for c0 in range(0, n_perm, ch):
                m = min(ch, n_perm - c0)
                if scheme == "free":
                    pm = np.array([x[rng.permutation(n)] for _ in range(m)]).T
                else:
                    pm = np.empty((n, m))
                    for j in range(m):
                        idx = np.arange(n)
                        for c in np.unique(lab):
                            w = np.where(lab == c)[0]; idx[w] = w[rng.permutation(len(w))]
                        pm[:, j] = x[idx]
                bb, zz = em.z(pm)
                allm = np.nanmean(zz, 0); nullall[c0:c0 + m] = allm
                pp = 2 * special.ndtr(-np.abs(zz))
                nhits[c0:c0 + m] = (pp <= thr).sum(0); minp[c0:c0 + m] = np.nanmin(pp, 0)
                passing = pp[pp <= thr_top[-1]]
                cnt_top += np.bincount(np.searchsorted(thr_top, passing, side="left"), minlength=topn).cumsum()
                for s, ix in si.items():
                    if ix.sum() == 0:
                        continue
                    null_s[s][c0:c0 + m] = zz[ix].mean(0)
                    null_c[s][c0:c0 + m] = zz[ix].mean(0) - allm
                    null_b[s][c0:c0 + m] = bb[ix].mean(0)
            allobs = z0.mean()
            calib.append(dict(
                model=model, scheme=scheme, obs_trans_hits_BH05=nobs, p_threshold=thr,
                mean_null_hits=float(nhits.mean()), empirical_FDR=float(nhits.mean() / nobs) if nobs else np.nan,
                obs_mean_z_all=float(allobs), null_sd_mean_z_all=float(nullall.std()),
                p_mean_z_all=float(((np.abs(nullall) >= abs(allobs)).sum() + 1) / (n_perm + 1)), **chk,
            ))
            if scheme == "free":
                np.save(f"{od}/{aid}_{model}_minp.npy", minp)
            fdr = (cnt_top / n_perm) / np.arange(1, topn + 1)
            qperm = np.minimum(np.minimum.accumulate(fdr[::-1])[::-1], 1)
            permq.append(pd.DataFrame(dict(
                model=model, scheme=scheme, gene=gt[otop], rank=np.arange(1, topn + 1), p=thr_top,
                beta=b0[otop], z=z0[otop], q_BH=q_obs[otop], q_perm=qperm,
                p_fwer_minp=[((minp <= v).sum() + 1) / (n_perm + 1) for v in thr_top],
            )))
            for s, ix in si.items():
                if ix.sum() == 0:
                    rows.append(dict(analysis=aid, model=model, scheme=scheme, set=s, n_genes=0))
                    continue
                o = z0[ix].mean(); oc = o - allobs; ob = b0[ix].mean()
                rows.append(dict(
                    analysis=aid, model=model, scheme=scheme, set=s, n_genes=int(ix.sum()),
                    n_negative=int((z0[ix] < 0).sum()), mean_z=o, null_sd=float(null_s[s].std()),
                    p_self=((np.abs(null_s[s]) >= abs(o)).sum() + 1) / (n_perm + 1),
                    mean_z_competitive=oc, p_competitive=((np.abs(null_c[s]) >= abs(oc)).sum() + 1) / (n_perm + 1),
                    mean_log2fc=ob, null_log2fc_lo=float(np.percentile(null_b[s], 2.5)),
                    null_log2fc_hi=float(np.percentile(null_b[s], 97.5)), mde_mean_z_80pct=2.80 * float(null_s[s].std()),
                ))
    r_df = pd.DataFrame(rows)
    for (_m, _sc), d in r_df.groupby(["model", "scheme"]):
        ok = d.n_genes > 0
        r_df.loc[d.index[ok], "q_self"] = T.bh(d.p_self[ok].values)
        r_df.loc[d.index[ok], "q_competitive"] = T.bh(d.p_competitive[ok].values)
    r_df.to_csv(f"{od}/{aid}_sets.tsv", sep="\t", index=False, float_format="%.4g")
    pd.DataFrame(setgenes).to_csv(f"{od}/{aid}_setgenes.tsv", sep="\t", index=False, float_format="%.4g")
    pd.concat(permq).to_csv(f"{od}/{aid}_permq_top500.tsv", sep="\t", index=False, float_format="%.4g")
    pd.DataFrame(calib).to_csv(f"{od}/{aid}_calib.tsv", sep="\t", index=False, float_format="%.4g")


def cmd_cond_local() -> None:
    vcf = str(VCF_916)
    vs = subprocess.run(["bcftools", "query", "-l", vcf], capture_output=True, text=True, check=True).stdout.split()
    h_df = pd.read_csv(f"{T.W}/results/trans_hits.tsv", sep="\t")
    rows, gmap = [], {"0/0": 0.0, "0|0": 0.0, "0/1": 1.0, "0|1": 1.0, "1|0": 1.0, "1/1": 2.0, "1|1": 2.0}
    analysis, vcf_index = None, {line: i for i, line in enumerate(vs)}
    for r in h_df.itertuples():
        if analysis != r.analysis:
            analysis = r.analysis
            li, x, y_mat, c_mat, e_data = T.design(analysis, "SG2021_leaf", 10)
            gene_index = {gene: i for i, gene in enumerate(e_data["genes"])}
            idx = [vcf_index[line] for line in li]
            kg = T.kinship(analysis, li)
        if pd.isna(r.chr) or pd.isna(r.start):
            rows.append(dict(analysis=analysis, gene=r.gene, n_local_snps=0, locus_snp_rank_note="no target coordinates"))
            continue
        y = y_mat[:, gene_index[r.gene]]
        c = int(r.chr); s0 = max(1, int(r.start) - 1_000_000); s1 = int(r.start) + 1_000_000
        out = subprocess.run(["bcftools", "query", "-r", f"{c}:{s0}-{s1}", "-f", "%CHROM:%POS:%REF:%ALT[\t%GT]\n", vcf],
                             capture_output=True, text=True, check=True).stdout.splitlines()
        ids, g_list = [], []
        for line in out:
            f = line.split("\t")
            g = np.array([gmap.get(f[1 + i], np.nan) for i in idx])
            ok = np.isfinite(g)
            if ok.mean() < 0.8:
                continue
            af = np.nanmean(g) / 2
            if min(af, 1 - af) < 0.02:
                continue
            g[~ok] = np.nanmean(g); ids.append(f[0]); g_list.append(g)
        if not ids:
            rows.append(dict(analysis=analysis, gene=r.gene, n_local_snps=0, locus_snp_rank_note="no eligible local SNPs"))
            continue
        g_mat = np.array(g_list).T
        _, z = T.Emmax(y[:, None], c_mat, kg).z(g_mat); z = z[0]
        if not np.isfinite(z).any():
            rows.append(dict(analysis=analysis, gene=r.gene, n_local_snps=len(ids), locus_snp_rank_note="no estimable local SNPs"))
            continue
        k = int(np.nanargmax(np.abs(z))); top = g_mat[:, k]
        b1, _se1, p1, _ = T.lmm(y[:, None], x, c_mat, kg)
        conditioned = np.column_stack([c_mat, top])
        if np.linalg.matrix_rank(np.column_stack([conditioned, x])) == conditioned.shape[1] + 1:
            b2, se2, p2, _ = T.lmm(y[:, None], x, conditioned, kg)
            note = "local SNP explains hit" if p2[0] > 0.05 else ("attenuated" if p2[0] > 1e-3 else "survives")
        else:
            b2 = se2 = p2 = [np.nan]
            note = "conditioned effect not identifiable"
        rows.append(dict(
            analysis=r.analysis, gene=r.gene, n_local_snps=len(ids), top_local_snp=ids[k],
            top_local_p=2 * stats.norm.sf(abs(z[k])), r2_locus_vs_top_local=np.corrcoef(x, top)[0, 1] ** 2,
            beta_before=b1[0], p_before=p1[0], beta_cond_local=b2[0], se_cond_local=se2[0], p_cond_local=p2[0],
            locus_snp_rank_note=note,
        ))
    cols = ["analysis", "gene", "n_local_snps", "top_local_snp", "top_local_p", "r2_locus_vs_top_local",
            "beta_before", "p_before", "beta_cond_local", "se_cond_local", "p_cond_local", "locus_snp_rank_note"]
    pd.DataFrame(rows, columns=cols).to_csv(f"{T.W}/results/trans_hits_conditional_local.tsv", sep="\t", index=False, float_format="%.4g")


def cmd_y1cond(aid: str, n_perm: int) -> None:
    with open(f"{T.W}/results/scan/{aid}.log.json") as stream:
        if json.load(stream)["status"] != "ok":
            return
    od = f"{T.W}/results/y1cond"; os.makedirs(od, exist_ok=True)
    li, x, y_mat, cfull, e_data = T.design(aid, "SG2021_leaf", 10)
    y1 = pd.read_csv(f"{T.W}/config/classes/Y1_pooledLoF.tsv", sep="\t", keep_default_na=False).set_index("line")["class"].reindex(li)
    d_cov = np.column_stack([(y1 == "LoF").values, (y1 == "NA").values]).astype(float)
    c_mat = np.column_stack([cfull, d_cov])
    genes = pd.Index(e_data["genes"]); pf = e_data["pass_filter"].astype(bool)
    scan = pd.read_csv(f"{T.W}/results/scan/{aid}.tsv.gz", sep="\t", index_col=0).loc[genes]
    cis = scan.cis.values.astype(bool)
    kg = T.kinship(aid, li)
    b, se, p, _h2 = T.lmm(y_mat, x, c_mat, kg)
    q = np.full(len(p), np.nan); q[pf] = T.bh(p[pf])
    out = pd.DataFrame(dict(beta=b, se=se, p=p, q=q, cis=cis, pass_filter=pf,
                            beta_primary=scan.beta_lmm_e10.values, p_primary=scan.p_lmm_e10.values), index=genes)
    out.index.name = "gene"; out.to_csv(f"{od}/{aid}_scan.tsv.gz", sep="\t", float_format="%.5g")
    log = dict(
        analysis=aid, n_permutations=n_perm, r_predictor_y1LoF=float(np.corrcoef(x, d_cov[:, 0])[0, 1]),
        lambda_=float(np.median(stats.chi2.isf(p[pf], 1)) / stats.chi2.ppf(0.5, 1)),
        nFDR05_cis=int(((q < 0.05) & cis).sum()), nFDR05_trans=int(((q < 0.05) & ~cis).sum()),
        trans_hits=list(genes[(q < 0.05) & ~cis]),
    )
    gs = pd.read_csv(f"{T.W}/config/gene_sets.tsv", sep="\t")
    sets = {s: set(d.gene) for s, d in gs.groupby("set")}
    tr = pf & ~cis & genes.isin(set().union(*sets.values())); gt = genes[tr]
    si = {s: np.array([g in v for g in gt]) for s, v in sets.items()}
    em = T.Emmax(y_mat[:, tr], c_mat, kg)
    b0, z0 = em.z(x[:, None]); b0, z0 = b0[:, 0], z0[:, 0]
    rng = np.random.default_rng(20261023); n = len(li)
    null = {s: np.empty(n_perm) for s in sets}; ch = 500
    for c0 in range(0, n_perm, ch):
        m = min(ch, n_perm - c0)
        _, zz = em.z(np.array([x[rng.permutation(n)] for _ in range(m)]).T)
        for s, ix in si.items():
            if ix.sum():
                null[s][c0:c0 + m] = zz[ix].mean(0)
    rows = []
    for s, ix in si.items():
        if not ix.sum():
            continue
        o = z0[ix].mean()
        rows.append(dict(analysis=aid, model="lmm_e10_y1class", scheme="free", set=s, n_genes=int(ix.sum()),
                         mean_z=o, null_sd=null[s].std(), p_self=((np.abs(null[s]) >= abs(o)).sum() + 1) / (n_perm + 1),
                         mean_log2fc=b0[ix].mean()))
    r_df = pd.DataFrame(rows); r_df["q_self"] = T.bh(r_df.p_self.values)
    r_df.to_csv(f"{od}/{aid}_sets.tsv", sep="\t", index=False, float_format="%.4g")
    with open(f"{od}/{aid}.log.json", "w") as fh:
        json.dump(log, fh, indent=1)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="cmd", required=True)
    p1 = sub.add_parser("scan"); p1.add_argument("analysis_id"); p1.add_argument("--n-splits", type=int, default=5)
    p2 = sub.add_parser("setperm"); p2.add_argument("analysis_id"); p2.add_argument("--n-perm", type=int, default=10000)
    sub.add_parser("cond_local")
    p4 = sub.add_parser("y1cond"); p4.add_argument("analysis_id"); p4.add_argument("--n-perm", type=int, default=10000)
    args = parser.parse_args()
    if args.cmd == "scan":
        cmd_scan(args.analysis_id, args.n_splits)
    elif args.cmd == "setperm":
        cmd_setperm(args.analysis_id, args.n_perm)
    elif args.cmd == "cond_local":
        cmd_cond_local()
    elif args.cmd == "y1cond":
        cmd_y1cond(args.analysis_id, args.n_perm)


if __name__ == "__main__":
    main()
