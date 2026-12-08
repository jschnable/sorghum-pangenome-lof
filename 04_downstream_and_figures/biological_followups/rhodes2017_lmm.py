#!/usr/bin/env python3
"""Kinship-corrected test of SbLAC14 knockouts against Rhodes et al. (2017) grain traits.

Model: y = intercept + 5 PANICLE PCs + covariates + KO + u, with chr4 LOCO VanRaden
kinship via lmm_panicle. Phenotypes analyzed on both published and ln(x + 0.1) scales.

Usage:
  python rhodes2017_lmm.py RHODES_TABLE_I_TXT [OUTDIR]
"""

from __future__ import annotations

import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path, ensure_lib_on_path

ensure_lib_on_path()
import lmm_panicle as LP

CHROM = 4


def main() -> None:
    if len(sys.argv) < 2:
        raise SystemExit("Usage: rhodes2017_lmm.py RHODES_TABLE_I_TXT [OUTDIR]")
    tab = Path(sys.argv[1])
    out = Path(sys.argv[2]) if len(sys.argv) >= 3 else data_path("v5_downstream", "literature", "novelty", "rhodes2017_v5")
    out.mkdir(parents=True, exist_ok=True)

    kin_ids = data_path("v4_downstream", "literature", "novelty", "data", "kin916_ids.txt")
    alleles = data_path("v4_lof_calls", "combined", "results", "allele_indicators_916.tsv")
    tan_path = data_path("v4_lof_calls", "tan1_tan2", "results", "tan_calls_916.tsv")

    num = re.compile(r"^([\d.]+|ND)$")
    rec = []
    with open(tab) as fh:
        for line in fh:
            tok = line.split()
            if len(tok) < 4 or tok[0] in ("Accession", "Supplementary", "ORAC") or not re.match(r"^[A-Za-z0-9]", tok[0]):
                continue
            for i in reversed(range(1, len(tok) - 2)):
                if all(num.match(t) for t in tok[i:i + 3]) and any(c.isdigit() for c in tok[0]):
                    v = [np.nan if t == "ND" else float(t) for t in tok[i:i + 3]]
                    rec.append(dict(line=tok[0], name=" ".join(tok[1:i]), ORAC=v[0], polyphenols=v[1],
                                    tannin_raw=v[2], tannin_ND=tok[i + 2] == "ND"))
                    break
    ph = pd.DataFrame(rec).drop_duplicates("line")
    ph["tannin"] = ph.tannin_raw.fillna(0.0)
    ph["tannin_detected"] = (~ph.tannin_ND).astype(int)

    a = pd.read_csv(alleles, sep="\t")
    tan = pd.read_csv(tan_path, sep="\t")[["line", "Tan1_status", "Tan2_status"]]
    d = ph.merge(a, on="line").merge(tan, on="line", how="left")
    d["KO_eff"] = ((d.lac14_anyLoF == 1) & (d.lac14_Q459 != 1)).astype(int)
    d["KO_any"] = d.lac14_anyLoF.astype(int)
    d["tannin_capable"] = np.where(
        d.Tan1_status.isna() | d.Tan2_status.isna(), np.nan,
        ((d.Tan1_status == "functional") & (d.Tan2_status == "functional")).astype(float),
    )
    d["Y1_LoF"] = pd.to_numeric(d.y1_anyLoF, errors="coerce")
    ids = [x.strip() for x in open(kin_ids)]
    d = d[d.line.isin(set(ids))].reset_index(drop=True)

    pf_path = str((out / "rhodes2017_pheno_panicle.tsv").resolve())
    pf = d[["line", "tannin", "polyphenols", "ORAC", "tannin_detected"]].rename(columns={"line": "genotype"})
    for c in ("tannin", "polyphenols", "ORAC"):
        pf[c + "__log"] = np.log(pf[c] + 0.1)
    pf.to_csv(pf_path, sep="\t", index=False)
    _i, _y, _w, _k = LP.load("tannin", CHROM, pf_path)
    pcs = pd.DataFrame(_w[:, 1:], columns=["PC1", "PC2", "PC3", "PC4", "PC5"])
    pcs.insert(0, "line", _i)
    d = d.merge(pcs, on="line")
    d.to_csv(out / "rhodes2017_matched_lines.tsv", sep="\t", index=False)

    def fit(y, x_mat, s_eig, u_eig):
        (ll, b, xtx, s2), logd = LP.fit(y, x_mat, s_eig, u_eig)
        return ll, 1.0 / (1.0 + np.exp(logd)), b, s2 * np.linalg.inv(xtx)

    def lmm(sub, trait, covs, term, transform=None):
        s = sub.dropna(subset=[trait, term] + covs)
        n1, n0 = int((s[term] == 1).sum()), int((s[term] == 0).sum())
        if n1 < 3 or n0 < 3:
            return dict(n_KO=n1, n_ref=n0)
        ti, ty, tw, tk = LP.load(trait + ("__log" if transform == "log" else ""), CHROM, pf_path)
        tix = {l: i for i, l in enumerate(ti)}
        ii = [tix[l] for l in s.line]
        y = ty[ii]
        x_mat = np.column_stack([tw[ii]] + [s[c].values.astype(float) for c in covs] + [s[term].values.astype(float)])
        s_, u_ = np.linalg.eigh(tk[np.ix_(ii, ii)])
        s_ = np.clip(s_, 0, None)
        f, r = fit(y, x_mat, s_, u_), fit(y, x_mat[:, :-1], s_, u_)
        lr = max(0.0, 2 * (f[0] - r[0])); se = np.sqrt(f[3][-1, -1]); b = f[2][-1]
        return dict(
            n_KO=n1, n_ref=n0, beta=b, ci_lo=b - 1.96 * se, ci_hi=b + 1.96 * se,
            p_lrt=stats.chi2.sf(lr, 1), h2=f[1],
            median_KO=float(np.median(s[trait][s[term] == 1])),
            median_ref=float(np.median(s[trait][s[term] == 0])),
        )

    traits = ["tannin", "polyphenols", "ORAC", "tannin_detected"]
    strata = {
        "all": d,
        "tannin-capable (Tan1 & Tan2 functional)": d[d.tannin_capable == 1],
        "tannin-null (Tan1 or Tan2 LoF)": d[d.tannin_capable == 0],
        "tannin-capable, Y1 functional": d[(d.tannin_capable == 1) & (d.Y1_LoF == 0)],
        "tannin-capable, Y1 LoF": d[(d.tannin_capable == 1) & (d.Y1_LoF == 1)],
        "Y1 functional": d[d.Y1_LoF == 0],
        "Y1 LoF": d[d.Y1_LoF == 1],
    }
    models = {"PCs": [], "PCs+tannin_capable": ["tannin_capable"], "PCs+Y1": ["Y1_LoF"], "PCs+tannin_capable+Y1": ["tannin_capable", "Y1_LoF"]}
    rows = []
    for sname, sub in strata.items():
        for mname, covs in models.items():
            covs2 = [c for c in covs if sub[c].nunique() > 1]
            if len(covs2) != len(covs) and mname != "PCs":
                continue
            for term in ("KO_eff", "KO_any"):
                for tr in traits:
                    for tf in ([None, "log"] if tr != "tannin_detected" else [None]):
                        rows.append(dict(stratum=sname, model=mname, KO_coding=term, trait=tr,
                                         scale="ln(x+0.1)" if tf else "published", **lmm(sub, tr, covs2, term, tf)))
    for allele in ["lac14_Q216", "lac14_W102", "lac14_A250fs", "lac14_K514", "lac14_ins12kb", "lac14_Q459", "lac14_Q199"]:
        for sname in ("all", "tannin-capable (Tan1 & Tan2 functional)"):
            sub = strata[sname]
            sub = sub[(sub[allele] == 1) | (sub.KO_any == 0)].copy()
            for mname, covs in (("PCs", []), ("PCs+tannin_capable+Y1", ["tannin_capable", "Y1_LoF"])):
                covs2 = [c for c in covs if sub[c].nunique() > 1]
                for tr in ("tannin", "polyphenols", "ORAC"):
                    rows.append(dict(stratum=sname, model=mname, KO_coding=allele, trait=tr,
                                     scale="published", **lmm(sub, tr, covs2, allele)))
    sub = strata["tannin-capable (Tan1 & Tan2 functional)"].copy()
    sub["KOxY1"] = sub.KO_eff * sub.Y1_LoF
    for tr in ("tannin", "polyphenols", "ORAC"):
        for tf in (None, "log"):
            rows.append(dict(stratum="tannin-capable (Tan1 & Tan2 functional)", model="PCs+Y1+KO",
                             KO_coding="KO_eff x Y1_LoF (interaction)", trait=tr,
                             scale="ln(x+0.1)" if tf else "published", **lmm(sub, tr, ["Y1_LoF", "KO_eff"], "KOxY1", tf)))
    pd.DataFrame(rows).to_csv(out / "rhodes2017_lmm_results.tsv", sep="\t", index=False, float_format="%.4g")

    cells = d.assign(
        tannin_capable=d.tannin_capable.map({1.0: "capable", 0.0: "null"}).fillna("NA"),
        Y1=d.Y1_LoF.map({0: "Y1 functional", 1: "Y1 LoF"}).fillna("NA"),
        KO=d.KO_eff.map({0: "intact", 1: "KO"}),
    )
    cells.groupby(["tannin_capable", "Y1", "KO"]).agg(
        n=("line", "size"), tannin_median=("tannin", "median"), tannin_mean=("tannin", "mean"),
        tannin_detected_frac=("tannin_detected", "mean"), polyphenols_median=("polyphenols", "median"),
        ORAC_median=("ORAC", "median"),
    ).reset_index().to_csv(out / "rhodes2017_cells.tsv", sep="\t", index=False, float_format="%.4g")
    print("Wrote Rhodes 2017 LMM results to", out)


if __name__ == "__main__":
    main()
