#!/usr/bin/env python3
"""Section 3 pooled-LoF LMM tests, summary tables, and gene-model data for Y1 and SbLAC14.

Consolidates:
  - lmm:        PANICLE LOCO-ML LMM pooled, per-allele, cumulative, sensitivity, and conditional tests
  - tables:     Summary tables (table1..5) and figure data TSVs (fig_A1, fig_A2)
  - gene_model: Gene features, protein domains/motifs, and allele table for fig_B1 & fig_B2

Usage:
  python y1_lac14_analysis.py [--step all|lmm|tables|gene_model] [--outdir PATH]
"""

from __future__ import annotations

import argparse
import csv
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

DEFAULT_OUT = data_path("v5_downstream", "paper_figures", "section3")
Y1ORD = ["y1ww", "copia", "rtx430", "acc41del", "ins7759"]
LACORD = ["Q216", "W102", "Q459", "A250fs", "K514", "ins12kb", "Q199"]


def run_lmm(out_dir: Path) -> None:
    gw = data_path("gwas_panicle_lab_v24_20261114", "gemma_layout")
    ind_path = data_path("v4_downstream", "paper_figures", "section3", "results_v4", "allele_indicators_916.tsv")
    res_dir = out_dir / "results_v5"
    res_dir.mkdir(parents=True, exist_ok=True)

    traits = {}
    for tr in "Lab":
        traits[f"{tr}_2025"] = f"seed_{tr}_NE2025"
        traits[f"{tr}_2021"] = f"seed_{tr}_NE2021"
    win = {"Y1": (1, 72_400_000, 72_700_000), "LAC14": (4, 60_800_000, 61_000_000)}
    chrom_map = {"Y1": 1, "LAC14": 4}
    fixed_lead = {"Y1": "1:72543914:G:A", "LAC14": "4:60898448:A:T"}

    ai = pd.read_csv(ind_path, sep="\t", dtype=str)
    lines = list(ai.line)
    idx = {s: i for i, s in enumerate(lines)}
    y1cls = ai.y1_class_v2.fillna("").values
    y1like = (ai.y1ww_like == "1").values
    lac = {k: (ai["lac14_" + k] == "1").values for k in LACORD}
    lacany = np.any([lac[k] for k in LACORD], axis=0)
    assert (lacany == (ai.lac14_anyLoF == "1").values).all()
    assert (np.isin(y1cls, Y1ORD) == (ai.y1_anyLoF == "1").values).all()

    best = {}
    for t, tn in traits.items():
        g = pd.read_csv(gw / f"{tn}.assoc.txt.gz", sep="\t", usecols=["chr", "rs", "ps", "p_lrt"])
        for gname, (c, a, b) in win.items():
            s = g[(g.chr.astype(str) == str(c)) & (g.ps >= a) & (g.ps <= b) & g.p_lrt.notna()]
            i = s.p_lrt.values.argmin()
            best[(gname, t)] = (s.rs.values[i], float(s.p_lrt.values[i]))

    snps = sorted({v[0] for v in best.values()} | set(fixed_lead.values()))
    pipe = LP._pipeline(LP.LAB)
    gm = pipe.geno_map.to_dataframe()
    gids = [str(v) for v in pipe.individual_ids]
    snp_map = {}
    for rs in snps:
        hit = np.flatnonzero(gm.MARKER.values == rs)
        assert len(hit) == 1, rs
        gv = np.asarray(pipe.genotype_matrix[:, int(hit[0])], dtype=float).ravel()
        v = np.full(len(lines), np.nan)
        for j, s in enumerate(gids):
            if s in idx:
                v[idx[s]] = gv[j]
        snp_map[rs] = v

    with open(res_dir / "best_snps.tsv", "w") as g:
        g.write("gene\ttrait\tbest_snp_in_window\tgwas_p_lrt\n")
        for (gn, t), (rs, p) in sorted(best.items()):
            g.write(f"{gn}\t{t}\t{rs}\t{p:.3g}\n")

    ind_fn = lambda m: np.where(m, 2.0, 0.0)

    def runs_for(gene, t):
        runs = []
        allm = np.ones(len(lines), bool)
        if gene == "Y1":
            lof = {k: y1cls == k for k in Y1ORD}
            anyl = np.isin(y1cls, Y1ORD)
            vmap = {"anyLoF": ind_fn(anyl)}
            for k in Y1ORD:
                vmap[f"{k}_vsAll"] = ind_fn(lof[k])
            for i in range(1, len(Y1ORD) + 1):
                vmap[f"cum{i}_vsAll"] = ind_fn(np.isin(y1cls, Y1ORD[:i]))
            amb = y1cls == "ambiguous"
            sens = {"noAmbig": allm & ~amb, "noAmbig_noY1wwLike": allm & ~amb & ~y1like}
            order = Y1ORD
        else:
            lof = lac
            anyl = lacany
            vmap = {"anyLoF": ind_fn(anyl), "anyLoF_noQ199": ind_fn(anyl & ~lac["Q199"])}
            for k in LACORD:
                vmap[f"{k}_vsAll"] = ind_fn(lof[k])
            for i in range(1, len(LACORD) + 1):
                vmap[f"cum{i}_vsAll"] = ind_fn(np.any([lof[k] for k in LACORD[:i]], axis=0))
            sens = {"noQ199line": allm & ~lac["Q199"]}
            order = LACORD
        lead = fixed_lead[gene]
        bs = best[(gene, t)][0]
        vmap["SNP_lead_" + lead] = snp_map[lead]
        if bs != lead:
            vmap["SNP_best_" + bs] = snp_map[bs]
        runs.append(("all", vmap, allm, {}))
        for k in order:
            other = np.any([lof[j] for j in order if j != k], axis=0) & ~lof[k]
            runs.append((f"vsFunc_{k}", {f"{k}_vsFunc": ind_fn(lof[k])}, ~other, {}))
        for i in range(1, len(order) + 1):
            added = np.any([lof[j] for j in order[:i]], axis=0)
            notyet = np.any([lof[j] for j in order[i:]], axis=0) & ~added if i < len(order) else np.zeros(len(lines), bool)
            runs.append((f"cumFunc{i}", {f"cum{i}_vsFunc": ind_fn(added)}, ~notyet, {}))
        for sn, m in sens.items():
            vv = {k: v for k, v in vmap.items() if k.startswith("anyLoF") or k.startswith("SNP_")}
            runs.append((sn, vv, m, {}))
        runs.append(("cond_lead", {"anyLoF": ind_fn(anyl)}, allm, {"lead": snp_map[lead]}))
        runs.append((
            "cond_anyLoF",
            {"SNP_lead_" + lead: snp_map[lead]} | ({"SNP_best_" + bs: snp_map[bs]} if bs != lead else {}),
            allm,
            {"anyLoF": ind_fn(anyl)},
        ))
        return runs

    with open(res_dir / "pooled_lmm_panicle_all.tsv", "w") as out:
        out.write("gene\ttrait\tscenario\tvariable\tcovariate_extra\tn_pheno\tn_carriers\tn_miss_geno\tbeta\tse\tcarrier_effect_2beta\tp_lrt\tLRT\tR2_LR\tPVE_beta\n")
        for t, tn in traits.items():
            for gene in ("Y1", "LAC14"):
                ch = chrom_map[gene]
                tids, ty, _, _ = LP.load(tn, ch)
                tpos = {s: i for i, s in enumerate(tids)}
                for sc, vmap, m, cv in runs_for(gene, t):
                    sel = [i for i, s in enumerate(lines) if m[i] and s in tpos]
                    ids_x = [lines[i] for i in sel]
                    y = ty[[tpos[s] for s in ids_x]]
                    cmat = np.column_stack([v[sel] for v in cv.values()]) if cv else None
                    for k, vec in vmap.items():
                        v = vec[sel]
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
    res_dir = out_dir / "results_v5"
    fig_data = out_dir / "figures_v5" / "data"
    fig_data.mkdir(parents=True, exist_ok=True)

    with open(res_dir / "pooled_lmm_panicle_all.tsv") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    tr_list = ["L_2025", "L_2021", "a_2025", "a_2021", "b_2025", "b_2021"]
    y1lab = {
        "y1ww": "y1-ww (3.2-kb promoter-exon 2 del)", "copia": "exon-3 Copia ins (5.15 kb)",
        "rtx430": "RTx430 haplotype", "acc41del": "acc41del (exon-3 acceptor)", "ins7759": "ins7759 (3.3-kb exon-3 ins)",
    }
    laclab = {
        "Q216": "Q216*", "W102": "W102*", "Q459": "Q459*", "A250fs": "A250fs",
        "K514": "K514*", "ins12kb": "12-kb Ty3 ins (codon 477)", "Q199": "Q199* (1 line, post hoc)",
    }
    ord_map = {"Y1": Y1ORD, "LAC14": LACORD}
    lab_map = {"Y1": y1lab, "LAC14": laclab}

    def get(g, t, sc, v):
        return next((r for r in rows if r["gene"] == g and r["trait"] == t and r["scenario"] == sc and r["variable"] == v), None)

    def snp(g, t, sc="all", kind="lead"):
        return next((r for r in rows if r["gene"] == g and r["trait"] == t and r["scenario"] == sc and r["variable"].startswith("SNP_" + kind)), None)

    def bestsnp(g, t, sc="all"):
        c = [r for r in rows if r["gene"] == g and r["trait"] == t and r["scenario"] == sc and r["variable"].startswith("SNP_")]
        return min(c, key=lambda r: float(r["p_lrt"]))

    f3 = lambda x: f"{float(x):.3f}"

    with open(res_dir / "table1_pooled_vs_snp.tsv", "w") as o:
        o.write("gene\ttrait\tyear\tmodel\tvariable\tn_lines\tn_carriers\tcarrier_effect(2beta)\tse(2beta)\tp_lrt\tR2_LR\tPVE_beta\tratio_R2_pooled_over_SNP\n")
        for g in ("Y1", "LAC14"):
            for t in tr_list:
                a, s = get(g, t, "all", "anyLoF"), bestsnp(g, t)
                pairs = [("pooled any-LoF", a), ("best SNP in window", s)]
                if g == "LAC14":
                    pairs.insert(1, ("any-LoF without Q199*", get(g, t, "all", "anyLoF_noQ199")))
                ld = snp(g, t)
                if ld["variable"] != s["variable"]:
                    pairs.append(("published lead SNP", ld))
                for nm, r in pairs:
                    ratio = (float(a["R2_LR"]) / float(r["R2_LR"]) if float(r["R2_LR"]) > 0 else float("inf")) if nm != "pooled any-LoF" else ""
                    o.write(f"{g}\t{t[0]}*\t{t[2:]}\t{nm}\t{r['variable'].replace('SNP_best_', '').replace('SNP_lead_', '')}\t{r['n_pheno']}\t{r['n_carriers']}\t{float(r['carrier_effect_2beta']):.2f}\t{2*float(r['se']):.2f}\t{r['p_lrt']}\t{f3(r['R2_LR'])}\t{f3(r['PVE_beta'])}\t{'' if ratio == '' else f'{ratio:.2f}'}\n")

    with open(res_dir / "table2_per_allele.tsv", "w") as o:
        o.write("gene\tallele\ttrait\tyear\tn_carriers\tvsAll_effect\tvsAll_p\tvsAll_R2_LR\tvsFunc_n_lines\tvsFunc_effect\tvsFunc_p\tvsFunc_R2_LR\n")
        for g in ("Y1", "LAC14"):
            for k in ord_map[g]:
                for t in tr_list:
                    a, b = get(g, t, "all", f"{k}_vsAll"), get(g, t, f"vsFunc_{k}", f"{k}_vsFunc")
                    o.write(f"{g}\t{lab_map[g][k]}\t{t[0]}*\t{t[2:]}\t{a['n_carriers']}\t{float(a['carrier_effect_2beta']):.2f}\t{a['p_lrt']}\t{f3(a['R2_LR'])}\t{b['n_pheno']}\t{float(b['carrier_effect_2beta']):.2f}\t{b['p_lrt']}\t{f3(b['R2_LR'])}\n")

    with open(res_dir / "table3_cumulative.tsv", "w") as o, open(fig_data / "fig_A1_cumulative.tsv", "w") as fd:
        o.write("gene\tstep\talleles_pooled\ttrait\tyear\tn_carriers\tvsAll_p\tvsAll_R2_LR\tvsFunc_n_lines\tvsFunc_p\tvsFunc_R2_LR\n")
        fd.write("gene\tstep\tstep_label\ttrait\tyear\tn_carriers\tR2_LR_vsAll\tp_vsAll\tR2_LR_vsFunc\tp_vsFunc\tR2_LR_bestSNP\tp_bestSNP\tbestSNP\n")
        for g in ("Y1", "LAC14"):
            for i in range(1, len(ord_map[g]) + 1):
                lab = " + ".join(lab_map[g][k].split(" (")[0] for k in ord_map[g][:i])
                short = ("" if i == 1 else "+") + lab_map[g][ord_map[g][i - 1]].split(" (")[0]
                for t in tr_list:
                    a, b, s = get(g, t, "all", f"cum{i}_vsAll"), get(g, t, f"cumFunc{i}", f"cum{i}_vsFunc"), bestsnp(g, t)
                    o.write(f"{g}\t{i}\t{lab}\t{t[0]}*\t{t[2:]}\t{a['n_carriers']}\t{a['p_lrt']}\t{f3(a['R2_LR'])}\t{b['n_pheno']}\t{b['p_lrt']}\t{f3(b['R2_LR'])}\n")
                    fd.write(f"{g}\t{i}\t{short}\t{t[0]}\t{t[2:]}\t{a['n_carriers']}\t{a['R2_LR']}\t{a['p_lrt']}\t{b['R2_LR']}\t{b['p_lrt']}\t{s['R2_LR']}\t{s['p_lrt']}\t{s['variable'].split('_')[-1]}\n")

    with open(res_dir / "table4_sensitivity_conditional.tsv", "w") as o:
        o.write("gene\tscenario\ttrait\tyear\tvariable\textra_covariate\tn_lines\tn_carriers\teffect(2beta)\tp_lrt\tR2_LR\n")
        for r in rows:
            if r["scenario"] in ("noAmbig", "noAmbig_noY1wwLike", "noQ199line", "cond_lead", "cond_anyLoF"):
                o.write(f"{r['gene']}\t{r['scenario']}\t{r['trait'][0]}*\t{r['trait'][2:]}\t{r['variable']}\t{r['covariate_extra']}\t{r['n_pheno']}\t{r['n_carriers']}\t{float(r['carrier_effect_2beta']):.2f}\t{r['p_lrt']}\t{f3(r['R2_LR'])}\n")

    with open(fig_data / "fig_A2_pooled_vs_snp.tsv", "w") as fd:
        fd.write("gene\ttrait\tyear\tmodel\tlabel\tn_carriers\tR2_LR\tp_lrt\n")
        for g in ("Y1", "LAC14"):
            for t in tr_list:
                a, s = get(g, t, "all", "anyLoF"), bestsnp(g, t)
                fd.write(f"{g}\t{t[0]}\t{t[2:]}\tpooled\tany LoF\t{a['n_carriers']}\t{a['R2_LR']}\t{a['p_lrt']}\n")
                fd.write(f"{g}\t{t[0]}\t{t[2:]}\tbest_snp\t{s['variable'].split('_')[-1]}\t{s['n_carriers']}\t{s['R2_LR']}\t{s['p_lrt']}\n")
                for k in ord_map[g]:
                    x = get(g, t, "all", f"{k}_vsAll")
                    fd.write(f"{g}\t{t[0]}\t{t[2:]}\tsingle_allele\t{lab_map[g][k].split(' (')[0]}\t{x['n_carriers']}\t{x['R2_LR']}\t{x['p_lrt']}\n")

    with open(res_dir / "allele_indicators_916.tsv") as fh:
        ind = list(csv.DictReader(fh, delimiter="\t"))
    with open(data_path("v4_lof_calls", "lac14", "fill", "q216_filled_calls.tsv")) as fh:
        q = {r["line"]: r for r in csv.DictReader(fh, delimiter="\t")}
    ph = {}
    for yr, fn in (
        ("2025", data_path("blues_v24", "lab", "NE2025_seed_Lab_BLUEs.tsv")),
        ("2021", data_path("blues_seed_traits", "NE2021_Lab", "NE2021_seed_Lab_BLUEs.tsv")),
    ):
        with open(fn) as fh:
            ph[yr] = {r[0] for r in list(csv.reader(fh, delimiter="\t"))[1:]}
    with open(res_dir / "table5_genotype_handling.tsv", "w") as o:
        o.write("gene\tgroup\tcoding_in_main_model\tlines_of_916\tphenotyped_NE2025\tphenotyped_NE2021\n")

        def w(g, grp, cod, m):
            n = [r["line"] for r in ind if m(r)]
            o.write(f"{g}\t{grp}\t{cod}\t{len(n)}\t{sum(s in ph['2025'] for s in n)}\t{sum(s in ph['2021'] for s in n)}\n")

        for k in Y1ORD:
            w("Y1", y1lab[k], "LoF (1)", lambda r, k=k: r["y1_class_v2"] == k)
        w("Y1", "  of which y1ww_like (ambiguous, BTx623 junction; merged into y1-ww)", "LoF (1)", lambda r: r["y1ww_like"] == "1")
        w("Y1", "intron-2 2.9-kb deletion", "functional (0)", lambda r: r["y1_class_v2"] == "intron2_del")
        w("Y1", "intact, no lesion found", "functional (0)", lambda r: r["y1_class_v2"] == "intact")
        w("Y1", "ambiguous, no lesion found (partial Y1-rr k-mer profile)", "functional (0); dropped in sensitivity run", lambda r: r["y1_class_v2"] == "ambiguous")
        w("Y1", "uncalled", "-", lambda r: r["y1_class_v2"] in ("", "NA"))
        for k in LACORD:
            w("LAC14", laclab[k], "LoF (1)", lambda r, k=k: r["lac14_" + k] == "1")
        w("LAC14", "no LoF called", "functional (0)", lambda r: r["lac14_anyLoF"] == "0")
        for src in ("strict", "vcf", "relaxed", "haptag"):
            w("LAC14", f"Q216* call source = {src}", "as called", lambda r, src=src: q[r["line"]]["source"] == src)
    print("Wrote Y1/SbLAC14 summary tables to", res_dir)


def run_gene_model_data(out_dir: Path) -> None:
    res_dir = out_dir / "results_v5"
    fig_data = out_dir / "figures_v5" / "data"
    fig_data.mkdir(parents=True, exist_ok=True)

    with open(res_dir / "allele_indicators_916.tsv") as fh:
        ind = list(csv.DictReader(fh, delimiter="\t"))
    ph = {}
    for yr, fn in (
        ("2025", data_path("blues_v24", "lab", "NE2025_seed_Lab_BLUEs.tsv")),
        ("2021", data_path("blues_seed_traits", "NE2021_Lab", "NE2021_seed_Lab_BLUEs.tsv")),
    ):
        with open(fn) as fh:
            ph[yr] = {r[0] for r in list(csv.reader(fh, delimiter="\t"))[1:]}

    def cnt(m):
        n = [r["line"] for r in ind if m(r)]
        return len(n), sum(s in ph["2025"] for s in n), sum(s in ph["2021"] for s in n)

    feats = [
        ("Y1", "Y1-rr (AY860968)", "gene", 1998, 8342), ("Y1", "Y1-rr (AY860968)", "UTR5", 1998, 2406),
        ("Y1", "Y1-rr (AY860968)", "CDS", 2407, 2539), ("Y1", "Y1-rr (AY860968)", "CDS", 2802, 2931),
        ("Y1", "Y1-rr (AY860968)", "CDS", 7146, 8034), ("Y1", "Y1-rr (AY860968)", "UTR3", 8035, 8342),
        ("LAC14", "BTx623 v5.1 chr4", "gene", 60906144, 60909152), ("LAC14", "BTx623 v5.1 chr4", "UTR5", 60906144, 60906347),
        ("LAC14", "BTx623 v5.1 chr4", "CDS", 60906348, 60906500), ("LAC14", "BTx623 v5.1 chr4", "CDS", 60907090, 60908578),
        ("LAC14", "BTx623 v5.1 chr4", "CDS", 60908725, 60908855), ("LAC14", "BTx623 v5.1 chr4", "UTR3", 60908856, 60909152),
    ]
    with open(fig_data / "gene_features.tsv", "w") as o:
        o.write("gene\tcoord_system\tfeature\tstart\tend\tstrand\n")
        for g, c, f, a, b in feats:
            o.write(f"{g}\t{c}\t{f}\t{a}\t{b}\t+\n")

    doms = [
        ("Y1", 383, "R2 MYB", "PF00249 Myb_DNA-binding", 14, 61, "2.6e-16"),
        ("Y1", 383, "R3 MYB", "PF00249 Myb_DNA-binding", 67, 112, "8.4e-18"),
        ("Y1", 383, "P_C (P1-type C-terminus)", "PF06640 P_C", 130, 383, "2.2e-79"),
        ("LAC14", 590, "Cu-oxidase_3 (domain I)", "PF07732 Cu-oxidase_3", 51, 167, "1.3e-41"),
        ("LAC14", 590, "Cu-oxidase (domain II)", "PF00394 Cu-oxidase", 177, 333, "1.6e-34"),
        ("LAC14", 590, "Cu-oxidase_2 (domain III)", "PF07731 Cu-oxidase_2", 438, 574, "7.1e-42"),
    ]
    with open(fig_data / "protein_domains.tsv", "w") as o:
        o.write("gene\tprotein_length_aa\tdomain\tpfam\tstart_aa\tend_aa\ti_evalue\n")
        for r in doms:
            o.write("\t".join(map(str, r)) + "\n")
    with open(fig_data / "protein_motifs.tsv", "w") as o:
        o.write("gene\tmotif\tpos_aa\tnote\n")
        for p, m in ((101, "HWH"), (146, "HAH"), (494, "HLH"), (553, "HCH")):
            o.write(f"LAC14\t{m}\t{p}\tCu-binding HxH motif (laccase signature; HCH carries the T1 Cys)\n")

    def lacg(cds):
        ex = [(60906348, 60906500), (60907090, 60908578), (60908725, 60908855)]
        acc = 0
        for a, b in ex:
            if cds <= acc + (b - a + 1):
                return a + (cds - acc - 1)
            acc += b - a + 1

    c_fn = lambda k: cnt(lambda r: r["y1_class_v2"] == k)
    l_fn = lambda k: cnt(lambda r: r["lac14_" + k] == "1")
    alleles = [
        ("Y1", "y1-ww", "deletion", 1283, 4500, 3218, "", "promoter + exons 1-2 + 5' intron 2 deleted", "no protein (transcript start removed)", "", *c_fn("y1ww"), "27", "LoF", "incl. 17 y1ww_like lines"),
        ("Y1", "Copia", "TE_insertion", 7484, 7484, 5153, "Ty1/Copia LTR-RT (RLC)", "exon-3 insertion, codon 201", "truncated after aa ~200 (in P_C)", 201, *c_fn("copia"), "6", "LoF", ""),
        ("Y1", "RTx430", "haplotype_inframe", 7351, 7735, 0, "", "four in-frame deletions (d5 aa @157, d5 @172, d1 @198, d1 @285) + missense clusters aa 163-195, 286-288, 326-358", "full length, altered C-terminal region", "157;172;198;285", *c_fn("rtx430"), "17 (Tx436-type)", "LoF / reduced", "intermediate phenotype"),
        ("Y1", "acc41del", "splice_deletion", 7131, 7171, 41, "", "last 15 nt of intron 2 (incl. AG acceptor) + first 26 nt of exon 3", "splice acceptor lost; if next AG used: fs after aa 87, stop at aa 239 (predicted)", 88, *c_fn("acc41del"), "0", "LoF", "19/20 carriers also carry 2 promoter variants"),
        ("Y1", "ins7759", "TE_insertion", 7759, 7762, 3288, "Ty3/Gypsy LTR-RT fragment (RLG; 5'-truncated, same family as LAC14 12-kb insertion)", "exon-3 insertion replacing 4 bp, codon 293", "aa 1-292 + 45 novel aa then stop", 293, *c_fn("ins7759"), "1 (PI329250)", "LoF", ""),
        ("Y1", "intron-2 deletion", "deletion_functional", 3037, 5929, 2893, "", "intron-2 internal deletion, exons intact", "functional (dark seed)", "", *c_fn("intron2_del"), "~20", "functional", "context only; not pooled"),
        ("LAC14", "W102*", "stop", lacg(306), lacg(306), 1, "", "TGG>TGA, CDS nt 306", "stop at codon 102", 102, *l_fn("W102"), "1 (PI297155)", "LoF", ""),
        ("LAC14", "Q199*", "stop", lacg(595), lacg(595), 1, "", "CAG>TAG, CDS nt 595 (k-mer gap + 1 RNA read)", "stop at codon 199", 199, *l_fn("Q199"), "0", "LoF", "single line PI656086; post hoc"),
        ("LAC14", "Q216*", "stop", lacg(646), lacg(646), 1, "", "C>T, CDS nt 646 (4:60,907,582); lead-SNP haplotype", "stop at codon 216", 216, *l_fn("Q216"), "3", "LoF", "calls filled (VCF / relaxed / haplotype tag)"),
        ("LAC14", "A250fs", "frameshift", lacg(748), lacg(748), 1, "", "1-bp deletion, CDS nt 748", "frameshift at codon 250 (assembly model 279 aa)", 250, *l_fn("A250fs"), "1 (PI534133)", "LoF", ""),
        ("LAC14", "Q459*", "stop", lacg(1375), lacg(1375), 1, "", "C>T, CDS nt 1375", "stop at codon 459", 459, *l_fn("Q459"), "1 (PI574398)", "LoF (no clear phenotype)", ""),
        ("LAC14", "12-kb ins", "TE_insertion", lacg(1431), lacg(1431), 12043, "Ty3/Gypsy LTR-RT (RLG), LTRs ~466 bp", "exon-2 insertion, CDS nt 1431", "insertion at codon 477 (assembly model 443 aa)", 477, *l_fn("ins12kb"), "1 (Ji2731)", "LoF", ""),
        ("LAC14", "K514*", "stop", lacg(1540), lacg(1540), 1, "", "A>T, CDS nt 1540", "stop at codon 514", 514, *l_fn("K514"), "1 (PI329501)", "LoF (no clear phenotype)", ""),
    ]
    with open(fig_data / "alleles.tsv", "w") as o:
        o.write("gene\tallele\ttype\tstart\tend\tsize_bp\tte_class\tlesion\tprotein_consequence\taa_pos\tn_lines_916\tn_pheno_NE2025\tn_pheno_NE2021\tn_assemblies\tclass\tnote\n")
        for r in alleles:
            o.write("\t".join(map(str, r)) + "\n")
    print("Wrote gene model figure data to", fig_data)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--step", choices=["all", "lmm", "tables", "gene_model"], default="all")
    parser.add_argument("--outdir", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    if args.step in ("all", "lmm"):
        run_lmm(args.outdir)
    if args.step in ("all", "tables"):
        run_tables(args.outdir)
    if args.step in ("all", "gene_model"):
        run_gene_model_data(args.outdir)


if __name__ == "__main__":
    main()
