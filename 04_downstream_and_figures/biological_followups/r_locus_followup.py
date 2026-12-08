#!/usr/bin/env python3
"""R-locus (chr3:63.0-64.5 Mb) k-mer typing, allele finalization, LMM tests, and summary tables.

Consolidates:
  - call_tiles:      BTx623 CDS tile k-mer fractions across 916 lines
  - finalize_calls:  Final allele and gene-status calls (DFR, CCR, CA)
  - lmm_alleles:     PANICLE chr3-LOCO ML LMM tests for candidate LoFs + chr3 window scan
  - lmm_nonref:      PANICLE chr3-LOCO ML LMM tests for non-reference haplotype variables
  - make_tables:     Allelic-series verdict table and Bonferroni-adjusted association table

Usage:
  python r_locus_followup.py [--step all|call_tiles|finalize_calls|lmm_alleles|lmm_nonref|make_tables]
"""

from __future__ import annotations

import argparse
import collections
import csv
import subprocess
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
import lmm_panicle

DEFAULT_OUT = data_path("v5_downstream", "candidate_followup", "R_locus")
CHROM = 3
WSTART, WEND = 63_000_000, 64_500_000
LEADS = ["3:63930955:T:C", "3:63619130:T:G"]
TRAITS = {f"{tr}_{yr}": f"seed_{tr}_NE{yr}" for tr in "Lab" for yr in ("2021", "2025")}


def _read_table(path: Path) -> list[dict[str, str]]:
    with open(path) as fh:
        rows = [l.rstrip("\n").split("\t") for l in fh]
    return [dict(zip(rows[0], r)) for r in rows[1:]]


def step_call_tiles(work_dir: Path) -> None:
    names = [l.strip() for l in open(work_dir / "data" / "kmer_presence.tsv.names") if l.strip()]
    n_lines = len(names)
    tiles = collections.defaultdict(list)
    with open(work_dir / "data" / "kmer_presence.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["set"] != "TILE":
                continue
            v = np.frombuffer(r["presence"].encode(), dtype=np.uint8) - 48 if r["in_table"] == "1" else np.zeros(n_lines, np.uint8)
            tiles[(r["gene"], r["group"])].append(v)

    sd2 = data_path("Supplementary_Data_2_accessions_phenotypes_PCs_v5.csv")
    with open(sd2) as fh:
        plat = {
            r["vcf_sample_id"]: (r["kmer_column_platform_v4"], r["kmer_column_depth_x_v4"])
            for r in csv.DictReader(fh)
            if r["in_v4_916"] == "1"
        }
    genes = sorted({g for g, _ in tiles})
    cols, mat = [], []
    for g in genes:
        allv = np.array([v for (gg, _e), vs in tiles.items() if gg == g for v in vs])
        cols.append(f"{g}_all")
        mat.append(allv.mean(0))
        for gg, e in sorted(tiles, key=lambda x: (x[0], int(x[1][4:]))):
            if gg == g:
                cols.append(f"{g}_{e}")
                mat.append(np.array(tiles[(gg, e)]).mean(0))
    mat = np.array(mat)
    (work_dir / "results").mkdir(parents=True, exist_ok=True)
    with open(work_dir / "results" / "tile_fractions_916.tsv", "w") as f:
        f.write("line\tplatform\tdepth_x\t" + "\t".join(cols) + "\n")
        for i, s in enumerate(names):
            f.write(f"{s}\t{plat[s][0]}\t{plat[s][1]}\t" + "\t".join(f"{x:.3f}" for x in mat[:, i]) + "\n")




def step_finalize_calls(work_dir: Path) -> None:
    with open(work_dir / "data" / "allele_definitions.tsv") as fh:
        adef = {r["allele"]: r for r in csv.DictReader(fh, delimiter="\t")}
    with open(work_dir / "results" / "kmer_allele_calls_916.tsv") as fh:
        calls = list(csv.DictReader(fh, delimiter="\t"))
    lines = [r["line"] for r in calls]
    sd2 = data_path("Supplementary_Data_2_accessions_phenotypes_PCs_v5.csv")
    with open(sd2) as fh:
        plat = {r["vcf_sample_id"]: r["kmer_column_platform_v4"] for r in csv.DictReader(fh) if r["in_v4_916"] == "1"}
    homo = {"dfr-72insG", "dfr-883delG", "dfr-1033delG", "ccr-159delG", "ccr-164delC", "ccr-447delG", "ca-42delG", "ca-96delC", "ca-461delG"}
    cand_vcf = str(work_dir / "data" / "vcf_candidate_genes.vcf.gz")
    vs = subprocess.run(["bcftools", "query", "-l", cand_vcf], capture_output=True, text=True, check=True).stdout.split()
    gt = subprocess.run(
        ["bcftools", "query", "-r", "3:63539010-63539010", "-f", "[%GT\t]\n", cand_vcf],
        capture_output=True, text=True, check=True,
    ).stdout.strip().split("\t")
    del24 = {s: {"0/0": 0, "1/1": 2}.get(g.replace("|", "/")) for s, g in zip(vs, gt)}

    alleles = list(adef)
    final = {a: {} for a in alleles}
    fsrc = {a: {} for a in alleles}
    for r in calls:
        s = r["line"]
        for a in alleles:
            c, why = r[a], r[a + "_src"]
            if c in ("carrier", "noncarrier"):
                final[a][s], fsrc[a][s] = c, why
                continue
            pr, gr = map(int, r[a + "_pR/gR"].split("/"))
            if a in homo and why == "conflict" and gr and pr / gr >= 0.9 and plat[s] == "Ultima":
                final[a][s], fsrc[a][s] = "noncarrier", "homopolymer_rule"
                continue
            if why == "conflict" and gr and pr / gr >= 0.9:
                final[a][s], fsrc[a][s] = "noncarrier", "REF_junction_rule"
                continue
            if a == "ccr-del24" and del24.get(s) in (0, 2):
                final[a][s], fsrc[a][s] = ("carrier" if del24[s] == 2 else "noncarrier"), "vcf"
                continue
            final[a][s] = "unresolved_rare" if why == "noALTkmers" else "unresolved"
            fsrc[a][s] = why

    genes = {"G230900": "DFR", "G233200": "CCR", "G234200": "CA"}
    pooled = {g: [a for a in alleles if adef[a]["gene"] == g and adef[a]["pooled_default"] == "1"] for g in genes}

    def status(s, al):
        if any(final[a][s] == "carrier" for a in al):
            return "LoF"
        if any(final[a][s] == "unresolved" for a in al):
            return "NA"
        return "functional"

    with open(work_dir / "results" / "r_calls_916.tsv", "w") as f:
        f.write("line\tkmer_platform\t" + "\t".join(f"{a}\t{a}_source" for a in alleles) + "\t" +
                "\t".join(f"{genes[g]}_status\t{genes[g]}_rare_unresolved\t{genes[g]}_LoF_alleles" for g in genes) + "\tanyR_LoF\n")
        for s in lines:
            st = {g: status(s, pooled[g]) for g in genes}
            anyr = "LoF" if "LoF" in st.values() else ("NA" if "NA" in st.values() else "functional")
            f.write(
                f"{s}\t{plat[s]}\t" + "\t".join(f"{final[a][s]}\t{fsrc[a][s]}" for a in alleles) + "\t" +
                "\t".join(
                    f"{st[g]}\t{int(any(final[a][s] == 'unresolved_rare' for a in pooled[g]))}\t"
                    f"{','.join(a for a in pooled[g] if final[a][s] == 'carrier') or '-'}"
                    for g in genes
                ) + f"\t{anyr}\n"
            )

    with open(work_dir / "results" / "fill_summary.tsv", "w") as f:
        f.write("allele\tgene\tpooled\tassembly_carriers\tcarriers\tcarrier_lines\tnoncarriers\tunresolved\tunresolved_rare_untypable\tby_kmer_strict\tby_kmer_relaxed\tby_homopolymer_rule\tby_REF_junction_rule\tby_vcf\n")
        for a in alleles:
            c = collections.Counter(final[a].values())
            sr = collections.Counter(fsrc[a][s] for s in lines if final[a][s] in ("carrier", "noncarrier"))
            car = sorted(s for s in lines if final[a][s] == "carrier")
            f.write(
                f"{a}\t{adef[a]['gene']}\t{adef[a]['pooled_default']}\t{adef[a]['assembly_carriers']}\t{c['carrier']}\t"
                f"{','.join(car) if len(car) <= 40 else str(len(car))}\t{c['noncarrier']}\t{c['unresolved']}\t{c['unresolved_rare']}\t"
                f"{sr['kmer_strict']}\t{sr['kmer_relaxed']}\t{sr['homopolymer_rule']}\t{sr['REF_junction_rule']}\t{sr['vcf']}\n"
            )


def _load_r_context(work_dir: Path):
    lof_dir = data_path("v4_lof_calls")
    wvcf = str(data_path("v4_downstream", "candidate_followup", "R_locus", "data", "vcf_chr3_63.0_64.5.vcf.gz"))
    r_rows = _read_table(work_dir / "results" / "r_calls_916.tsv")
    lines = [r["line"] for r in r_rows]
    idx = {s: i for i, s in enumerate(lines)}
    y_map = {r["line"]: r for r in _read_table(lof_dir / "combined" / "results" / "allele_indicators_916.tsv")}
    y1c = {r["line"]: r["class_v2"] for r in _read_table(lof_dir / "y1" / "results" / "y1_allele_calls_v2_916.tsv")}
    t_map = {r["line"]: r for r in _read_table(lof_dir / "tan1_tan2" / "results" / "tan_calls_916.tsv")}
    assert set(y_map) == set(lines) == set(t_map)

    y1lof = np.array([y_map[s]["y1_anyLoF"] == "1" for s in lines])
    y1func = ~y1lof
    y1intact = np.array([y1c[s] == "intact" for s in lines])
    t1 = np.array([t_map[s]["Tan1_status"] for s in lines])
    t2 = np.array([t_map[s]["Tan2_status"] for s in lines])
    tannull = np.where((t1 == "LoF") | (t2 == "LoF"), 1.0, np.where((t1 == "functional") & (t2 == "functional"), 0.0, np.nan))

    allele = lambda a: np.array([2.0 if r[a] == "carrier" else 0.0 if r[a] in ("noncarrier", "unresolved_rare") else np.nan for r in r_rows])
    status = lambda c: np.array([2.0 if r[c] == "LoF" else 0.0 if r[c] == "functional" else np.nan for r in r_rows])
    var_map = {
        "anyR_LoF": status("anyR_LoF"), "CCR_anyLoF": status("CCR_status"),
        "DFR_anyLoF": status("DFR_status"), "CA_anyLoF": status("CA_status"),
        "ccr-111_128del": allele("ccr-111_128del"), "ccr-164delC": allele("ccr-164delC"),
        "ctrl_dfr-1033delG": allele("dfr-1033delG"), "ctrl_ccr-del24": allele("ccr-del24"),
    }

    vs = subprocess.run(["bcftools", "query", "-l", wvcf], capture_output=True, text=True, check=True).stdout.split()
    q = subprocess.run(
        ["bcftools", "query", "-i", "N_ALT=1", "-r", f"3:{WSTART}-{WEND}", "-f", "%CHROM:%POS:%REF:%ALT[\t%GT]\n", wvcf],
        capture_output=True, text=True, check=True,
    ).stdout.strip().split("\n")
    code = {"0/0": 0.0, "0|0": 0.0, "0/1": 1.0, "1/0": 1.0, "0|1": 1.0, "1|0": 1.0, "1/1": 2.0, "1|1": 2.0}
    snpids, g_mat = [], []
    vix = np.array([vs.index(s) for s in lines])
    for line in q:
        t = line.split("\t")
        snpids.append(t[0])
        g_mat.append(np.array([code.get(x, np.nan) for x in t[1:]])[vix])
    g_mat = np.array(g_mat)
    snpi = {s: i for i, s in enumerate(snpids)}
    for ld in LEADS:
        var_map["SNP_" + ld] = g_mat[snpi[ld]]
    return lines, idx, y1func, y1intact, tannull, var_map, snpids, g_mat


def _run_lmm_batch(v_dict, trait: str, keep, cv, idx):
    ids, ph, w_mat, k_mat = lmm_panicle.load(trait, CHROM)
    ix = np.array([idx[s] for s in ids])
    y = np.where(keep[ix], ph, np.nan)
    cvv = [np.where(np.isnan(v[ix]), np.nanmean(v[ix]), v[ix]) for v in cv.values()]
    ww = np.column_stack([w_mat] + cvv) if cvv else w_mat
    ok = ~np.isnan(y)
    yy, wo = y[ok], ww[ok]
    s_eig, u_eig = np.linalg.eigh(k_mat[np.ix_(ok, ok)])
    s_eig = np.clip(s_eig, 0, None)
    (l0, *_), _ = lmm_panicle.fit(yy, wo, s_eig, u_eig)
    proj = wo @ np.linalg.pinv(wo)
    res = []
    for k, v in v_dict.items():
        x = v[ix][ok].copy()
        m = np.isnan(x)
        if m.all():
            continue
        if m.any():
            x[m] = x[~m].mean()
        if x.std() == 0:
            continue
        xc = x - proj @ x
        if 1 - (xc @ xc) / ((x - x.mean()) @ (x - x.mean())) >= 0.9999:
            continue
        x_mat = np.column_stack([wo, x])
        (l1, b, xtx, s2), _ = lmm_panicle.fit(yy, x_mat, s_eig, u_eig)
        qq = wo.shape[1]
        se = np.sqrt(s2 * np.linalg.inv(xtx)[qq, qq])
        res.append({"rs": k, "beta": b[qq], "se": se, "p_lrt": chi2.sf(max(2 * (l1 - l0), 0), 1)})
    return res, y, ix


def step_lmm_alleles(work_dir: Path) -> None:
    lines, idx, y1func, y1intact, tannull, var_map, snpids, g_mat = _load_r_context(work_dir)
    nl = len(lines)
    (work_dir / "results").mkdir(parents=True, exist_ok=True)
    with open(work_dir / "results" / "r_lmm_panicle_alleles.tsv", "w") as out_a, open(
        work_dir / "results" / "r_lmm_panicle_window_scan.tsv", "w"
    ) as out_b:
        out_a.write("trait\tscenario\tvariable\tcovariate_extra\tn_pheno\tn_carriers_pheno\tn_miss_geno\tbeta\tse\tcarrier_effect_2beta\tp_lrt\tR2_LR\tcarrier_mean\tnoncarrier_mean\n")
        out_b.write("trait\tscenario\trs\tps\tn_pheno\tn_alt_pheno\taf_pheno\tbeta\tse\tp_lrt\n")
        for t, trait in TRAITS.items():
            allm = np.ones(nl, bool)
            y1f = y1func.astype(float) * 2
            scen = [
                ("all", allm, {}), ("Y1func", y1func, {}), ("Y1intact", y1intact, {}),
                ("cond_Y1", allm, {"Y1func": y1f}), ("Y1func_condTan", y1func, {"tannin_null": tannull}),
            ]
            for sc, m, cv in scen:
                res, y, ix = _run_lmm_batch(var_map, trait, m, cv, idx)
                for r in res:
                    v = var_map[r["rs"]][ix]
                    ok = ~np.isnan(y)
                    p = float(r["p_lrt"])
                    l_stat = chi2.isf(p, 1) if p > 0 else np.inf
                    car = (v >= 1) & ok if r["rs"].startswith("SNP_") else (v == 2) & ok
                    non = (v == 0) & ok
                    out_a.write(
                        f"{t}\t{sc}\t{r['rs']}\t{','.join(cv) or '-'}\t{ok.sum()}\t{car.sum()}\t{int((np.isnan(v) & ok).sum())}\t"
                        f"{float(r['beta']):.4g}\t{float(r['se']):.4g}\t{2 * float(r['beta']):.4g}\t{p:.3g}\t"
                        f"{1 - np.exp(-l_stat / ok.sum()):.4f}\t{np.nanmean(y[car]) if car.any() else np.nan:.3f}\t{np.nanmean(y[non]):.3f}\n"
                    )
            for var in ["anyR_LoF", "CCR_anyLoF", "SNP_" + LEADS[0], "SNP_" + LEADS[1]]:
                x = var_map[var]
                inter = np.where(np.isnan(x), np.nan, (x > 0).astype(float) * y1func * 2)
                res, y, ix = _run_lmm_batch({f"{var}_x_Y1func": inter}, trait, allm, {"main": x, "Y1func": y1f}, idx)
                for r in res:
                    v = inter[ix]; ok = ~np.isnan(y); p = float(r["p_lrt"]); l_stat = chi2.isf(p, 1) if p > 0 else np.inf
                    car = (v == 2) & ok
                    out_a.write(
                        f"{t}\tinteraction\t{r['rs']}\tmain,Y1func\t{ok.sum()}\t{car.sum()}\t{int((np.isnan(v) & ok).sum())}\t"
                        f"{float(r['beta']):.4g}\t{float(r['se']):.4g}\t{2 * float(r['beta']):.4g}\t{p:.3g}\t"
                        f"{1 - np.exp(-l_stat / ok.sum()):.4f}\t{np.nanmean(y[car]) if car.any() else np.nan:.3f}\t{np.nanmean(y[(v == 0) & ok]):.3f}\n"
                    )
            out_a.flush()
            for sc, m, cv in [("all", allm, {}), ("Y1func", y1func, {}), ("Y1func_condTan", y1func, {"tannin_null": tannull})]:
                v_win = {s: g_mat[i] for i, s in enumerate(snpids)}
                res, y, ix = _run_lmm_batch(v_win, trait, m, cv, idx)
                ok = ~np.isnan(y)
                for r in res:
                    g = v_win[r["rs"]][ix][ok]; gg = g[~np.isnan(g)]
                    out_b.write(
                        f"{t}\t{sc}\t{r['rs']}\t{r['rs'].split(':')[1]}\t{ok.sum()}\t{int((gg >= 1).sum())}\t"
                        f"{gg.mean() / 2 if len(gg) else np.nan:.4f}\t{r['beta']:.6e}\t{r['se']:.6e}\t{r['p_lrt']:.6e}\n"
                    )
                out_b.flush()


def step_lmm_nonref(work_dir: Path) -> None:
    lines, idx, y1func, _y1intact, _tannull, var_map, _snpids, _g_mat = _load_r_context(work_dir)
    nl = len(lines)
    v4n = data_path("v4_downstream", "candidate_followup", "R_locus", "nonref")
    nv = _read_table(v4n / "data" / "nonref_variables_916.tsv")
    nvi = {r["line"]: r for r in nv}
    for k in nv[0]:
        if k != "line":
            var_map[k] = np.array([np.nan if nvi[s][k] == "NA" else float(nvi[s][k]) for s in lines])
    hs = {r["line"]: r for r in _read_table(v4n / "data" / "hap_scores_916.tsv")}
    var_map["aHap_tagscore>=0.8"] = np.array([2.0 if float(hs[s]["hap_score_63930955"]) >= 0.8 else 0.0 for s in lines])
    for k in ["anyR_LoF", "CCR_anyLoF", "DFR_anyLoF", "CA_anyLoF", "ccr-111_128del", "ccr-164delC", "ctrl_dfr-1033delG", "ctrl_ccr-del24"]:
        var_map.pop(k)
    lead = var_map["SNP_" + LEADS[0]]
    seg = var_map["seg_63.515_2.2kb_present"]
    hap = var_map["aHap_tagscore>=0.8"]

    out_dir = work_dir / "nonref" / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "nonref_lmm_panicle.tsv", "w") as out_a:
        out_a.write("trait\tscenario\tvariable\tcovariate_extra\tn_pheno\tn_carriers_pheno\tn_miss_geno\tbeta\tse\tcarrier_effect_2beta\tp_lrt\tR2_LR\tcarrier_mean\tnoncarrier_mean\n")
        for t, trait in TRAITS.items():
            allm = np.ones(nl, bool)
            y1f = y1func.astype(float) * 2
            scen = [
                ("all", allm, {}), ("Y1func", y1func, {}), ("cond_Y1", allm, {"Y1func": y1f}),
                ("cond_lead63930955", allm, {"lead": lead}), ("cond_seg63.515", allm, {"seg": seg}),
                ("cond_aHap", allm, {"aHap": hap}), ("Y1func_cond_lead", y1func, {"lead": lead}),
            ]
            for sc, m, cv in scen:
                res, y, ix = _run_lmm_batch(var_map, trait, m, cv, idx)
                for r in res:
                    v = var_map[r["rs"]][ix]; ok = ~np.isnan(y); p = float(r["p_lrt"])
                    l_stat = chi2.isf(p, 1) if p > 0 else np.inf
                    car = (v >= 1) & ok if r["rs"].startswith("SNP_") else (v == 2) & ok
                    non = (v == 0) & ok
                    out_a.write(
                        f"{t}\t{sc}\t{r['rs']}\t{','.join(cv) or '-'}\t{ok.sum()}\t{car.sum()}\t{int((np.isnan(v) & ok).sum())}\t"
                        f"{float(r['beta']):.4g}\t{float(r['se']):.4g}\t{2 * float(r['beta']):.4g}\t{p:.3g}\t"
                        f"{1 - np.exp(-l_stat / ok.sum()):.4f}\t{np.nanmean(y[car]) if car.any() else np.nan:.3f}\t{np.nanmean(y[non]):.3f}\n"
                    )
                out_a.flush()


def step_make_tables(work_dir: Path) -> None:
    with open(work_dir / "data" / "assembly_taxonomy.tsv") as fh:
        tax = {r["sample"]: r["taxon_group"] for r in csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t")}
    with open(work_dir / "results" / "fill_summary.tsv") as fh:
        fs = {r["allele"]: r for r in csv.DictReader(fh, delimiter="\t")}
    with open(work_dir / "data" / "allele_definitions.tsv") as fh:
        ad = {r["allele"]: r for r in csv.DictReader(fh, delimiter="\t")}
    verdict = {
        "dfr-72insG": "real in assembly only; no carrier among 916 lines (no ALT k-mer in table, i.e. < 5 carriers)",
        "dfr-883delG": "no panel carrier (ALT k-mers only in Ultima lines with full REF = homopolymer error); Leoti not in panel; Leoti assembly has frameshifts in all 3 genes",
        "dfr-1033delG": "control (C-terminal extension, not LoF); 3 panel carriers; NOT supported by the PI554646 panel line (same haplotype, 574/575 SNPs) -> assembly error in PI554646, allele real elsewhere",
        "ccr-111_128del": "3 panel carriers (PI656073 good support; SC1114 moderate; PI533867 weak: 5.5x Ultima, exon-1 GC dropout)",
        "ccr-136delG": "no panel carrier typed (no ALT k-mer in table)",
        "ccr-159delG": "NOT supported by the PI574406 panel line (same haplotype, 608/608 SNPs; REF junction present) -> assembly error",
        "ccr-164delC": "1 panel carrier (PI534026, 13/14 ALT groups, 0/28 REF)",
        "ccr-447delG": "no panel carrier (Ultima homopolymer-error k-mers only)",
        "ccr-ins411": "no panel carrier (ALT C-run k-mers occur with full REF in 343 lines)",
        "ccr-del24": "control (in-frame 8-aa deletion); 31 panel carriers; k-mer and VCF 3:63539010 agree; 7/7 assembly-panel lines concordant",
        "ca-42delG": "no panel carrier (Ultima homopolymer-error k-mers only); ChineseAmber assembly has 8 scattered 1-bp CDS deletions",
        "ca-96delC": "no panel carrier typed; PI510757 assembly has 4 scattered 1-bp CDS deletions",
        "ca-461delG": "no panel carrier typed; PI601552 dropped from v4",
        "ca-acc8": "NOT supported by the PI554646 panel line (same haplotype) -> assembly error",
        "ca-1239delC": "no panel carrier typed",
        "ca-1239insCT": "no panel carrier typed",
    }
    with open(work_dir / "results" / "allelic_series.tsv", "w") as f:
        f.write("gene\tallele\tLoF_pooled\tlesion\tassemblies\tassembly_taxon\tpanel_carriers\tpanel_carrier_lines\tpanel_unresolved\tpanel_untypable_rare\tverdict\n")
        for a, r in ad.items():
            asm = r["assembly_carriers"].split(",")
            t = ",".join(sorted({tax.get(x, "?") for x in asm}))
            f.write(
                f"{r['gene']}\t{a}\t{r['pooled_default']}\t{r['description']}\t"
                f"{r['assembly_carriers'] if len(asm) < 6 else str(len(asm)) + ' assemblies'}\t{t}\t"
                f"{fs[a]['carriers']}\t{fs[a]['carrier_lines'] if int(fs[a]['carriers']) < 10 else '(see r_calls_916.tsv)'}\t"
                f"{fs[a]['unresolved']}\t{fs[a]['unresolved_rare_untypable']}\t{verdict[a]}\n"
            )
        f.write(
            f"G230900\tdfr-region-gap\t-\tDFR window absent from chr3 and whole assembly; 17-18 kb missing at an N-run (assembly gap)\t"
            f"PI532566,R931-9452-2\t{tax['PI532566']},{tax['R931-9452-2']}\t0\t-\t-\t-\t"
            "unresolved (assembly gap); no panel line lacks DFR tile k-mers (all 916 >= 0.5 of 740 tiles)\n"
        )
        f.write(
            f"G233200\tccr-exon1-gap\t-\tapparent exon-1 deletions (116 / 127 bp; 8-bp ins with N) ending at N-runs\t"
            f"PI532566,R931-9452-2,IS12661\t{tax['PI532566']},{tax['R931-9452-2']},{tax['IS12661']}\t-\t-\t-\t-\tassembly gaps, not called\n"
        )
    a_df = pd.read_csv(work_dir / "results" / "r_lmm_panicle_alleles.tsv", sep="\t")
    a_df["p_bonf3"] = np.minimum(1, a_df["p_lrt"] * 3)
    keep = a_df[a_df.scenario.isin(["all", "Y1func", "cond_Y1", "Y1func_condTan", "interaction"])]
    keep.to_csv(work_dir / "results" / "table_assoc.tsv", sep="\t", index=False)


STEPS = {
    "call_tiles": step_call_tiles,
    "finalize_calls": step_finalize_calls,
    "lmm_alleles": step_lmm_alleles,
    "lmm_nonref": step_lmm_nonref,
    "make_tables": step_make_tables,
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--step", choices=["all", *STEPS.keys()], default="all")
    parser.add_argument("--workdir", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    selected = list(STEPS.keys()) if args.step == "all" else [args.step]
    for name in selected:
        STEPS[name](args.workdir)


if __name__ == "__main__":
    main()
