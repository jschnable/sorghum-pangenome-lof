#!/usr/bin/env python3
r"""Generate all manuscript main and supplementary LaTeX tables.

Consolidates:
  - main_loci:   main_loci_summary.tex (Main Table 1) and loci_table_v5.tex (Supp. Table S1)
  - supp_traits: supp_traits_37.tex (all 37 supporting phenotypes + 3 LoF-GWAS-only traits)
  - supp_hits:   supp_lof_top_hits.tex (top 20-trait LoF burden hits + 5 conditional SKAT-O genes)

Usage:
  python build_manuscript_tables.py
  python build_manuscript_tables.py main_loci supp_hits
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import pandas as pd

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path, table_path

BONF = 0.05 / 6422916  # 7.784626e-9


def _fmt_p_bold(p: float, bold: bool = False) -> str:
    m, x = f"{p:.1e}".split("e")
    core = f"{m}\\times10^{{{int(x)}}}"
    return f"$\\mathbf{{{core}}}$" if bold else f"${core}$"


def _fmt_p_general(p: float | None) -> str:
    if p is None or (isinstance(p, float) and math.isnan(p)):
        return "---"
    if p >= 0.01:
        return f"${p:.2f}$"
    if p >= 0.001:
        return f"${p:.3f}$"
    exp = int(math.floor(math.log10(p)))
    mant = p / (10.0 ** exp)
    if mant >= 9.95:
        mant /= 10.0
        exp += 1
    return f"${mant:.1f}\\times10^{{{exp}}}$"


def _fmt_beta(b: float) -> str:
    s = f"{b:.2f}"
    return f"$-{s[1:]}$" if s.startswith("-") else f"${s}$"


def _fmt_locus_tex(loc: str) -> str:
    if loc == "Y1":
        return r"\textit{Y1}"
    if loc == "SbLAC14":
        return r"\textit{SbLAC14}"
    if loc == "SbF3'H3":
        return r"\textit{SbF3$'$H3}"
    return loc


def _tex_escape(s: object) -> str:
    if not isinstance(s, str):
        return ""
    s = s.replace("\u2011", "-").replace("\u2013", "--").replace("\u2014", "---").replace("\u202f", " ")
    return s.replace("&", "\\&").replace("%", "\\%").replace("_", "\\_").replace("#", "\\#")


def build_main_loci_tables() -> None:
    """Build Main Table 1 (main_loci_summary.tex) and Supp. Table S1 (loci_table_v5.tex)."""
    loci = [
        ("Y1",         "Y1",         "1:72543914:G:A", 72543914),
        ("SbLAC14",    "SbLAC14",    "4:60898448:A:T", 60898448),
        ("chr2_58.92", "chr2 58.92", "2:58919706:G:C", 58919706),
        ("SbF3'H3",    "SbF3'H3",    "4:57737075:C:T", 57737075),
        ("chr1_67.95", "chr1 67.95", "1:67968090:G:A", 67960000),
        ("chr8_64.44", "chr8 64.44", "8:64345868:T:C", 64390000),
        ("chr8_65.1",  "chr8 65.1",  "8:65105121:C:CT", 65105121),
        ("chr4_60.47", "chr4 60.47", "4:60475486:T:C", 60470000),
        ("chr1_26.1",  "chr1 26.1",  "1:26105319:G:A", 26105319),
    ]
    clean_replacements = {
        ("SbLAC14", "a*", 2025): (0.082, 2.834606e-10),
        ("SbLAC14", "b*", 2025): (0.678, 2.460179e-06),
        ("SbF3'H3", "b*", 2025): (0.196, 3.391060e-07),
        ("SbLAC14", "L*", 2021): (None,  3.730800e-12),
        ("SbLAC14", "a*", 2021): (None,  4.578700e-11),
        ("chr2 58.92", "b*", 2021): (None, 3.559500e-04),
        ("SbF3'H3", "L*", 2021): (None,  2.111300e-04),
        ("chr8 64.44", "b*", 2021): (None, 3.181700e-05),
    }

    gdir = data_path("v5_downstream", "gwas_tables")
    w_df = pd.read_csv(gdir / "windows_v5.tsv", sep="\t")
    w_df = w_df[w_df.version == "v5"]
    k_df = pd.read_csv(gdir / "kmer_loci_v5_ids_250kb.tsv", sep="\t")
    k_df = k_df[(k_df.trait.str.endswith("NE2025") & (k_df.version == "v5")) |
                (k_df.trait.str.endswith("NE2021") & (k_df.version == "v4"))]
    ka_df = (
        pd.read_csv(gdir / "kmer_ids_stats_250_v5.tsv", sep="\t")
        .drop_duplicates(["trait", "kmer_id"])
        .set_index(["trait", "kmer_id"])
    )

    clean_rows = []
    for key, lab, lead, ctr in loci:
        for y in (2025, 2021):
            for t in "Lab":
                w = w_df[(w_df.locus == key) & (w_df.year == y) & (w_df.trait == t)]
                lead_row = w[w.rs == lead].iloc[0]
                best_row = w[(w.pos - ctr).abs() <= 250000].sort_values("p_lrt").iloc[0]
                k_row = k_df[(k_df.locus == key) & (k_df.trait == f"seed_{t}_NE{y}")].iloc[0]
                ka = ka_df.loc[(k_row.trait, k_row.kmer_id)] if (k_row.trait, k_row.kmer_id) in ka_df.index else None
                k_af = float(ka.af) if ka is not None else None
                k_p = float(k_row.best_p)
                rkey = (lab, t + "*", y)
                if rkey in clean_replacements:
                    k_af, k_p = clean_replacements[rkey]
                clean_rows.append(dict(
                    locus=lab, trait=t + "*", year=y, lead=lead,
                    lead_af=float(lead_row.af), lead_beta=float(lead_row.beta), lead_p=float(lead_row.p_lrt),
                    best_p=float(best_row.p_lrt), kmer_af=k_af, kmer_p=k_p,
                ))

    s1_path = table_path("loci_table_v5.tex")
    with open(s1_path, "w") as o:
        o.write("% v5 (916-line panel, v2.4 phenotypes). Marker PANICLE 0.6.0 LOCO MLM LRT p "
                "(lead = fixed per-locus marker; best = best marker within +-250 kb); bold = below 7.79e-9. "
                "k-mer = best homopolymer-filtered (max_hp < 9) placed k-mer within +-250 kb.\n")
        o.write("\\begin{tabular}{llrlrrlrlr}\n\\toprule\n")
        o.write("Locus & Trait & Year & Lead marker & AF & $\\beta$ & $p$ (lead) & $p$ (best marker) & k-mer AF & $p$ (best k-mer)\\\\\n")
        o.write("\\midrule\n")
        prev_locus = None
        for d in clean_rows:
            if prev_locus is not None and d["locus"] != prev_locus:
                o.write("\\addlinespace[4pt]\n")
            prev_locus = d["locus"]
            kmer_af_s = f"{d['kmer_af']:.3f}" if (d["kmer_af"] is not None and not math.isnan(d["kmer_af"])) else "--"
            o.write(
                f"{_fmt_locus_tex(d['locus'])} & ${d['trait'][0]}^*$ & {d['year']} & {d['lead']} & "
                f"{d['lead_af']:.3f} & {_fmt_beta(d['lead_beta'])} & "
                f"{_fmt_p_bold(d['lead_p'], d['lead_p'] < BONF)} & {_fmt_p_bold(d['best_p'], d['best_p'] < BONF)} & "
                f"{kmer_af_s} & {_fmt_p_bold(d['kmer_p'], False)}\\\\\n"
            )
        o.write("\\bottomrule\n\\end{tabular}\n")
    print("Wrote", s1_path)

    lookup = {(d["locus"], d["trait"], d["year"]): d for d in clean_rows}
    pooled_lof = {
        ("Y1", "a*"): (1.61e-87, 3.84e-62),
        ("SbLAC14", "L*"): (1.73e-13, 6.59e-13),
    }
    main_spec = [
        ("Y1",         r"\textit{Y1} (\textit{Sobic.001G398100})",            "1:72,543,914", "a*", "Yes ($\\ge 6$)"),
        ("SbLAC14",    r"\textit{SbLAC14} (\textit{Sobic.004G236000})",       "4:60,898,448", "L*", "No (flavonol)"),
        ("chr2 58.92", r"chr2 58.92 (\textit{Z}; \textit{Sobic.002G190200})", "2:58,919,706", "L*", "Yes (2)"),
        ("SbF3'H3",    r"\textit{SbF3$'$H3} (\textit{Sobic.004G200900})",     "4:57,737,075", "a*", "Yes (1)"),
        ("chr8 64.44", r"chr8 64.44",                                         "8:64,345,868", "L*", "No"),
        ("chr8 65.1",  r"chr8 65.1",                                          "8:65,105,121", "L*", "No"),
        ("chr4 60.47", r"chr4 60.47",                                         "4:60,475,486", "a*", "No (unresolved)"),
        ("chr1 67.95", r"chr1 67.95",                                         "1:67,968,090", "a*", "No (opt.\\ var.)"),
        ("chr1 26.1",  r"chr1 26.1",                                          "1:26,105,319", "a*", "No (unresolved)"),
    ]
    fmt_pair = lambda p25, p21: f"{_fmt_p_bold(p25, p25 < BONF)} / {_fmt_p_bold(p21, p21 < BONF)}"

    t1_path = table_path("main_loci_summary.tex")
    with open(t1_path, "w") as o:
        o.write("% Main Table 1: compact 9-locus summary (v5 PANICLE 0.6.0 LOCO MLM + homopolymer-filtered max_hp < 9 k-mer GWAS + pooled LoF LMM).\n")
        o.write("% Bold indicates p < 7.79e-9 (raw marker Bonferroni threshold, 0.05 / 6,422,916).\n")
        o.write("\\begin{tabular}{llcllll}\n\\toprule\n")
        o.write("Locus (candidate) & Lead marker (v5.1) & Primary trait & Best marker $p$ (2025 / 2021) & Best clean k-mer $p$ (2025 / 2021) & Pooled LoF $p$ (2025 / 2021) & Prior direct color\\\\\n")
        o.write("\\midrule\n")
        for key, label, lead_disp, trait, prior in main_spec:
            r25, r21 = lookup[(key, trait, 2025)], lookup[(key, trait, 2021)]
            m_str = fmt_pair(r25["best_p"], r21["best_p"])
            k_str = fmt_pair(r25["kmer_p"], r21["kmer_p"])
            lof_str = fmt_pair(*pooled_lof[(key, trait)]) if (key, trait) in pooled_lof else "--"
            o.write(f"{label} & {lead_disp} & ${trait[0]}^*$ & {m_str} & {k_str} & {lof_str} & {prior}\\\\\n")
        o.write("\\bottomrule\n\\end{tabular}\n")
    print("Wrote", t1_path)


def build_supp_traits_table() -> None:
    """Build supp_traits_37.tex (all 37 supporting traits + 3 LoF-GWAS-only traits)."""
    skat_dir = data_path("rv_clean_20261207", "skat", "summary")
    mani_path = data_path("rv_clean_20261207", "inputs", "trait_manifest_37.tsv")
    item5_dir = data_path("v5_downstream", "lof_census_results", "item5_assoc", "results_final_v39")

    mani = pd.read_csv(mani_path, sep="\t")
    skts = pd.read_csv(skat_dir / "skato_trait_summary.tsv", sep="\t")
    ph20 = pd.read_csv(item5_dir / "prep" / "phenotypes.tsv", sep="\t")
    t37 = mani.merge(skts[["trait", "n_samples", "lambda_GC", "calibration_tier"]], on="trait", how="left").set_index("trait")

    trait_meta = [
        ("seed_L_NE2025", "Seed lightness ($L^*$)", "2025 / NE", "CIELAB $L^*$ (raw primary; rank-INT)", "Yes", "Seed color (CIELAB)"),
        ("seed_a_NE2025", "Seed redness ($a^*$)", "2025 / NE", "CIELAB $a^*$ (raw primary; rank-INT)", "Yes", "Seed color (CIELAB)"),
        ("seed_b_NE2025", "Seed yellowness ($b^*$)", "2025 / NE", "CIELAB $b^*$ (raw primary; rank-INT)", "Yes", "Seed color (CIELAB)"),
        ("seed_L_NE2021", "Seed lightness ($L^*$)", "2021 / NE", "CIELAB $L^*$ (raw primary; rank-INT)", "Yes", "Seed color (CIELAB)"),
        ("seed_a_NE2021", "Seed redness ($a^*$)", "2021 / NE", "CIELAB $a^*$ (raw primary; rank-INT)", "Yes", "Seed color (CIELAB)"),
        ("seed_b_NE2021", "Seed yellowness ($b^*$)", "2021 / NE", "CIELAB $b^*$ (raw primary; rank-INT)", "Yes", "Seed color (CIELAB)"),
        ("seed_red_intensity_NE2025", "Seed red channel intensity", "2025 / NE", "0--255 sRGB BLUE (rank-INT)", "No", "Seed color (RGB)"),
        ("seed_green_intensity_NE2025", "Seed green channel intensity", "2025 / NE", "0--255 sRGB BLUE (rank-INT)", "No", "Seed color (RGB)"),
        ("seed_blue_intensity_NE2025", "Seed blue channel intensity", "2025 / NE", "0--255 sRGB BLUE (rank-INT)", "No", "Seed color (RGB)"),
        ("seed_red_intensity_NE2021", "Seed red channel intensity", "2021 / NE", "0--255 sRGB BLUE (rank-INT)", "No", "Seed color (RGB)"),
        ("seed_green_intensity_NE2021", "Seed green channel intensity", "2021 / NE", "0--255 sRGB BLUE (rank-INT)", "No", "Seed color (RGB)"),
        ("seed_blue_intensity_NE2021", "Seed blue channel intensity", "2021 / NE", "0--255 sRGB BLUE (rank-INT)", "No", "Seed color (RGB)"),
        ("seed_area_mm2_NE2025", "Seed projected area", "2025 / NE", "mm$^2$ BLUE (rank-INT)", "Yes", "Seed morphology"),
        ("seed_length_mm_NE2025", "Seed length", "2025 / NE", "mm BLUE (rank-INT)", "Yes", "Seed morphology"),
        ("seed_width_mm_NE2025", "Seed width", "2025 / NE", "mm BLUE (rank-INT)", "Yes", "Seed morphology"),
        ("thousand_kernel_weight_g_NE2025", "Thousand-kernel weight (TKW)", "2025 / NE", "g BLUE (rank-INT)", "Yes", "Seed morphology"),
        ("seed_area_mm2_NE2021", "Seed projected area", "2021 / NE", "mm$^2$ BLUE (rank-INT)", "Yes", "Seed morphology"),
        ("seed_length_mm_NE2021", "Seed length", "2021 / NE", "mm BLUE (rank-INT)", "Yes", "Seed morphology"),
        ("seed_width_mm_NE2021", "Seed width", "2021 / NE", "mm BLUE (rank-INT)", "Yes", "Seed morphology"),
        ("seed_mass_g_NE2025_QC", "Plot grain mass (QC)", "2025 / NE", "g BLUE (rank-INT)", "Yes", "Grain composition & mass"),
        ("seed_mass_g_NE2021", "Plot grain mass", "2021 / NE", "g BLUE (rank-INT)", "No", "Grain composition & mass"),
        ("oil_pct_NE2021_QC", "Grain oil content (QC)", "2021 / NE", "\\% dry wt BLUE (rank-INT)", "Yes", "Grain composition & mass"),
        ("protein_pct_NE2021", "Grain protein content", "2021 / NE", "\\% dry wt BLUE (rank-INT)", "No", "Grain composition & mass"),
        ("starch_pct_NE2021", "Grain starch content", "2021 / NE", "\\% dry wt BLUE (rank-INT)", "No", "Grain composition & mass"),
        ("ash_pct_NE2021", "Grain ash content", "2021 / NE", "\\% dry wt BLUE (rank-INT)", "No", "Grain composition & mass"),
        ("days_to_flower_NE2025", "Days to flowering", "2025 / NE", "Days BLUE (rank-INT)", "Yes$^{\\dagger}$", "Phenology & architecture"),
        ("days_to_flower_NE2021", "Days to flowering", "2021 / NE", "Days BLUE (rank-INT)", "Yes$^{\\dagger}$", "Phenology & architecture"),
        ("days_to_flower_MI2021", "Days to flowering", "2021 / MI", "Days BLUE (rank-INT)", "No", "Phenology & architecture"),
        ("plant_height_cm_NE2025", "Plant height", "2025 / NE", "cm BLUE (rank-INT)", "No", "Phenology & architecture"),
        ("flag_leaf_height_cm_NE2025", "Flag-leaf height", "2025 / NE", "cm BLUE (rank-INT)", "No", "Phenology & architecture"),
        ("flag_leaf_height_cm_NE2021", "Flag-leaf height", "2021 / NE", "cm BLUE (rank-INT)", "No", "Phenology & architecture"),
        ("panicle_length_cm_NE2025", "Panicle length", "2025 / NE", "cm BLUE (rank-INT)", "No", "Phenology & architecture"),
        ("leaf_number_NE2025", "Leaf number (QC)", "2025 / NE", "Count BLUE (rank-INT)", "No", "Phenology & architecture"),
        ("panicles_per_plant_NE2021", "Panicles per plant", "2021 / NE", "Count BLUE (rank-INT)", "No", "Phenology & architecture"),
        ("chlorophyll_concentration_umol_per_m2_NE2025", "Leaf chlorophyll content", "2025 / NE", "$\\mu$mol m$^{-2}$ BLUE (rank-INT)", "No", "Phenology & architecture"),
        ("anthracnose_aug13_NE2025", "Anthracnose severity (Aug 13)", "2025 / NE", "Visual score BLUE (rank-INT)", "No", "Foliar disease"),
        ("anthracnose_aug28_NE2025", "Anthracnose severity (Aug 28)", "2025 / NE", "Visual score BLUE (rank-INT)", "No", "Foliar disease"),
    ]
    assert len(trait_meta) == 37
    assert {x[0] for x in trait_meta} == set(t37.index), "Mismatch in 37 traits!"

    lines = [
        "% Supplementary Table: All 37 supporting phenotypes plus the 3 additional traits",
        "% tested in the 20-trait pangenome LoF GWAS (generated directly from disk).",
        "\\begin{adjustbox}{max width=\\textwidth}",
        "\\begin{tabular}{llclccc}",
        "\\toprule",
        "Trait & Year / Loc. & $n$ (GWAS / SKAT-O) & Scale & 20-trait LoF & SKAT-O $\\lambda_{\\mathrm{GC}}$ & Calibration tier\\\\",
        "\\midrule",
    ]
    cur_group = None
    for key, name, yr, scale, in20, grp in trait_meta:
        if grp != cur_group:
            if cur_group is not None:
                lines.append("\\addlinespace[3pt]")
            lines.append(f"\\multicolumn{{7}}{{l}}{{\\textit{{{_tex_escape(grp)}}}}}\\\\")
            cur_group = grp
        row = t37.loc[key]
        tier = "Primary" if row["calibration_tier"] == "Primary_well_calibrated" else "Inflated"
        lam = float(row["lambda_GC"])
        lam_str = f"\\textbf{{{lam:.3f}}}" if tier == "Inflated" else f"{lam:.3f}"
        lines.append(f"{name} & {yr} & {int(row['n_non_na'])} / {int(row['n_samples'])} & {scale} & {in20} & {lam_str} & {tier}\\\\")

    n_pc1_25 = int(ph20["seed_PC1_NE2025"].notna().sum())
    n_pc1_21 = int(ph20["seed_PC1_NE2021"].notna().sum())
    n_dis = int(ph20["disease"].notna().sum())
    n_ft21_lof = int(ph20["FT_NE2021"].notna().sum())
    n_ft25_lof = int(ph20["FT_NE2025"].notna().sum())
    lines += [
        "\\midrule",
        "\\multicolumn{7}{l}{\\textit{Additional phenotypes included in the 20-trait pangenome LoF GWAS only (not in 37-trait SKAT-O)}}\\\\",
        f"Seed color PC1 (2025)$^{{\\ddagger}}$ & 2025 / NE & {n_pc1_25} / --- & PC1 of $z$-scored RGB BLUEs (raw) & Yes & --- & ---\\\\",
        f"Seed color PC1 (2021)$^{{\\ddagger}}$ & 2021 / NE & {n_pc1_21} / --- & PC1 of per-line mean sRGB (raw) & Yes & --- & ---\\\\",
        f"Foliar disease severity (drone ExG) & Unrec. / NE & {n_dis} / --- & Drone excess-green \\% BLUE (raw) & Yes & --- & ---\\\\",
        "\\bottomrule",
        f"\\multicolumn{{7}}{{p{{24.5cm}}}}{{\\footnotesize Notes: All 37 supporting phenotypes were rank-inverse-normal-transformed (rank-INT) for the 37-trait marker GWAS and rare-variant SKAT-O (median $\\lambda_{{\\mathrm{{GC}}}} = 1.046$ across 30 Primary traits at $\\lambda_{{\\mathrm{{GC}}}} \\leq 1.30$ vs.\\ $1.579$ across 7 Inflated traits in bold); primary CIELAB seed-color GWAS ($L^*$, $a^*$, $b^*$) and the 20-trait pangenome LoF burden GWAS analyzed untransformed BLUEs (or raw PC1). $^{{\\dagger}}$Flowering time in the 20-trait LoF GWAS used the matching sufficient-N SpATS BLUEs ($n = {n_ft21_lof}$ in 2021, Spearman $\\rho = 1.000$; $n = {n_ft25_lof}$ in 2025, $\\rho = 1.000$). $^{{\\ddagger}}$Seed color PC1 summarizes overall grain lightness/color along the principal axis of per-line flatbed sRGB means in 2021 (Shrestha et al.\\ 2025) and $z$-scored SDSU VIBE RGB BLUEs in 2025.}}\\\\",
        "\\end{tabular}",
        "\\end{adjustbox}",
    ]
    out = table_path("supp_traits_37.tex")
    out.write_text("\n".join(lines) + "\n")
    print("Wrote", out)


def build_supp_lof_hits_table() -> None:
    """Build supp_lof_top_hits.tex (top 20-trait LoF hits + 5 conditional SKAT-O genes)."""
    skat_dir = data_path("rv_clean_20261207", "skat", "summary")
    item5_dir = data_path("v5_downstream", "lof_census_results", "item5_assoc", "results_final_v39")
    annot_gz = data_path("candidate_followup", "chr2_bed_trans", "data", "gene_annot.tsv.gz")

    gh = pd.read_csv(item5_dir / "classified" / "gene_hits_classified.tsv", sep="\t")
    gh_h = gh[gh["kind"] == "G_headline"].copy()
    gh_h["gene"] = gh_h["unit"].str.split("#").str[0]

    ab = pd.read_csv(item5_dir / "classified" / "AB" / "AB_gene_sets.tsv", sep="\t")
    ab_h = ab[ab["B_coding"] == "G_headline"][["trait", "gene", "set", "p_A", "BTx623_LoF", "allele_types"]]
    gh_h = gh_h.merge(ab_h, on=["trait", "gene"], how="left")

    fc = pd.read_csv(item5_dir / "multiallele" / "followup_conditional.tsv", sep="\t")
    fc["gene"] = fc["unit"].str.split("#").str[0]
    fc_map = {(r["trait"], r["gene"]): float(r["p_best_marker"]) for _, r in fc.iterrows()}

    ga_annot = pd.read_csv(annot_gz, sep="\t").set_index("gene")["function_phrase"].to_dict()
    gl = pd.read_csv(item5_dir / "classified" / "gene_level_all.tsv.gz", sep="\t",
                     usecols=["trait", "kind", "unit", "n_LoF", "p_lrt"])
    sp = pd.read_csv(item5_dir / "multiallele" / "screen_pooled.tsv", sep="\t")

    trait_label = {
        "seed_PC1_NE2025": "Seed PC1 (2025)", "seed_PC1_NE2021": "Seed PC1 (2021)",
        "seed_L_NE2025": "Seed $L^*$ (2025)", "seed_L_NE2021": "Seed $L^*$ (2021)",
        "seed_a_NE2025": "Seed $a^*$ (2025)", "seed_a_NE2021": "Seed $a^*$ (2021)",
        "seed_b_NE2025": "Seed $b^*$ (2025)", "seed_b_NE2021": "Seed $b^*$ (2021)",
        "FT_NE2021": "Flowering time (2021)", "FT_NE2025": "Flowering time (2025)",
        "seed_length_NE2025": "Seed length (2025)", "seed_length_NE2021": "Seed length (2021)",
        "seed_width_NE2025": "Seed width (2025)", "seed_width_NE2021": "Seed width (2021)",
        "seed_area_NE2025": "Seed area (2025)", "seed_area_NE2021": "Seed area (2021)",
        "seed_mass_NE2025": "Plot grain mass (2025)", "TKW_NE2025": "TKW (2025)",
        "oil_NE2021": "Grain oil \\% (2021)", "disease": "Foliar disease (ExG)",
        "seed_red_intensity_NE2025": "Seed red intensity (2025)",
        "ash_pct_NE2021": "Grain ash \\% (2021)",
        "seed_blue_intensity_NE2021": "Seed blue intensity (2021)",
    }
    gene_symbol = {
        "Sobic.001G398100": "\\textit{Y1}", "Sobic.004G236000": "\\textit{SbLAC14}",
        "Sobic.004G280800": "\\textit{Tan1}", "Sobic.001G341700": "\\textit{AT1/GS3}",
    }
    annot_overrides = {
        "Sobic.004G236000": "TT10-like laccase (polyphenol oxidase)",
        "Sobic.001G398100": "MYB transcription factor (pericarp pigmentation)",
        "Sobic.004G280800": "WD40 regulator of grain tannin biosynthesis",
        "Sobic.001G341700": "G-protein $\\gamma$ subunit; grain size \\& alkaline tolerance",
        "Sobic.001G387400": "Uncharacterized expressed protein",
        "Sobic.009G254600": "$\\alpha/\\beta$-hydrolase (strigolactone/karrikin signaling)",
        "Sobic.009G254800": "ATP-dependent Hsp70 folding chaperone",
        "Sobic.009G250000": "bHLH transcription factor (stomatal development)",
        "Sobic.009G258300": "Putative LOB-domain transcription factor",
        "Sobic.004G154000": "Root-expressed endo-1,4-$\\beta$-xylanase",
        "Sobic.004G064700": "Tubby-like transcriptional regulator (reproductive dev.)",
        "Sobic.004G261700": "ARID--Hsp20 transcription factor",
        "Sobic.007G153900": "NADH-dependent nitrate reductase",
        "Sobic.003G289900": "Epsin-like clathrin adaptor (membrane trafficking)",
        "Sobic.009G079500": "SCF ubiquitin ligase substrate adapter (LRR)",
        "Sobic.002G305200": "DUF3123 family protein of unknown function",
    }
    selected_pairs = [
        ("Sobic.001G398100", "seed_PC1_NE2025"), ("Sobic.001G398100", "seed_L_NE2025"),
        ("Sobic.009G254600", "FT_NE2021"), ("Sobic.009G254800", "FT_NE2021"),
        ("Sobic.004G236000", "seed_a_NE2025"), ("Sobic.004G236000", "seed_L_NE2025"),
        ("Sobic.009G250000", "FT_NE2021"), ("Sobic.009G258300", "FT_NE2021"),
        ("Sobic.001G387400", "seed_a_NE2025"), ("Sobic.004G280800", "seed_L_NE2025"),
        ("Sobic.001G365332", "seed_a_NE2025"), ("Sobic.009G245900", "FT_NE2021"),
        ("Sobic.001G341700", "seed_length_NE2025"), ("Sobic.006G066700", "seed_mass_NE2025"),
        ("Sobic.001G463301", "seed_a_NE2025"), ("Sobic.004G064700", "seed_mass_NE2025"),
        ("Sobic.004G154000", "seed_width_NE2025"), ("Sobic.001G515500", "seed_PC1_NE2021"),
    ]

    part_a = []
    for g, tr in selected_pairs:
        r = gh_h[(gh_h["gene"] == g) & (gh_h["trait"] == tr)].iloc[0]
        p_b = float(r["p_lrt"])
        p_a = float(r["p_A"]) if pd.notna(r["p_A"]) else float("nan")
        p_snp = float(r["gwas_best_p_window"]) if pd.notna(r["gwas_best_p_window"]) else fc_map.get((tr, g), float("nan"))
        btx = bool(r["BTx623_LoF"]) if pd.notna(r["BTx623_LoF"]) else False
        sym = f" ({gene_symbol[g]})" if g in gene_symbol else ""
        btx_mark = "$^{\\dagger}$" if btx else ""
        ann_txt = annot_overrides.get(g, _tex_escape(ga_annot.get(g, "Uncharacterized protein")))
        p_a_str = _fmt_p_general(p_a) if not math.isnan(p_a) else "Untested"
        p_snp_str = _fmt_p_general(p_snp) if not math.isnan(p_snp) else "---"
        beats_snp = (not math.isnan(p_snp)) and (p_b < p_snp)
        p_b_str = f"$\\mathbf{{{_fmt_p_general(p_b)[1:-1]}}}$" if (p_b < 7.79e-9 or beats_snp) else _fmt_p_general(p_b)
        if beats_snp:
            p_b_str += "$^{*}$"
        part_a.append((f"{g}{sym}{btx_mark}", ann_txt, trait_label[tr], str(int(r["n_LoF"])), p_b_str, p_a_str, p_snp_str))

    r_kas_sp = sp[(sp["unit"] == "Sobic.005G134700#primary") & (sp["trait"] == "seed_b_NE2025")].iloc[0]
    r_kas_a = gl[(gl["unit"] == "Sobic.005G134700#primary") & (gl["trait"] == "seed_b_NE2025") & (gl["kind"] == "G_scanA")].iloc[0]
    part_a.append((
        "Sobic.005G134700$^{\\S}$",
        "$\\beta$-ketoacyl-ACP synthase III (KAS III)",
        trait_label["seed_b_NE2025"],
        str(int(r_kas_sp["n_LoF"])),
        f"$\\mathbf{{{_fmt_p_general(float(r_kas_sp['p']))[1:-1]}}}$" + "$^{*}$",
        _fmt_p_general(float(r_kas_a["p_lrt"])),
        _fmt_p_general(fc_map[("seed_b_NE2025", "Sobic.005G134700")]),
    ))

    nov_p = pd.read_csv(skat_dir / "skato_hits_primary_novel_skatonly.tsv", sep="\t")
    cond = pd.read_csv(skat_dir / "skato_conditional_major_loci.tsv", sep="\t")
    nov_m = nov_p.merge(cond[["trait", "gene", "cond_locus", "p_base", "p_cond"]], on=["trait", "gene"], how="left")
    nov_surv = nov_m[nov_m["p_cond"] < nov_m["thr_trait_bonf"]].sort_values("p_base")
    assert len(nov_surv) == 5, f"Expected 5 surviving SKAT-only hits, got {len(nov_surv)}"

    cond_label = {"none": "no major locus on chr", "Dw3_hmm": "\\textit{Dw3}", "SbLAC14_LoF": "\\textit{SbLAC14}", "Dw1_hmm": "\\textit{Dw1}"}
    part_b = []
    for _, r in nov_surv.iterrows():
        g, tr = r["gene"], r["trait"]
        ann_txt = annot_overrides.get(g, _tex_escape(ga_annot.get(g, r["function_phrase"])))
        car_var = f"{int(r['n_carriers_postqc'])} ({int(r['n_var_postqc'])} var.)"
        p_cond_s = f"{_fmt_p_general(float(r['p_cond']))} ({cond_label.get(r['cond_locus'], r['cond_locus'])})"
        part_b.append((g, ann_txt, trait_label[tr], car_var, _fmt_p_general(float(r["p_base"])), p_cond_s))

    lines = [
        "% Supplementary Table: Top genome-wide pangenome LoF GWAS hits and",
        "% conditional-surviving novel rare-variant SKAT-O genes (generated from disk).",
        "\\begin{adjustbox}{max width=\\textwidth}",
        "\\begin{tabular}{lllrrrr}",
        "\\toprule",
        "\\multicolumn{7}{l}{\\textbf{a, Top genome-wide pangenome LoF burden GWAS hits (20 traits)}}\\\\",
        "\\midrule",
        "Gene ID (symbol) & Putative function (BTx623 v5.1) & Trait (year) & Carriers & Pangenome LoF $p$ & Ref.\\ VCF $p$ & Best SNP $p$\\\\",
        "\\midrule",
    ]
    for row in part_a:
        lines.append(" & ".join(row) + "\\\\")
    lines += [
        "\\midrule",
        "\\multicolumn{7}{l}{\\textbf{b, Novel rare-variant SKAT-O genes surviving major-locus conditioning (5 of 12 primary SKAT-only hits)}}\\\\",
        "\\midrule",
        "Gene ID & Putative function (BTx623 v5.1) & Trait (year) & Carriers (var.) & Uncond.\\ SKAT-O $p$ & \\multicolumn{2}{r}{Conditioned SKAT-O $p$ (locus)}\\\\",
        "\\midrule",
    ]
    for g, ann_txt, tr_lbl, car_var, pb_s, pc_s in part_b:
        lines.append(f"{g} & {ann_txt} & {tr_lbl} & {car_var} & {pb_s} & \\multicolumn{{2}}{{r}}{{{pc_s}}}\\\\")
    lines += [
        "\\bottomrule",
        "\\multicolumn{7}{p{28.0cm}}{\\footnotesize Notes: Part \\textbf{a} lists all distinct genes passing the strict marker-GWAS Bonferroni bar ($p < 7.79\\times10^{-9}$, bold), all genes where pooled pangenome LoF outperforms the best $\\pm 250$-kb window SNP ($^{*}$), and top study-wide non-color hits across 20 traits (PANICLE LOCO MLM LRT). Ref.\\ VCF $p$ is from the reference-only VCF coding burden scan (``Untested'' where no testable coding variant exists in the reference VCF); ``---'' indicates no matched window-SNP scan for that trait. $^{\\dagger}$Gene disrupted in the BTx623 reference genome. $^{\\S}$Multi-allele pooled Bonferroni hit ($p = 4.7\\times10^{-5}$ across two independent alleles vs.\\ $1.7\\times10^{-4}$ for best window SNP). Part \\textbf{b} lists the five novel rare-variant SKAT-O genes (no marker GWAS hit within 1~Mb; $\\geq 2$ variants, $\\geq 10$ carriers; primary well-calibrated traits $\\lambda_{\\mathrm{GC}} \\leq 1.30$) remaining below per-trait Bonferroni ($p < 1.86$--$1.93\\times10^{-6}$) after conditioning on major loci (\\textit{Ma1}/\\textit{Dw2}, \\textit{Y1}, \\textit{SbLAC14}, \\textit{Dw1}, \\textit{Dw3}).}\\\\",
        "\\end{tabular}",
        "\\end{adjustbox}",
    ]
    out = table_path("supp_lof_top_hits.tex")
    out.write_text("\n".join(lines) + "\n")
    print("Wrote", out)


TARGETS = {
    "main_loci": build_main_loci_tables,
    "supp_traits": build_supp_traits_table,
    "supp_hits": build_supp_lof_hits_table,
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("targets", nargs="*", default=["all"], choices=["all", *TARGETS.keys()])
    args = parser.parse_args()
    selected = list(TARGETS.keys()) if "all" in args.targets else args.targets
    for name in selected:
        TARGETS[name]()


if __name__ == "__main__":
    main()
