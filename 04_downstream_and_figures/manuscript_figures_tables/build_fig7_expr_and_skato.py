#!/usr/bin/env python3
"""Build Main Figure 4: Empirical and functional validation of genome-wide LoF calls.

Outputs (6.50 in wide, 300 dpi):
  <SORGHUM_FIGURES_DIR>/fig_lof_validation.pdf
  <SORGHUM_FIGURES_DIR>/fig_lof_validation.png

Panels (described in caption; no in-figure titles, legends, or callout boxes):
  a: Percentage of census LoF lesions significantly downregulated in leaf RNA-seq (BH q < 0.05)
  b: Median all-lesion log2 fold change across lesion classes and matched cis controls
  c: NMD-predicted vs. escape/non-NMD downregulation rates (95% Wilson CI)
  d: Local-eQTL independence of 1,185 significant LoF lesions
  e: Empirical resequencing confirmation across 62 matched assembly-panel pairs
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
import numpy as np
import pandas as pd

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import data_path, fig_path  # noqa: E402
from pub_style import (  # noqa: E402
    BLACK, C_BLUE, C_GREY, C_LIGHT, C_SKY, C_TEAL, C_VERM, FULL_W,
    apply_pub_style, place_panel_label, save_pub,
)

apply_pub_style()

BASE = data_path("v5_downstream", "lof_census_results")
EXPR_DIR = BASE / "item6_expression" / "results"
OUT_PDF = fig_path("fig_lof_validation.pdf")


def wilson_ci(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    p = k / n
    denom = 1.0 + z**2 / n
    center = (p + z**2 / (2.0 * n)) / denom
    half = z * np.sqrt((p * (1.0 - p) + z**2 / (4.0 * n)) / n) / denom
    return max(0.0, center - half) * 100.0, min(1.0, center + half) * 100.0


# ── Load data ─────────────────────────────────────────────────────────────────
df_lt = pd.read_csv(EXPR_DIR / "summary_by_lesion_type.tsv", sep="\t").set_index("lesion_type")
df_fc = pd.read_csv(EXPR_DIR / "summary_by_flag_class.tsv", sep="\t").set_index("flag_class")
df_null = pd.read_csv(EXPR_DIR / "summary_null_comparison.tsv", sep="\t")
df_ctrl = pd.read_csv(EXPR_DIR / "control_tests.tsv", sep="\t", usecols=["beta"])
df_nmd = pd.read_csv(EXPR_DIR / "summary_nmd_test.tsv", sep="\t")
df_ext = pd.read_csv(EXPR_DIR / "summary_extra_tests.tsv", sep="\t")
df_eqtl = pd.read_csv(EXPR_DIR / "summary_local_eqtl.tsv", sep="\t").set_index("class2")
df2 = pd.read_csv(BASE / "items2_4/results_final_v39/item2/item2_error_rates_by_lesion.tsv", sep="\t")

ctrl_row = df_null[df_null["set"] == "matched cis controls (all)"].iloc[0]
ctrl_med_beta = float(df_ctrl["beta"].median())

panel_a_rows = [
    ("Whole-gene absence",   float(df_lt.loc["gene_absent", "frac_down"]) * 100,                    float(df_lt.loc["gene_absent", "median_log2fc_all"]),                    "main"),
    ("Rare gene absence",    float(df_fc.loc["gene_absent_rare", "frac_down"]) * 100,               float(df_fc.loc["gene_absent_rare", "median_log2fc_all"]),               "subset"),
    ("Exon deletion",        float(df_lt.loc["exon_deletion", "frac_down"]) * 100,                  float(df_lt.loc["exon_deletion", "median_log2fc_all"]),                  "main"),
    ("Large insertion",      float(df_lt.loc["insertion_ge50", "frac_down"]) * 100,                 float(df_lt.loc["insertion_ge50", "median_log2fc_all"]),                 "main"),
    ("ORF-preserving ins.",  float(df_fc.loc["insertion_ge50_full_length_orf", "frac_down"]) * 100, float(df_fc.loc["insertion_ge50_full_length_orf", "median_log2fc_all"]), "subset"),
    ("Splice-site",          float(df_lt.loc["splice_site", "frac_down"]) * 100,                    float(df_lt.loc["splice_site", "median_log2fc_all"]),                    "main"),
    ("Premature stop",       float(df_lt.loc["stop_gained", "frac_down"]) * 100,                    float(df_lt.loc["stop_gained", "median_log2fc_all"]),                    "main"),
    ("Frameshift",           float(df_lt.loc["frameshift", "frac_down"]) * 100,                     float(df_lt.loc["frameshift", "median_log2fc_all"]),                     "main"),
    ("Matched cis controls", float(ctrl_row["frac_down"]) * 100,                                    ctrl_med_beta,                                                           "ctrl"),
]

# ── Layout (6.50 x 4.70 in) ───────────────────────────────────────────────────
fig = plt.figure(figsize=(FULL_W, 4.70))
gs_outer = GridSpec(
    2, 1, figure=fig, height_ratios=[1.12, 1.0], hspace=0.38,
    left=0.235, right=0.985, top=0.965, bottom=0.115,
)
gs_top = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[0], width_ratios=[1.05, 1.0], wspace=0.14)
ax_a = fig.add_subplot(gs_top[0, 0])
ax_b = fig.add_subplot(gs_top[0, 1], sharey=ax_a)

gs_bot = GridSpecFromSubplotSpec(1, 3, subplot_spec=gs_outer[1])
ax_c = fig.add_subplot(gs_bot[0, 0])
ax_d = fig.add_subplot(gs_bot[0, 1])
ax_e = fig.add_subplot(gs_bot[0, 2])
for ax_i, x0, w in [
    (ax_c, 0.095, 0.215),
    (ax_d, 0.415, 0.095),
    (ax_e, 0.725, 0.260),
]:
    pos = ax_i.get_position()
    ax_i.set_position([x0, pos.y0, w, pos.height])

# ── Panels a & b: Leaf RNA-seq perturbation ───────────────────────────────────
y_pos = np.array([8.5, 7.6, 6.6, 5.6, 4.7, 3.7, 2.7, 1.7, 0.4])
labels_a = [r[0] for r in panel_a_rows]
pcts_a = [r[1] for r in panel_a_rows]
fcs_a = [r[2] for r in panel_a_rows]
kinds_a = [r[3] for r in panel_a_rows]

colors_a = [C_BLUE if k == "main" else (C_SKY if k == "subset" else C_GREY) for k in kinds_a]
colors_b = [C_VERM if k == "main" else ("#E8A37E" if k == "subset" else C_GREY) for k in kinds_a]
heights = [0.64 if k != "subset" else 0.52 for k in kinds_a]

for y, pct, col, h, k in zip(y_pos, pcts_a, colors_a, heights, kinds_a):
    hatch = "///" if k == "subset" else None
    ec = C_BLUE if k == "subset" else "none"
    ax_a.barh(y, pct, height=h, color=col, edgecolor=ec, lw=0.45, hatch=hatch, zorder=3)

ax_a.axvline(pcts_a[-1], color=C_GREY, ls="--", lw=0.7, zorder=2)
ax_a.axhline(1.05, color=C_LIGHT, ls="--", lw=0.6, zorder=1)
ax_a.set_yticks(y_pos)
ax_a.set_yticklabels(labels_a)
ax_a.set_xlim(0, 100)
ax_a.set_xticks([0, 20, 40, 60, 80, 100])
ax_a.set_ylim(-0.2, 9.15)
ax_a.set_xlabel("Downregulated lesions (%)")

for y, fc, col, h, k in zip(y_pos, fcs_a, colors_b, heights, kinds_a):
    hatch = "///" if k == "subset" else None
    ec = C_VERM if k == "subset" else "none"
    ax_b.barh(y, fc, height=h, color=col, edgecolor=ec, lw=0.45, hatch=hatch, zorder=3)

ax_b.axvline(0.0, color=BLACK, lw=0.6, zorder=4)
ax_b.axhline(1.05, color=C_LIGHT, ls="--", lw=0.6, zorder=1)
ax_b.set_xlim(-2.3, 0.1)
ax_b.set_xticks([-2.0, -1.5, -1.0, -0.5, 0.0])
ax_b.set_xticklabels(["−2.0", "−1.5", "−1.0", "−0.5", "0"])
ax_b.set_xlabel(r"Median $\log_2$ fold change")
plt.setp(ax_b.get_yticklabels(), visible=False)
ax_b.tick_params(axis="y", length=0)
ax_b.spines["left"].set_visible(False)

# ── Panel c: NMD downregulation signature ─────────────────────────────────────
ext_stop = df_ext[df_ext["test"] == "stop_gained: NMD vs escape (multi-exon), sig_down"].iloc[0]
nmd_all = df_nmd.iloc[0]

vals_nmd = [float(ext_stop["frac_group1"]) * 100, float(nmd_all["frac_dec_nmd"]) * 100]
vals_non = [float(ext_stop["frac_group2"]) * 100, float(nmd_all["frac_dec_non"]) * 100]
ns_nmd = [int(ext_stop["n_group1"]), int(nmd_all["n_nmd"])]
ns_non = [int(ext_stop["n_group2"]), int(nmd_all["n_non"])]

ci_nmd = [wilson_ci(round(p / 100 * n), n) for p, n in zip(vals_nmd, ns_nmd)]
ci_non = [wilson_ci(round(p / 100 * n), n) for p, n in zip(vals_non, ns_non)]
err_nmd = [[v - lo for v, (lo, hi) in zip(vals_nmd, ci_nmd)], [hi - v for v, (lo, hi) in zip(vals_nmd, ci_nmd)]]
err_non = [[v - lo for v, (lo, hi) in zip(vals_non, ci_non)], [hi - v for v, (lo, hi) in zip(vals_non, ci_non)]]

x_grp = np.array([0.0, 1.1])
w_bar = 0.36
ax_c.bar(x_grp - w_bar / 2 - 0.02, vals_nmd, width=w_bar, color=C_BLUE, edgecolor="white", lw=0.4, zorder=3)
ax_c.bar(x_grp + w_bar / 2 + 0.02, vals_non, width=w_bar, color=C_SKY, edgecolor="white", lw=0.4, zorder=3)
ax_c.errorbar(x_grp - w_bar / 2 - 0.02, vals_nmd, yerr=err_nmd, fmt="none", ecolor=BLACK, elinewidth=0.7, capsize=2.0, zorder=4)
ax_c.errorbar(x_grp + w_bar / 2 + 0.02, vals_non, yerr=err_non, fmt="none", ecolor=BLACK, elinewidth=0.7, capsize=2.0, zorder=4)

ax_c.set_xticks(x_grp)
ax_c.set_xticklabels(["Multi-exon\nstop", "Stop +\nframeshift"])
ax_c.set_ylabel("Downregulated lesions (%)")
ax_c.set_ylim(0, 75)
ax_c.set_yticks([0, 20, 40, 60])
ax_c.set_xlim(-0.52, 1.62)

# ── Panel d: Local-eQTL independence (100% stacked bar) ───────────────────────
n_top = int(df_eqtl.loc["lof_is_top", "n"])
n_prox = int(df_eqtl.loc["top_variant_is_LoF_proxy(r2>=0.8)", "n"])
n_indep = int(df_eqtl.loc["stronger_eqtl_lof_independent", "n"])
n_expl = int(df_eqtl.loc["stronger_eqtl_lof_explained", "n"])
n_tot = n_top + n_prox + n_indep + n_expl

bot = 0.0
for cnt, col in [(n_expl, C_LIGHT), (n_indep, C_TEAL), (n_prox, C_SKY), (n_top, C_BLUE)]:
    pct = cnt / n_tot * 100.0
    ax_d.bar(0, pct, width=0.58, bottom=bot, color=col, edgecolor="white", lw=0.7, zorder=3)
    bot += pct

ax_d.set_xlim(-0.6, 0.6)
ax_d.set_ylim(0, 100)
ax_d.set_yticks([0, 25, 50, 75, 100])
ax_d.set_xticks([0])
ax_d.set_xticklabels(["Significant\nlesions"])
ax_d.set_ylabel("Lesions (%)")

# ── Panel e: Empirical resequencing confirmation (62 matched pairs) ───────────
lesion_order = [
    ("all", "All lesions"),
    ("start_lost", "Start-loss"),
    ("stop_gained", "Premature stop"),
    ("exon_deletion", "Exon deletion"),
    ("frameshift", "Frameshift"),
    ("splice_site", "Splice-site"),
    ("insertion_ge50", "Large insertion"),
    ("gene_absent", "Gene absence"),
]
sub2 = df2[df2["carrier_class"].isin(["single", "multi", "ge20"])].copy()
sub2["pct"] = sub2["confirmed_rate"] * 100.0
piv2 = sub2.pivot(index="b_class", columns="carrier_class", values="pct")

y_e = np.array([8.1, 6.8, 5.8, 4.8, 3.8, 2.8, 1.8, 0.8])
for idx, (code, _) in enumerate(lesion_order):
    y = y_e[idx]
    ax_e.plot([piv2.loc[code, "single"], piv2.loc[code, "ge20"]], [y, y],
              color=C_LIGHT, lw=1.1 if code == "all" else 0.85, zorder=1)

s_vals = [piv2.loc[c, "single"] for c, _ in lesion_order]
m_vals = [piv2.loc[c, "multi"] for c, _ in lesion_order]
c_vals = [piv2.loc[c, "ge20"] for c, _ in lesion_order]
ax_e.scatter(s_vals, y_e, s=18, color=C_VERM, marker="o", edgecolor="white", lw=0.35, zorder=3)
ax_e.scatter(m_vals, y_e, s=18, color=C_BLUE, marker="s", edgecolor="white", lw=0.35, zorder=4)
ax_e.scatter(c_vals, y_e, s=18, color=C_TEAL, marker="D", edgecolor="white", lw=0.35, zorder=5)
ax_e.axhline(7.45, color=C_LIGHT, ls="--", lw=0.6, zorder=0)

ax_e.set_yticks(y_e)
ax_e.set_yticklabels([lbl for _, lbl in lesion_order])
ax_e.set_xlim(0, 105)
ax_e.set_xticks([0, 25, 50, 75, 100])
ax_e.set_ylim(0.2, 8.75)
ax_e.set_xlabel("Resequencing confirmation (%)")

place_panel_label(fig, ax_a, "a", pad_x_pt=5.5)
place_panel_label(fig, ax_b, "b", pad_x_pt=5.5)
place_panel_label(fig, ax_c, "c")
place_panel_label(fig, ax_d, "d")
place_panel_label(fig, ax_e, "e", pad_x_pt=5.0)

save_pub(fig, OUT_PDF, OUT_PDF.with_suffix(".png"))
plt.close(fig)
print("Saved:", OUT_PDF)
