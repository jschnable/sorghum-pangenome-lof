#!/usr/bin/env python3
"""Build Main Figure 5: Evolutionary constraint and 20-trait pangenome LoF GWAS.

Outputs (6.50 in wide, 300 dpi):
  <SORGHUM_FIGURES_DIR>/fig_census_gwas.pdf
  <SORGHUM_FIGURES_DIR>/fig_census_gwas.png

Panels (described in caption; no in-figure titles, legends, or callout boxes):
  a: Cultivated LoF rate per assembly across PACMAD outgroup conservation bins
  b: Genome-wide pangenome LoF burden GWAS (20 traits) vs. reference-only VCF scan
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
    BLACK, C_BLUE, C_GREY, C_OCHRE, C_SKY, C_VERM, FULL_W,
    TEXT_PT, apply_pub_style, place_panel_label, save_pub,
)

apply_pub_style()

BASE = data_path("v5_downstream", "lof_census_results")
OUT_PDF = fig_path("fig_census_gwas.pdf")

# ── Load data ─────────────────────────────────────────────────────────────────
df4_asm = pd.read_csv(BASE / "items2_4/results_final_v39/item4/item4_per_assembly_LoF_rate_by_support.tsv", sep="\t")

gl_full = BASE / "item5_assoc/results_final_v39/classified/gene_level_all.tsv.gz"
gl_lite = BASE / "item5_assoc/results_final_v39/classified/gene_level_fig5.tsv.gz"
gl = pd.read_csv(
    gl_full if gl_full.exists() else gl_lite,
    sep="\t", usecols=["trait", "kind", "unit", "n_LoF", "p_lrt"],
)
gl["gene"] = gl["unit"].str.split("#").str[0]
gh = gl[gl["kind"] == "G_headline"][["trait", "gene", "n_LoF", "p_lrt"]].rename(columns={"p_lrt": "p_B"})
ga = gl[gl["kind"] == "G_scanA"][["trait", "gene", "p_lrt"]].rename(columns={"p_lrt": "p_A"})
df5 = gh.merge(ga, on=["trait", "gene"], how="left")

ab = pd.read_csv(BASE / "item5_assoc/results_final_v39/classified/AB/AB_gene_sets.tsv", sep="\t")
ab_h = ab[ab["B_coding"] == "G_headline"][["trait", "gene", "set", "BTx623_LoF", "v51_model"]]
df5 = df5.merge(ab_h, on=["trait", "gene"], how="left")
df5["set"] = df5["set"].fillna("ns")
df5["BTx623_LoF"] = df5["BTx623_LoF"].astype("boolean").fillna(False).astype(bool)
df5["mlogB"] = -np.log10(df5["p_B"].clip(lower=1e-300))
df5["mlogA"] = -np.log10(df5["p_A"].clip(lower=1e-300))

# ── Layout (6.50 x 2.95 in, 2 side-by-side panels) ────────────────────────────
fig = plt.figure(figsize=(FULL_W, 2.95))
gs = GridSpec(
    1, 2, figure=fig, width_ratios=[1.0, 1.85], wspace=0.34,
    left=0.095, right=0.985, top=0.945, bottom=0.165,
)
ax_a = fig.add_subplot(gs[0, 0])

gs_b = GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 1], height_ratios=[0.22, 0.78], hspace=0.08)
ax_b_top = fig.add_subplot(gs_b[0, 0])
ax_b_bot = fig.add_subplot(gs_b[1, 0], sharex=ax_b_top)

# ── Panel a: Evolutionary constraint across PACMAD outgroups ──────────────────
bins = ["0-2", "3-4", "5-6", "7"]
bin_colors = [C_VERM, C_OCHRE, C_SKY, C_BLUE]
rng = np.random.default_rng(42)
positions = np.arange(len(bins))

for i, b in enumerate(bins):
    vals = df4_asm[b].values * 100.0
    ep = df4_asm["error_prone"].values == 1
    jitter = rng.uniform(-0.18, 0.18, size=len(vals))
    ax_a.scatter(positions[i] + jitter[~ep], vals[~ep], s=6, color=bin_colors[i], alpha=0.45, edgecolors="none", zorder=2)
    ax_a.scatter(positions[i] + jitter[ep], vals[ep], s=6, facecolor="none", edgecolor=bin_colors[i], lw=0.45, alpha=0.65, zorder=2)

bp = ax_a.boxplot(
    [df4_asm[b].values * 100.0 for b in bins],
    positions=positions, widths=0.44, showfliers=False, patch_artist=True, zorder=3,
    boxprops=dict(linewidth=0.65, color=BLACK),
    whiskerprops=dict(linewidth=0.6, color=BLACK),
    capprops=dict(linewidth=0.6, color=BLACK),
    medianprops=dict(linewidth=1.2, color=BLACK),
)
for patch, col in zip(bp["boxes"], bin_colors):
    patch.set_facecolor(col)
    patch.set_alpha(0.25)

ax_a.set_xticks(positions)
ax_a.set_xticklabels(["0–2", "3–4", "5–6", "7"])
ax_a.set_xlabel("Conserved outgroup species")
ax_a.set_ylabel("LoF rate per assembly (%)")
ax_a.set_xlim(-0.55, 3.55)
ax_a.set_ylim(0, 12.5)
ax_a.set_yticks([0, 2, 4, 6, 8, 10, 12])

# ── Panel b: Genome-wide LoF burden GWAS vs. reference-only VCF scan ──────────
X_UNTEST_CENTER = -1.78
rng_c = np.random.default_rng(7)
untested_mask = df5["p_A"].isna()
df5["x_plot"] = df5["mlogA"].copy()
df5.loc[untested_mask, "x_plot"] = X_UNTEST_CENTER + rng_c.uniform(-0.45, 0.45, size=untested_mask.sum())
df5.loc[(df5["gene"] == "Sobic.004G280800") & (df5["trait"] == "seed_L_NE2025"), "x_plot"] = X_UNTEST_CENTER - 0.12
df5.loc[(df5["gene"] == "Sobic.004G280800") & (df5["trait"] == "seed_PC1_NE2025"), "x_plot"] = X_UNTEST_CENTER + 0.22

ns_df = df5[df5["set"] == "ns"]
aonly_df = df5[df5["set"] == "A_only"]
both_df = df5[df5["set"] == "both"]
bonly_norm = df5[(df5["set"] == "B_only") & (~df5["BTx623_LoF"])]
bonly_btx = df5[(df5["set"] == "B_only") & (df5["BTx623_LoF"])]

bg_low = ns_df[(ns_df["mlogB"] < 2.2) & (ns_df["mlogA"].fillna(0) < 2.2)]
bg_hi = ns_df[~ns_df.index.isin(bg_low.index)]
bg_plot = pd.concat([bg_low.sample(n=min(3500, len(bg_low)), random_state=11), bg_hi], ignore_index=True)

THR_B = -np.log10(0.05 / 2430.0)
THR_A = -np.log10(0.05 / 5755.0)

for ax in (ax_b_top, ax_b_bot):
    ax.axvspan(-2.70, -0.82, color="#F4F5F7", zorder=0)
    ax.axvline(-0.82, color=C_GREY, ls="-", lw=0.55, zorder=1)
    ax.scatter(bg_plot["x_plot"], bg_plot["mlogB"], s=3.5, color="#CFD4DA", alpha=0.35, edgecolors="none", zorder=1, rasterized=True)
    ax.scatter(aonly_df["x_plot"], aonly_df["mlogB"], s=14, color=C_SKY, alpha=0.85, edgecolor=C_BLUE, lw=0.35, zorder=3)
    ax.scatter(both_df["x_plot"], both_df["mlogB"], s=18, color=C_BLUE, alpha=0.92, edgecolor="white", lw=0.35, zorder=4)
    ax.scatter(bonly_norm["x_plot"], bonly_norm["mlogB"], s=20, color=C_VERM, alpha=0.95, edgecolor="white", lw=0.35, zorder=5)
    ax.scatter(bonly_btx["x_plot"], bonly_btx["mlogB"], s=28, color=C_VERM, marker="D", alpha=0.98, edgecolor=BLACK, lw=0.5, zorder=6)

ax_b_bot.plot([0, 16.5], [0, 16.5], color=C_GREY, ls=":", lw=0.65, zorder=2)
ax_b_bot.axhline(THR_B, color=C_VERM, ls="--", lw=0.6, alpha=0.8, zorder=2)
ax_b_bot.axvline(THR_A, color=C_GREY, ls="--", lw=0.6, alpha=0.8, zorder=2)
ax_b_top.axvline(THR_A, color=C_GREY, ls="--", lw=0.6, alpha=0.8, zorder=2)

ax_b_top.set_ylim(33.2, 37.2)
ax_b_top.set_yticks([34, 36])
ax_b_bot.set_ylim(-0.6, 22.8)
ax_b_bot.set_yticks([0, 5, 10, 15, 20])
ax_b_bot.set_xlim(-2.70, 16.5)
ax_b_bot.set_xticks([X_UNTEST_CENTER, 0, 2, 4, 6, 8, 10, 12, 14, 16])
ax_b_bot.set_xticklabels(["Untested", "0", "2", "4", "6", "8", "10", "12", "14", "16"])
ax_b_bot.set_xlabel(r"Reference-only VCF coding burden ($-\log_{10}\,p$)")

ax_b_top.spines["bottom"].set_visible(False)
ax_b_top.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
d = 0.011
ax_b_top.plot((-d, +d), (-3.0 * d, +3.0 * d), transform=ax_b_top.transAxes, color=BLACK, clip_on=False, lw=0.65)
ax_b_bot.plot((-d, +d), (1 - d, 1 + d), transform=ax_b_bot.transAxes, color=BLACK, clip_on=False, lw=0.65)

# Shared y-axis label spanning ax_b_bot..ax_b_top
fig.canvas.draw()
r = fig.canvas.get_renderer()
bb_top = ax_b_top.get_window_extent(r)
bb_bot = ax_b_bot.get_window_extent(r)
yc_fig = fig.transFigure.inverted().transform((0, 0.5 * (bb_bot.y0 + bb_top.y1)))[1]
tick_x0 = min(t.get_window_extent(r).x0 for t in ax_b_bot.get_yticklabels() if t.get_text().strip())
ylab_b_x = fig.transFigure.inverted().transform((tick_x0 - 8.5 * fig.dpi / 72.0, 0))[0]
ylab_b = fig.text(ylab_b_x, yc_fig, r"Pangenome LoF burden ($-\log_{10}\,p$)",
                  ha="center", va="center", rotation="vertical", fontsize=TEXT_PT, color=BLACK)

place_panel_label(fig, ax_a, "a")
place_panel_label(fig, ax_b_top, "b", ylabel_artist=ylab_b)

save_pub(fig, OUT_PDF, OUT_PDF.with_suffix(".png"))
plt.close(fig)
print("Saved:", OUT_PDF)
