#!/usr/bin/env python3
"""Generate Section 5 multilocus, tannin, and epistasis figures.

Consolidates:
  - C1:  fig_C1_cumulative.pdf        (cumulative variance explained, coding A vs B)
  - C2:  fig_C2_total_beyond_Y1.pdf   (6 core loci split into Y1 vs beyond Y1)
  - C3:  fig_C3_Y1xLAC14.pdf          (Y1 x SbLAC14 2x2 cell means)
  - W1:  fig_W1_decomposition.pdf     (variance decomposition with Tan1/Tan2)
  - W2:  fig_W2_drop_one.pdf          (drop-one R2_LR with/without tannin)
  - W3:  fig_W3_interactions.pdf      (interaction LRTs under tannin adjustment)
  - E1:  fig_E1_boxcox_lambda.pdf     (interaction t across Box-Cox lambda)
  - E2:  fig_E2_t_by_scale.pdf        (Y1 x SbLAC14 interaction t across 21 scales)
  - E3:  fig_E3_cells.pdf             (raw 2x2 cell means on 6 scales)

Usage:
  python plot_multilocus_epistasis.py
  python plot_multilocus_epistasis.py W1 E1
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path, fig_path

SEC5 = data_path("v5_downstream", "paper_figures", "section5_multilocus")
ML_DATA = SEC5 / "figures" / "data"
TAN_DATA = SEC5 / "with_tannin" / "figures" / "data"
EPI_DATA = SEC5 / "epistasis" / "figures" / "data"


def _base_rc() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "font.size": 7,
        "pdf.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
    })


def plot_C1() -> None:
    _base_rc()
    ink2, grid = "#52514e", "#e6e5e1"
    col = {"A": "#2a78d6", "B": "#eb6834"}
    ls = {"2025": "-", "2021": (0, (3, 2))}
    mk = {"2025": "o", "2021": "s"}
    tname = {"L": "L* (lightness)", "a": "a* (redness)", "b": "b* (yellowness)"}
    with open(ML_DATA / "fig_C1_cumulative.tsv") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    labels = {int(r["step"]): r["step_label"] for r in rows}

    fig, axs = plt.subplots(2, 3, figsize=(7.2, 4.9), sharey="row")
    for i, metric in enumerate(("in-sample R2_LR", "cross-year r2")):
        for j, tr in enumerate("Lab"):
            ax = axs[i, j]
            for cod in "AB":
                for yr in ("2025", "2021"):
                    rr = sorted(
                        [r for r in rows if r["metric"] == metric and r["trait"] == tr and r["coding"] == cod and r["year_predicted"] == yr],
                        key=lambda r: int(r["step"]),
                    )
                    path = [r for r in rr if int(r["step"]) <= 6]
                    ax.plot([int(r["step"]) for r in path], [float(r["value"]) for r in path],
                            color=col[cod], ls=ls[yr], lw=1.6, marker=mk[yr], ms=3.6, mec="white", mew=0.6, zorder=3)
                    for r in rr:
                        if int(r["step"]) > 6:
                            ax.plot([int(r["step"]) + 0.3], [float(r["value"])], marker=mk[yr], ms=4.2,
                                    mfc="white", mec=col[cod], mew=1.2, ls="none", zorder=3)
            ax.axvline(6.65, color=grid, lw=0.8)
            ax.set_xticks(list(range(1, 7)) + [7.3, 8.3])
            ax.set_xticklabels([labels[k] for k in range(1, 9)], rotation=40, ha="right", fontsize=5.8)
            ax.yaxis.grid(True, color=grid, lw=0.5); ax.set_axisbelow(True)
            if i == 0:
                ax.set_title(tname[tr], fontsize=7.5)
        top = max(float(r["value"]) for r in rows if r["metric"] == metric)
        axs[i, 0].set_ylim(0, top * 1.06)
        axs[i, 0].set_ylabel(
            r"In-sample $R^2_{\mathrm{LR}}$ beyond kinship + 5 PCs"
            if i == 0 else "Cross-year r² (fit other year,\npredict this year; shared lines)",
            fontsize=6.5,
        )
    handles = [
        Line2D([], [], color=col["A"], lw=1.6, label="A: Y1 any-LoF + SbLAC14 any-knockout"),
        Line2D([], [], color=col["B"], lw=1.6, label="B: lead markers only"),
        Line2D([], [], color=ink2, lw=1.2, ls="-", marker="o", ms=3.6, label="2025 (top: fitted; bottom: predicted)"),
        Line2D([], [], color=ink2, lw=1.2, ls=(0, (3, 2)), marker="s", ms=3.6, label="2021"),
    ]
    fig.legend(handles=handles, loc="upper center", ncol=4, frameon=False, fontsize=6.3, bbox_to_anchor=(0.5, 1.0))
    fig.text(0.99, 0.005, "Open symbols right of divider: added to the 6-locus model (not cumulative with each other).",
             ha="right", fontsize=5.5, color=ink2)
    fig.tight_layout(rect=(0, 0.01, 1, 0.95))
    out = fig_path("fig_C1_cumulative.pdf")
    fig.savefig(out)
    plt.close(fig)
    print("Wrote", out)


def plot_C2() -> None:
    _base_rc()
    ink2, grid, surf = "#52514e", "#e6e5e1", "#ffffff"
    dark = {"A": "#2a78d6", "B": "#eb6834"}
    light = {"A": "#9ec5f4", "B": "#f6b89a"}
    with open(ML_DATA / "fig_C2_total_beyond_Y1.tsv") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    metrics = [
        ("in-sample R2_LR", r"In-sample $R^2_{\mathrm{LR}}$ (kinship + 5 PCs)"),
        ("in-sample OLS partial R2", "In-sample OLS partial R² (5 PCs)"),
        ("cross-year r2", "Cross-year r² (out of sample)"),
    ]
    groups = [(t, y) for t in "Lab" for y in ("2025", "2021")]
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.7), sharey=True)
    for ax, (m, title) in zip(axs, metrics):
        for gi, (t, y) in enumerate(groups):
            for k, cod in enumerate("AB"):
                r = next(r for r in rows if r["metric"] == m and r["trait"] == t and r["year"] == y and r["coding"] == cod)
                x = gi + (k - 0.5) * 0.38
                y1, bey = float(r["Y1_alone"]), float(r["beyond_Y1"])
                ax.bar(x, y1, width=0.36, color=dark[cod], edgecolor=surf, lw=0.6)
                ax.bar(x, max(bey, 0), bottom=y1, width=0.36, color=light[cod], edgecolor=surf, lw=0.6)
                if t != "b":
                    ax.text(x, float(r["all6"]) + 0.008, f"{float(r['all6']):.2f}", ha="center", fontsize=4.8, color=ink2)
        ax.set_xticks(range(len(groups)))
        ax.set_xticklabels([f"{ {'L': 'L*', 'a': 'a*', 'b': 'b*'}[t]}\n{y}" for t, y in groups], fontsize=6)
        ax.set_title(title, fontsize=6.8)
        ax.yaxis.grid(True, color=grid, lw=0.5); ax.set_axisbelow(True)
    axs[0].set_ylabel("Variance explained by the 6 core loci")
    handles = [
        Patch(color=dark["A"], label="A: Y1 alone (any-LoF)"),
        Patch(color=light["A"], label="A: added by 5 other loci"),
        Patch(color=dark["B"], label="B: Y1 alone (lead SNP)"),
        Patch(color=light["B"], label="B: added by 5 other loci"),
    ]
    fig.legend(handles=handles, loc="upper center", ncol=4, frameon=False, fontsize=6.2)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    out = fig_path("fig_C2_total_beyond_Y1.pdf")
    fig.savefig(out)
    plt.close(fig)
    print("Wrote", out)


def plot_C3() -> None:
    _base_rc()
    ink2, grid = "#52514e", "#e6e5e1"
    col = {"Y1 functional": "#6250d6", "Y1 LoF": "#1baf7a"}
    ls = {"2025": "-", "2021": (0, (3, 2))}
    mk = {"2025": "o", "2021": "s"}
    tname = {"L": "L* (lightness)", "a": "a* (redness)", "b": "b* (yellowness)"}
    with open(ML_DATA / "fig_C3_Y1xLAC14_cells.tsv") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.5))
    for ax, t in zip(axs, "Lab"):
        for y1 in ("Y1 functional", "Y1 LoF"):
            for k, yr in enumerate(("2025", "2021")):
                rr = [r for r in rows if r["trait"] == t and r["year"] == yr and r["y1_class"] == y1]
                rr.sort(key=lambda r: r["lac14_class"] != "SbLAC14 intact")
                xs = [0 + (k - 0.5) * 0.12, 1 + (k - 0.5) * 0.12]
                ys = [float(r["mean_centred_BLUE"]) for r in rr]
                es = [float(r["se"]) for r in rr]
                ax.errorbar(xs, ys, yerr=es, color=col[y1], ls=ls[yr], marker=mk[yr], ms=3.8, mec="white", mew=0.6, lw=1.4, capsize=0, elinewidth=0.8)
        ax.set_xticks([0, 1]); ax.set_xticklabels(["SbLAC14 intact", "SbLAC14 knockout"])
        ax.set_xlim(-0.6, 1.4); ax.axhline(0, color=grid, lw=0.6, zorder=0)
        ax.set_title(tname[t], fontsize=7.5)
        ax.yaxis.grid(True, color=grid, lw=0.5); ax.set_axisbelow(True)
    axs[0].set_ylabel("Mean BLUE (centered) ± SE")

    def nlab(y1: str) -> str:
        c = {r["lac14_class"]: r["n"] for r in rows if r["trait"] == "L" and r["year"] == "2025" and r["y1_class"] == y1}
        return f"(2025 n: {c['SbLAC14 intact']} intact / {c['SbLAC14 knockout']} knockout)"

    handles = [
        Line2D([], [], color=col["Y1 functional"], lw=1.4, label="Y1 functional " + nlab("Y1 functional")),
        Line2D([], [], color=col["Y1 LoF"], lw=1.4, label="Y1 any LoF " + nlab("Y1 LoF")),
        Line2D([], [], color=ink2, ls="-", marker="o", ms=3.5, label="2025"),
        Line2D([], [], color=ink2, ls=(0, (3, 2)), marker="s", ms=3.5, label="2021"),
    ]
    fig.legend(handles=handles, loc="upper center", ncol=4, frameon=False, fontsize=6.3)
    fig.tight_layout(rect=(0, 0, 1, 0.9))
    out = fig_path("fig_C3_Y1xLAC14.pdf")
    fig.savefig(out)
    plt.close(fig)
    print("Wrote", out)


def plot_W1() -> None:
    _base_rc()
    ink, ink2, grid, surf = "#0b0b0b", "#52514e", "#e6e5e1", "#ffffff"
    segc = {
        "Y1": "#2a78d6", "SbLAC14": "#eb6834", "Tan1/Tan2": "#1baf7a",
        "chr2, SbF3'H3, chr1, chr8": "#eda100",
    }
    with open(TAN_DATA / "fig_W1_decomposition.tsv") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    cods = [("A_null", "A-null"), ("A_int", "A-int"), ("B", "B")]
    groups = [(t, y) for t in "Lab" for y in ("2025", "2021")]

    fig, axs = plt.subplots(2, 1, figsize=(7.2, 5.8), sharex=False)
    for ax, (metric, title) in zip(axs, (
        ("in-sample R2_LR", r"In-sample $R^2_{\mathrm{LR}}$ beyond kinship + 5 PCs"),
        ("cross-year r2", r"Cross-year $r^2$ (fitted in the other year; year = predicted year)"),
    )):
        xt, xl, max_y = [], [], 0.0
        for gi, (t, y) in enumerate(groups):
            for ci, (cod, lab) in enumerate(cods):
                x = gi * 3.6 + ci * 1.05
                rr = [r for r in rows if r["metric"] == metric and r["coding"] == cod and r["trait"] == t and r["year"] == y]
                bottom = 0.0
                for r in rr:
                    if r["segment"] in segc:
                        h = max(float(r["increment"]), 0.0)
                        ax.bar(x, h, bottom=bottom, width=0.92, color=segc[r["segment"]], edgecolor=surf, lw=0.6)
                        bottom += h
                tot = float([r for r in rr if r["segment"].startswith("chr2")][0]["cumulative"])
                c6 = float([r for r in rr if r["segment"].startswith("total without")][0]["cumulative"])
                ax.plot([x - 0.46, x + 0.46], [c6, c6], color=ink, lw=1.0, zorder=4)
                top_y = max(bottom, tot, c6)
                max_y = max(max_y, top_y)
                ax.text(x, top_y + 0.012, f"{tot:.2f}", ha="center", va="bottom", fontsize=5.0, color=ink2)
                xt.append(x); xl.append(lab)
        ax.set_xticks(xt); ax.set_xticklabels(xl, fontsize=5.6); ax.tick_params(axis="x", pad=2)
        for gi, (t, y) in enumerate(groups):
            ax.annotate(
                f"{ {'L': 'L*', 'a': 'a*', 'b': 'b*'}[t]} {y}",
                xy=(gi * 3.6 + 1.05, 0), xycoords=("data", "axes fraction"),
                xytext=(0, -21), textcoords="offset points", ha="center", fontsize=6.8, color=ink,
            )
        ax.set_ylim(0, max_y * 1.13)
        ax.set_title(title, fontsize=7.3, loc="left", pad=4)
        ax.yaxis.grid(True, color=grid, lw=0.5); ax.set_axisbelow(True)
        ax.set_ylabel("Variance explained")

    handles = [Patch(color=c, label=k) for k, c in segc.items()] + [Line2D([], [], color=ink, lw=1.0, label="6 core loci, no Tan")]
    fig.legend(handles=handles, loc="upper center", ncol=5, frameon=False, fontsize=6.3)
    fig.tight_layout(rect=(0, 0.03, 1, 0.95), h_pad=2.8)
    out = fig_path("fig_W1_decomposition.pdf")
    fig.savefig(out)
    plt.close(fig)
    print("Wrote", out)


def plot_W2() -> None:
    _base_rc()
    ink2, grid = "#52514e", "#e6e5e1"
    col = {"A_null": "#2a78d6", "B": "#eb6834"}
    terms = ["Y1", "SbLAC14", "Tan", "chr2_58.92", "SbF3'H3_chr4_57.74", "chr1_67.95", "chr8_64.44"]
    lab = {"Tan": "Tan1/Tan2", "chr2_58.92": "chr2 58.92", "SbF3'H3_chr4_57.74": "SbF3'H3", "chr1_67.95": "chr1 67.95", "chr8_64.44": "chr8 64.44"}
    with open(TAN_DATA / "fig_W2_drop_one.tsv") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    fig, axs = plt.subplots(2, 3, figsize=(7.2, 4.4), sharey=True)
    for j, t in enumerate("Lab"):
        for i, y in enumerate(("2025", "2021")):
            ax = axs[i, j]
            for cod in ("A_null", "B"):
                for k, term in enumerate(terms):
                    yy = len(terms) - 1 - k + (0.15 if cod == "A_null" else -0.15)
                    v = {r["model"]: float(r["R2_LR_drop_one"]) for r in rows
                         if r["coding"] == cod and r["trait"] == t and r["year"] == y and r["term"] == term}
                    if "core6" in v and "core6+Tan" in v:
                        ax.plot([v["core6"], v["core6+Tan"]], [yy, yy], color=col[cod], lw=0.9, alpha=0.7)
                    if "core6" in v:
                        ax.plot(v["core6"], yy, "o", ms=4, mfc="white", mec=col[cod], mew=1.1)
                    if "core6+Tan" in v:
                        ax.plot(v["core6+Tan"], yy, "o", ms=4, color=col[cod], mec="white", mew=0.5)
            ax.set_yticks(range(len(terms))); ax.set_yticklabels([lab.get(x, x) for x in terms[::-1]], fontsize=6)
            ax.set_xscale("symlog", linthresh=0.01); ax.set_xlim(0, 0.4)
            ax.set_xticks([0, 0.01, 0.03, 0.1, 0.3]); ax.set_xticklabels(["0", "0.01", "0.03", "0.1", "0.3"], fontsize=6)
            ax.xaxis.grid(True, color=grid, lw=0.5); ax.set_axisbelow(True)
            ax.set_title(f"{ {'L': 'L*', 'a': 'a*', 'b': 'b*'}[t]} {y}", fontsize=7)
            if i == 1:
                ax.set_xlabel(r"Drop-one $R^2_{\mathrm{LR}}$ (symlog)", fontsize=6.5)
    handles = [
        Line2D([], [], color=col["A_null"], lw=1, label="A-null (pooled classes)"),
        Line2D([], [], color=col["B"], lw=1, label="B (lead / best SNPs)"),
        Line2D([], [], ls="none", marker="o", mfc="white", mec=ink2, label="6 core loci, no Tan"),
        Line2D([], [], ls="none", marker="o", color=ink2, label="6 core loci + Tan"),
    ]
    fig.legend(handles=handles, loc="upper center", ncol=4, frameon=False, fontsize=6.3)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    out = fig_path("fig_W2_drop_one.pdf")
    fig.savefig(out)
    plt.close(fig)
    print("Wrote", out)


def plot_W3() -> None:
    _base_rc()
    ink2, grid = "#52514e", "#e6e5e1"
    col = {"A_null": "#2a78d6", "B": "#eb6834"}
    mk = {"2025": "o", "2021": "s"}
    with open(TAN_DATA / "fig_W3_interactions.tsv") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    tests = sorted({(int(r["order"]), r["test"]) for r in rows})

    fig, axs = plt.subplots(1, 3, figsize=(7.2, 3.0), sharey=True)
    for ax, t in zip(axs, "Lab"):
        for r in rows:
            if r["trait"] != t:
                continue
            k = int(r["order"])
            yy = len(tests) - k + (0.12 if r["coding"] == "A_null" else -0.12) + (0.05 if r["year"] == "2025" else -0.05)
            ax.plot(-math.log10(float(r["p"])), yy, mk[r["year"]], ms=3.8,
                    color=col[r["coding"]] if r["year"] == "2025" else "white", mec=col[r["coding"]], mew=1.0)
        for v, ls in ((-math.log10(0.05), ":"), (3, "--")):
            ax.axvline(v, color=ink2, lw=0.6, ls=ls)
        ax.set_yticks([len(tests) - k for k, _ in tests]); ax.set_yticklabels([lab for _, lab in tests], fontsize=5.8)
        ax.axhline(len(tests) - 4.5, color=grid, lw=0.8)
        ax.xaxis.grid(True, color=grid, lw=0.5); ax.set_axisbelow(True)
        ax.set_title({"L": "L* (lightness)", "a": "a* (redness)", "b": "b* (yellowness)"}[t], fontsize=7.2)
        ax.set_xlabel("−log10 p (drop-one LRT)", fontsize=6.5)
    handles = [
        Line2D([], [], ls="none", marker="o", color=col["A_null"], label="A-null"),
        Line2D([], [], ls="none", marker="o", color=col["B"], label="B"),
        Line2D([], [], ls="none", marker="o", color=ink2, label="2025 (filled)"),
        Line2D([], [], ls="none", marker="s", mfc="white", mec=ink2, label="2021 (open)"),
        Line2D([], [], color=ink2, ls=":", lw=0.6, label="p = 0.05"),
        Line2D([], [], color=ink2, ls="--", lw=0.6, label="p = 0.001"),
    ]
    fig.legend(handles=handles, loc="upper center", ncol=6, frameon=False, fontsize=6.2)
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    out = fig_path("fig_W3_interactions.pdf")
    fig.savefig(out)
    plt.close(fig)
    print("Wrote", out)


def plot_E1() -> None:
    _base_rc()
    ink2, grid = "#52514e", "#e6e5e1"
    col = {"Y1xSbLAC14": "#2a78d6", "Y1xchr2_58.92": "#eb6834", "Y1xchr8_64.44": "#1baf7a"}
    lab = {"Y1xSbLAC14": "Y1 × SbLAC14", "Y1xchr2_58.92": "Y1 × chr2 58.92", "Y1xchr8_64.44": "Y1 × chr8 64.44"}
    d_df = pd.read_csv(EPI_DATA / "fig_E1_boxcox_lambda.tsv", sep="\t")

    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.75), sharey=True)
    for ax, yr in zip(axs, (2025, 2021)):
        m = d_df[(d_df.year == yr) & (d_df.interaction == "ML_lambda_additive_model")].iloc[0]
        ax.axvspan(m.ci_lo, m.ci_hi, color=grid, lw=0, zorder=0)
        ci_label = f'Preferred λ: {m["lambda"]:.2f} [{m.ci_lo:.2f}, {m.ci_hi:.2f}]'
        leg_band = ax.legend(
            handles=[Patch(fc=grid, ec="#c5c3bd", lw=0.5, label=ci_label)],
            loc="upper left", bbox_to_anchor=(-0.015, 1.01), frameon=False,
            fontsize=5.4, handlelength=0.9, handletextpad=0.4, labelcolor=ink2,
        )
        ax.add_artist(leg_band)
        for v, t in ((-1, "≈K/S"), (0, "log Y"), (1 / 3, "≈L*"), (1, "Y")):
            ax.axvline(v, color=ink2, lw=0.5, ls=(0, (1, 2)), zorder=1)
            ax.text(v, -6.3 if v != 1 / 3 else -5.75, t, ha="left" if v == 1 / 3 else "center", fontsize=5.8, color=ink2)
        for h in (-1.96, 1.96):
            ax.axhline(h, color=ink2, lw=0.5, ls="--", zorder=1)
        ax.axhline(0, color=ink2, lw=0.6, zorder=1)
        for it, c in col.items():
            s = d_df[(d_df.year == yr) & (d_df.interaction == it)]
            ax.plot(s["lambda"], s.t_int, color=c, lw=1.6, label=lab[it])
        ax.set_title(f"{yr}", fontsize=7.5)
        ax.set_xlabel("Box-Cox power λ applied to reflectance Y")
        ax.set_xlim(-3, 2); ax.set_ylim(-6.6, 6.0)
    axs[0].set_ylabel("interaction t (LMM)\n<0: locus darkens more in Y1-LoF")
    axs[0].legend(frameon=False, fontsize=6, loc="lower left", bbox_to_anchor=(0.0, 0.08))
    fig.tight_layout()
    out = fig_path("fig_E1_boxcox_lambda.pdf")
    fig.savefig(out)
    plt.close(fig)
    print("Wrote", out)


def plot_E2() -> None:
    _base_rc()
    ink2, grid = "#52514e", "#e6e5e1"
    col = {2025: "#2a78d6", 2021: "#eb6834"}
    name = {
        "seed_L": "L*", "Y": "Y (reflectance)", "logY": "ln Y", "logitY": "logit Y",
        "KS": "K/S (Kubelka-Munk)", "logKS": "ln K/S", "rint_L": "rank-normal L*", "rint_Y": "rank-normal Y",
        "Rlin": "linear R", "Glin": "linear G", "Blin": "linear B", "ODR": "OD red", "ODG": "OD green", "ODB": "OD blue",
        "seed_a": "a*", "rint_a": "rank-normal a*", "logRG": "ln(R/G)", "seed_b": "b*", "rint_b": "rank-normal b*",
        "Cab": "chroma C*", "hab": "hue angle",
    }
    d_df = pd.read_csv(EPI_DATA / "fig_E2_t_by_scale.tsv", sep="\t")
    order = list(dict.fromkeys(d_df.scale))
    fig, ax = plt.subplots(figsize=(3.6, 4.4))
    for k, yr in enumerate((2025, 2021)):
        s = d_df[d_df.year == yr].set_index("scale").loc[order]
        t = np.abs(s.t_int.values) * np.sign(s.ratio_LoF_over_func_LMM.values - 1)
        yy = np.arange(len(order)) + (k - 0.5) * 0.28
        ax.scatter(t, yy, s=16, color=col[yr], edgecolor="white", lw=0.5, zorder=3, label=f"{yr}")
    for v in (-1.96, 1.96):
        ax.axvline(v, color=ink2, lw=0.5, ls="--")
    ax.axvline(0, color=ink2, lw=0.6)
    for i, sc in enumerate(order):
        if sc in ("rint_Y", "ODB", "logRG"):
            ax.axhline(i + 0.5, color=grid, lw=0.6)
    ax.set_yticks(range(len(order))); ax.set_yticklabels([name[s] for s in order]); ax.invert_yaxis()
    ax.set_xlabel("interaction |t|, signed: + = knockout effect\nlarger in Y1-LoF background")
    ax.xaxis.grid(True, color=grid, lw=0.5); ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=6.3, loc="upper left")
    fig.tight_layout()
    out = fig_path("fig_E2_t_by_scale.pdf")
    fig.savefig(out)
    plt.close(fig)
    print("Wrote", out)


def plot_E3() -> None:
    _base_rc()
    ink2, grid = "#52514e", "#e6e5e1"
    col = {"Y1 functional": "#6250d6", "Y1 LoF": "#1baf7a"}
    ls = {2025: "-", 2021: (0, (3, 2))}; mk = {2025: "o", 2021: "s"}
    tmap = {
        "seed_L": "L* (lightness)", "Y": "Y (reflectance, linear)", "logY": "ln Y",
        "KS": "K/S (absorber amount)", "seed_a": "a* (redness)", "seed_b": "b* (yellowness)",
    }
    d_df = pd.read_csv(EPI_DATA / "fig_E3_cells.tsv", sep="\t")
    fig, axs = plt.subplots(1, 6, figsize=(7.2, 2.4))
    for ax, sc in zip(axs, tmap):
        for y1 in col:
            for k, yr in enumerate((2025, 2021)):
                s = d_df[(d_df.scale == sc) & (d_df.year == yr) & (d_df.y1_class == y1)].sort_values("lac14_class")
                xs = [0 + (k - 0.5) * 0.12, 1 + (k - 0.5) * 0.12]
                ax.errorbar(xs, s["mean"], yerr=s["se"], color=col[y1], ls=ls[yr], marker=mk[yr],
                            ms=3.4, mec="white", mew=0.5, lw=1.3, elinewidth=0.8)
        ax.set_xticks([0, 1]); ax.set_xticklabels(["intact", "KO"]); ax.set_xlim(-0.5, 1.5)
        ax.set_title(tmap[sc], fontsize=6.5); ax.yaxis.grid(True, color=grid, lw=0.5); ax.set_axisbelow(True)
        ax.set_xlabel("SbLAC14", fontsize=6)
    handles = [
        Line2D([], [], color=col["Y1 functional"], lw=1.3, label="Y1 functional"),
        Line2D([], [], color=col["Y1 LoF"], lw=1.3, label="Y1 any LoF"),
        Line2D([], [], color=ink2, marker="o", ms=3.4, label="2025"),
        Line2D([], [], color=ink2, ls=(0, (3, 2)), marker="s", ms=3.4, label="2021"),
    ]
    fig.legend(handles=handles, loc="upper center", ncol=4, frameon=False, fontsize=6.3)
    fig.tight_layout(rect=(0, 0, 1, 0.9))
    out = fig_path("fig_E3_cells.pdf")
    fig.savefig(out)
    plt.close(fig)
    print("Wrote", out)


TARGETS = {
    "C1": plot_C1, "C2": plot_C2, "C3": plot_C3,
    "W1": plot_W1, "W2": plot_W2, "W3": plot_W3,
    "E1": plot_E1, "E2": plot_E2, "E3": plot_E3,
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
