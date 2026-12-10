#!/usr/bin/env python3
"""Generate allelic-series, gene/protein diagram, tannin, and GRIN figures.

Consolidates:
  - A1:       fig_A1_cumulative.pdf        (Y1 & SbLAC14 cumulative R2_LR)
  - A2:       fig_A2_pooled_vs_snp.pdf     (Y1 & SbLAC14 pooled LoF vs best SNP)
  - B1_B2:    fig_B1_Y1_alleles.pdf, fig_B2_LAC14_alleles.pdf
  - B3_Tan1:  fig_B3_Tan1_alleles.pdf
  - B4_Tan2:  fig_B4_Tan2_alleles.pdf
  - T1:       fig_T1_pooled_vs_snp.pdf     (Tan1, Tan2, Tannin pooled vs best SNP)
  - T2:       fig_T2_cumulative.pdf        (Tan1 & Tan2 cumulative R2_LR)
  - T3:       fig_T3_tannin.pdf            (Tan1 x Tan2 L*, GRIN testa, PANICLE LMM R2)
  - grin:     grin_descriptors.pdf         (GRIN seed descriptors by genotype class)

Usage:
  python plot_allelic_series.py            # generate all figures
  python plot_allelic_series.py B1_B2 T3 grin
"""

from __future__ import annotations

import argparse
import csv
import gzip
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon, Rectangle
import numpy as np
import pandas as pd
from scipy import stats

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import data_path, ensure_lib_on_path, fig_path
from pub_style import (
    BLACK, C_BLUE, C_GREY, C_LIGHT, C_PURPLE, C_SKY, C_TEAL, C_VERM, FULL_W,
    apply_pub_style, place_panel_label, place_panel_labels_column, save_pub,
)

ensure_lib_on_path()
from lmm_panicle import lmm_lrt

SEC3_DATA = data_path("v5_downstream", "paper_figures", "section3", "figures_v5", "data")
TAN_DATA = data_path("v5_downstream", "paper_figures", "section3", "tan1_tan2", "figures_v5", "data")


def _base_rc(font_size: float = 7.0) -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
        "font.size": font_size,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
    })


def _spread(xs, lo: float, hi: float, w: float, n_iter: int = 200):
    xs = list(xs)
    for _ in range(n_iter):
        moved = False
        for i in range(1, len(xs)):
            if xs[i] - xs[i - 1] < w:
                d = (w - (xs[i] - xs[i - 1])) / 2
                xs[i - 1] -= d
                xs[i] += d
                moved = True
        xs = [min(max(x, lo), hi) for x in xs]
        if not moved:
            break
    return xs


def plot_A1() -> None:
    _base_rc()
    ink, ink2, grid = "#0b0b0b", "#52514e", "#e6e5e1"
    col = {"L": "#2a78d6", "a": "#eb6834", "b": "#1baf7a"}
    name = {"L": "L* (lightness)", "a": "a* (redness)", "b": "b* (yellowness)"}
    with open(SEC3_DATA / "fig_A1_cumulative.tsv") as fh:
        rows_all = list(csv.DictReader(fh, delimiter="\t"))

    fig, axs = plt.subplots(2, 2, figsize=(7.2, 4.6), sharey="row")
    for i, g in enumerate(("Y1", "LAC14")):
        for j, yr in enumerate(("2025", "2021")):
            ax = axs[i, j]
            rows = [r for r in rows_all if r["gene"] == g and r["year"] == yr]
            steps = sorted({int(r["step"]) for r in rows})
            xs = steps + [max(steps) + 1.3]
            labs = [next(r["step_label"] for r in rows if int(r["step"]) == s) for s in steps] + ["best SNP"]
            ends = []
            for tr in ("L", "a", "b"):
                rr = sorted([r for r in rows if r["trait"] == tr], key=lambda r: int(r["step"]))
                y = [float(r["R2_LR_vsAll"]) for r in rr]
                ax.plot(steps, y, color=col[tr], lw=2, marker="o", ms=4, mec="white", mew=0.8, label=name[tr], zorder=3)
                ax.plot([xs[-1]], [float(rr[0]["R2_LR_bestSNP"])], marker="D", ms=5, mfc="white", mec=col[tr], mew=1.4, ls="none", zorder=3)
                ends.append([y[-1], col[tr]])
            ends.sort()
            for k in range(1, len(ends)):
                if ends[k][0] - ends[k - 1][0] < 0.045 * max(e[0] for e in ends) * 1.6:
                    ends[k].append(1)
            for e in ends:
                off = 0.004 * (1 if len(e) > 2 else 0) * (5 if g == "Y1" else 1)
                ax.text(steps[-1] + 0.15, e[0] + off, f"{e[0]:.3f}", fontsize=5.8, color=ink2,
                        va="bottom" if len(e) > 2 else "center")
            ax.set_xticks(xs); ax.set_xticklabels(labs, rotation=35, ha="right", fontsize=6)
            ax.axvline(max(steps) + 0.65, color=grid, lw=0.8)
            ax.yaxis.grid(True, color=grid, lw=0.5); ax.set_axisbelow(True)
            gname = "Y1 (Sobic.001G398100)" if g == "Y1" else "SbLAC14 (Sobic.004G236000)"
            ax.set_title(f"{gname}, {yr}", fontsize=7.5, loc="left", color=ink)
            if j == 0:
                ax.set_ylabel(r"Variance explained ($R^2_{\mathrm{LR}}$)")
            ax.set_ylim(0, None)
    for i in range(2):
        axs[i, 0].set_ylim(0, max(a.dataLim.ymax for a in axs[i]) * 1.12)
    axs[0, 0].legend(frameon=False, fontsize=6.3, loc="upper left")
    fig.text(
        0.99, 0.005,
        "Lines: pooled LoF indicator vs all other lines (each step adds the named allele). "
        "Open diamonds: best single SNP in the gene window. Same PANICLE model throughout (LOCO kinship + 5 PCs, ML LRT).",
        ha="right", va="bottom", fontsize=5.6, color=ink2,
    )
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    out = fig_path("fig_A1_cumulative.pdf")
    fig.savefig(out)
    plt.close(fig)
    print("Wrote", out)


def plot_A2() -> None:
    _base_rc()
    ink, ink2, grid, muted = "#0b0b0b", "#52514e", "#e6e5e1", "#b5b3ad"
    c_pool, c_snp = "#2a78d6", "#eb6834"
    with open(SEC3_DATA / "fig_A2_pooled_vs_snp.tsv") as fh:
        rows_all = list(csv.DictReader(fh, delimiter="\t"))
    rows_spec = [("L", "2025"), ("L", "2021"), ("a", "2025"), ("a", "2021"), ("b", "2025"), ("b", "2021")]
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0))
    bonf = -math.log10(7.8e-9)
    lp = lambda r: -math.log10(float(r["p_lrt"]))
    for ax, g in zip(axs, ("Y1", "LAC14")):
        xmax = max(lp(r) for r in rows_all if r["gene"] == g)
        for k, (tr, yr) in enumerate(rows_spec):
            y = len(rows_spec) - 1 - k
            rr = [r for r in rows_all if r["gene"] == g and r["trait"] == tr and r["year"] == yr]
            singles = [r for r in rr if r["model"] == "single_allele"]
            ax.plot([lp(r) for r in singles], [y] * len(singles), ls="none", marker="|", ms=7, mew=1.0, color=muted, zorder=2)
            pool = next(r for r in rr if r["model"] == "pooled")
            snp = next(r for r in rr if r["model"] == "best_snp")
            ax.plot([lp(snp), lp(pool)], [y, y], color="#cfcdc7", lw=1.4, zorder=1)
            ax.plot([lp(snp)], [y], marker="D", ms=5, mfc="white", mec=c_snp, mew=1.4, ls="none", zorder=3)
            ax.plot([lp(pool)], [y], marker="o", ms=6, mfc=c_pool, mec="white", mew=0.8, ls="none", zorder=4)
            ax.text(max(lp(pool), lp(snp)) + 0.035 * xmax, y,
                    f"R² {float(pool['R2_LR']):.3f} vs {float(snp['R2_LR']):.3f}", va="center", fontsize=5.8, color=ink2)
        ax.set_yticks(range(len(rows_spec))); ax.set_yticklabels([f"{t}* {y}" for t, y in rows_spec][::-1])
        ax.axvline(bonf, color=ink2, lw=0.6, ls=(0, (3, 2)))
        ax.text(bonf, len(rows_spec) - 0.45, " genome-wide\n Bonferroni", fontsize=5.5, color=ink2, va="bottom")
        ax.xaxis.grid(True, color=grid, lw=0.5); ax.set_axisbelow(True)
        ax.set_xlabel("−log10 p (LRT)")
        ax.set_xlim(0, xmax * 1.35); ax.set_ylim(-0.6, len(rows_spec) + 0.3)
        ax.set_title("Y1: 5 LoF alleles pooled" if g == "Y1" else "SbLAC14: 7 knockouts pooled", loc="left", fontsize=7.5, color=ink)
    handles = [
        Line2D([], [], marker="o", ms=6, mfc=c_pool, mec="white", ls="none"),
        Line2D([], [], marker="D", ms=5, mfc="white", mec=c_snp, mew=1.4, ls="none"),
        Line2D([], [], marker="|", ms=7, color=muted, ls="none"),
    ]
    fig.legend(handles, ["any LoF (pooled)", "best single SNP in gene window", "each LoF allele alone (vs all others)"],
               loc="lower center", ncol=3, frameon=False, fontsize=6.3)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    out = fig_path("fig_A2_pooled_vs_snp.pdf")
    fig.savefig(out)
    plt.close(fig)
    print("Wrote", out)


def _plot_gene_b1_b2(gene_name: str) -> None:
    _base_rc()
    ink, ink2, muted = "#0b0b0b", "#52514e", "#9a9893"
    col = {
        "deletion": "#2a78d6", "TE_insertion": "#eb6834", "splice_deletion": "#1baf7a",
        "stop": "#6250d6", "frameshift": "#6250d6",
        "haplotype_inframe": "#52514e", "deletion_functional": "#9a9893",
    }
    type_label = {
        "deletion": "Deletion", "TE_insertion": "TE insertion",
        "splice_deletion": "Splice-site deletion",
        "stop": "Premature stop (*) / frameshift (fs)",
        "haplotype_inframe": "In-frame indel / missense haplotype",
        "deletion_functional": "Deletion, functional allele (context)",
    }
    cds_h, utr_h = 0.34, 0.18

    def rd(fname: str):
        with open(SEC3_DATA / fname) as fh:
            return [dict(r) for r in csv.DictReader(fh, delimiter="\t") if r["gene"] == gene_name]

    feat, alleles, dom, mot = rd("gene_features.tsv"), rd("alleles.tsv"), rd("protein_domains.tsv"), rd("protein_motifs.tsv")
    if gene_name == "Y1":
        for r in alleles:
            if r["allele"] == "y1-ww":
                r["n_assemblies"] = "27"
            elif r["allele"] == "Copia":
                r["n_assemblies"] = "6"

    gene = [f for f in feat if f["feature"] == "gene"][0]
    g0, g1 = int(gene["start"]), int(gene["end"])
    if gene_name == "Y1":
        x0, x1, sb = 1000, 8650, 1000
        title = "Y1 (Sobic.001G398100), Y1-rr reference (GenBank AY860968)"
        out = fig_path("fig_B1_Y1_alleles.pdf")
    else:
        x0, x1, sb = g0 - 250, g1 + 250, 500
        title = "SbLAC14 (Sobic.004G236000), BTx623 v5.1 chr4"
        out = fig_path("fig_B2_LAC14_alleles.pdf")
    w = x1 - x0

    fig = plt.figure(figsize=(7.2, 5.0))
    ax = fig.add_axes([0.03, 0.43, 0.94, 0.53])
    axp = fig.add_axes([0.03, 0.11, 0.94, 0.26])
    for a in (ax, axp):
        a.set_axis_off()

    ax.set_xlim(x0, x1)
    ax.set_ylim(-1.3, 4.6 if gene_name == "Y1" else 2.6)
    ax.plot([g0, g1], [0, 0], color=ink, lw=0.8, zorder=1)
    for f in feat:
        a, b = int(f["start"]), int(f["end"])
        if f["feature"] == "CDS":
            ax.add_patch(Rectangle((a, -cds_h / 2), b - a + 1, cds_h, fc="#3a3a38", ec="#3a3a38", lw=0.6, zorder=3))
        elif f["feature"].startswith("UTR"):
            ax.add_patch(Rectangle((a, -utr_h / 2), b - a + 1, utr_h, fc="white", ec="#3a3a38", lw=0.7, zorder=2))
    ax.annotate("", xy=(g0 + 0.035 * w, 0.62), xytext=(g0, 0.62),
                arrowprops=dict(arrowstyle="-|>", color=ink, lw=0.8, mutation_scale=6))
    ax.plot([g0, g0], [0, 0.62], color=ink, lw=0.8)
    ex = sorted([(int(f["start"]), int(f["end"])) for f in feat if f["feature"] in ("CDS", "UTR5", "UTR3")])
    merged = []
    for a, b in ex:
        if merged and a <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(b, merged[-1][1]))
        else:
            merged.append((a, b))
    for i, (a, b) in enumerate(merged):
        ax.text((a + b) / 2, -0.42, f"E{i + 1}", ha="center", va="top", fontsize=6, color=ink2)
    ax.plot([x1 - sb - 0.01 * w, x1 - 0.01 * w], [-1.05, -1.05], color=ink, lw=1)
    ax.text(x1 - sb / 2 - 0.01 * w, -1.18, f"{sb / 1000:g} kb", ha="center", va="top", fontsize=6)
    if gene_name == "LAC14":
        ax.text(x0, -1.18, f"chr4:{g0:,}–{g1:,} (+)", ha="left", va="top", fontsize=6, color=ink2)
    else:
        ax.text(x0, -1.18, "Y1-rr coordinates; BTx623 itself carries y1-ww (its v5.1 model is the exon-3 remnant)",
                ha="left", va="top", fontsize=6, color=ink2)

    def nlab(r):
        asm = r["n_assemblies"].split(" (")[0]
        return f"n = {r['n_lines_916']}" + (f"; {asm} asm" if asm not in ("0", "") else "; 0 asm")

    pts = sorted([r for r in alleles if r["type"] in ("stop", "frameshift", "TE_insertion", "splice_deletion")],
                 key=lambda r: int(r["start"]))
    labw = (0.20 if len(pts) <= 4 else 0.138) * w
    xs = _spread([int(r["start"]) for r in pts], x0 + labw / 2, x1 - labw / 2, labw)
    lab_xy = {r["allele"]: (x, 1.35) for r, x in zip(pts, xs)}

    for r in alleles:
        t, a, b, c = r["type"], int(r["start"]), int(r["end"]), col[r["type"]]
        if t in ("deletion", "deletion_functional"):
            y = 3.9 if t == "deletion" else 3.15
            ls = "-" if t == "deletion" else (0, (3, 2))
            ax.plot([a, b], [y, y], color=c, lw=1.6, ls=ls, solid_capstyle="butt")
            for xx in (a, b):
                ax.plot([xx, xx], [y - 0.18, y + 0.05], color=c, lw=1.2)
            kb = int(r["size_bp"]) / 1000
            lab = (f"{r['allele']}  Δ{kb:.1f} kb  ({nlab(r)})" if t == "deletion"
                   else f"intron-2 Δ{kb:.1f} kb — functional, not pooled  (n = {r['n_lines_916']})")
            ax.text((a + b) / 2, y + 0.16, lab, ha="center", va="bottom", fontsize=6.5,
                    color=ink if t == "deletion" else ink2)
        elif t == "haplotype_inframe":
            y = 2.75
            ax.add_patch(Rectangle((a, y - 0.07), b - a, 0.14, fc="#e4e3df", ec="none"))
            for aa in r["aa_pos"].split(";"):
                xx = 7146 + (int(aa) * 3 - 264)
                ax.plot([xx, xx], [y - 0.16, y + 0.16], color=c, lw=1.0)
            ax.text(a - 0.012 * w, y, f"RTx430 haplotype: 4 in-frame Δ + missense  ({nlab(r)})",
                    ha="right", va="center", fontsize=6.5, color=ink)
        else:
            lx, y = lab_xy[r["allele"]]
            gy = cds_h / 2 + 0.33
            ax.plot([a, a, lx], [cds_h / 2 + 0.02, gy, y - 0.08], color=muted, lw=0.5, zorder=1)
            if t == "TE_insertion":
                s_ = 0.011 * w
                ax.add_patch(Polygon([[a - s_, gy + 0.22], [a + s_, gy + 0.22], [a, gy]],
                                     closed=True, fc=c, ec=c, lw=0.5, zorder=4))
                kb = int(r["size_bp"]) / 1000
                te = r["te_class"].split(" (")[0]
                head = f"{r['allele']}: {kb:.2f}-kb ins" if r["allele"] != "12-kb ins" else f"{kb:.1f}-kb ins"
                lab = f"{head}\n{te}\n{nlab(r)}"
            elif t == "splice_deletion":
                ax.plot([a - 0.008 * w, a, a + 0.008 * w], [gy, gy + 0.18, gy], color=c, lw=1.2, zorder=4)
                lab = f"acc41del: 41-bp Δ,\nexon-3 splice acceptor\n{nlab(r)}"
            else:
                ax.plot([a], [gy + 0.08], marker="o", ms=4.2, mfc=c, mec="white", mew=0.6, zorder=4)
                lab = f"{r['allele']}\n{nlab(r)}"
            ax.text(lx, y, lab, ha="center", va="bottom", fontsize=6.2, color=ink, linespacing=1.15)
    ax.set_title(title, loc="left", fontsize=8, fontweight="bold", color=ink, pad=2)
    ax.text(-0.02, 1.0, "a", transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom")

    L = int(dom[0]["protein_length_aa"])
    axp.set_xlim(-0.06 * L, 1.06 * L)
    axp.set_ylim(-1.6, 2.2)
    axp.add_patch(Rectangle((1, -0.12), L - 1, 0.24, fc="#d9d8d4", ec="none"))
    dcol = ["#c9ddf4", "#fbd9c8", "#c6eadb"]
    for i, d in enumerate(dom):
        a, b = int(d["start_aa"]), int(d["end_aa"])
        fc = "#c9ddf4" if "MYB" in d["domain"] else dcol[i % 3]
        axp.add_patch(Rectangle((a, -0.3), b - a, 0.6, fc=fc, ec="#7d7c78", lw=0.5))
        axp.text((a + b) / 2, 0, d["domain"].split(" (")[0] if b - a < 120 else d["domain"],
                 ha="center", va="center", fontsize=6, color=ink)
    for m in mot:
        axp.plot([int(m["pos_aa"])], [-0.42], marker="^", ms=3.2, color=ink2, mec="none")
    if mot:
        axp.text(L, -0.62, "▲ Cu-binding HxH motifs", ha="right", va="top", fontsize=5.8, color=ink2)
    axp.text(1, -0.5, "1", ha="center", va="top", fontsize=6, color=ink2)
    axp.text(L, -0.5 if not mot else -0.95, f"{L} aa", ha="right", va="top", fontsize=6, color=ink2)

    prot = []
    for r in alleles:
        if r["class"] == "functional":
            continue
        if r["type"] == "haplotype_inframe":
            for aa in r["aa_pos"].split(";"):
                axp.plot([int(aa), int(aa)], [-0.32, -0.6], color=col[r["type"]], lw=0.9)
            axp.text(int(r["aa_pos"].split(";")[0]), -0.7,
                     "RTx430: in-frame Δ at aa 157, 172, 198, 285 (+ missense)",
                     ha="left", va="top", fontsize=6, color=ink2)
            continue
        if r["aa_pos"] == "":
            axp.text(-0.05 * L, 1.55, f"{r['allele']}: no protein (promoter–exon 2 deleted)",
                     ha="left", va="center", fontsize=6.3, color=ink)
            continue
        prot.append((int(r["aa_pos"]), r))
    prot.sort(key=lambda z: z[0])

    lac14_layout = {
        "W102*": (0, "left"), "Q199*": (0, "right"), "Q216*": (1, "right"),
        "A250fs": (0, "left"), "Q459*": (0, "right"), "12-kb ins": (1, "right"), "K514*": (0, "left"),
    }
    last = {}
    for p, r in prot:
        if gene_name == "LAC14" and r["allele"] in lac14_layout:
            lv, ha = lac14_layout[r["allele"]]
        else:
            lv = 0
            while lv in last and p - last[lv] < 0.12 * L:
                lv += 1
            last[lv] = p
            ha = "left"
        y = 0.78 + 0.62 * lv
        c = col[r["type"]]
        axp.plot([p, p], [0.3, y - 0.05], color=muted, lw=0.5, zorder=2)
        if r["type"] == "TE_insertion":
            s = 0.009 * L
            axp.add_patch(Polygon([[p - s, y + 0.12], [p + s, y + 0.12], [p, y - 0.06]], closed=True, fc=c, ec=c, zorder=4))
            dx = 0.014 * L
        elif r["type"] == "splice_deletion":
            axp.plot([p - 0.006 * L, p, p + 0.006 * L], [y - 0.05, y + 0.1, y - 0.05], color=c, lw=1.1, zorder=4)
            dx = 0.010 * L
        else:
            axp.plot([p], [y + 0.03], marker="o", ms=4, mfc=c, mec="white", mew=0.5, zorder=4)
            dx = 0.009 * L
        short = {
            "acc41del": "acc41del (aa 88; fs → *239, predicted)",
            "Copia": "Copia (aa 201)",
            "ins7759": "ins7759 (aa 293; +45 aa → *)",
            "12-kb ins": "Ty3 ins (aa 477)",
        }.get(r["allele"], r["allele"])
        tx = p + dx if ha == "left" else p - dx
        axp.text(tx, y + 0.04, short, ha=ha, va="center", fontsize=6.1, color=ink, zorder=5)
    axp.text(-0.02, 1.0, "b", transform=axp.transAxes, fontsize=9, fontweight="bold", va="bottom")

    used = []
    for r in alleles:
        k = "stop" if r["type"] == "frameshift" else r["type"]
        if k not in used:
            used.append(k)
    hs = []
    for k in used:
        if k in ("deletion", "deletion_functional"):
            h = Line2D([], [], color=col[k], lw=1.6, ls="-" if k == "deletion" else (0, (3, 2)))
        elif k == "TE_insertion":
            h = Line2D([], [], color=col[k], marker="v", ls="none", ms=5)
        elif k == "splice_deletion":
            h = Line2D([], [], color=col[k], marker="^", ls="none", ms=5, mfc="none")
        elif k == "haplotype_inframe":
            h = Line2D([], [], color=col[k], marker="|", ls="none", ms=6)
        else:
            h = Line2D([], [], color=col[k], marker="o", ls="none", ms=4.5, mec="white")
        hs.append((h, type_label[k]))
    fig.legend([h for h, _ in hs], [l for _, l in hs], loc="lower left", bbox_to_anchor=(0.03, 0.0),
               ncol=len(hs) if len(hs) <= 3 else 3, frameon=False, fontsize=6, handlelength=1.6, columnspacing=1.2)
    fig.text(0.97, 0.075, "n = panel lines carrying the allele (of 916); asm = pangenome assemblies carrying it",
             ha="right", va="bottom", fontsize=5.6, color=ink2)
    fig.savefig(out)
    plt.close(fig)
    print("Wrote", out)


def plot_B1_B2() -> None:
    _plot_gene_b1_b2("Y1")
    _plot_gene_b1_b2("LAC14")


def plot_B3_Tan1() -> None:
    _base_rc()
    ink, ink2, muted = "#0b0b0b", "#52514e", "#9a9893"
    col = {
        "deletion": "#2a78d6", "TE_insertion": "#eb6834", "stop": "#6250d6",
        "frameshift": "#6250d6", "stoploss": "#6250d6", "haplotype_inframe": "#52514e",
    }
    cds_h, utr_h = 0.34, 0.18

    def rd(fname: str):
        with open(TAN_DATA / fname) as fh:
            return [dict(r) for r in csv.DictReader(fh, delimiter="\t") if r["gene"] == "Tan1"]

    feat, alleles, dom = rd("tan_gene_features.tsv"), rd("tan_alleles.tsv"), rd("tan_protein_domains.tsv")
    gene = [f for f in feat if f["feature"] == "gene"][0]
    g0, g1 = int(gene["start"]), int(gene["end"])
    x0, x1, sb = g0 - 150, 64849000, 250
    w = x1 - x0
    title = "Tan1 (Sobic.004G280800, WD40), BTx623 v5.1 chr4; functional ORF drawn (BTx623 carries tan1-b)"
    out = fig_path("fig_B3_Tan1_alleles.pdf")

    fig = plt.figure(figsize=(7.2, 5.4))
    ax = fig.add_axes([0.03, 0.42, 0.94, 0.53])
    axp = fig.add_axes([0.03, 0.10, 0.94, 0.27])
    for a in (ax, axp):
        a.set_axis_off()
    ax.set_xlim(x0, x1); ax.set_ylim(-1.5, 3.0)
    ax.plot([g0, min(g1, x1)], [0, 0], color=ink, lw=0.8, zorder=1)
    for f in feat:
        a, b = int(f["start"]), min(int(f["end"]), x1)
        if f["feature"] == "CDS":
            ax.add_patch(Rectangle((a, -cds_h / 2), b - a + 1, cds_h, fc="#3a3a38", ec="#3a3a38", lw=0.6, zorder=3))
        elif f["feature"].startswith("UTR"):
            ax.add_patch(Rectangle((a, -utr_h / 2), b - a + 1, utr_h, fc="white", ec="#3a3a38", lw=0.7, zorder=2))
    if g1 > x1:
        ax.text(x1, -0.3, f"3′ UTR continues\nto {g1:,}", ha="right", va="top", fontsize=5.6, color=ink2)
    ax.annotate("", xy=(g0 + 0.035 * w, 0.62), xytext=(g0, 0.62),
                arrowprops=dict(arrowstyle="-|>", color=ink, lw=0.8, mutation_scale=6))
    ax.plot([g0, g0], [0, 0.62], color=ink, lw=0.8)
    ax.plot([x1 - sb - 0.01 * w, x1 - 0.01 * w], [-1.25, -1.25], color=ink, lw=1)
    ax.text(x1 - sb / 2 - 0.01 * w, -1.36, f"{sb:g} bp", ha="center", va="top", fontsize=6)
    ax.text(x0, -1.36, f"chr4:{g0:,}–{g1:,} (+)", ha="left", va="top", fontsize=6, color=ink2)

    def nlab(r):
        n = "n = 0 typed" if r["n_lines_916"].startswith("0 typed") else f"n = {r['n_lines_916']}"
        return f"{n}; {r['n_assemblies']} asm"

    pts = sorted([r for r in alleles if r["type"] in ("frameshift", "stop", "stoploss", "TE_insertion")],
                 key=lambda r: int(r["start"]))
    labw = 0.165 * w
    row_y = [1.05, 2.15]
    lab_xy = {}
    for row in range(2):
        rr = pts[row::2]
        for r, x in zip(rr, _spread([int(r["start"]) for r in rr], x0 + labw / 2, x1 - labw / 2, labw, 300)):
            lab_xy[r["allele"]] = (x, row_y[row])

    for r in alleles:
        t, a, b, c = r["type"], int(r["start"]), int(r["end"]), col[r["type"]]
        present = not r["n_lines_916"].startswith("0")
        tc = ink if present else muted
        lx, y = lab_xy[r["allele"]]
        gy = cds_h / 2 + 0.30
        ax.plot([a, a, lx], [cds_h / 2 + 0.02, gy, y - 0.06], color=muted, lw=0.5, zorder=1)
        ax.plot([a], [gy + 0.08], marker="o", ms=4.2,
                mfc=c if t != "stoploss" else "white", mec=c if t == "stoploss" else "white", mew=0.9, zorder=4)
        lab = f"{r['allele']}\n{r['lesion'] if len(r['lesion']) < 22 else 'stop-loss'}\n{nlab(r)}"
        ax.text(lx, y, lab, ha="center", va="bottom", fontsize=5.7, color=tc, linespacing=1.12, zorder=5,
                bbox=dict(fc="white", ec="none", pad=0.3))
    ax.set_title(title, loc="left", fontsize=7.6, fontweight="bold", color=ink, pad=2)
    ax.text(-0.02, 1.0, "a", transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom")

    L = int(dom[0]["protein_length_aa"])
    axp.set_xlim(-0.06 * L, 1.06 * L); axp.set_ylim(-1.0, 2.6)
    axp.add_patch(Rectangle((1, -0.12), L - 1, 0.24, fc="#d9d8d4", ec="none"))
    dc = {"WD40 β-propeller": "#c9ddf4", "WD40 repeat": "#9fc3ec"}
    for d in dom:
        a, b = int(d["start_aa"]), int(d["end_aa"])
        h = 0.6 if d["domain"] != "WD40 repeat" else 0.36
        axp.add_patch(Rectangle((a, -h / 2), b - a, h, fc=dc.get(d["domain"], "#e4e3df"), ec="#7d7c78", lw=0.5,
                                zorder=2 if d["domain"] != "WD40 repeat" else 3))
        if d["domain"] != "WD40 repeat":
            axp.text((a + b) / 2, -0.42, d["domain"] + f" ({d['pfam'].split()[0]})", ha="center", va="top", fontsize=5.8, color=ink2)
    axp.text(L * 0.66, -0.75, "darker boxes: WD40 repeats (PF00400)", ha="center", va="top", fontsize=5.6, color=ink2)
    axp.text(-0.01 * L, 0, "1", ha="right", va="center", fontsize=6, color=ink2)
    axp.text(L + 0.01 * L, 0, f"{L} aa", ha="left", va="center", fontsize=6, color=ink2)
    prot = sorted([(int(r["aa_pos"]), r) for r in alleles if r["aa_pos"] and r["type"] != "haplotype_inframe"], key=lambda z: z[0])
    last = {}
    for p, r in prot:
        lv = 0
        while lv in last and abs(p - last[lv]) < 0.22 * L:
            lv += 1
        last[lv] = p
        y = 0.65 + 0.42 * lv; c = col[r["type"]]
        present = not r["n_lines_916"].startswith("0")
        axp.plot([p, p], [0.3, y - 0.05], color=muted, lw=0.5)
        axp.plot([p], [y + 0.03], marker="o", ms=4,
                 mfc=c if r["type"] != "stoploss" else "white", mec=c if r["type"] == "stoploss" else "white", mew=0.8)
        right = p > 0.72 * L
        axp.text(p + (-0.008 if right else 0.008) * L, y + 0.04,
                 f"{r['allele']} ({r['protein_consequence']})" if present else r["allele"],
                 ha="right" if right else "left", va="center", fontsize=5.7, color=ink if present else muted,
                 zorder=5, bbox=dict(fc="white", ec="none", pad=0.4))
    axp.text(-0.02, 1.0, "b", transform=axp.transAxes, fontsize=9, fontweight="bold", va="bottom")

    used = []
    for r in alleles:
        k = "frameshift" if r["type"] == "stop" else r["type"]
        if k not in used:
            used.append(k)
    labs = {"frameshift": "Frameshift / premature stop", "stoploss": "Stop-loss (read-through)"}
    hs = [
        (Line2D([], [], color=col[k], marker="o", mfc="white" if k == "stoploss" else col[k],
                mec=col[k] if k == "stoploss" else "white", ls="none", ms=4.5), labs[k])
        for k in used if k in labs
    ]
    fig.legend([h for h, _ in hs], [l for _, l in hs], loc="lower left", bbox_to_anchor=(0.03, 0.0), ncol=3,
               frameon=False, fontsize=6, handlelength=1.6, columnspacing=1.2)
    fig.text(0.97, 0.07, "n = panel lines carrying the allele (of 916); asm = pangenome assemblies; grey = not found in the panel",
             ha="right", va="bottom", fontsize=5.6, color=ink2)
    fig.savefig(out)
    plt.close(fig)
    print("Wrote", out)


def plot_B4_Tan2() -> None:
    _base_rc()
    ink, ink2, muted = "#0b0b0b", "#52514e", "#9a9893"
    col = {
        "deletion": "#2a78d6", "TE_insertion": "#eb6834", "stop": "#6250d6",
        "frameshift": "#6250d6", "stoploss": "#6250d6", "haplotype_inframe": "#52514e",
    }
    cds_h, utr_h = 0.34, 0.18

    def rd(fname: str):
        with open(TAN_DATA / fname) as fh:
            return [dict(r) for r in csv.DictReader(fh, delimiter="\t") if r["gene"] == "Tan2"]

    feat, alleles, dom = rd("tan_gene_features.tsv"), rd("tan_alleles.tsv"), rd("tan_protein_domains.tsv")
    gene = [f for f in feat if f["feature"] == "gene"][0]
    g0, g1 = int(gene["start"]), int(gene["end"])
    x0, x1, sb = g0 - 250, g1 + 450, 1000
    w = x1 - x0
    title = "Tan2 (Sobic.002G076600, bHLH), BTx623 v5.1 chr2"
    out = fig_path("fig_B4_Tan2_alleles.pdf")

    fig = plt.figure(figsize=(7.2, 5.4))
    ax = fig.add_axes([0.03, 0.42, 0.94, 0.53])
    axp = fig.add_axes([0.03, 0.10, 0.94, 0.27])
    for a in (ax, axp):
        a.set_axis_off()

    ax.set_xlim(x0, x1); ax.set_ylim(-1.5, 4.15)
    ax.plot([g0, min(g1, x1)], [0, 0], color=ink, lw=0.8, zorder=1)
    for f in feat:
        a, b = int(f["start"]), min(int(f["end"]), x1)
        if f["feature"] == "CDS":
            ax.add_patch(Rectangle((a, -cds_h / 2), b - a + 1, cds_h, fc="#3a3a38", ec="#3a3a38", lw=0.6, zorder=3))
        elif f["feature"].startswith("UTR"):
            ax.add_patch(Rectangle((a, -utr_h / 2), b - a + 1, utr_h, fc="white", ec="#3a3a38", lw=0.7, zorder=2))
    ax.annotate("", xy=(g0 + 0.035 * w, 0.62), xytext=(g0, 0.62),
                arrowprops=dict(arrowstyle="-|>", color=ink, lw=0.8, mutation_scale=6))
    ax.plot([g0, g0], [0, 0.62], color=ink, lw=0.8)
    for i, f in enumerate([f for f in feat if f["feature"] == "CDS"]):
        a, b = int(f["start"]), int(f["end"])
        ax.text((a + b) / 2, -0.30, f"{i + 1}", ha="center", va="top", fontsize=5.6, color=ink2)
    ax.text(x0, -0.30, "exon", ha="left", va="top", fontsize=5.6, color=ink2)
    ax.plot([x1 - sb - 0.01 * w, x1 - 0.01 * w], [-1.25, -1.25], color=ink, lw=1)
    ax.text(x1 - sb / 2 - 0.01 * w, -1.36, f"{sb / 1000:g} kb", ha="center", va="top", fontsize=6)
    ax.text(x0, -1.36, f"chr2:{g0:,}–{g1:,} (+)", ha="left", va="top", fontsize=6, color=ink2)

    def nlab(r):
        n = "n = 0 typed" if r["n_lines_916"].startswith("0 typed") else f"n = {r['n_lines_916']}"
        return f"{n}; {r['n_assemblies']} asm"

    lab_a = {
        "tan2-dZL": (8017800, 1.25, "center"), "tan2-572delC": (8019120, 1.25, "center"),
        "tan2-1067delC": (8020050, 1.05, "center"), "tan2-1214delC": (8020650, 1.72, "center"),
        "tan2-b": (8021350, 2.32, "center"), "tan2-1250delC": (8022480, 2.48, "center"),
        "tan2-eZL": (8023480, 2.38, "center"), "tan2-LTR1417": (8023820, 1.56, "center"),
        "tan2-a": (8023920, 0.78, "center"),
    }
    for r in alleles:
        t, a, b, c = r["type"], int(r["start"]), int(r["end"]), col[r["type"]]
        present = not r["n_lines_916"].startswith("0")
        tc = ink if present else muted
        if t == "deletion":
            y = 3.55 if b - a > 200 else 3.85
            ax.plot([a, b], [y, y], color=c, lw=1.6, solid_capstyle="butt")
            for xx in (a, b):
                ax.plot([xx, xx], [y - 0.18, y + 0.05], color=c, lw=1.2)
            if b - a > 200:
                ax.text(b + 0.01 * w, y, f"{r['allele']}: {r['lesion']}  ({nlab(r)})", ha="left", va="center", fontsize=6.0, color=tc)
            else:
                ax.text(a - 0.012 * w, y, f"{r['allele']}: {r['lesion']}  ({nlab(r)})", ha="right", va="center", fontsize=6.0, color=tc)
        elif t == "haplotype_inframe":
            y = 3.30
            ax.add_patch(Rectangle((a - 0.004 * w, y - 0.07), b - a + 0.008 * w, 0.14, fc="#e4e3df", ec="none"))
            for xx in (a, (a + b) // 2, b):
                ax.plot([xx, xx], [y - 0.16, y + 0.16], color=c, lw=1.0)
            ax.text(a - 0.012 * w, y + 0.02, f"{r['allele']}: in-frame +3/+9 bp ({nlab(r)})\nfunctional in our data; not pooled",
                    ha="right", va="center", fontsize=6.0, color=ink2)
        else:
            lx, y, ha = lab_a[r["allele"]]
            gy = cds_h / 2 + 0.30
            ax.plot([a, a, lx], [cds_h / 2 + 0.02, gy, y - 0.06], color=muted, lw=0.5, zorder=1)
            if t == "TE_insertion":
                s_ = 0.011 * w
                ax.add_patch(Polygon([[a - s_, gy + 0.22], [a + s_, gy + 0.22], [a, gy]], closed=True, fc=c, ec=c, lw=0.5, zorder=4))
                lab = f"{r['allele']}\n7.8-kb LTR-RT\n{nlab(r)}"
            else:
                ax.plot([a], [gy + 0.08], marker="o", ms=4.2,
                        mfc=c if t != "stoploss" else "white", mec=c if t == "stoploss" else "white", mew=0.9, zorder=4)
                lab = (f"{r['allele']}\n{r['lesion'] if len(r['lesion']) < 22 else 'stop-loss'}\n{nlab(r)}"
                       if present else f"{r['allele']}\n{nlab(r).replace('n = 0 typed; ', '').replace('n = 0; ', '')}")
            ax.text(lx, y, lab, ha=ha, va="bottom", fontsize=5.6, color=tc, linespacing=1.12, zorder=5)

    ax.set_title(title, loc="left", fontsize=7.6, fontweight="bold", color=ink, pad=2)
    ax.text(-0.02, 1.0, "a", transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom")

    L = int(dom[0]["protein_length_aa"])
    axp.set_xlim(-0.06 * L, 1.07 * L); axp.set_ylim(-1.0, 2.75)
    axp.add_patch(Rectangle((1, -0.12), L - 1, 0.24, fc="#d9d8d4", ec="none"))
    dc = {"bHLH-MYC_N": "#fbd9c8", "bHLH": "#c9ddf4", "ACT-like": "#c6eadb"}
    for d in dom:
        a, b = int(d["start_aa"]), int(d["end_aa"])
        axp.add_patch(Rectangle((a, -0.3), b - a, 0.6, fc=dc.get(d["domain"], "#e4e3df"), ec="#7d7c78", lw=0.5, zorder=2))
        axp.text((a + b) / 2, -0.42, d["domain"] + f" ({d['pfam'].split()[0]})", ha="center", va="top", fontsize=5.8, color=ink2)
    axp.text(-0.01 * L, 0, "1", ha="right", va="center", fontsize=6, color=ink2)
    axp.text(L + 0.01 * L, 0, f"{L} aa", ha="left", va="center", fontsize=6, color=ink2)

    prot_layout = {
        "tan2-ex1del415": (0, "left"), "tan2-dZL": (1, "right"), "tan2-572delC": (1.75, "left"),
        "tan2-1067delC": (0, "right"), "tan2-1214delC": (1, "right"), "tan2-b": (2, "right"),
        "tan2-1250delC": (3, "right"), "tan2-eZL": (3, "left"), "tan2-LTR1417": (2, "left"), "tan2-a": (1, "left"),
    }
    prot = sorted([(int(r["aa_pos"]), r) for r in alleles if r["aa_pos"] and r["type"] != "haplotype_inframe"], key=lambda z: z[0])
    for p, r in prot:
        lv, ha = prot_layout[r["allele"]]
        y = 0.68 + 0.52 * lv; c = col[r["type"]]
        present = not r["n_lines_916"].startswith("0")
        axp.plot([p, p], [0.3, y - 0.05], color=muted, lw=0.5, zorder=2)
        if r["type"] == "TE_insertion":
            s = 0.009 * L
            axp.add_patch(Polygon([[p - s, y + 0.12], [p + s, y + 0.12], [p, y - 0.06]], closed=True, fc=c, ec=c, zorder=4))
            dx = 0.014 * L
        else:
            axp.plot([p], [y + 0.03], marker="o", ms=4,
                     mfc=c if r["type"] != "stoploss" else "white", mec=c if r["type"] == "stoploss" else "white", mew=0.8, zorder=4)
            dx = 0.009 * L
        tx = p + dx if ha == "left" else p - dx
        txt = f"{r['allele']} ({r['protein_consequence']})" if present else r["allele"]
        axp.text(tx, y + 0.04, txt, ha=ha, va="center", fontsize=5.7, color=ink if present else muted, zorder=5)
    axp.text(-0.02, 1.0, "b", transform=axp.transAxes, fontsize=9, fontweight="bold", va="bottom")

    used = []
    for r in alleles:
        k = "frameshift" if r["type"] == "stop" else r["type"]
        if k not in used:
            used.append(k)
    labs = {
        "frameshift": "Frameshift / premature stop", "stoploss": "Stop-loss (read-through)",
        "TE_insertion": "TE insertion", "deletion": "Deletion", "haplotype_inframe": "In-frame haplotype (not LoF here)",
    }
    hs = []
    for k in used:
        if k == "deletion":
            h = Line2D([], [], color=col[k], lw=1.6)
        elif k == "TE_insertion":
            h = Line2D([], [], color=col[k], marker="v", ls="none", ms=5)
        elif k == "haplotype_inframe":
            h = Line2D([], [], color=col[k], marker="|", ls="none", ms=6)
        elif k == "stoploss":
            h = Line2D([], [], color=col[k], marker="o", mfc="white", ls="none", ms=4.5)
        else:
            h = Line2D([], [], color=col[k], marker="o", ls="none", ms=4.5, mec="white")
        hs.append((h, labs[k]))
    fig.legend([h for h, _ in hs], [l for _, l in hs], loc="lower left", bbox_to_anchor=(0.03, 0.0), ncol=3,
               frameon=False, fontsize=6, handlelength=1.6, columnspacing=1.2)
    fig.text(0.97, 0.07, "n = panel lines carrying the allele (of 916); asm = pangenome assemblies; grey = not found in the panel",
             ha="right", va="bottom", fontsize=5.6, color=ink2)
    fig.savefig(out)
    plt.close(fig)
    print("Wrote", out)


def plot_T1() -> None:
    _base_rc()
    ink, ink2, grid, muted = "#0b0b0b", "#52514e", "#e6e5e1", "#b5b3ad"
    c_pool, c_snp = "#2a78d6", "#eb6834"
    with open(TAN_DATA / "fig_T1_pooled_vs_snp.tsv") as fh:
        rows_all = list(csv.DictReader(fh, delimiter="\t"))
    rows_spec = [("L", "2025"), ("L", "2021"), ("a", "2025"), ("a", "2021"), ("b", "2025"), ("b", "2021")]
    titles = {"Tan1": "Tan1: 4 LoF alleles pooled", "Tan2": "Tan2: 4 LoF alleles pooled", "Tannin": "Tannin genotype: Tan1 or Tan2 LoF"}
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 3.1), sharex=True)
    bonf = -math.log10(7.8e-9)
    lp = lambda r: -math.log10(float(r["p_lrt"]))
    xmax = max(lp(r) for r in rows_all)
    for ax, g in zip(axs, ("Tan1", "Tan2", "Tannin")):
        for k, (tr, yr) in enumerate(rows_spec):
            y = len(rows_spec) - 1 - k
            rr = [r for r in rows_all if r["gene"] == g and r["trait"] == tr and r["year"] == yr]
            singles = [r for r in rr if r["model"] == "single_allele"]
            ax.plot([lp(r) for r in singles], [y] * len(singles), ls="none", marker="|", ms=7, mew=1.0, color=muted, zorder=2)
            pool = next(r for r in rr if r["model"] == "pooled")
            snp = next(r for r in rr if r["model"] == "best_snp")
            ax.plot([lp(snp), lp(pool)], [y, y], color="#cfcdc7", lw=1.4, zorder=1)
            ax.plot([lp(snp)], [y], marker="D", ms=5, mfc="white", mec=c_snp, mew=1.4, ls="none", zorder=3)
            ax.plot([lp(pool)], [y], marker="o", ms=6, mfc=c_pool, mec="white", mew=0.8, ls="none", zorder=4)
            ax.text(xmax * 1.08, y, f"{float(pool['R2_LR']):.3f} | {float(snp['R2_LR']):.3f}", va="center", fontsize=5.6, color=ink2)
        ax.set_yticks(range(len(rows_spec))); ax.set_yticklabels([f"{t}* {y}" for t, y in rows_spec][::-1])
        ax.axvline(bonf, color=ink2, lw=0.6, ls=(0, (3, 2)))
        ax.text(bonf, len(rows_spec) - 0.45, " Bonferroni", fontsize=5.5, color=ink2, va="bottom")
        ax.text(xmax * 1.08, len(rows_spec) - 0.45, "R² pooled | SNP", fontsize=5.3, color=ink2, va="bottom")
        ax.xaxis.grid(True, color=grid, lw=0.5); ax.set_axisbelow(True)
        ax.set_xlabel("−log10 p (LRT)"); ax.set_xlim(0, xmax * 1.5); ax.set_ylim(-0.6, len(rows_spec) + 0.4)
        ax.set_title(titles[g], loc="left", fontsize=7.2, color=ink)
    handles = [
        Line2D([], [], marker="o", ms=6, mfc=c_pool, mec="white", ls="none"),
        Line2D([], [], marker="D", ms=5, mfc="white", mec=c_snp, mew=1.4, ls="none"),
        Line2D([], [], marker="|", ms=7, color=muted, ls="none"),
    ]
    fig.legend(handles, ["pooled (any LoF / tannin-null)", "best single SNP in gene window (±250 kb)",
                         "each allele (Tan1, Tan2) or each gene (tannin) alone"],
               loc="lower center", ncol=3, frameon=False, fontsize=6.0)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    out = fig_path("fig_T1_pooled_vs_snp.pdf")
    fig.savefig(out)
    plt.close(fig)
    print("Wrote", out)


def plot_T2() -> None:
    _base_rc()
    ink2, grid = "#52514e", "#e6e5e1"
    col = {"L": "#2a78d6", "a": "#eb6834", "b": "#1baf7a"}
    with open(TAN_DATA / "fig_T2_cumulative.tsv") as fh:
        rows_all = list(csv.DictReader(fh, delimiter="\t"))

    fig, axs = plt.subplots(2, 2, figsize=(7.2, 4.6), sharey="row")
    for i, g in enumerate(("Tan1", "Tan2")):
        for j, yr in enumerate(("2025", "2021")):
            ax = axs[i, j]
            steps = sorted({(int(r["step"]), r["step_label"]) for r in rows_all if r["gene"] == g})
            for tr in ("L", "a", "b"):
                rr = sorted([r for r in rows_all if r["gene"] == g and r["year"] == yr and r["trait"] == tr],
                            key=lambda r: int(r["step"]))
                x = [int(r["step"]) for r in rr]
                ax.plot(x, [float(r["R2_LR_vsAll"]) for r in rr], color=col[tr], lw=2, marker="o", ms=4, label=f"{tr}* vs all")
                ax.plot(x, [float(r["R2_LR_vsFunc"]) for r in rr], color=col[tr], lw=1.2, ls=(0, (3, 2)), marker="o", ms=3, mfc="white")
                ax.axhline(float(rr[0]["R2_LR_bestSNP"]), color=col[tr], lw=0.8, alpha=0.45)
            ax.set_xticks([s for s, _ in steps])
            ax.set_xticklabels(
                [f'{l}\n(n={next(r["n_carriers"] for r in rows_all if r["gene"] == g and r["year"] == yr and int(r["step"]) == s)})'
                 for s, l in steps], fontsize=5.8,
            )
            ax.yaxis.grid(True, color=grid, lw=0.5); ax.set_axisbelow(True)
            ax.set_title(f"{g}, {yr}", loc="left", fontsize=7.5)
            if j == 0:
                ax.set_ylabel(r"$R^2_{\mathrm{LR}}$")
    handles = [Line2D([], [], color=col[t], lw=2) for t in "Lab"] + [
        Line2D([], [], color=ink2, lw=2),
        Line2D([], [], color=ink2, lw=1.2, ls=(0, (3, 2))),
        Line2D([], [], color=ink2, lw=0.8, alpha=0.45),
    ]
    fig.legend(handles, ["L*", "a*", "b*", "pooled vs all other lines", "pooled vs functional lines only", "best single SNP (±250 kb)"],
               loc="lower center", ncol=6, frameon=False, fontsize=6.2)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    out = fig_path("fig_T2_cumulative.pdf")
    fig.savefig(out)
    plt.close(fig)
    print("Wrote", out)


def plot_T3() -> None:
    _base_rc()
    ink, ink2, grid, muted = "#0b0b0b", "#52514e", "#e6e5e1", "#b5b3ad"
    c_pool, c_snp = "#2a78d6", "#eb6834"
    out = fig_path("fig_T3_tannin.pdf")

    t = pd.read_csv(
        data_path("candidate_followup", "grin_descriptors", "data", "line_descriptors_genotypes.tsv"),
        sep="\t", usecols=["line", "testa_present"],
    )
    k_df = pd.read_csv(data_path("rv_clean_20261207", "inputs", "panicle_K_full.tsv.gz"), sep="\t", index_col=0)
    pcs = pd.read_csv(data_path("rv_clean_20261207", "inputs", "panicle_pcs.tsv"), sep="\t").set_index("genotype")
    pc_cols = ["PC1", "PC2", "PC3", "PC4", "PC5"]
    c_df = pd.read_csv(
        data_path("v5_downstream", "paper_figures", "section3", "tan1_tan2", "results_v5", "tan_calls_916.tsv"),
        sep="\t",
    ).set_index("line")
    st = lambda x: x.map({"LoF": 1, "functional": 0})
    t["Tan1_anyLoF"] = t.line.map(st(c_df.Tan1_status))
    t["Tan2_anyLoF"] = t.line.map(st(c_df.Tan2_status))
    t["tannin_null"] = np.where(
        (t.Tan1_anyLoF == 1) | (t.Tan2_anyLoF == 1), 1,
        np.where((t.Tan1_anyLoF == 0) & (t.Tan2_anyLoF == 0), 0, np.nan),
    )
    t = t.join(pcs, on="line")
    s = t[t.testa_present.notna() & t.line.isin(k_df.index) & t.PC1.notna()].copy()
    s["absent"] = 1 - s.testa_present

    tan_v4 = data_path("v4_downstream", "paper_figures", "section3", "tan1_tan2", "data_v4")
    samples = (tan_v4 / "vcf_samples.txt").read_text().split()
    need_snps = {"4:64840141:CGCCG:C", "2:7945720:CTCTA:C", "4:64848274:G:T"}
    dos = {}
    with gzip.open(tan_v4 / "window_dosage.tsv.gz", "rt") as fh:
        for line in fh:
            m_id = line.split("\t", 1)[0]
            if m_id in need_snps:
                x = line.rstrip("\n").split("\t")
                dos[m_id] = pd.Series([np.nan if v == "NA" else float(v) for v in x[1:]], index=samples)

    def oriented(marker: str):
        v = s.line.map(dos[marker].map({0: 0, 2: 1}))
        ok = v.notna()
        tab = pd.crosstab(v[ok], s.absent[ok]).reindex(index=[0, 1], columns=[0, 1], fill_value=0)
        orr, _ = stats.fisher_exact(tab.values)
        return v if orr >= 1 else 1 - v

    s["SNP_best_Tan1win"] = oriented("4:64840141:CGCCG:C")
    s["SNP_best_Tan2win"] = oriented("2:7945720:CTCTA:C")
    s["SNP_tan1a_tag_64848274"] = s.line.map(dos["4:64848274:G:T"].map({0: 0, 2: 1}))
    s["SNP_two_best_either"] = np.where(
        (s.SNP_best_Tan1win == 1) | (s.SNP_best_Tan2win == 1), 1,
        np.where(s.SNP_best_Tan1win.notna() & s.SNP_best_Tan2win.notna(), 0, np.nan),
    )

    panicle_r2 = {}
    for pname in ["tannin_null", "Tan1_anyLoF", "SNP_two_best_either",
                  "SNP_best_Tan1win", "SNP_tan1a_tag_64848274", "SNP_best_Tan2win"]:
        d = s[s[pname].notna()]
        X = np.column_stack([np.ones(len(d)), d[pc_cols].values, d[pname].values.astype(float)])
        beta, plmm, _ = lmm_lrt(d.absent.values.astype(float), X, k_df.loc[d.line, d.line].values)
        l_stat = stats.chi2.isf(plmm, 1)
        panicle_r2[pname] = 1.0 - np.exp(-l_stat / len(d))

    with open(TAN_DATA / "fig_T3_tannin_cells.tsv") as fh:
        cells = list(csv.DictReader(fh, delimiter="\t"))
    with open(TAN_DATA / "fig_T3_grin.tsv") as fh:
        grin = {r["predictor"]: r for r in csv.DictReader(fh, delimiter="\t")}

    fig = plt.figure(figsize=(7.2, 3.2))
    axa = fig.add_axes([0.06, 0.20, 0.35, 0.70])
    axb = fig.add_axes([0.52, 0.20, 0.18, 0.70])
    axc = fig.add_axes([0.82, 0.20, 0.16, 0.70])

    cl_spec = [
        ("functional", "functional", "B1_B2_"),
        ("LoF", "functional", "tan1 only"),
        ("functional", "LoF", "tan2 only"),
        ("LoF", "LoF", "both LoF"),
    ]
    rng = np.random.default_rng(1)
    for k, yr in enumerate(("2025", "2021")):
        for i, (t1, t2, lab) in enumerate(cl_spec):
            v = np.array([float(r["L"]) for r in cells if r["year"] == yr and r["Tan1"] == t1 and r["Tan2"] == t2])
            x = i * 2.6 + k
            c = c_pool if lab == "B1_B2_" else muted
            axa.plot(x + rng.uniform(-0.3, 0.3, len(v)), v, ls="none", marker="o", ms=1.6, alpha=0.5, color=c, mec="none")
            axa.plot([x - 0.38, x + 0.38], [np.median(v)] * 2, color=ink, lw=1.4)
            axa.text(x, 82, f"{len(v)}", ha="center", fontsize=5.5, color=ink2)
    axa.set_xticks([i * 2.6 + 0.5 for i in range(4)])
    axa.set_xticklabels([f"{l}\n(2025 | 2021)" for _, _, l in cl_spec], fontsize=6)
    axa.set_ylabel("seed L* BLUE (higher = lighter)"); axa.set_ylim(15, 86)
    axa.yaxis.grid(True, color=grid, lw=0.5); axa.set_axisbelow(True)
    axa.set_title("a  L* by Tan1 × Tan2 genotype (bar = median; n above)", loc="left", fontsize=7)

    al_spec = [
        ("allele_tan1-a", "tan1-a"), ("allele_tan1-b", "tan1-b"),
        ("allele_tan1-c", "tan1-c"), ("allele_tan1-dZL", "tan1-dZL"),
        ("allele_tan2-a", "tan2-a"), ("allele_tan2-LTR1417", "tan2-LTR1417"),
        ("allele_tan2-ex1del415", "tan2-ex1del415"), ("allele_tan2-g", "tan2-g (in-frame)"),
    ]
    ys = []
    for j, (k, lab) in enumerate(al_spec):
        r = grin[k]; n = int(r["n_flagged"]); pres = float(r["pct_testa_present_if_flagged"])
        y = len(al_spec) - j
        axb.barh(y, pres * 100, height=0.6, color=muted if "tan2-g" not in lab else "#c9c7c1")
        axb.text(pres * 100 + 2, y, f"{round(pres * n)}/{n}", va="center", fontsize=5.6, color=ink2)
        ys.append((y, lab))
    r = grin["tannin_null"]
    fn, tn = int(r["testa_absent_missed"]), int(r["testa_present_unflagged"])
    nb = fn + tn
    axb.barh(0, tn / nb * 100, height=0.6, color=c_pool)
    axb.text(tn / nb * 100 + 2, 0, f"{tn}/{nb}", va="center", fontsize=5.6, color=ink2)
    axb.set_yticks([y for y, _ in ys] + [0]); axb.set_yticklabels([l for _, l in ys] + ["B1_B2_ lines"], fontsize=6)
    axb.set_xlim(0, 118); axb.set_xlabel("% scored testa present")
    axb.xaxis.grid(True, color=grid, lw=0.5); axb.set_axisbelow(True)
    axb.set_title("b  GRIN testa by allele", loc="left", fontsize=7)

    p_spec = [
        ("tannin_null", "tannin genotype\n(pooled calls)", c_pool),
        ("Tan1_anyLoF", "Tan1 any LoF", c_pool),
        ("SNP_two_best_either", "best SNP pair*", c_snp),
        ("SNP_best_Tan1win", "best Tan1-window SNP*", c_snp),
        ("SNP_tan1a_tag_64848274", "tan1-a tag SNP", c_snp),
        ("SNP_best_Tan2win", "best Tan2-window SNP*", c_snp),
    ]
    for j, (k, lab, c) in enumerate(p_spec):
        y = len(p_spec) - j; v = panicle_r2[k]
        axc.barh(y, v, height=0.6, color=c)
        axc.text(v + 0.006, y, f"{v:.3f}", va="center", fontsize=5.6, color=ink2)
    axc.set_yticks([len(p_spec) - j for j in range(len(p_spec))])
    axc.set_yticklabels([l for _, l, _ in p_spec], fontsize=5.8)
    axc.set_xlim(0, 0.32); axc.set_xticks([0.0, 0.1, 0.2, 0.3])
    axc.set_xlabel(r"$R^2_{\mathrm{LR}}$, testa absent")
    axc.xaxis.grid(True, color=grid, lw=0.5); axc.set_axisbelow(True)
    axc.set_title("c  predicting testa", loc="left", fontsize=7)

    fig.text(0.98, 0.02, "* SNPs chosen on these same GRIN scores (favors the SNP); n = 189–207 lines with a GRIN testa score",
             ha="right", fontsize=5.6, color=ink2)
    fig.savefig(out)
    plt.close(fig)
    print("Wrote", out)


def plot_grin() -> None:
    d_dir = data_path("v5_downstream", "candidate_followup", "grin_descriptors", "data")
    out = fig_path("grin_descriptors.pdf")

    p_df = pd.read_csv(d_dir / "plot_proportions.tsv", sep="\t")
    pts = pd.read_csv(d_dir / "plot_points_testa.tsv", sep="\t")
    c_car, c_non = "#eb6834", "#2a78d6"
    ink, ink2, grid = "#0b0b0b", "#52514e", "#e4e3df"
    plt.rcParams.update({
        "font.size": 8.5, "axes.edgecolor": ink2, "axes.labelcolor": ink,
        "xtick.color": ink2, "ytick.color": ink2,
        "axes.spines.top": False, "axes.spines.right": False,
        "font.family": "DejaVu Sans", "pdf.fonttype": 42,
    })

    fig = plt.figure(figsize=(11, 8.2), facecolor="white")
    gs = fig.add_gridspec(1, 4, top=0.88, bottom=0.56, wspace=0.14)
    gs2 = fig.add_gridspec(1, 4, top=0.40, bottom=0.05, wspace=0.42)
    genos = list(dict.fromkeys(p_df.genotype_label))
    descs = list(dict.fromkeys(p_df.descriptor_label))

    for j, d in enumerate(descs):
        ax = fig.add_subplot(gs[0, j])
        for i, g in enumerate(genos):
            y = len(genos) - 1 - i
            for cls, col, dy in [("non-carrier", c_non, 0.14), ("carrier", c_car, -0.14)]:
                r = p_df[(p_df.genotype_label == g) & (p_df.descriptor_label == d) & (p_df.cls == cls)].iloc[0]
                ax.plot([r.lo * 100, r.hi * 100], [y + dy] * 2, color=col, lw=2, solid_capstyle="round")
                ax.plot(r.frac * 100, y + dy, "o", ms=6, color=col, mec="white", mew=1.2, zorder=3)
                ax.text(102, y + dy, f"{r.k}/{r.n}", va="center", fontsize=6.5, color=ink2)
            ax.text(2.5, y - 0.43, f"OR {r.OR:.2g}   LMM p={r.p_lmm_K:.3g}", fontsize=6.2, color=ink2, va="center", ha="left")
        ax.set_xlim(-3, 120); ax.set_ylim(-0.72, len(genos) - 0.38)
        ax.set_xticks([0, 25, 50, 75, 100]); ax.grid(axis="x", color=grid, lw=0.6); ax.set_axisbelow(True)
        ax.set_yticks(range(len(genos))); ax.set_yticklabels(genos[::-1] if j == 0 else [])
        ax.tick_params(axis="y", length=0)
        ax.set_title(d, fontsize=9.5, color=ink, loc="left", fontweight="bold")
        ax.set_xlabel("% of lines (GRIN descriptor)")

    fig.text(0.02, 0.975, "A  GRIN seed descriptors by genotype class (dot = %, bar = 95% Wilson CI; n = lines with a GRIN record)",
             fontsize=10, fontweight="bold", color=ink)
    fig.legend(handles=[Line2D([], [], marker="o", ls="", color=c_car, label="carrier of focal allele"),
                        Line2D([], [], marker="o", ls="", color=c_non, label="non-carrier")],
               loc="upper left", bbox_to_anchor=(0.02, 0.96), ncol=2, frameon=False, fontsize=8)

    rng = np.random.default_rng(1)
    for k, (g, gl, tr) in enumerate([
        ("LAC14_anyLoF", "SbLAC14 knockout", "seed_L_NE2025"),
        ("chr2_dark_hom", "chr2 58.92 dark allele", "seed_L_NE2025"),
        ("LAC14_anyLoF", "SbLAC14 knockout", "seed_a_NE2025"),
        ("chr2_dark_hom", "chr2 58.92 dark allele", "seed_a_NE2025"),
    ]):
        ax = fig.add_subplot(gs2[0, k])
        s = pts[pts[g].notna() & pts[tr].notna()]
        xt, xl = [], []
        for si, (tv, tl) in enumerate([(0, "no testa"), (1, "testa")]):
            vals = []
            for ci, (cv, col) in enumerate([(0, c_non), (1, c_car)]):
                v = s[(s.testa_present == tv) & (s[g] == cv)][tr].values
                vals.append(v)
                x = si * 2.6 + ci
                ax.scatter(x + rng.uniform(-0.22, 0.22, len(v)), v, s=9, color=col, alpha=0.55, lw=0)
                if len(v):
                    ax.plot([x - 0.32, x + 0.32], [np.median(v)] * 2, color=ink, lw=2, solid_capstyle="round")
                xt.append(x); xl.append(f'{"carrier" if cv else "non"}\nn={len(v)}')
            p = stats.mannwhitneyu(vals[1], vals[0]).pvalue if min(map(len, vals)) >= 2 else np.nan
            dm = np.median(vals[1]) - np.median(vals[0])
            ax.text(si * 2.6 + 0.5, 1.02, f"{tl}\nΔ {dm:+.1f}\np {p:.1g}",
                    transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=6.8, color=ink)
        ax.set_xticks(xt); ax.set_xticklabels(xl, fontsize=6.5)
        ax.set_ylabel({"seed_L_NE2025": "L* BLUE, 2025 (lighter →)", "seed_a_NE2025": "a* BLUE, 2025 (redder →)"}[tr])
        ax.grid(axis="y", color=grid, lw=0.6); ax.set_axisbelow(True)
        ax.set_title(gl, fontsize=9, color=ink, loc="left", fontweight="bold", pad=36)

    fig.text(0.02, 0.49, "B  Seed color by genotype, split by GRIN testa (Mann-Whitney within stratum)",
             fontsize=10, fontweight="bold", color=ink)
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print("Wrote", out)


def plot_fig2_allelic_series() -> None:
    """Unified Main Figure 2: Y1 (a, b) and SbLAC14 (c, d) gene & protein schematics."""
    apply_pub_style()
    col = {
        "deletion": C_BLUE,
        "TE_insertion": C_VERM,
        "splice_deletion": C_TEAL,
        "stop": C_PURPLE,
        "frameshift": C_PURPLE,
        "haplotype_inframe": "#555555",
        "deletion_functional": C_GREY,
    }
    dom_cols = ["#C8DCF0", "#F7D5C4", "#C3E6D8"]

    def rd(fname: str, gene_name: str):
        with open(SEC3_DATA / fname) as fh:
            return [dict(r) for r in csv.DictReader(fh, delimiter="\t") if r["gene"] == gene_name]

    fig = plt.figure(figsize=(FULL_W, 4.15))
    gs = fig.add_gridspec(
        4, 1, height_ratios=[1.25, 0.85, 1.05, 0.85], hspace=0.58,
        left=0.06, right=0.98, top=0.96, bottom=0.095,
    )
    ax_yg = fig.add_subplot(gs[0, 0])
    ax_yp = fig.add_subplot(gs[1, 0])
    ax_lg = fig.add_subplot(gs[2, 0])
    ax_lp = fig.add_subplot(gs[3, 0])

    def _style_track_axis(ax: plt.Axes) -> None:
        ax.spines["left"].set_visible(False)
        ax.set_yticks([])

    def _draw_gene_track(ax: plt.Axes, gene_name: str) -> None:
        feat = rd("gene_features.tsv", gene_name)
        alleles = rd("alleles.tsv", gene_name)
        gene = [f for f in feat if f["feature"] == "gene"][0]
        g0, g1 = int(gene["start"]), int(gene["end"])
        origin = 0.0 if gene_name == "Y1" else float(g0)
        to_kb = lambda bp: (float(bp) - origin) / 1000.0
        x0, x1 = (0.95, 8.65) if gene_name == "Y1" else (-0.15, (g1 - g0 + 200) / 1000.0)
        w = x1 - x0
        cds_h, utr_h = 0.34, 0.18

        _style_track_axis(ax)
        ax.set_xlim(x0, x1)
        ax.set_ylim(-0.45, 2.35 if gene_name == "Y1" else 1.45)
        ax.plot([to_kb(g0), to_kb(g1)], [0, 0], color=BLACK, lw=0.75, zorder=1)
        for f in feat:
            a, b = to_kb(f["start"]), to_kb(f["end"])
            if f["feature"] == "CDS":
                ax.add_patch(Rectangle((a, -cds_h / 2), b - a, cds_h, fc="#303030", ec="#303030", lw=0.5, zorder=3))
            elif f["feature"].startswith("UTR"):
                ax.add_patch(Rectangle((a, -utr_h / 2), b - a, utr_h, fc="white", ec="#303030", lw=0.6, zorder=2))
        ax.plot([to_kb(g0), to_kb(g0)], [0, 0.55], color=BLACK, lw=0.7)
        ax.annotate("", xy=(to_kb(g0) + 0.03 * w, 0.55), xytext=(to_kb(g0), 0.55),
                    arrowprops=dict(arrowstyle="-|>", color=BLACK, lw=0.7, mutation_scale=5))

        for r in alleles:
            t, a, b, c = r["type"], to_kb(r["start"]), to_kb(r["end"]), col[r["type"]]
            if t in ("deletion", "deletion_functional"):
                y = 2.05 if t == "deletion" else 1.45
                ls = "-" if t == "deletion" else (0, (3, 1.8))
                ax.plot([a, b], [y, y], color=c, lw=1.4, ls=ls, solid_capstyle="butt")
                for xx in (a, b):
                    ax.plot([xx, xx], [y - 0.14, y + 0.05], color=c, lw=1.0)
            elif t == "haplotype_inframe":
                y = 1.15
                ax.add_patch(Rectangle((a, y - 0.06), b - a, 0.12, fc=C_LIGHT, ec="none"))
                for aa in r["aa_pos"].split(";"):
                    xx = to_kb(7146 + (int(aa) * 3 - 264))
                    ax.plot([xx, xx], [y - 0.14, y + 0.14], color=c, lw=0.85)
            else:
                gy = cds_h / 2 + 0.42
                ax.plot([a, a], [cds_h / 2 + 0.02, gy], color=C_GREY, lw=0.55, zorder=1)
                if t == "TE_insertion":
                    s_ = 0.011 * w
                    ax.add_patch(Polygon([[a - s_, gy + 0.25], [a + s_, gy + 0.25], [a, gy]],
                                         closed=True, fc=c, ec=c, lw=0.4, zorder=4))
                elif t == "splice_deletion":
                    ax.plot([a - 0.008 * w, a, a + 0.008 * w], [gy, gy + 0.22, gy], color=c, lw=1.1, zorder=4)
                else:
                    ax.plot([a], [gy + 0.06], marker="o", ms=3.8, mfc=c, mec="white", mew=0.45, zorder=4)

        if gene_name == "Y1":
            ax.set_xticks([1, 2, 3, 4, 5, 6, 7, 8])
            ax.set_xlabel(r"Position on $\it{Y1}$-rr (kb)")
        else:
            ax.set_xticks([0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0])
            ax.set_xlabel(r"Position from $\it{SbLAC14}$ TSS (kb)")

    def _draw_protein_track(ax: plt.Axes, gene_name: str) -> None:
        alleles = rd("alleles.tsv", gene_name)
        dom = rd("protein_domains.tsv", gene_name)
        mot = rd("protein_motifs.tsv", gene_name)
        L = int(dom[0]["protein_length_aa"])
        _style_track_axis(ax)
        ax.set_xlim(-0.02 * L, 1.02 * L)
        ax.set_ylim(-0.62, 1.25)
        ax.add_patch(Rectangle((1, -0.10), L - 1, 0.20, fc=C_LIGHT, ec="none"))
        for i, d in enumerate(dom):
            a, b = int(d["start_aa"]), int(d["end_aa"])
            fc = dom_cols[0] if "MYB" in d["domain"] else dom_cols[i % 3]
            ax.add_patch(Rectangle((a, -0.25), b - a, 0.50, fc=fc, ec="#666666", lw=0.5))
        for m in mot:
            ax.plot([int(m["pos_aa"])], [-0.40], marker="^", ms=3.0, color=BLACK, mec="none")
        for r in alleles:
            if r["class"] == "functional":
                continue
            c = col[r["type"]]
            if r["type"] == "haplotype_inframe":
                for aa in r["aa_pos"].split(";"):
                    ax.plot([int(aa), int(aa)], [-0.26, -0.50], color=c, lw=0.85)
                continue
            if r["aa_pos"] == "":
                continue
            p = int(r["aa_pos"])
            gy = 0.72
            ax.plot([p, p], [0.25, gy], color=C_GREY, lw=0.55, zorder=2)
            if r["type"] == "TE_insertion":
                s_ = 0.011 * L
                ax.add_patch(Polygon([[p - s_, gy + 0.22], [p + s_, gy + 0.22], [p, gy]],
                                     closed=True, fc=c, ec=c, lw=0.4, zorder=4))
            elif r["type"] == "splice_deletion":
                ax.plot([p - 0.008 * L, p, p + 0.008 * L], [gy, gy + 0.20, gy], color=c, lw=1.1, zorder=4)
            else:
                ax.plot([p], [gy + 0.06], marker="o", ms=3.8, mfc=c, mec="white", mew=0.45, zorder=4)
        ticks = [0, 100, 200, 300, 383] if gene_name == "Y1" else [0, 100, 200, 300, 400, 500, 590]
        ax.set_xticks(ticks)
        ax.set_xlabel("Amino acid position")

    _draw_gene_track(ax_yg, "Y1")
    _draw_protein_track(ax_yp, "Y1")
    _draw_gene_track(ax_lg, "LAC14")
    _draw_protein_track(ax_lp, "LAC14")

    for ax, letter in [(ax_yg, "a"), (ax_yp, "b"), (ax_lg, "c"), (ax_lp, "d")]:
        place_panel_label(fig, ax, letter, x_override_fig=0.015)

    out = fig_path("fig_allelic_series.pdf")
    save_pub(fig, out, out.with_suffix(".png"))
    plt.close(fig)
    print("Wrote", out)


def plot_fig3_pooled_vs_snp() -> None:
    """Unified Main Figure 3: Pooled LoF vs best single SNP across Y1, SbLAC14, Tan1, Tan2, Tannin."""
    apply_pub_style()
    with open(SEC3_DATA / "fig_A2_pooled_vs_snp.tsv") as fh:
        rows_a2 = list(csv.DictReader(fh, delimiter="\t"))
    with open(TAN_DATA / "fig_T1_pooled_vs_snp.tsv") as fh:
        rows_t1 = list(csv.DictReader(fh, delimiter="\t"))

    rows_spec = [("L", "2025"), ("L", "2021"), ("a", "2025"), ("a", "2021"), ("b", "2025"), ("b", "2021")]
    ylabels = [f"${t}^*$ {y}" for t, y in rows_spec][::-1]
    bonf = -math.log10(7.8e-9)
    lp = lambda r: -math.log10(float(r["p_lrt"]))

    fig = plt.figure(figsize=(FULL_W, 3.85))
    gs_outer = fig.add_gridspec(
        2, 1, height_ratios=[1.0, 1.0], hspace=0.40,
        left=0.115, right=0.985, top=0.96, bottom=0.11,
    )
    gs_top = gs_outer[0].subgridspec(1, 2, wspace=0.18)
    gs_bot = gs_outer[1].subgridspec(1, 3, wspace=0.18)

    ax_a = fig.add_subplot(gs_top[0, 0])
    ax_b = fig.add_subplot(gs_top[0, 1], sharey=ax_a)
    ax_c = fig.add_subplot(gs_bot[0, 0])
    ax_d = fig.add_subplot(gs_bot[0, 1], sharey=ax_c)
    ax_e = fig.add_subplot(gs_bot[0, 2], sharey=ax_c)

    def _draw_dotpanel(ax: plt.Axes, rows_all, g: str, xmax: float, show_ytick_labels: bool) -> None:
        for k, (tr, yr) in enumerate(rows_spec):
            y = len(rows_spec) - 1 - k
            rr = [r for r in rows_all if r["gene"] == g and r["trait"] == tr and r["year"] == yr]
            singles = [r for r in rr if r["model"] == "single_allele"]
            ax.plot([lp(r) for r in singles], [y] * len(singles), ls="none", marker="|", ms=5.5, mew=0.85, color=C_GREY, zorder=2)
            pool = next(r for r in rr if r["model"] == "pooled")
            snp = next(r for r in rr if r["model"] == "best_snp")
            ax.plot([lp(snp), lp(pool)], [y, y], color=C_LIGHT, lw=1.1, zorder=1)
            ax.plot([lp(snp)], [y], marker="D", ms=4.2, mfc="white", mec=C_VERM, mew=1.1, ls="none", zorder=3)
            ax.plot([lp(pool)], [y], marker="o", ms=4.8, mfc=C_BLUE, mec="white", mew=0.6, ls="none", zorder=4)
        ax.axvline(bonf, color=BLACK, lw=0.6, ls="--", zorder=1)
        ax.set_yticks(range(len(rows_spec)))
        if show_ytick_labels:
            ax.set_yticklabels(ylabels)
        else:
            ax.tick_params(axis="y", labelleft=False)
        ax.set_xlim(0, xmax)
        ax.set_ylim(-0.55, len(rows_spec) - 0.45)
        ax.set_xlabel(r"$-\log_{10}\,p$ (LRT)")

    _draw_dotpanel(ax_a, rows_a2, "Y1", 95.0, True)
    _draw_dotpanel(ax_b, rows_a2, "LAC14", 15.5, False)
    _draw_dotpanel(ax_c, rows_t1, "Tan1", 22.0, True)
    _draw_dotpanel(ax_d, rows_t1, "Tan2", 22.0, False)
    _draw_dotpanel(ax_e, rows_t1, "Tannin", 22.0, False)

    place_panel_labels_column(fig, [(ax_a, "a"), (ax_c, "c")], pad_x_pt=5.5)
    place_panel_label(fig, ax_b, "b", pad_x_pt=5.5)
    place_panel_label(fig, ax_d, "d", pad_x_pt=5.5)
    place_panel_label(fig, ax_e, "e", pad_x_pt=5.5)

    out = fig_path("fig_pooled_vs_snp.pdf")
    save_pub(fig, out, out.with_suffix(".png"))
    plt.close(fig)
    print("Wrote", out)


TARGETS = {
    "A1": plot_A1,
    "A2": plot_A2,
    "B1_B2": plot_B1_B2,
    "B3_Tan1": plot_B3_Tan1,
    "B4_Tan2": plot_B4_Tan2,
    "T1": plot_T1,
    "T2": plot_T2,
    "T3": plot_T3,
    "grin": plot_grin,
    "fig2": plot_fig2_allelic_series,
    "fig3": plot_fig3_pooled_vs_snp,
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
