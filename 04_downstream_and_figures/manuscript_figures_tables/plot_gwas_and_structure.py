#!/usr/bin/env python3
"""Generate GWAS, population structure, Rhodes 2017, and F3H cluster figures.

Consolidates:
  - manhattan:      manhattan_seed_{L,a,b}_NE{2021,2025}.pdf and manhattan_all.pdf
  - pca_marker:     pca_marker.pdf (916-accession marker PCA colored by sequencing platform)
  - rhodes2017:     rhodes2017_lmm_forest.pdf (SbLAC14 LoF vs Rhodes et al. 2017 grain traits)
  - f3h_cluster:    supp_f3h_cluster.pdf (SbF3'H3 regional GWAS + structural/sequence comparison)

Usage:
  python plot_gwas_and_structure.py                  # generate all figures
  python plot_gwas_and_structure.py manhattan f3h_cluster
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon, Rectangle
import numpy as np
import pandas as pd

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import data_path, fig_path
from pub_style import (
    BLACK, C_BLUE, C_GREY, C_PURPLE, C_TEAL, C_VERM, FULL_W,
    apply_pub_style, place_panel_label, place_panel_labels_column, save_pub,
)


def plot_manhattan() -> None:
    """Plot per-trait and combined 6x2 k-mer + marker GWAS Manhattan figures."""
    v5data = data_path("v5_downstream", "paper_figures", "manhattan", "data")
    v4kdata = data_path("v4_downstream", "paper_figures", "manhattan", "data")

    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "pdf.fonttype": 42,
        "axes.spines.top": False, "axes.spines.right": False,
    })
    chr_len = {
        1: 85112863, 2: 79114963, 3: 80873341, 4: 71215609, 5: 77058072,
        6: 62713908, 7: 68911884, 8: 65779274, 9: 63277606, 10: 62870657,
    }
    off, x0 = {}, 0
    for c, L in chr_len.items():
        off[c] = x0
        x0 += L
    tot = x0
    cen = {c: off[c] + chr_len[c] / 2 for c in chr_len}
    bonf = 0.05 / 6422916  # 7.785e-9

    loci = [
        (1, 72543914, "Y1",       0, -17, "center"),
        (2, 58919706, "chr2",     0, -17, "center"),
        (4, 57737075, "SbF3'H3", -6, -17, "right"),
        (4, 60475486, "4:60.47",  0, -27, "center"),
        (4, 60898448, "SbLAC14",  6, -17, "left"),
        (8, 64345868, "8:64.44", -5, -17, "right"),
        (8, 65105121, "8:65.1",   5, -17, "left"),
    ]
    kcol = {"bowtie2": "#5f5f5f", "rescued": "#f07b6d", "graph_only": "#2a9d8f"}
    klab = {"bowtie2": "Bowtie2", "rescued": "Pangenome rescued", "graph_only": "Graph-only (bubble anchor)"}
    mcol = "#5b84b8"
    traits = [(t, y) for t in "Lab" for y in (2025, 2021)]
    name_map = {"L": "$L^*$", "a": "$a^*$", "b": "$b^*$"}

    def load(t: str, y: int):
        tag = f"seed_{t}_NE{y}"
        kpath = (v5data if y == 2025 else v4kdata) / f"kmer_{tag}.tsv.gz"
        k = None
        if kpath.exists():
            k = pd.read_csv(kpath, sep="\t", header=None, names=["chr", "pos", "p", "method"], dtype={"chr": str})
            k = k[k.chr.isin([str(c) for c in chr_len])].copy()
            k["chr"] = k.chr.astype(int)
            k["x"] = k.pos + k.chr.map(off)
            k["y"] = -np.log10(k.p)
            k = k[k.y >= 3]
        m = pd.read_csv(v5data / f"marker_{tag}.tsv", sep="\t", header=None, names=["chr", "pos", "p"])
        m["x"] = m.pos + m.chr.map(off)
        m["y"] = -np.log10(m.p)
        return k, m[m.y >= 3]

    def chrom_bar(ax, ylo):
        for c in chr_len:
            ax.plot([off[c], off[c] + chr_len[c]], [ylo, ylo],
                    color="black" if c % 2 == 0 else "#9a9a9a",
                    lw=4, solid_capstyle="butt", clip_on=False, zorder=0)

    def panel(ax, d, kind, ymax, title, show_loci, label_loci=True, fs_lab=6.2):
        ylo = 2.8
        if kind == "kmer":
            for meth in ("bowtie2", "rescued", "graph_only"):
                s = d[d.method == meth]
                ax.scatter(s.x, s.y, s=4, color=kcol[meth], alpha=0.6, lw=0, rasterized=True,
                           zorder={"graph_only": 1, "bowtie2": 2, "rescued": 3}[meth])
        else:
            ax.scatter(d.x, d.y, s=4, color=mcol, alpha=0.6, lw=0, rasterized=True, zorder=2)
            ax.axhline(-np.log10(bonf), color="black", ls="--", lw=0.8, zorder=1)
        chrom_bar(ax, ylo)
        ax.set_xlim(0, tot)
        ax.set_ylim(ylo, ymax)
        ax.set_xticks([cen[c] for c in chr_len])
        ax.set_xticklabels([str(c) for c in chr_len])
        ax.set_ylabel(r"$-\log_{10}\,p$")
        ax.text(0.995, 0.96, title, transform=ax.transAxes, ha="right", va="top", fontweight="bold", fontsize=9)
        if show_loci:
            for c, p, lab, dx, dy, ha in loci:
                xp = off[c] + p
                ax.plot(xp, ylo, marker="^", color="black", ms=4, clip_on=False, zorder=5)
                if label_loci:
                    use_leader = lab in ("SbF3'H3", "4:60.47", "SbLAC14", "8:64.44", "8:65.1")
                    ap = dict(arrowstyle="-", lw=0.45, color="#555555", shrinkA=1.5, shrinkB=2.5) if use_leader else None
                    ax.annotate(
                        lab, xy=(xp, ylo), xytext=(dx, dy), textcoords="offset points",
                        ha=ha, va="top", fontsize=fs_lab,
                        fontstyle="italic" if lab in ("Y1", "SbF3'H3", "SbLAC14") else "normal",
                        arrowprops=ap, annotation_clip=False,
                    )

    def kmer_legend(ax):
        handles = [Line2D([], [], marker="o", ls="", color=kcol[m], label=klab[m], ms=5) for m in kcol]
        ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False, fontsize=7.5)

    data = {ty: load(*ty) for ty in traits}

    has_all_kmer = all(data[ty][0] is not None for ty in traits)
    if has_all_kmer:
        for (t, y), (k, m) in data.items():
            ymax = max(k.y.max(), m.y.max(), -np.log10(bonf)) * 1.08
            fig, ax = plt.subplots(2, 1, figsize=(8.2, 5.5), sharex=False)
            panel(ax[0], k, "kmer", ymax, "k-mer GWAS", True, False)
            kmer_legend(ax[0])
            panel(ax[1], m, "marker", ymax, "Marker GWAS", True, True, fs_lab=6.5)
            ax[1].set_xlabel("Chromosome", labelpad=26)
            fig.suptitle(f'Seed {name_map[t]}, {y} (n = {"879" if y == 2025 else "797"})', fontsize=10, x=0.01, ha="left")
            fig.tight_layout(h_pad=2.2)
            out = fig_path(f"manhattan_seed_{t}_NE{y}.pdf")
            fig.savefig(out, dpi=300, bbox_inches="tight")
            plt.close(fig)
            print("Wrote", out)

    # ── Helper for strict pub-style Manhattan panels ──────────────────────────
    kcol_pub = {"bowtie2": "#4A4A4A", "rescued": C_VERM, "graph_only": C_TEAL}
    mcol_pub = C_BLUE
    bonf_y = -np.log10(bonf)
    ylo = 2.8

    def _draw_pub_manhattan(ax, d, kind: str, ymax: float, show_x: bool, show_tri: bool) -> None:
        if kind == "kmer":
            for meth in ("bowtie2", "rescued", "graph_only"):
                s = d[d.method == meth]
                ax.scatter(
                    s.x, s.y, s=2.2, color=kcol_pub[meth], alpha=0.65, lw=0,
                    rasterized=True, zorder={"graph_only": 1, "bowtie2": 2, "rescued": 3}[meth],
                )
        else:
            ax.scatter(d.x, d.y, s=2.2, color=mcol_pub, alpha=0.65, lw=0, rasterized=True, zorder=2)
            ax.axhline(bonf_y, color=BLACK, ls="--", lw=0.6, zorder=1)
        for c in chr_len:
            ax.plot(
                [off[c], off[c] + chr_len[c]], [ylo, ylo],
                color=BLACK if c % 2 == 0 else C_GREY,
                lw=2.4, solid_capstyle="butt", clip_on=False, zorder=0,
            )
        ax.set_xlim(0, tot)
        ax.set_ylim(ylo, ymax)
        ax.set_xticks([cen[c] for c in chr_len])
        if show_x:
            ax.set_xticklabels([str(c) for c in chr_len])
            ax.set_xlabel("Chromosome")
        else:
            ax.set_xticklabels([])
        if show_tri:
            for c, p, *_ in loci:
                ax.plot(off[c] + p, ylo, marker="^", color=BLACK, ms=3.0, clip_on=False, zorder=5)
        ax.set_ylabel(r"$-\log_{10}\,p$")

    # ── Main Figure 1: 2025-unified 4-panel figure ────────────────────────────
    #   a (top-left):   actual sorghum seed color photograph
    #   b (top-middle): 2025 seed color space (L* vs a*, true perceptual sRGB)
    #   c (bottom):     2025 Miami plot (L* up blue, a* down vermilion) with direct locus labels
    #   d (top-right):  chr1 Y1 conditional zoom (a* 2025 uncond vs + lead SNP) + Y1 x-axis marker
    def _lab_to_srgb(L: np.ndarray, a: np.ndarray, b: np.ndarray) -> np.ndarray:
        fy = (L + 16.0) / 116.0
        fx = a / 500.0 + fy
        fz = fy - b / 200.0
        delta = 6.0 / 29.0
        finv = lambda t: np.where(t > delta, t**3, 3.0 * (delta**2) * (t - 4.0 / 29.0))
        X, Y, Z = 0.95047 * finv(fx), 1.00000 * finv(fy), 1.08883 * finv(fz)
        r_lin = 3.2404542 * X - 1.5371385 * Y - 0.4985314 * Z
        g_lin = -0.9692660 * X + 1.8760108 * Y + 0.0415560 * Z
        b_lin = 0.0556434 * X - 0.2040259 * Y + 1.0572252 * Z
        gamma = lambda u: np.where(
            np.clip(u, 0.0, 1.0) <= 0.0031308,
            12.92 * np.clip(u, 0.0, 1.0),
            1.055 * (np.clip(u, 0.0, 1.0) ** (1.0 / 2.4)) - 0.055,
        )
        return np.column_stack([gamma(r_lin), gamma(g_lin), gamma(b_lin)])

    def _add_break_slashes(ax_hi, ax_lo, size_x=0.007, size_y_hi=0.075, size_y_lo=0.035):
        kw = dict(color=BLACK, lw=0.75, clip_on=False, zorder=10)
        ax_hi.plot((-size_x, size_x), (-size_y_hi, size_y_hi), transform=ax_hi.transAxes, **kw)
        ax_lo.plot((-size_x, size_x), (1.0 - size_y_lo, 1.0 + size_y_lo), transform=ax_lo.transAxes, **kw)

    apply_pub_style()
    p6 = pd.read_csv(
        data_path("gwas_panicle_lab_v24_20261114", "pheno_lab6_v24.tsv"), sep="\t"
    )
    p25 = p6.dropna(subset=["seed_L_NE2025", "seed_a_NE2025", "seed_b_NE2025"]).copy()
    y1z = pd.read_csv(v5data / "y1_cond_zoom_chr1.tsv.gz", sep="\t")
    seed_photo = mpimg.imread(v5data / "sorghum_seed_color_photo.jpg")
    _, mL25 = data[("L", 2025)]
    _, ma25 = data[("a", 2025)]

    fig1 = plt.figure(figsize=(FULL_W, 4.78), facecolor="white")
    y_top_row, h_top_row = 0.625, 0.343
    ax_a = fig1.add_axes([0.036, y_top_row, 0.295, h_top_row])
    ax_b = fig1.add_axes([0.422, y_top_row, 0.228, h_top_row])
    ax_d = fig1.add_axes([0.736, y_top_row, 0.249, h_top_row])

    left_c, width_c = 0.092, 0.893
    h_cap_top, h_gap_br, h_main_top = 0.056, 0.011, 0.146
    h_chr_gap, h_main_bot, h_cap_bot = 0.017, 0.146, 0.064
    y_bot_cap = 0.084
    y_bot_main = y_bot_cap + h_cap_bot + h_gap_br
    y_top_main = y_bot_main + h_main_bot + h_chr_gap
    y_top_cap = y_top_main + h_main_top + h_gap_br

    ax_c_tcap = fig1.add_axes([left_c, y_top_cap, width_c, h_cap_top])
    ax_c_tmain = fig1.add_axes([left_c, y_top_main, width_c, h_main_top])
    ax_c_bmain = fig1.add_axes([left_c, y_bot_main, width_c, h_main_bot])
    ax_c_bcap = fig1.add_axes([left_c, y_bot_cap, width_c, h_cap_bot])

    # Panel a: Actual sorghum grain color variation photograph
    ax_a.imshow(seed_photo, aspect="auto", interpolation="bilinear")
    ax_a.set_xticks([])
    ax_a.set_yticks([])
    for sp in ("top", "right", "bottom", "left"):
        ax_a.spines[sp].set_visible(True)
        ax_a.spines[sp].set_color("#333333")
        ax_a.spines[sp].set_linewidth(0.55)

    # Panel b: 2025 true-color seed space (n = 879)
    rgb25 = _lab_to_srgb(
        p25["seed_L_NE2025"].to_numpy(),
        p25["seed_a_NE2025"].to_numpy(),
        p25["seed_b_NE2025"].to_numpy(),
    )
    order25 = np.argsort(p25["seed_L_NE2025"].to_numpy())
    ax_b.scatter(
        p25["seed_a_NE2025"].to_numpy()[order25],
        p25["seed_L_NE2025"].to_numpy()[order25],
        c=rgb25[order25], s=11.5, edgecolors="#333333", linewidths=0.22, alpha=0.92, zorder=2,
    )
    ax_b.set_xlim(2, 35)
    ax_b.set_ylim(20, 77)
    ax_b.set_xticks([5, 15, 25, 35])
    ax_b.set_yticks([20, 35, 50, 65, 75])
    ax_b.set_xlabel(r"Seed redness ($a^*$)")
    ax_b.set_ylabel(r"Seed lightness ($L^*$)")

    # Panel d: chr1 Y1 conditional zoom (a* 2025 uncond vermilion vs + lead SNP purple)
    x_mb = y1z["pos"].to_numpy() / 1e6
    y_unc = y1z["mlog_unc"].to_numpy()
    y_cnd = y1z["mlog_cond_snp"].to_numpy()
    y1_mb = 72.537392
    ax_d.axvline(y1_mb, color="#666666", ls=":", lw=0.75, zorder=1)
    ax_d.axhline(bonf_y, color=BLACK, ls="--", lw=0.65, zorder=2)
    ax_d.scatter(x_mb, y_unc, s=2.8, color=C_VERM, alpha=0.34, lw=0, rasterized=True, zorder=3)
    ax_d.scatter(x_mb, y_cnd, s=3.4, color=C_PURPLE, alpha=0.90, lw=0, rasterized=True, zorder=4)
    lead_idx = int(np.argmax(y_unc))
    ax_d.scatter(
        [x_mb[lead_idx]], [y_unc[lead_idx]], s=11,
        facecolors=C_VERM, edgecolors=BLACK, linewidths=0.55, zorder=5,
    )
    ax_d.plot([y1_mb], [0.0], marker="^", ms=4.2, color=BLACK, clip_on=False, zorder=7)
    ax_d.annotate(
        "Y1", xy=(y1_mb, 0.0), xytext=(3.0, -3.5), textcoords="offset points",
        ha="left", va="top", color=BLACK, fontsize=7.0, fontstyle="italic", annotation_clip=False,
    )
    key_d = [
        Line2D([], [], marker="o", ls="", color=C_VERM, alpha=0.65, ms=3.8, label="unconditioned"),
        Line2D([], [], marker="o", ls="", color=C_PURPLE, ms=3.8, label="conditioned"),
    ]
    ax_d.legend(
        handles=key_d, loc="upper left", bbox_to_anchor=(-0.03, 1.02), frameon=False,
        handlelength=0.9, handletextpad=0.25, labelspacing=0.25, borderaxespad=0.2, borderpad=0.05,
    )
    ax_d.set_xlim(68.0, 77.0)
    ax_d.set_ylim(0, 52)
    ax_d.set_xticks([68, 70, 72, 74, 76])
    ax_d.set_yticks([0, 10, 20, 30, 40, 50])
    ax_d.set_xlabel("Chr. 1 position (Mb)")
    ax_d.set_ylabel(r"$-\log_{10}\,p$ ($a^*$)")

    # Panel c: 2025 Miami plot (L* up blue, a* down vermilion) with direct locus labels
    y_lo_cut, y_break_lo = 2.8, 13.8
    y_break_hi_t, y_top_max = 24.0, 42.0
    y_break_hi_b, y_bot_max = 24.0, 55.0

    mL_cap = mL25[mL25["y"] >= y_break_hi_t]
    ax_c_tmain.scatter(mL25["x"], mL25["y"], s=2.4, color=C_BLUE, alpha=0.72, lw=0, rasterized=True, zorder=2)
    ax_c_tcap.scatter(mL_cap["x"], mL_cap["y"], s=2.4, color=C_BLUE, alpha=0.72, lw=0, rasterized=True, zorder=2)
    ax_c_tmain.axhline(bonf_y, color=BLACK, ls="--", lw=0.65, zorder=3)
    ax_c_tcap.set_xlim(0, tot)
    ax_c_tcap.set_ylim(y_break_hi_t, y_top_max)
    ax_c_tcap.set_yticks([30, 40])
    ax_c_tcap.spines["bottom"].set_visible(False)
    ax_c_tcap.set_xticks([])
    ax_c_tmain.set_xlim(0, tot)
    ax_c_tmain.set_ylim(y_lo_cut, y_break_lo)
    ax_c_tmain.set_yticks([5, 10])
    ax_c_tmain.spines["bottom"].set_visible(False)
    ax_c_tmain.set_xticks([])

    ma_cap = ma25[ma25["y"] >= y_break_hi_b]
    ax_c_bmain.scatter(ma25["x"], ma25["y"], s=2.4, color=C_VERM, alpha=0.72, lw=0, rasterized=True, zorder=2)
    ax_c_bcap.scatter(ma_cap["x"], ma_cap["y"], s=2.4, color=C_VERM, alpha=0.72, lw=0, rasterized=True, zorder=2)
    ax_c_bmain.axhline(bonf_y, color=BLACK, ls="--", lw=0.65, zorder=3)
    ax_c_bmain.set_xlim(0, tot)
    ax_c_bmain.set_ylim(y_break_lo, y_lo_cut)
    ax_c_bmain.set_yticks([5, 10])
    ax_c_bmain.spines["bottom"].set_visible(False)
    ax_c_bmain.set_xticks([])
    ax_c_bcap.set_xlim(0, tot)
    ax_c_bcap.set_ylim(y_bot_max, y_break_hi_b)
    ax_c_bcap.set_yticks([30, 50])
    ax_c_bcap.set_xticks([cen[c] for c in chr_len])
    ax_c_bcap.set_xticklabels([str(c) for c in chr_len])
    ax_c_bcap.set_xlabel("Chromosome")

    _add_break_slashes(ax_c_tcap, ax_c_tmain, size_x=0.007, size_y_hi=0.075, size_y_lo=0.035)
    _add_break_slashes(ax_c_bmain, ax_c_bcap, size_x=0.007, size_y_hi=0.035, size_y_lo=0.075)

    ax_bar = fig1.add_axes([left_c, y_bot_main + h_main_bot, width_c, h_chr_gap], facecolor="none")
    ax_bar.set_xlim(0, tot)
    ax_bar.set_ylim(-1.0, 1.0)
    ax_bar.axis("off")
    for c in chr_len:
        ax_bar.plot(
            [off[c], off[c] + chr_len[c]], [0.0, 0.0],
            color=BLACK if c % 2 == 0 else "#9A9A9A",
            lw=2.8, solid_capstyle="butt", clip_on=False, zorder=2,
        )

    # Direct full-italic gene labels on detected peaks & dotted baseline pointers on missed Tan1/Tan2
    ax_c_tcap.text(
        off[1] + 72543914 + 1.0e7, 36.2, "Y1",
        ha="left", va="center", color=BLACK, fontsize=7.0, fontstyle="italic",
    )
    ax_c_tmain.text(
        off[2] + 58919706, 10.65, "Z",
        ha="center", va="bottom", color=BLACK, fontsize=7.0, fontstyle="italic",
    )
    ax_c_tmain.text(
        off[4] + 60898448, 10.85, "SbLAC14",
        ha="center", va="bottom", color=BLACK, fontsize=7.0, fontstyle="italic",
    )
    ax_c_bmain.annotate(
        "SbF3\u2032H3",
        xy=(off[4] + 57737075, 9.85),
        xytext=(off[4] + 57737075 - 1.2e7, 12.1),
        ha="right", va="top", color=BLACK, fontsize=7.0, fontstyle="italic",
        arrowprops=dict(arrowstyle="-", color="#555555", lw=0.5, shrinkA=1.0, shrinkB=1.5),
    )

    x_tan2 = off[2] + 8019515
    ax_c_tmain.plot([x_tan2, x_tan2], [y_lo_cut, 10.4], color="#666666", ls=":", lw=0.75, zorder=1)
    ax_c_tmain.plot([x_tan2], [y_lo_cut], marker="o", ms=2.6, mfc="white", mec=BLACK, mew=0.65, clip_on=False, zorder=5)
    ax_c_tmain.text(x_tan2 + 0.5e7, 10.75, "Tan2", ha="left", va="bottom", color=BLACK, fontsize=7.0, fontstyle="italic")

    x_tan1 = off[4] + 64849281
    ax_c_bmain.plot([x_tan1, x_tan1], [y_lo_cut, 10.8], color="#666666", ls=":", lw=0.75, zorder=1)
    ax_c_bmain.plot([x_tan1], [y_lo_cut], marker="o", ms=2.6, mfc="white", mec=BLACK, mew=0.65, clip_on=False, zorder=5)
    ax_c_bmain.text(x_tan1 + 0.7e7, 11.15, "Tan1", ha="left", va="top", color=BLACK, fontsize=7.0, fontstyle="italic")

    # Separate y-axis labels for upper (L*) and lower (a*) halves of Panel c
    x_ylab_c = 0.036
    c_ylab_top = fig1.text(
        x_ylab_c, 0.5 * (y_top_main + (y_top_cap + h_cap_top)),
        r"$-\log_{10}\,p$ ($L^*$)", rotation=90, ha="center", va="center", color=BLACK, fontsize=7.0,
    )
    fig1.text(
        x_ylab_c, 0.5 * (y_bot_cap + (y_bot_main + h_main_bot)),
        r"$-\log_{10}\,p$ ($a^*$)", rotation=90, ha="center", va="center", color=BLACK, fontsize=7.0,
    )

    place_panel_label(fig1, ax_a, "a", x_override_fig=0.011)
    place_panel_label(fig1, ax_b, "b", pad_x_pt=3.5)
    place_panel_label(fig1, ax_d, "d", pad_x_pt=3.5)
    place_panel_label(fig1, ax_c_tcap, "c", ylabel_artist=c_ylab_top, x_override_fig=0.011)

    out_main = fig_path("fig1_manhattan_marker.pdf")
    save_pub(fig1, out_main, out_main.with_suffix(".png"))
    plt.close(fig1)
    print("Wrote", out_main)

    # ── Supplementary Fig: remaining 4 marker-GWAS panels (2021 L*, a*, b* + 2025 b*) ──
    apply_pub_style()
    rem_traits = [("L", 2021), ("a", 2021), ("b", 2021), ("b", 2025)]
    fig_mr, ax_mr = plt.subplots(4, 1, figsize=(FULL_W, 5.20))
    fig_mr.subplots_adjust(left=0.095, right=0.988, top=0.980, bottom=0.070, hspace=0.22)
    for idx, (t, y) in enumerate(rem_traits):
        _, m = data[(t, y)]
        ymax = max(m.y.max(), bonf_y) * 1.08
        _draw_pub_manhattan(ax_mr[idx], m, "marker", ymax, show_x=(idx == 3), show_tri=(idx == 3))
    place_panel_labels_column(fig_mr, [(ax_mr[i], chr(ord("a") + i)) for i in range(4)], pad_x_pt=4.0)
    out_mr = fig_path("supp_manhattan_marker_remaining.pdf")
    save_pub(fig_mr, out_mr, out_mr.with_suffix(".png"))
    plt.close(fig_mr)
    print("Wrote", out_mr)

    # ── Supplementary Fig: all 6 k-mer GWAS panels (when heavy k-mer tables exist) ──
    if has_all_kmer:
        apply_pub_style()
        fig_km, ax_km = plt.subplots(6, 1, figsize=(FULL_W, 7.20))
        fig_km.subplots_adjust(left=0.095, right=0.988, top=0.985, bottom=0.055, hspace=0.22)
        for idx, (t, y) in enumerate(traits):
            k, _ = data[(t, y)]
            ymax = max(k.y.max(), bonf_y) * 1.08
            _draw_pub_manhattan(ax_km[idx], k, "kmer", ymax, show_x=(idx == 5), show_tri=(idx == 5))
        place_panel_labels_column(fig_km, [(ax_km[i], chr(ord("a") + i)) for i in range(6)], pad_x_pt=4.0)
        out_km = fig_path("supp_manhattan_kmer_all.pdf")
        save_pub(fig_km, out_km, out_km.with_suffix(".png"))
        plt.close(fig_km)
        print("Wrote", out_km)
    else:
        print("Skipping supp_manhattan_kmer_all.pdf (heavy kmer_seed_*.tsv.gz files not in local data dir; see AGENTS.md for HCC path)")


def plot_pca_marker() -> None:
    """Plot 916-accession marker PCA colored by sequencing platform."""
    d_dir = data_path("v4_downstream", "paper_figures", "section1", "data")
    out = fig_path("pca_marker.pdf")

    d = pd.read_csv(d_dir / "pca_marker.tsv", sep="\t")
    v = pd.read_csv(d_dir / "pca_marker.varexp.tsv", sep="\t").set_index("PC").pct_var
    assert len(d) == 916, f"Expected 916 rows, got {len(d)}"

    col = {"Illumina": "#2a78d6", "Ultima 2025": "#eb6834", "Ultima 2026": "#1baf7a"}
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "pdf.fonttype": 42,
        "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
    })

    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6), facecolor="white")
    for ax, (a, b) in zip(axes, (("PC1", "PC2"), ("PC3", "PC4"))):
        ax.set_facecolor("white")
        for g, c in col.items():
            s = d[d.platform_group == g]
            ax.scatter(s[a], s[b], s=10, color=c, alpha=0.75, linewidths=0.3, edgecolors="white", label=f"{g} (n={len(s)})")
        ax.set_xlabel(f"{a} ({v[a]:.1f}%)")
        ax.set_ylabel(f"{b} ({v[b]:.1f}%)")
        ax.tick_params(labelsize=7)

    axes[0].legend(frameon=False, fontsize=7, markerscale=1.5, loc="best")
    fig.suptitle("Marker PCA (1M random variants, MAF >= 0.05)", fontsize=9, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(out, dpi=300, facecolor="white")
    plt.close(fig)
    print("Wrote", out, "with counts:", dict(d.platform_group.value_counts()))


def plot_rhodes2017() -> None:
    """Plot forest plot of SbLAC14 LoF effects on Rhodes et al. (2017) grain traits."""
    d_dir = data_path("v5_downstream", "literature", "novelty", "rhodes2017_v5")
    out = fig_path("rhodes2017_lmm_forest.pdf")

    R = pd.read_csv(d_dir / "rhodes2017_lmm_results.tsv", sep="\t")
    R_pub = R[R.scale == "published"].set_index(["stratum", "model", "KO_coding", "trait"], verify_integrity=True)

    def fmt_p(p: float) -> str:
        if p < 0.01:
            m, x = f"{p:.1e}".split("e")
            return f"p={m}e{int(x)}"
        if p < 0.1:
            return f"p={p:.3f}"
        return f"p={p:.2f}"

    tc = "tannin-capable (Tan1 & Tan2 functional)"
    rows = [
        ("All lines", "all", "PCs", "KO_eff", "pooled"),
        ("All lines + tannin genotype", "all", "PCs+tannin_capable", "KO_eff", "pooled"),
        ("All lines + tannin genotype + Y1", "all", "PCs+tannin_capable+Y1", "KO_eff", "pooled"),
        ("Tannin-capable", tc, "PCs", "KO_eff", "pooled"),
        ("Tannin-capable + Y1", tc, "PCs+Y1", "KO_eff", "pooled"),
        ("Tannin-capable, Y1 functional", "tannin-capable, Y1 functional", "PCs", "KO_eff", "pooled"),
        ("Tannin-capable, Y1 LoF", "tannin-capable, Y1 LoF", "PCs", "KO_eff", "pooled"),
        ("Tannin-null", "tannin-null (Tan1 or Tan2 LoF)", "PCs", "KO_eff", "pooled"),
        ("Q216* (lead haplotype)", "all", "PCs+tannin_capable+Y1", "lac14_Q216", "allele"),
        ("W102*", "all", "PCs+tannin_capable+Y1", "lac14_W102", "allele"),
        ("12-kb insertion", "all", "PCs+tannin_capable+Y1", "lac14_ins12kb", "allele"),
        ("A250fs", "all", "PCs+tannin_capable+Y1", "lac14_A250fs", "allele"),
        ("Q459* (no L*/a* effect)", "all", "PCs+tannin_capable+Y1", "lac14_Q459", "allele"),
    ]
    traits = [
        ("tannin", "Condensed tannin\n(g CE/kg)"),
        ("polyphenols", "Total polyphenols\n(g GAE/kg)"),
        ("ORAC", "ORAC\n(µmol TE/g)"),
    ]
    col = {"pooled": "#2a78d6", "allele": "#eb6834"}
    ink, muted, grid = "#0b0b0b", "#52514e", "#e2e2e2"

    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "pdf.fonttype": 42,
        "font.size": 8, "axes.edgecolor": muted, "axes.labelcolor": ink,
        "xtick.color": muted, "ytick.color": ink,
    })

    fig, axes = plt.subplots(1, 3, figsize=(11.8, 5.3), sharey=True, facecolor="white")
    ypos, y = [], 0
    for lab, *_ in rows:
        ypos.append(y)
        y -= 1
        if lab == "Tannin-null":
            y -= 0.8

    for ax, (tr, tlab) in zip(axes, traits):
        ax.set_facecolor("white")
        ax.axvline(0, color=muted, lw=0.8, zorder=1)
        ax.grid(axis="x", color=grid, lw=0.6, zorder=0)
        for (lab, st, mo, co, grp), yy in zip(rows, ypos):
            r = R_pub.loc[(st, mo, co, tr)]
            if pd.isna(r.beta):
                ax.text(0, yy, "n < 3", va="center", ha="center", color=muted, fontsize=7)
                continue
            small = r.n_KO < 5
            c = "#a3a29d" if small else col[grp]
            ax.plot([r.ci_lo, r.ci_hi], [yy, yy], color=c, lw=2, solid_capstyle="round", zorder=2)
            ax.plot(r.beta, yy, "o", ms=6, color=c, mec="white", mew=1.5, zorder=3)
            p = r.p_lrt
            ax.text(1.02, yy, fmt_p(p), transform=ax.get_yaxis_transform(),
                    va="center", ha="left", fontsize=6.8, color=ink if p < 0.05 else muted)
        ax.set_xlabel("Knockout effect, β (95% CI)\n" + tlab.replace("\n", " "), color=ink)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)

    labels = [
        f"{lab} (n={int(R_pub.loc[(st, mo, co, 'polyphenols')].n_KO)} vs {int(R_pub.loc[(st, mo, co, 'polyphenols')].n_ref)})"
        for (lab, st, mo, co, _grp) in rows
    ]
    axes[0].set_yticks(ypos)
    axes[0].set_yticklabels(labels)
    axes[0].set_ylim(min(ypos) - 0.8, 0.8)

    handles = [
        Line2D([], [], color=col["pooled"], marker="o", lw=2, label="Pooled knockouts (excl. Q459*)"),
        Line2D([], [], color=col["allele"], marker="o", lw=2, label="Single allele vs intact lines\n(PCs + tannin genotype + Y1)"),
        Line2D([], [], color="#a3a29d", marker="o", lw=2, label="Fewer than 5 knockout lines"),
    ]
    fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False, fontsize=7.5, bbox_to_anchor=(0.55, 1.0))
    fig.suptitle(
        "SbLAC14 knockouts vs published grain phenotypes (Rhodes et al. 2017, Kansas SAP; PANICLE chr4 LOCO + 5 PCs)",
        y=1.06, fontsize=9, color=ink,
    )
    fig.tight_layout(rect=(0, 0, 0.96, 0.95), w_pad=4.2)
    fig.savefig(out, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("Wrote", out)


def plot_f3h_cluster() -> None:
    """Plot SbF3'H cluster regional GWAS (v5 PANICLE) and structural/sequence comparison."""
    d_dir = data_path("paper_figures", "supp_f3h_cluster", "data")
    assoc_v5 = d_dir / "assoc_astar_v5_region.tsv"
    out_pdf = fig_path("supp_f3h_cluster.pdf")

    mm = 1 / 25.4
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],
        "font.size": 6, "axes.linewidth": 0.5,
        "xtick.major.width": 0.5, "ytick.major.width": 0.5,
        "xtick.major.size": 2, "ytick.major.size": 2,
        "xtick.labelsize": 5.5, "ytick.labelsize": 5.5,
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "mathtext.fontset": "custom",
        "mathtext.rm": "Liberation Sans",
        "mathtext.it": "Liberation Sans:italic",
        "mathtext.bf": "Liberation Sans:bold",
        "svg.fonttype": "none",
    })

    ink, ink2, muted, grid = "#0b0b0b", "#52514e", "#9a9893", "#e6e5e1"
    col = {"F3H2": "#2a78d6", "F3H3": "#eb6834", "F3H1": "#1baf7a", "other": "#b5b3ad"}
    tint = {"F3H2": "#c9ddf4", "F3H3": "#fbd9c8", "F3H1": "#c6eadb", "other": "#ffffff"}
    win_fc, win_hatch = "#ffffff", "////"

    def tsv(name: str):
        with open(d_dir / name) as fh:
            return list(csv.DictReader(fh, delimiter="\t"))

    ann = {r["key"]: r["value"] for r in tsv("annotations.tsv")}
    utr_snp = 57737075
    lead_v5 = 57739358
    ld0, ld1 = 57736574, 57761310

    fig = plt.figure(figsize=(183 * mm, 178 * mm), facecolor="white")

    def axmm(x, y, w, h):
        return fig.add_axes([x / 183, 1 - (y + h) / 178, w / 183, h / 178])

    def letter(x, y, s):
        fig.text(x / 183, 1 - y / 178, s, fontsize=8, fontweight="bold", va="top", ha="left")

    def clean(ax):
        for s in ax.spines.values():
            s.set_visible(False)
        ax.set_xticks([]); ax.set_yticks([])

    def window(ax, x0, x1, y, h):
        ax.add_patch(Rectangle((x0, y - h / 2), x1 - x0, h, fc=win_fc, ec=ink2, lw=0.4, hatch=win_hatch, zorder=3))

    # Panel a
    x0, x1 = 57690000, 57826000
    gm = tsv("btx623_gene_models.tsv")
    with open(assoc_v5) as fh:
        assoc = list(csv.DictReader(fh, delimiter="\t"))
    lx, lw = 22, 156
    letter(2, 2, "a")
    tracks = [
        ("a21", "$a^*$ 2021", lead_v5, "2021 lead 4:57,739,358"),
        ("a25", "$a^*$ 2025", lead_v5, "2025 lead 4:57,739,358"),
    ]
    for i, (tr, name, lead, lab) in enumerate(tracks):
        ax = axmm(lx, 4 + i * 13.5, lw, 11.5)
        pts = [r for r in assoc if r["trait"] == tr]
        xs = [int(r["pos"]) for r in pts]
        ys = [-math.log10(float(r["p_lrt"])) for r in pts]
        hi = [r["r2_lead"] not in ("NA", "") and float(r["r2_lead"]) >= 0.8 for r in pts]
        ax.axvspan(ld0, ld1, color=grid, lw=0, zorder=0)
        ax.scatter([x for x, h in zip(xs, hi) if not h], [y for y, h in zip(ys, hi) if not h], s=1.2, c=muted, lw=0, zorder=2)
        ax.scatter([x for x, h in zip(xs, hi) if h], [y for y, h in zip(ys, hi) if h], s=2.5, c=ink, lw=0, zorder=3)
        lp = [(x, y) for x, y, r in zip(xs, ys, pts) if int(r["pos"]) == lead][0]
        ax.scatter([lp[0]], [lp[1]], s=14, marker="D", fc="white", ec=ink, lw=0.6, zorder=4)
        ax.plot([lp[0] + 1000, ld1 + 1200], [lp[1], lp[1]], color=ink, lw=0.4, zorder=1)
        ax.text(ld1 + 1600, lp[1], lab, va="center", ha="left", fontsize=5.5)
        ax.set_xlim(x0, x1); ax.set_ylim(0, 12.2)
        ax.set_yticks([0, 4, 8, 12]); ax.set_xticks([])
        for s in ("top", "right", "bottom"):
            ax.spines[s].set_visible(False)
        ax.set_ylabel("−log$_{10}$ P", fontsize=5.5, labelpad=1)
        ax.text(x0 + 800, 11.8, name, va="top", ha="left", fontsize=6)
        if i == 0:
            ax.text(ld0 + (ld1 - ld0) / 2, 12.1, "r² > 0.9 block", ha="center", va="bottom", fontsize=5.5, color=ink2)
            ax.scatter([x1 - 31000], [10.8], s=2.5, c=ink, lw=0)
            ax.text(x1 - 29800, 10.8, "r² ≥ 0.8 with lead", va="center", fontsize=5.5, color=ink2)
            ax.scatter([x1 - 31000], [8.5], s=1.2, c=muted, lw=0)
            ax.text(x1 - 29800, 8.5, "r² < 0.8", va="center", fontsize=5.5, color=ink2)

    ax = axmm(lx, 31, lw, 16)
    ax.set_xlim(x0, x1); ax.set_ylim(-1.6, 1.4)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.set_yticks([])
    ticks = list(range(57700000, 57826000, 20000))
    ax.set_xticks(ticks); ax.set_xticklabels([f"{t / 1e6:.2f}" for t in ticks])
    ax.set_xlabel("Chromosome 4 position, BTx623 v5.1 (Mb)", fontsize=6, labelpad=1)
    ax.axvspan(ld0, ld1, color=grid, lw=0, zorder=0)
    ax.axvline(utr_snp, color=ink, lw=0.5, ls=(0, (2, 1.5)), zorder=5, ymin=0.15)
    genes = {}
    for r in gm:
        genes.setdefault(r["gene"], dict(label=r["label"], cls=r["class"], strand=r["strand"], exon=[], CDS=[]))
        g = genes[r["gene"]]
        if r["feature"] == "gene":
            g["span"] = (int(r["start"]), int(r["end"]))
        else:
            g[r["feature"]].append((int(r["start"]), int(r["end"])))
    lab_y = {
        "Sobic.004G200744": 0.75, "Sobic.004G200788": -1.05, "Sobic.004G200833": 0.75,
        "Sobic.004G200900": 0.75, "Sobic.004G201100": 0.75,
    }
    for gid, g in genes.items():
        a, b = g["span"]
        if b < x0 or a > x1:
            continue
        cls = g["cls"]
        c = col["F3H2"] if cls == "F3H2frag" else col.get(cls, col["other"])
        ax.plot([a, b], [0, 0], color=c, lw=0.6, zorder=2, solid_capstyle="butt")
        for s, e in g["exon"]:
            ax.add_patch(Rectangle((s, -0.22), e - s + 1, 0.44, fc=c if cls != "F3H2frag" else "white", ec=c, lw=0.5, zorder=3))
        for s, e in g["CDS"]:
            ax.add_patch(Rectangle((s, -0.38), e - s + 1, 0.76, fc=c if cls != "F3H2frag" else "white", ec=c, lw=0.5, zorder=3))
        tip = b + 900 if g["strand"] == "+" else a - 900
        ax.annotate("", xy=(tip, 0.55), xytext=(b - 300 if g["strand"] == "+" else a + 300, 0.55),
                    arrowprops=dict(arrowstyle="-|>,head_length=0.25,head_width=0.12", lw=0.5, color=c, shrinkA=0, shrinkB=0))
        short = gid.replace("Sobic.004G", "")
        idx_map = {"200744": (b, "right"), "200788": (a, "left"), "200900": (utr_snp - 500, "right"),
                   "201400": (b, "right"), "201600": (a, "left")}
        ix, iha = idx_map.get(short, ((a + b) / 2, "center"))
        if cls == "other":
            ax.text(ix, -0.62, short, ha=iha, va="top", fontsize=5.5, color=ink2)
        else:
            y = lab_y[gid]
            nm = {"Sobic.004G200744": "SbF3'H2", "Sobic.004G200788": "788 fragment",
                  "Sobic.004G200833": "SbF3'H2 dup.", "Sobic.004G200900": "SbF3'H3",
                  "Sobic.004G201100": "SbF3'H1"}[gid]
            if y > 0:
                nx_map = {"Sobic.004G200833": (b, "right"), "Sobic.004G200900": (a, "left")}
                nx, nha = nx_map.get(gid, ((a + b) / 2, "center"))
                ax.text(nx, y + 0.05, nm, ha=nha, va="bottom", fontsize=6,
                        fontweight="bold" if gid.endswith("900") else "normal")
                ax.text(ix, -0.62, short, ha=iha, va="top", fontsize=5.5, color=ink2)
            else:
                ax.text(ix, -0.62, f"{short} (fragment)", ha=iha, va="top", fontsize=5.5, color=ink2)
    ax.text(utr_snp + 600, -1.45, "SbF3'H3 3′ UTR SNP (4:57,737,075)", fontsize=5.5, ha="left", va="bottom", color=ink)

    # Panel b
    letter(2, 58, "b")
    axb = axmm(lx, 59, lw, 27)
    clean(axb)
    fr = tsv("fusion_models_relative.tsv")
    mods = {}
    for r in fr:
        mods.setdefault(r["model"], []).append((r["part"], int(r["rel_start"]), int(r["rel_end"]), r["origin"]))
    prom, gap = 1000, 1900
    h3off = 1798 + gap + prom
    xmax = h3off + 3288 + 250
    axb.set_xlim(-prom - 1900, xmax); axb.set_ylim(-2.3, 1.5)
    y1, y2 = 0.55, -1.15

    def draw_model(ax, parts, y, xoff, hcds=0.36, hutr=0.2):
        for part, s, e, o in parts:
            s, e = s + xoff, e + xoff
            if part == "intron":
                ax.plot([s, e], [y, y], color=col[o], lw=0.6, zorder=2, solid_capstyle="butt")
            elif part.startswith("utr"):
                ax.add_patch(Rectangle((s, y - hutr / 2), e - s + 1, hutr, fc=col[o], ec=col[o], lw=0.3, zorder=3))
            elif part == "ex2_window":
                window(ax, s, e + 1, y, hcds)
            else:
                ax.add_patch(Rectangle((s, y - hcds / 2), e - s + 1, hcds, fc=col[o], ec=col[o], lw=0.3, zorder=3))

    def promoter(ax, xoff, y, c):
        ax.plot([xoff - prom, xoff - 1], [y, y], color=c, lw=1.2, zorder=2, solid_capstyle="butt")
        ax.annotate("", xy=(xoff + 160, y + 0.42), xytext=(xoff - 140, y + 0.42),
                    arrowprops=dict(arrowstyle="-|>,head_length=0.25,head_width=0.12", lw=0.5, color=c, shrinkA=0, shrinkB=0))
        ax.plot([xoff - 140, xoff - 140], [y + 0.1, y + 0.42], color=c, lw=0.5)

    promoter(axb, 0, y1, col["F3H2"])
    draw_model(axb, mods["BTx623 SbF3'H2"], y1, 0)
    xa, xb = 1798 + 120, h3off - prom - 120
    axb.plot([1798, xa], [y1, y1], color=muted, lw=0.5); axb.plot([xb, h3off - prom], [y1, y1], color=muted, lw=0.5)
    for xx in (xa, xb):
        axb.plot([xx - 60, xx + 60], [y1 - 0.2, y1 + 0.2], color=muted, lw=0.5)
    axb.text((xa + xb) / 2, y1, f"{int(ann['btx744_900_intergenic_bp']) / 1000:.1f} kb\n(788, SbF3'H2 dup.)",
             ha="center", va="center", fontsize=5.5, color=ink2, linespacing=0.95)
    promoter(axb, h3off, y1, col["F3H3"])
    draw_model(axb, mods["BTx623 SbF3'H3"], y1, h3off)
    axb.text(-prom - 1850, y1, "BTx623\n(reference)", ha="left", va="center", fontsize=6, linespacing=0.95)
    axb.text(600, y1 + 0.5, "SbF3'H2 (200744)", ha="center", va="bottom", fontsize=6, color=ink)
    axb.text(h3off + 1600, y1 + 0.5, "SbF3'H3 (200900)", ha="center", va="bottom", fontsize=6, color=ink)

    promoter(axb, 0, y2, col["F3H2"])
    draw_model(axb, mods["Nakei-MS3B fusion"], y2, 0)
    axb.text(-prom - 1850, y2, "Nakei-MS3B\n(Mizuno et al.\n2014)", ha="left", va="center", fontsize=6, linespacing=0.95)
    axb.plot([-664, -664], [y2 - 0.32, y2 + 0.05], color=ink, lw=0.5)
    axb.text(-664, y2 - 0.36, "−664C", ha="center", va="top", fontsize=5.5)
    utr3_900 = [p for p in mods["BTx623 SbF3'H3"] if p[0] == "utr3"][0]
    lead_off = int(ann["lead_rel_900_cds_start"]) - utr3_900[1]
    utrf = [p for p in mods["Nakei-MS3B fusion"] if p[0] == "utr3"][0]
    lx_pos = utrf[1] + lead_off
    axb.plot([lx_pos, lx_pos], [y2 + 0.12, y2 + 0.42], color=ink, lw=0.5)
    axb.text(lx_pos, y2 + 0.45, f"3′ UTR SNP {ann['nakei_lead_base']}", ha="center", va="bottom", fontsize=5.5)
    lx1 = h3off + int(ann["lead_rel_900_cds_start"])
    axb.plot([lx1, lx1], [y1 - 0.12, y1 - 0.42], color=ink, lw=0.5)
    axb.text(lx1, y1 - 0.45, "3′ UTR SNP C", ha="center", va="top", fontsize=5.5)
    win = [p for p in mods["Nakei-MS3B fusion"] if p[0] == "ex2_window"][0]
    h2end, h3start = win[1], win[2] + 1
    h3s_ref = h3off + (h3start - 1135 + 2414)
    h3e_ref = h3off + utr3_900[2]
    yt, yb = y1 - 0.2, y2 + 0.2
    axb.add_patch(Polygon([(-prom, yt), (h2end, yt), (h2end, yb), (-prom, yb)], closed=True, fc=col["F3H2"], alpha=0.16, lw=0, zorder=0))
    axb.add_patch(Polygon([(h3s_ref, yt), (h3e_ref, yt), (utrf[2], yb), (h3start, yb)], closed=True, fc=col["F3H3"], alpha=0.16, lw=0, zorder=0))
    axb.plot([h2end, h3s_ref], [y1 + 0.95, y1 + 0.95], color=ink, lw=0.5, ls=(0, (2, 1.5)))
    for xx in (h2end, h3s_ref):
        axb.plot([xx, xx], [y1 + 0.95, y1 + 0.78], color=ink, lw=0.5)
    axb.text((h2end + h3s_ref) / 2, y1 + 1.0,
             "absent from Nakei-MS3B: SbF3'H2 3′ end to SbF3'H3 exon 2 (deletion; genomic extent not resolved)",
             ha="center", va="bottom", fontsize=5.5)
    axb.text(2700, y2 - 0.75,
             "single chimeric gene, no separate SbF3'H3; SbF3'H2 promoter;\nwound-induced in leaf (Mizuno RNA-seq, DRA001265)",
             ha="left", va="center", fontsize=5.5, color=ink2, linespacing=0.95)
    axb.text((win[1] + win[2]) / 2, y2 - 0.32, "switch, codons 381–426", ha="center", va="top", fontsize=5.5)
    axb.plot([xmax - 1250, xmax - 250], [-2.15, -2.15], color=ink, lw=0.6)
    axb.text(xmax - 750, -2.1, "1 kb", ha="center", va="bottom", fontsize=5.5)

    # Panel c
    letter(2, 89, "c")
    axc = axmm(lx, 90, lw, 24)
    clean(axc)
    pi = tsv("pi513676_haplotype.tsv")
    pi_atg = [int(r["start"]) for r in pi if r["label"] == "SbF3'H3" and r["feature"] == "CDS"][0]
    bt_atg = [min(int(r["start"]) for r in gm if r["gene"] == "Sobic.004G200900" and r["feature"] == "CDS")][0]
    cx0, cx1 = -31500, 31500
    axc.set_xlim(cx0 - 9000, cx1); axc.set_ylim(-1.9, 1.5)
    ya, yb_c = 0.6, -0.85

    def gene_row(ax, items, y, atg):
        for g in items:
            c = col["F3H2"] if g["cls"] == "F3H2frag" else col.get(g["cls"], col["other"])
            a, b = g["span"][0] - atg, g["span"][1] - atg
            ax.plot([a, b], [y, y], color=c, lw=0.6, zorder=2, solid_capstyle="butt")
            for s, e in g.get("exon", []):
                ax.add_patch(Rectangle((s - atg, y - 0.13), e - s + 1, 0.26, fc=c if g["cls"] != "F3H2frag" else "white", ec=c, lw=0.4, zorder=3))
            for s, e in g["CDS"]:
                ax.add_patch(Rectangle((s - atg, y - 0.24), e - s + 1, 0.48, fc=c if g["cls"] != "F3H2frag" else "white", ec=c, lw=0.4, zorder=3))
            tip = b + 1300 if g["strand"] == "+" else a - 1300
            ax.annotate("", xy=(tip, y + 0.36), xytext=(b - 300 if g["strand"] == "+" else a + 300, y + 0.36),
                        arrowprops=dict(arrowstyle="-|>,head_length=0.25,head_width=0.12", lw=0.5, color=c, shrinkA=0, shrinkB=0))

    bt_items = [genes[g] for g in ["Sobic.004G200744", "Sobic.004G200788", "Sobic.004G200833", "Sobic.004G200900", "Sobic.004G201100"]]
    gene_row(axc, bt_items, ya, bt_atg)
    names = {"Sobic.004G200744": "SbF3'H2", "Sobic.004G200788": "788", "Sobic.004G200833": "SbF3'H2 dup.",
             "Sobic.004G200900": "SbF3'H3", "Sobic.004G201100": "SbF3'H1"}
    for gid in names:
        a, b = genes[gid]["span"]
        axc.text((a + b) / 2 - bt_atg, ya + 0.5, names[gid], ha="center", va="bottom", fontsize=5.5)
    axc.text(cx0 - 8800, ya, "BTx623\n(reference; SNP C)", ha="left", va="center", fontsize=6, linespacing=0.95)
    pig = {}
    for r in pi:
        if r["feature"] in ("gene", "CDS"):
            g = pig.setdefault(r["label"], dict(cls=r["class"], strand=r["strand_or_base"], CDS=[]))
            if r["feature"] == "gene":
                g["span"] = (int(r["start"]), int(r["end"]))
            else:
                g["CDS"].append((int(r["start"]), int(r["end"])))
    gene_row(axc, list(pig.values()), yb_c, pi_atg)
    for lab, g in pig.items():
        a, b = g["span"]
        axc.text((a + b) / 2 - pi_atg, yb_c - 0.42, lab, ha="center", va="top", fontsize=5.5)
    tract_x = 0.0
    for r in pi:
        if r["feature"] == "tract":
            a, b = int(r["start"]) - pi_atg, int(r["end"]) - pi_atg
            if r["class"] == "tract_F3H2":
                axc.add_patch(Rectangle((a, yb_c - 0.24), b - a + 1, 0.48, fc=col["F3H2"], ec=col["F3H2"], lw=0.3, zorder=4))
                tract_x = (a + b) / 2
    lead_rec = [r for r in pi if r["feature"] == "snp"][0]
    lxp = int(lead_rec["start"]) - pi_atg
    axc.plot([lxp, lxp], [yb_c + 0.25, yb_c + 0.62], color=ink, lw=0.5)
    axc.text(lxp + 250, yb_c + 0.62, f"3′ UTR SNP {lead_rec['strand_or_base']}", ha="left", va="center", fontsize=5.5)
    axc.annotate("SbF3'H2-type tract in exon 2 (see d)", xy=(tract_x, yb_c - 0.25), xytext=(tract_x + 6000, yb_c - 0.85),
                 fontsize=5.5, ha="left", va="center", arrowprops=dict(arrowstyle="-", lw=0.4, color=ink, shrinkA=1, shrinkB=0))
    axc.text(cx0 - 8800, yb_c, "PI513676\n(red-seed,\nlead-alt)", ha="left", va="center", fontsize=6, linespacing=0.95)
    axc.plot([0, 0], [yb_c - 0.3, ya + 0.3], color=muted, lw=0.4, ls=(0, (1, 1.5)), zorder=0)
    axc.text(cx1 - 200, yb_c + 0.62, "both genes intact; SbF3'H3 at its own promoter", ha="right", va="center", fontsize=5.5, color=ink2)
    axc.plot([cx0 + 200, cx0 + 5200], [-1.75, -1.75], color=ink, lw=0.6)
    axc.text(cx0 + 2700, -1.7, "5 kb", ha="center", va="bottom", fontsize=5.5)
    axc.text(cx0 + 6000, -1.75, "aligned on the SbF3'H3 start codon", ha="left", va="center", fontsize=5.5, color=ink2)

    # Panel d
    letter(2, 117, "d")
    axd = axmm(lx, 118, lw, 22)
    for s in ("top", "right", "left"):
        axd.spines[s].set_visible(False)
    segs = tsv("exon2_origin_segments.tsv")
    dnt = tsv("exon2_diag_nt.tsv")
    d_rows = ["BTx623 SbF3'H2", "BTx623 SbF3'H3", "Mizuno fusion (Nakei-MS3B RNA)", "Red-seed allele (PI513676)"]
    rlab = ["BTx623 SbF3'H2", "BTx623 SbF3'H3", "Mizuno fusion", "Red-seed allele"]
    nt2c = lambda n: (n - 1) / 3 + 1
    axd.set_xlim(304 - 50, 518); axd.set_ylim(-0.6, 4.4)
    axd.axvspan(nt2c(1279), nt2c(1505), ymin=0.0, ymax=0.83, color=grid, lw=0, zorder=0)
    axd.text((nt2c(1279) + nt2c(1505)) / 2, 3.95, "identical in BTx623 SbF3'H2 and SbF3'H3", ha="center", va="bottom", fontsize=5.5, color=ink2)
    axd.annotate("", xy=(370, 4.05), xytext=(381, 4.05), arrowprops=dict(arrowstyle="-", lw=0.6, color=ink))
    axd.text(375.5, 4.15, "SRS5", ha="center", va="bottom", fontsize=5.5)
    for i, (row, lab) in enumerate(zip(d_rows, rlab)):
        y = 3 - i
        for r in segs:
            if r["allele"] != row:
                continue
            a, b = nt2c(int(r["cds_nt_start"])), nt2c(int(r["cds_nt_end"]) + 1)
            if r["origin"] == "window":
                window(axd, a, b, y, 0.5)
            else:
                axd.add_patch(Rectangle((a, y - 0.25), b - a, 0.5, fc=col[r["origin"]], ec="white", lw=0.5, zorder=2))
        for r in dnt:
            if r["allele"] == row:
                x = nt2c(int(r["cds_nt"])) + 1 / 6
                axd.plot([x, x], [y + 0.27, y + 0.38], color=ink, lw=0.4)
        axd.text(304 - 47, y, lab, ha="left", va="center", fontsize=6)
    axd.text(nt2c(1139) / 2 + nt2c(1278) / 2, 1 + 0.3, "381–426", ha="center", va="bottom", fontsize=5.5)
    axd.text(nt2c(1034) / 2 + nt2c(1041) / 2 - 3, 0 + 0.3, "345–347", ha="right", va="bottom", fontsize=5.5)
    axd.text(nt2c(1279) / 2 + nt2c(1505) / 2, 0 + 0.3, "427–501", ha="center", va="bottom", fontsize=5.5)
    axd.set_xticks([304, 345, 351, 369, 380, 426, 502, 517])
    axd.set_xticklabels(["304", "345", "351", "369", "380", "426", "502", "517"])
    axd.tick_params(axis="x", labelsize=5.5)
    axd.set_yticks([])
    axd.set_xlabel("Exon 2, codon (SbF3'H3 numbering)", fontsize=6, labelpad=1)

    # Panel e
    letter(2, 147, "e")
    axe = axmm(lx, 149, lw, 21)
    clean(axe)
    res = tsv("residues_diag30.tsv")
    sites = sorted({int(r["pos_SbF3H3"]) for r in res})
    erows = ["BTx623 SbF3'H2", "BTx623 SbF3'H3", "Mizuno fusion", "Red-seed allele"]
    cell = {(r["allele"], int(r["pos_SbF3H3"])): r for r in res}
    xpos, x = {}, 0.0
    for s in sites:
        if s == 304:
            x += 0.6
        xpos[s] = x; x += 1
    nx = x
    axe.set_xlim(-8.4, nx + 0.2); axe.set_ylim(-0.9, 5.6)
    for i, a in enumerate(erows):
        y = 3 - i
        axe.text(-8.2, y, a, ha="left", va="center", fontsize=6)
        for s in sites:
            r = cell[(a, s)]
            axe.add_patch(Rectangle((xpos[s] + 0.04, y - 0.44), 0.92, 0.88, fc=tint[r["origin"]], ec="white", lw=0.4))
            axe.text(xpos[s] + 0.5, y, r["residue"], ha="center", va="center", fontsize=5.5, color=ink)
    for s in sites:
        axe.text(xpos[s] + 0.5, 3.6, str(s), ha="center", va="bottom", fontsize=5, rotation=90, color=ink2)
    ex1_end = xpos[297] + 1; ex2_0 = xpos[304]
    axe.plot([0, ex1_end], [4.75, 4.75], color=ink2, lw=0.5)
    axe.text(ex1_end / 2, 4.8, "exon 1", ha="center", va="bottom", fontsize=5.5, color=ink2)
    axe.plot([ex2_0, nx], [4.75, 4.75], color=ink2, lw=0.5)
    axe.text((ex2_0 + nx) / 2 - 2.2, 4.8, "exon 2", ha="center", va="bottom", fontsize=5.5, color=ink2)
    c0 = xpos[351]
    axe.add_patch(Rectangle((c0 - 0.02, -0.5), nx - c0 + 0.04, 2.0, fc="none", ec=ink, lw=0.7, zorder=5))
    axe.text(c0 + (nx - c0) / 2, -0.55, "identical, 351–517", ha="center", va="top", fontsize=5.5)
    axe.text(-8.2, -0.55, "Residues at the 30 sites where BTx623 SbF3'H2 and SbF3'H3 differ", ha="left", va="top", fontsize=5.5, color=ink2)

    # Shared legend
    lg = axmm(lx, 172, lw, 5)
    clean(lg); lg.set_xlim(0, 156); lg.set_ylim(0, 1)
    x = 0
    for key, txt in [("F3H2", "SbF3'H2 (200744; = 200833)"), ("F3H3", "SbF3'H3 (200900)"), ("F3H1", "SbF3'H1 (201100)"), ("other", "other genes")]:
        lg.add_patch(Rectangle((x, 0.3), 3, 0.45, fc=col[key], ec=col[key], lw=0.3))
        lg.text(x + 4, 0.52, txt, va="center", fontsize=5.5); x += 4 + len(txt) * 1.05 + 4
    lg.add_patch(Rectangle((x, 0.3), 3, 0.45, fc=win_fc, ec=ink2, lw=0.4, hatch=win_hatch))
    lg.text(x + 4, 0.52, "unresolved breakpoint window (paralog-identical sequence)", va="center", fontsize=5.5)

    fig.savefig(out_pdf, facecolor="white")
    plt.close(fig)
    print("Wrote", out_pdf)


TARGETS = {
    "manhattan": plot_manhattan,
    "pca_marker": plot_pca_marker,
    "rhodes2017": plot_rhodes2017,
    "f3h_cluster": plot_f3h_cluster,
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
