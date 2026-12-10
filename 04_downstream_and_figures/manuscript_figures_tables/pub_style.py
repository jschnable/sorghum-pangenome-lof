"""Shared publication styling for Science/Nature-grade manuscript figures.

Design contract:
  - Exact figure width: 6.5 in (full width) or 3.25 in (single column) at 300 dpi.
  - Single sans-serif TrueType font (Liberation Sans, metrically equivalent to
    Helvetica/Arial, embedding cleanly as Type 42 vector text in PDF),
    single uniform font size (7.0 pt), and pure black (#000000) for all text.
  - Only exception: bold panel letters (9.0 pt bold, pure black), aligned so
    the visual top of the letter is flush with the top of the y-axis spine and
    horizontally aligned with the y-axis label (if room without overlap) or to
    the left of the y-axis label (if the y-axis label spans the full axis).
  - No figure titles, no panel titles, no in-figure legends, no callout boxes.
"""

from __future__ import annotations

from pathlib import Path
from typing import Iterable

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.textpath import TextPath

FULL_W = 6.5
HALF_W = 3.25
DPI = 300

FONT_FAMILY = "Liberation Sans"
FONT_FALLBACKS = ["Liberation Sans", "Helvetica", "Arial", "TeX Gyre Heros", "Nimbus Sans"]
TEXT_PT = 7.0
PANEL_PT = 9.0

# Restrained, colorblind-safe Science/Nature palette
BLACK = "#000000"
C_BLUE = "#1F5A8A"
C_VERM = "#C85226"
C_TEAL = "#1B8A6B"
C_OCHRE = "#D49A2A"
C_PURPLE = "#5E4FA2"
C_SKY = "#74ADD1"
C_GREY = "#8C939A"
C_LIGHT = "#D5D9DE"
C_GRID = "#EBEBEB"


def apply_pub_style() -> None:
    """Apply strict single-font, single-size, pure-black publication rcParams."""
    mpl.rcParams.update({
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "figure.dpi": DPI,
        "savefig.dpi": DPI,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "font.family": "sans-serif",
        "font.sans-serif": FONT_FALLBACKS,
        "font.size": TEXT_PT,
        "axes.labelsize": TEXT_PT,
        "axes.titlesize": TEXT_PT,
        "xtick.labelsize": TEXT_PT,
        "ytick.labelsize": TEXT_PT,
        "legend.fontsize": TEXT_PT,
        "text.color": BLACK,
        "axes.labelcolor": BLACK,
        "axes.edgecolor": BLACK,
        "xtick.color": BLACK,
        "ytick.color": BLACK,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "xtick.minor.width": 0.45,
        "ytick.minor.width": 0.45,
        "xtick.minor.size": 1.5,
        "ytick.minor.size": 1.5,
        "xtick.major.pad": 2.5,
        "ytick.major.pad": 2.5,
        "axes.labelpad": 3.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": False,
        "mathtext.fontset": "custom",
        "mathtext.rm": FONT_FAMILY,
        "mathtext.it": f"{FONT_FAMILY}:italic",
        "mathtext.bf": f"{FONT_FAMILY}:bold",
        "mathtext.default": "it",
    })


def _glyph_metrics_px(fig: plt.Figure, letter: str) -> tuple[float, float, float]:
    """Return (ink_width_px, ink_height_px, baseline_to_top_px) for a bold panel letter."""
    fp = FontProperties(family=FONT_FAMILY, weight="bold", size=PANEL_PT)
    tp = TextPath((0, 0), letter, prop=fp)
    ext = tp.get_extents()  # in points (1 pt = fig.dpi / 72 px)
    pt_to_px = fig.dpi / 72.0
    return ext.width * pt_to_px, ext.height * pt_to_px, ext.ymax * pt_to_px


def place_panel_label(
    fig: plt.Figure,
    ax: plt.Axes,
    letter: str,
    *,
    ylabel_artist: mpl.text.Text | None = None,
    x_override_fig: float | None = None,
    pad_x_pt: float = 3.5,
    gap_y_pt: float = 3.0,
) -> mpl.text.Text:
    """Place a bold panel letter aligned strictly with the top of `ax`'s y-axis line.

    Horizontal rule:
      - If `ax` has a y-axis label (or `ylabel_artist` is passed):
          * If there is vertical clearance between the top of the y-axis label
            and the bottom of the panel letter, align the letter horizontally
            with the text of the y-axis label.
          * Otherwise (the y-axis label spans the full height of the y-axis),
            place the letter to the left of the y-axis label.
      - If `ax` has no y-axis label (e.g., right-hand shared-y panel), place
        the letter to the left of its y-tick labels (or left of the spine).
    """
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    pt_to_px = fig.dpi / 72.0

    ax_bb = ax.get_window_extent(renderer)
    y_top_px = ax_bb.y1
    let_w_px, let_h_px, baseline_to_top_px = _glyph_metrics_px(fig, letter)

    # Exact baseline y so the visual ink top of the glyph equals y_top_px
    y_base_px = y_top_px - baseline_to_top_px

    if x_override_fig is not None:
        x_px = x_override_fig * fig.bbox.width
        ha = "left"
    else:
        ylab = ylabel_artist if ylabel_artist is not None else ax.yaxis.label
        has_ylab = ylab is not None and bool(ylab.get_text().strip()) and ylab.get_visible()
        if has_ylab:
            yl_bb = ylab.get_window_extent(renderer)
            if yl_bb.y1 <= (y_top_px - let_h_px - gap_y_pt * pt_to_px):
                # Room above y-axis label: align horizontally with y-axis label text
                x_px = 0.5 * (yl_bb.x0 + yl_bb.x1)
                ha = "center"
            else:
                # Y-axis label uses full axis height: place to the left of the y-axis label
                x_px = yl_bb.x0 - pad_x_pt * pt_to_px
                ha = "right"
        else:
            # No y-axis label: align left of visible y-tick labels (or left of y-spine)
            tick_x0s = [
                t.get_window_extent(renderer).x0
                for t in ax.get_yticklabels()
                if t.get_visible() and t.get_text().strip()
            ]
            ref_x0 = min(tick_x0s) if tick_x0s else ax_bb.x0
            x_px = ref_x0 - pad_x_pt * pt_to_px
            ha = "right"

    # Clamp inside figure left margin with 1.5 pt safety buffer
    min_x_px = 1.5 * pt_to_px
    if ha == "right" and (x_px - let_w_px) < min_x_px:
        x_px = min_x_px + let_w_px
    elif ha == "center" and (x_px - 0.5 * let_w_px) < min_x_px:
        x_px = min_x_px + 0.5 * let_w_px
    elif ha == "left" and x_px < min_x_px:
        x_px = min_x_px

    x_fig, y_fig = fig.transFigure.inverted().transform((x_px, y_base_px))
    return fig.text(
        x_fig, y_fig, letter,
        fontsize=PANEL_PT, fontweight="bold", color=BLACK,
        ha=ha, va="baseline",
    )


def place_panel_labels_column(
    fig: plt.Figure,
    ax_letters: Iterable[tuple[plt.Axes, str]],
    *,
    pad_x_pt: float = 3.5,
    gap_y_pt: float = 3.0,
) -> list[mpl.text.Text]:
    """Place panel labels for a vertical column of panels with aligned x-coordinate."""
    items = list(ax_letters)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    pt_to_px = fig.dpi / 72.0

    # Determine whether any panel in the column requires left-of-ylabel placement
    col_x_px: float | None = None
    col_ha = "center"
    any_overlap = False
    ylab_bbs = []
    for ax, letter in items:
        ax_bb = ax.get_window_extent(renderer)
        _, let_h_px, _ = _glyph_metrics_px(fig, letter)
        ylab = ax.yaxis.label
        if ylab.get_text().strip() and ylab.get_visible():
            yl_bb = ylab.get_window_extent(renderer)
            ylab_bbs.append(yl_bb)
            if yl_bb.y1 > (ax_bb.y1 - let_h_px - gap_y_pt * pt_to_px):
                any_overlap = True

    if ylab_bbs:
        min_x0 = min(bb.x0 for bb in ylab_bbs)
        mean_cx = sum(0.5 * (bb.x0 + bb.x1) for bb in ylab_bbs) / len(ylab_bbs)
        if any_overlap:
            col_x_px = min_x0 - pad_x_pt * pt_to_px
            col_ha = "right"
        else:
            col_x_px = mean_cx
            col_ha = "center"
    else:
        tick_x0s = []
        for ax, _ in items:
            for t in ax.get_yticklabels():
                if t.get_visible() and t.get_text().strip():
                    tick_x0s.append(t.get_window_extent(renderer).x0)
            if not tick_x0s:
                tick_x0s.append(ax.get_window_extent(renderer).x0)
        col_x_px = min(tick_x0s) - pad_x_pt * pt_to_px
        col_ha = "right"

    out = []
    for ax, letter in items:
        ax_bb = ax.get_window_extent(renderer)
        let_w_px, _, baseline_to_top_px = _glyph_metrics_px(fig, letter)
        y_base_px = ax_bb.y1 - baseline_to_top_px
        x_px = col_x_px
        min_x_px = 1.5 * pt_to_px
        if col_ha == "right" and (x_px - let_w_px) < min_x_px:
            x_px = min_x_px + let_w_px
        elif col_ha == "center" and (x_px - 0.5 * let_w_px) < min_x_px:
            x_px = min_x_px + 0.5 * let_w_px
        x_fig, y_fig = fig.transFigure.inverted().transform((x_px, y_base_px))
        out.append(fig.text(
            x_fig, y_fig, letter,
            fontsize=PANEL_PT, fontweight="bold", color=BLACK,
            ha=col_ha, va="baseline",
        ))
    return out


def save_pub(fig: plt.Figure, pdf_path: Path | str, png_path: Path | str | None = None) -> None:
    """Save figure at exact figsize and 300 dpi (never using bbox_inches='tight')."""
    pdf_path = Path(pdf_path)
    pdf_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(pdf_path, dpi=DPI)
    if png_path is not None:
        png_path = Path(png_path)
        png_path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(png_path, dpi=DPI)
