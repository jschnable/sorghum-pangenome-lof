#!/usr/bin/env python3
"""Build Main Figure: Independent origins of LoF allelic series across Y1, Tan1, Tan2, and SbLAC14.

Outputs (6.50 in wide, 300 dpi):
  <SORGHUM_FIGURES_DIR>/fig_allele_origins.pdf
  <SORGHUM_FIGURES_DIR>/fig_allele_origins.png

Layout (4 rows x 3 columns; unified allele color palette per row, zero extra color keys):
  Row a: Y1      — [±15 kb flanking-SNP tree + LoF|SNP strips] [Whole-genome PCA] [Africa + Asia map]
  Row b: Tan1    — [±15 kb flanking-SNP tree + LoF|SNP strips] [Whole-genome PCA] [Africa + Asia map]
  Row c: Tan2    — [±15 kb flanking-SNP tree + LoF|SNP strips] [Whole-genome PCA] [Africa + Asia map]
  Row d: SbLAC14 — [±15 kb flanking-SNP tree + LoF|SNP strips] [Whole-genome PCA] [Africa + Asia map]
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
from matplotlib.collections import PatchCollection
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Polygon, Wedge
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import dendrogram

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from paths import data_path, fig_path  # noqa: E402
from pub_style import (  # noqa: E402
    BLACK, C_BLUE, C_OCHRE, C_PURPLE, C_TEAL, C_VERM, FULL_W,
    apply_pub_style, place_panel_labels_column, save_pub,
)

apply_pub_style()

ORIG_DIR = data_path("v5_downstream", "paper_figures", "section3", "origins_fig")
ALLELE_ORDER = {
    "Y1":      ["y1-ww", "RTx430", "Copia", "acc41del", "ins7759"],
    "Tan1":    ["tan1-a", "tan1-c", "tan1-b"],
    "Tan2":    ["tan2-a", "ex1del415", "LTR1417", "tan2-b"],
    "SbLAC14": ["Q216*", "W102*", "Q459*", "A250fs", "K514*", "12-kb Ty3"],
}
PAL = [C_BLUE, C_VERM, C_TEAL, C_OCHRE, C_PURPLE, "#D16BA5"]
INTACT_COL = "#E4E7EB"


def load_alleles(samples: list[str]) -> dict[str, pd.Series]:
    ind = pd.read_csv(
        data_path("v5_downstream", "paper_figures", "section3", "results_v5", "allele_indicators_916.tsv"),
        sep="\t",
    ).set_index("line")
    tan = pd.read_csv(
        data_path("v5_downstream", "paper_figures", "section3", "tan1_tan2", "results_v5", "tan_calls_916.tsv"),
        sep="\t",
    ).set_index("line")

    out: dict[str, pd.Series] = {}
    y1_map = {"y1ww": "y1-ww", "rtx430": "RTx430", "copia": "Copia", "acc41del": "acc41del", "ins7759": "ins7759"}
    out["Y1"] = pd.Series(
        [y1_map.get(ind.at[s, "y1_class_v2"], "Intact") if s in ind.index else "Intact" for s in samples],
        index=samples,
    )
    for g, cols in [
        ("Tan1", [("tan1-a", "tan1-a"), ("tan1-c", "tan1-c"), ("tan1-dZL", "tan1-c"), ("tan1-b", "tan1-b")]),
        ("Tan2", [("tan2-a", "tan2-a"), ("tan2-ex1del415", "ex1del415"), ("tan2-LTR1417", "LTR1417"), ("tan2-b", "tan2-b")]),
    ]:
        vals = []
        for s in samples:
            lab = "Intact"
            if s in tan.index:
                for col, nm in cols:
                    if col in tan.columns and str(tan.at[s, col]) == "carrier":
                        lab = nm
                        break
            vals.append(lab)
        out[g] = pd.Series(vals, index=samples)

    lac_cols = [
        ("lac14_Q216", "Q216*"), ("lac14_W102", "W102*"), ("lac14_Q459", "Q459*"),
        ("lac14_A250fs", "A250fs"), ("lac14_K514", "K514*"), ("lac14_ins12kb", "12-kb Ty3"),
    ]
    vals_l = []
    for s in samples:
        lab = "Intact"
        if s in ind.index:
            for col, nm in lac_cols:
                if ind.at[s, col] == 1:
                    lab = nm
                    break
        vals_l.append(lab)
    out["SbLAC14"] = pd.Series(vals_l, index=samples)
    return out


def load_basemap() -> tuple[list[np.ndarray], dict[str, dict[str, float]]]:
    with open(ORIG_DIR / "ne_110m_admin_0_countries.geojson") as fh:
        gj = json.load(fh)
    cc_ref = pd.read_csv(ORIG_DIR / "plot_country_counts.tsv", sep="\t")
    ctry_xy = cc_ref[["country", "lon", "lat"]].dropna().drop_duplicates("country").set_index("country").to_dict("index")
    polys: list[np.ndarray] = []
    for feat in gj["features"]:
        geom = feat["geometry"]
        parts = geom["coordinates"] if geom["type"] == "MultiPolygon" else [geom["coordinates"]]
        pts = np.vstack([np.array(p[0]) for p in parts])
        cx, cy = float(pts[:, 0].mean()), float(pts[:, 1].mean())
        for k in ("NAME", "NAME_LONG", "ADMIN"):
            nm = feat["properties"].get(k)
            if nm and nm not in ctry_xy:
                ctry_xy[nm] = {"lon": cx, "lat": cy}
        for part in parts:
            polys.append(np.array(part[0]))
    ctry_xy.setdefault("Democratic Republic of the Congo", ctry_xy.get("Dem. Rep. Congo", {"lon": 23.6, "lat": -2.9}))
    ctry_xy.setdefault("Tanzania", {"lon": 34.9, "lat": -6.3})
    ctry_xy.setdefault("South Sudan", {"lon": 30.2, "lat": 7.9})
    ctry_xy.setdefault("Eswatini", {"lon": 31.5, "lat": -26.5})
    ctry_xy.setdefault("Cote d'Ivoire", {"lon": -5.5, "lat": 7.5})
    return polys, ctry_xy


def main() -> None:
    lead_df = pd.read_csv(ORIG_DIR / "lead_snp_gts_916.tsv", sep="\t")
    samples = list(lead_df["line"])
    alleles = load_alleles(samples)

    passp = pd.read_csv(
        data_path("v4_downstream", "paper_figures", "section3", "origins", "results", "passport_916.tsv"),
        sep="\t",
    ).set_index("line")
    pca = pd.read_csv(
        data_path("v4_downstream", "paper_figures", "section1", "data", "pca_marker.tsv"),
        sep="\t",
    ).set_index("sample")
    pca_var = pd.read_csv(
        data_path("v4_downstream", "paper_figures", "section1", "data", "pca_marker.varexp.tsv"),
        sep="\t",
    ).set_index("PC")["pct_var"]
    x_all = pca.reindex(samples)["PC1"].values
    y_all = pca.reindex(samples)["PC2"].values

    map_polys, ctry_xy = load_basemap()

    # Exact 6.50 in width x 6.45 in height: 4 rows x 3 conceptual columns
    fig = plt.figure(figsize=(FULL_W, 6.45))
    gs = GridSpec(
        4, 5, figure=fig,
        width_ratios=[0.90, 0.055, 0.04, 0.90, 1.38],
        wspace=0.05, hspace=0.20,
        left=0.058, right=0.986, top=0.978, bottom=0.072,
    )

    genes = ["Y1", "Tan1", "Tan2", "SbLAC14"]
    panel_pairs = []

    for row, g in enumerate(genes):
        Z = pd.read_csv(ORIG_DIR / f"upgma_{g}.tsv.gz", sep="\t").to_numpy(dtype=np.float64)
        s_al = alleles[g]
        al_order = ALLELE_ORDER[g]
        al_colors = {a: PAL[i] for i, a in enumerate(al_order)}
        al_colors["Intact"] = INTACT_COL

        ax_tree = fig.add_subplot(gs[row, 0])
        ax_s1 = fig.add_subplot(gs[row, 1], sharey=ax_tree)
        ax_s2 = fig.add_subplot(gs[row, 2], sharey=ax_tree)
        ax_pca = fig.add_subplot(gs[row, 3])
        ax_map = fig.add_subplot(gs[row, 4])

        # Fine-tune horizontal positions for crisp spacing with zero label overlap
        pt = ax_tree.get_position()
        pp = ax_pca.get_position()
        pm = ax_map.get_position()
        ax_s1.set_position([pt.x1 + 0.008, pt.y0, 0.021, pt.height])
        ax_s2.set_position([pt.x1 + 0.033, pt.y0, 0.014, pt.height])
        ax_pca.set_position([pp.x0 + 0.078, pp.y0, pp.width - 0.062, pp.height])
        ax_map.set_position([pm.x0 + 0.052, pm.y0, pm.width - 0.052, pm.height])

        # ── Col 1: Flanking-SNP UPGMA dendrogram + LoF | SNP strips ───────────
        dn = dendrogram(Z, orientation="left", no_labels=True, no_plot=True)
        icoord = np.array(dn["icoord"])
        dcoord = np.array(dn["dcoord"])
        leaves = dn["leaves"]
        n_leaves = len(leaves)
        y_coords = icoord / 10.0
        max_d = float(dcoord.max())

        for xs, ys in zip(dcoord, y_coords):
            ax_tree.plot(xs, ys, color="#555A60", lw=0.32, rasterized=True)

        ax_tree.set_xlim(max_d * 1.03, -max_d * 0.01)
        ax_tree.set_ylim(0, n_leaves)
        ax_tree.spines["left"].set_visible(False)
        ax_tree.spines["right"].set_visible(False)
        ax_tree.spines["top"].set_visible(False)
        ax_tree.set_yticks([])
        # Clean rounded ticks (no trailing .00 colliding with LoF strip!)
        t_top = round(max_d, 1) if round(max_d, 1) <= max_d else round(max_d - 0.05, 1)
        t_mid = round(t_top / 2.0, 2)
        ax_tree.set_xticks([0.0, t_mid, t_top])
        ax_tree.set_xticklabels(["0", f"{t_mid:g}", f"{t_top:g}"])
        ax_tree.set_ylabel(g, fontstyle="italic", labelpad=5)
        if row == 3:
            ax_tree.set_xlabel("Flanking SNP distance")

        # Strip 1: LoF allele
        rgb1 = np.array([mcolors.to_rgb(al_colors[s_al.iloc[idx]]) for idx in leaves], dtype=float).reshape(n_leaves, 1, 3)
        ax_s1.imshow(rgb1, aspect="auto", origin="lower", extent=[0, 1, 0, n_leaves], interpolation="nearest")
        ax_s1.set_xticks([0.5] if row == 3 else [])
        ax_s1.set_xticklabels(["LoF"] if row == 3 else [], rotation=90)
        ax_s1.set_yticks([])
        for sp in ax_s1.spines.values():
            sp.set_visible(True); sp.set_linewidth(0.45); sp.set_color(BLACK)

        # Strip 2: Best single GWAS SNP
        lg = lead_df[g].values
        snp_cmap = {2: "#111111", 1: "#888888", 0: "#FFFFFF", -1: "#DFD8CE"}
        rgb2 = np.array([mcolors.to_rgb(snp_cmap[int(lg[idx])]) for idx in leaves], dtype=float).reshape(n_leaves, 1, 3)
        ax_s2.imshow(rgb2, aspect="auto", origin="lower", extent=[0, 1, 0, n_leaves], interpolation="nearest")
        ax_s2.set_xticks([0.5] if row == 3 else [])
        ax_s2.set_xticklabels(["SNP"] if row == 3 else [], rotation=90)
        ax_s2.set_yticks([])
        for sp in ax_s2.spines.values():
            sp.set_visible(True); sp.set_linewidth(0.45); sp.set_color(BLACK)

        # ── Col 2: Whole-genome PCA (exact same allele colors) ────────────────
        ax_pca.scatter(x_all, y_all, s=3.2, color="#D8DCE2", alpha=0.65, edgecolors="none", zorder=1, rasterized=True)
        for idx_a, a in enumerate(al_order):
            mask = (s_al == a).values
            ax_pca.scatter(
                x_all[mask], y_all[mask],
                s=9.0 if mask.sum() < 40 else 6.0,
                color=al_colors[a], alpha=0.88,
                edgecolors="#FFFFFF", linewidths=0.30,
                zorder=2 + idx_a,
            )
        ax_pca.set_xticks([-0.05, 0.0, 0.05])
        ax_pca.set_yticks([-0.04, 0.0, 0.04])
        ax_pca.set_ylabel(f"PC2 ({pca_var['PC2']:.1f}%)", labelpad=2)
        if row < 3:
            ax_pca.set_xticklabels([])
        else:
            ax_pca.set_xticklabels(["−0.05", "0", "0.05"])
            ax_pca.set_xlabel(f"PC1 ({pca_var['PC1']:.1f}%)")

        # ── Col 3: Minimalist Old-World Africa + Asia Map (country pie charts incl. Intact) ──
        ax_map.add_collection(PatchCollection(
            [Polygon(p) for p in map_polys],
            facecolor="#F1F3F5", edgecolor="#FFFFFF", linewidth=0.32, zorder=1,
        ))
        ax_map.set_xlim(-20, 126)
        ax_map.set_ylim(-36, 44)
        ax_map.set_aspect("equal", adjustable="box")
        ax_map.set_xticks([-15, 25, 65, 105])
        if row < 3:
            ax_map.set_xticklabels([])
        else:
            ax_map.set_xticklabels(["15°W", "25°E", "65°E", "105°E"])
            ax_map.set_xlabel("Longitude")
        ax_map.set_yticks([-30, 0, 30])
        ax_map.set_yticklabels(["30°S", "0°", "30°N"])

        ctry_all = passp.reindex(samples)["country"]
        pie_rows = []
        for ctry, tot_c in ctry_all.value_counts().items():
            if int(tot_c) < 3 or ctry not in ctry_xy:
                continue
            lon, lat = ctry_xy[ctry]["lon"], ctry_xy[ctry]["lat"]
            if not (-20 <= lon <= 126 and -36 <= lat <= 44):
                continue
            sub_al = s_al[ctry_all == ctry]
            slices = []
            for a in al_order:
                c_a = int((sub_al == a).sum())
                if c_a > 0:
                    slices.append((a, c_a, al_colors[a]))
            c_int = int((sub_al == "Intact").sum())
            if c_int > 0:
                slices.append(("Intact", c_int, "#C8CFD6"))
            pie_rows.append((ctry, int(tot_c), lon, lat, slices))

        pie_rows.sort(key=lambda x: -x[1])
        for rank, (ctry, tot_c, lon, lat, slices) in enumerate(pie_rows):
            rad = min(1.45 + 0.44 * np.sqrt(tot_c), 6.8)
            z0 = 3.0 + rank * 0.04
            if len(slices) == 1:
                ax_map.add_patch(Wedge(
                    (lon, lat), rad, 0, 360, facecolor=slices[0][2],
                    edgecolor="#FFFFFF", linewidth=0.50, zorder=z0,
                ))
            else:
                theta = 90.0
                for _, cnt, col_s in slices:
                    dth = 360.0 * (cnt / tot_c)
                    ax_map.add_patch(Wedge(
                        (lon, lat), rad, theta - dth, theta, facecolor=col_s,
                        edgecolor="#FFFFFF", linewidth=0.35, zorder=z0,
                    ))
                    theta -= dth
            ax_map.add_patch(Wedge(
                (lon, lat), rad, 0, 360, facecolor="none",
                edgecolor="#333333", linewidth=0.32, zorder=z0 + 0.02,
            ))

        panel_pairs.append((ax_tree, chr(ord("a") + row)))

    place_panel_labels_column(fig, panel_pairs, pad_x_pt=4.0)
    out_pdf = fig_path("fig_allele_origins.pdf")
    save_pub(fig, out_pdf, out_pdf.with_suffix(".png"))
    plt.close(fig)
    print("Wrote", out_pdf)


if __name__ == "__main__":
    main()
