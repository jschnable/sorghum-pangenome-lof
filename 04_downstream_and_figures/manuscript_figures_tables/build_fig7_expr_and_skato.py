#!/usr/bin/env python3
"""
Build Main Figure 7: Leaf RNA-seq validation of pangenome LoF lesions & reference-based SKAT-O limits.
Output: <SORGHUM_FIGURES_DIR>/fig_expr_and_skato.pdf

Panels:
  a: Leaf RNA-seq perturbation across 1,764 census LoF lesions vs. 8,197 matched cis controls
     (left: % downregulated at BH q < 0.05; right: median all-lesion log2FC)
  b: NMD downregulation signature (left) & local-eQTL independence of 1,185 significant lesions (right)
  c: Reference-based rare-variant SKAT-O conditioning collapse & calibration/SV limits
"""
import os
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.patches import Patch

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path, fig_path

# ── Publication typography & style (Nature Genetics) ──────────────────────────
mpl.rcParams.update({
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
    'font.family': 'sans-serif',
    'font.sans-serif': ['Liberation Sans', 'DejaVu Sans', 'Arial', 'Helvetica'],
    'font.size': 8.0,
    'axes.titlesize': 9.0,
    'axes.labelsize': 8.4,
    'xtick.labelsize': 7.4,
    'ytick.labelsize': 7.4,
    'legend.fontsize': 6.9,
    'axes.linewidth': 0.7,
    'xtick.major.width': 0.7,
    'ytick.major.width': 0.7,
    'xtick.major.size': 3.0,
    'ytick.major.size': 3.0,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'figure.facecolor': 'white',
    'axes.facecolor': 'white',
    'savefig.facecolor': 'white',
})

# Okabe-Ito colorblind-safe palette
C_SKY    = '#56B4E9'
C_TEAL   = '#009E73'
C_BLUE   = '#0072B2'
C_VERM   = '#D55E00'
C_DARK   = '#222222'
C_MID    = '#555555'
C_GREY   = '#9AA0A6'
C_MUTE   = '#CFD4DA'

EXPR_DIR = str(data_path('v5_downstream', 'lof_census_results', 'item6_expression', 'results'))
SKAT_DIR = str(data_path('rv_clean_20261207', 'skat', 'summary'))
OUT_PDF  = str(fig_path('fig_expr_and_skato.pdf'))

def wilson_ci(k, n, z=1.96):
    p = k / n
    denom = 1 + z**2 / n
    center = (p + z**2 / (2 * n)) / denom
    half = z * np.sqrt((p * (1 - p) + z**2 / (4 * n)) / n) / denom
    return max(0.0, center - half) * 100.0, min(1.0, center + half) * 100.0

# ── Load data from disk ───────────────────────────────────────────────────────
df_lt   = pd.read_csv(f'{EXPR_DIR}/summary_by_lesion_type.tsv', sep='\t').set_index('lesion_type')
df_fc   = pd.read_csv(f'{EXPR_DIR}/summary_by_flag_class.tsv', sep='\t').set_index('flag_class')
df_null = pd.read_csv(f'{EXPR_DIR}/summary_null_comparison.tsv', sep='\t')
df_ctrl = pd.read_csv(f'{EXPR_DIR}/control_tests.tsv', sep='\t', usecols=['beta'])
df_nmd  = pd.read_csv(f'{EXPR_DIR}/summary_nmd_test.tsv', sep='\t')
df_ext  = pd.read_csv(f'{EXPR_DIR}/summary_extra_tests.tsv', sep='\t')
df_eqtl = pd.read_csv(f'{EXPR_DIR}/summary_local_eqtl.tsv', sep='\t').set_index('class2')

df_sk_ts   = pd.read_csv(f'{SKAT_DIR}/skato_trait_summary.tsv', sep='\t')
df_sk_cond = pd.read_csv(f'{SKAT_DIR}/skato_conditional_major_loci.tsv', sep='\t')
df_sk_bonf = pd.read_csv(f'{SKAT_DIR}/skato_hits_all_bonf.tsv', sep='\t')
df_sk_nov  = pd.read_csv(f'{SKAT_DIR}/skato_hits_primary_novel_skatonly.tsv', sep='\t')

ctrl_row = df_null[df_null['set'] == 'matched cis controls (all)'].iloc[0]
ctrl_med_beta = float(df_ctrl['beta'].median())

panel_a_rows = [
    ('Whole-gene absence',       int(df_lt.loc['gene_absent', 'n']),                    float(df_lt.loc['gene_absent', 'frac_down']) * 100,                    float(df_lt.loc['gene_absent', 'median_log2fc_all']),                    'main'),
    ('– Rare gene absence',      int(df_fc.loc['gene_absent_rare', 'n']),               float(df_fc.loc['gene_absent_rare', 'frac_down']) * 100,               float(df_fc.loc['gene_absent_rare', 'median_log2fc_all']),               'subset'),
    ('Exon deletion',            int(df_lt.loc['exon_deletion', 'n']),                  float(df_lt.loc['exon_deletion', 'frac_down']) * 100,                  float(df_lt.loc['exon_deletion', 'median_log2fc_all']),                  'main'),
    ('Large insertion (≥50 bp)', int(df_lt.loc['insertion_ge50', 'n']),                 float(df_lt.loc['insertion_ge50', 'frac_down']) * 100,                 float(df_lt.loc['insertion_ge50', 'median_log2fc_all']),                 'main'),
    ('– ORF-preserving ins.',    int(df_fc.loc['insertion_ge50_full_length_orf', 'n']), float(df_fc.loc['insertion_ge50_full_length_orf', 'frac_down']) * 100, float(df_fc.loc['insertion_ge50_full_length_orf', 'median_log2fc_all']), 'subset'),
    ('Splice-site',              int(df_lt.loc['splice_site', 'n']),                    float(df_lt.loc['splice_site', 'frac_down']) * 100,                    float(df_lt.loc['splice_site', 'median_log2fc_all']),                    'main'),
    ('Premature stop',           int(df_lt.loc['stop_gained', 'n']),                    float(df_lt.loc['stop_gained', 'frac_down']) * 100,                    float(df_lt.loc['stop_gained', 'median_log2fc_all']),                    'main'),
    ('Frameshift',               int(df_lt.loc['frameshift', 'n']),                     float(df_lt.loc['frameshift', 'frac_down']) * 100,                     float(df_lt.loc['frameshift', 'median_log2fc_all']),                     'main'),
    ('Matched $\\it{cis}$ controls', int(ctrl_row['n']),                                float(ctrl_row['frac_down']) * 100,                                    ctrl_med_beta,                                                           'ctrl'),
]

sk_m = df_sk_cond.merge(
    df_sk_bonf[['trait', 'gene', 'thr_trait_bonf', 'calibration_tier']],
    on=['trait', 'gene'], how='left'
)
sk_m['survives'] = sk_m['p_cond'] < sk_m['thr_trait_bonf']
sk_prim = sk_m[sk_m['calibration_tier'] == 'Primary_well_calibrated']

ma1_pre  = int((sk_prim['cond_locus'] == 'Ma1_class+T41602+Dw2_hmm').sum())
ma1_post = int(sk_prim.loc[sk_prim['cond_locus'] == 'Ma1_class+T41602+Dw2_hmm', 'survives'].sum())
y1_pre   = int((sk_prim['cond_locus'] == 'Y1_LoF').sum())
y1_post  = int(sk_prim.loc[sk_prim['cond_locus'] == 'Y1_LoF', 'survives'].sum())

nov_m = df_sk_nov.merge(df_sk_cond[['trait', 'gene', 'p_cond']], on=['trait', 'gene'], how='left')
nov_pre  = len(nov_m)
nov_post = int((nov_m['p_cond'] < nov_m['thr_trait_bonf']).sum())

n_cal   = int((df_sk_ts['calibration_tier'] == 'Primary_well_calibrated').sum())
med_cal = float(df_sk_ts.loc[df_sk_ts['calibration_tier'] == 'Primary_well_calibrated', 'lambda_GC'].median())
n_inf   = int((df_sk_ts['calibration_tier'] == 'Supplement_inflated').sum())
med_inf = float(df_sk_ts.loc[df_sk_ts['calibration_tier'] == 'Supplement_inflated', 'lambda_GC'].median())

# ── Figure layout (7.5 x 6.5 inches) ──────────────────────────────────────────
fig = plt.figure(figsize=(7.5, 6.5))
gs_outer = GridSpec(2, 1, figure=fig, height_ratios=[1.08, 1.0], hspace=0.40,
                    left=0.225, right=0.98, top=0.925, bottom=0.085)

gs_a = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[0], width_ratios=[1.15, 1.0], wspace=0.14)
ax_a1 = fig.add_subplot(gs_a[0, 0])
ax_a2 = fig.add_subplot(gs_a[0, 1], sharey=ax_a1)

gs_bot = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[1], width_ratios=[1.22, 0.92], wspace=0.28)
gs_b   = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_bot[0, 0], width_ratios=[1.22, 0.92], wspace=0.30)
ax_b1  = fig.add_subplot(gs_b[0, 0])
ax_b2  = fig.add_subplot(gs_b[0, 1])
ax_c   = fig.add_subplot(gs_bot[0, 1])

# Clean manual x-positions for bottom row to reclaim left label margin cleanly
for ax_i, new_x0, new_w in [
    (ax_b1, 0.075, 0.255),
    (ax_b2, 0.382, 0.205),
    (ax_c,  0.675, 0.300),
]:
    pos = ax_i.get_position()
    ax_i.set_position([new_x0, pos.y0, new_w, pos.height])

# ══════════════════════════════════════════════════════════════════════════════
# PANEL A — Leaf RNA-seq perturbation (1,764 lesions vs. 8,197 matched controls)
# ══════════════════════════════════════════════════════════════════════════════
y_pos = np.array([8.5, 7.6, 6.6, 5.6, 4.7, 3.7, 2.7, 1.7, 0.35])
labels_a = [f'{r[0]} (n={r[1]:,})' for r in panel_a_rows]
pcts_a   = [r[2] for r in panel_a_rows]
fcs_a    = [r[3] for r in panel_a_rows]
kinds_a  = [r[4] for r in panel_a_rows]

colors_a1 = [C_BLUE if k == 'main' else (C_SKY if k == 'subset' else C_GREY) for k in kinds_a]
colors_a2 = [C_VERM if k == 'main' else ('#F2A879' if k == 'subset' else C_GREY) for k in kinds_a]
heights_a = [0.66 if k != 'subset' else 0.54 for k in kinds_a]

for y, pct, col, h, k in zip(y_pos, pcts_a, colors_a1, heights_a, kinds_a):
    hatch = '///' if k == 'subset' else None
    ec = '#1C5B85' if k == 'subset' else 'none'
    ax_a1.barh(y, pct, height=h, color=col, edgecolor=ec, linewidth=0.5, hatch=hatch, zorder=3)
    ax_a1.text(pct + 1.5, y, f'{pct + 1e-9:.1f}%', va='center', ha='left',
               fontsize=6.8, fontweight=('bold' if k == 'main' else 'normal'),
               color=(C_DARK if k != 'ctrl' else C_MID))

ax_a1.axvline(pcts_a[-1], color=C_MID, linestyle='--', linewidth=0.8, alpha=0.75, zorder=2)
ax_a1.axhline(1.02, color='#BBBBBB', linestyle='--', linewidth=0.7, zorder=1)
ax_a1.axhspan(-0.2, 1.02, color='#F7F8F9', zorder=0)

ax_a1.set_yticks(y_pos)
ax_a1.set_yticklabels(labels_a)
for lbl, k in zip(ax_a1.get_yticklabels(), kinds_a):
    if k == 'subset':
        lbl.set_style('italic')
        lbl.set_fontsize(6.9)
        lbl.set_color('#444444')
    elif k == 'ctrl':
        lbl.set_fontweight('bold')
        lbl.set_color('#444444')

ax_a1.set_xlim(0, 108)
ax_a1.set_xticks([0, 20, 40, 60, 80, 100])
ax_a1.set_ylim(-0.2, 9.25)
ax_a1.set_xlabel('Downregulated lesions, BH $q < 0.05$ (%)', labelpad=4)
ax_a1.xaxis.grid(True, linestyle=':', linewidth=0.5, color='#DDDDDD', zorder=0)

ax_a1.text(
    106.5, 2.55,
    'All LoF (47.8%) vs.\nmatched controls (32.5%)\nWilcoxon $p = 4.66\\times10^{-47}$',
    ha='right', va='center', fontsize=6.4, color=C_DARK,
    bbox=dict(boxstyle='round,pad=0.28', facecolor='#F5F8FB', edgecolor='#B8C9DA', linewidth=0.65)
)

for y, fc, col, h, k in zip(y_pos, fcs_a, colors_a2, heights_a, kinds_a):
    hatch = '///' if k == 'subset' else None
    ec = '#9A4200' if k == 'subset' else 'none'
    ax_a2.barh(y, fc, height=h, color=col, edgecolor=ec, linewidth=0.5, hatch=hatch, zorder=3)
    fc_txt = f'−{abs(fc):.2f}' if fc < 0 else f'{fc:.2f}'
    ax_a2.text(fc - 0.06, y, fc_txt, va='center', ha='right',
               fontsize=6.8, fontweight=('bold' if k == 'main' else 'normal'),
               color=(C_DARK if k != 'ctrl' else C_MID))

ax_a2.axvline(0.0, color=C_DARK, linewidth=0.8, zorder=4)
ax_a2.axhline(1.02, color='#BBBBBB', linestyle='--', linewidth=0.7, zorder=1)
ax_a2.axhspan(-0.2, 1.02, color='#F7F8F9', zorder=0)
ax_a2.set_xlim(-2.65, 0.12)
ax_a2.set_xticks([-2.5, -2.0, -1.5, -1.0, -0.5, 0.0])
ax_a2.set_xticklabels(['−2.5', '−2.0', '−1.5', '−1.0', '−0.5', '0'])
ax_a2.set_xlabel('Median $\\log_2$FC (all tested lesions)', labelpad=4)
ax_a2.xaxis.grid(True, linestyle=':', linewidth=0.5, color='#DDDDDD', zorder=0)
plt.setp(ax_a2.get_yticklabels(), visible=False)
ax_a2.tick_params(axis='y', length=0)
ax_a2.spines['left'].set_visible(False)

# Neutral pattern legend applying cleanly to both % down and log2FC bars
sub_handles = [
    Patch(facecolor='#666666', label='Primary lesion class'),
    Patch(facecolor='#CCCCCC', edgecolor='#555555', hatch='///', linewidth=0.5, label='Flagged nested subset'),
]
ax_a2.legend(handles=sub_handles, loc='lower left', frameon=True, facecolor='white',
             edgecolor='#CCCCCC', framealpha=0.95, fontsize=6.4, borderpad=0.3,
             bbox_to_anchor=(0.01, 0.16))

fig.text(0.015, 0.963, 'a', fontsize=11.5, fontweight='bold', va='top', ha='left')
fig.text(0.042, 0.961, 'Leaf RNA-seq perturbation across 1,764 census LoF lesions vs. 8,197 matched $\\it{cis}$ controls (659 lines)',
         fontsize=8.8, fontweight='bold', va='top', ha='left')

# ══════════════════════════════════════════════════════════════════════════════
# PANEL B1 (left) — NMD downregulation signature
# ══════════════════════════════════════════════════════════════════════════════
ext_stop = df_ext[df_ext['test'] == 'stop_gained: NMD vs escape (multi-exon), sig_down'].iloc[0]
nmd_all  = df_nmd.iloc[0]

stop_nmd_n, stop_esc_n = int(ext_stop['n_group1']), int(ext_stop['n_group2'])
stop_nmd_p, stop_esc_p = float(ext_stop['frac_group1']) * 100, float(ext_stop['frac_group2']) * 100
stop_or, stop_pval = float(ext_stop['OR']), float(ext_stop['p'])

all_nmd_n, all_non_n = int(nmd_all['n_nmd']), int(nmd_all['n_non'])
all_nmd_p, all_non_p = float(nmd_all['frac_dec_nmd']) * 100, float(nmd_all['frac_dec_non']) * 100
all_or, all_pval = float(nmd_all['logit_OR_nmd_adj_af_type']), float(nmd_all['logit_p'])

x_grp = np.array([0.0, 1.15])
w_bar = 0.36
vals_nmd = [stop_nmd_p, all_nmd_p]
vals_non = [stop_esc_p, all_non_p]
ns_nmd   = [stop_nmd_n, all_nmd_n]
ns_non   = [stop_esc_n, all_non_n]

ci_nmd = [wilson_ci(round(p / 100 * n), n) for p, n in zip(vals_nmd, ns_nmd)]
ci_non = [wilson_ci(round(p / 100 * n), n) for p, n in zip(vals_non, ns_non)]
err_nmd = [[v - lo for v, (lo, hi) in zip(vals_nmd, ci_nmd)],
           [hi - v for v, (lo, hi) in zip(vals_nmd, ci_nmd)]]
err_non = [[v - lo for v, (lo, hi) in zip(vals_non, ci_non)],
           [hi - v for v, (lo, hi) in zip(vals_non, ci_non)]]

ax_b1.bar(x_grp - w_bar/2 - 0.02, vals_nmd, width=w_bar, color=C_BLUE, edgecolor='white', linewidth=0.5,
          label='NMD-predicted', zorder=3)
ax_b1.bar(x_grp + w_bar/2 + 0.02, vals_non, width=w_bar, color=C_SKY, edgecolor='white', linewidth=0.5,
          label='Escape / non-NMD', zorder=3)

ax_b1.errorbar(x_grp - w_bar/2 - 0.02, vals_nmd, yerr=err_nmd, fmt='none', ecolor=C_DARK, elinewidth=0.8, capsize=2.2, zorder=4)
ax_b1.errorbar(x_grp + w_bar/2 + 0.02, vals_non, yerr=err_non, fmt='none', ecolor=C_DARK, elinewidth=0.8, capsize=2.2, zorder=4)

# Value labels cleanly below lower CI cap so errorbars never touch digits
for xi, vn, vo, (lo_n, hi_n), (lo_o, hi_o), nn, no in zip(x_grp, vals_nmd, vals_non, ci_nmd, ci_non, ns_nmd, ns_non):
    ax_b1.text(xi - w_bar/2 - 0.02, lo_n - 3.2, f'{vn:.1f}%', ha='center', va='top', fontsize=6.6, fontweight='bold', color='white', zorder=5)
    ax_b1.text(xi + w_bar/2 + 0.02, lo_o - 3.2, f'{vo:.1f}%', ha='center', va='top', fontsize=6.6, fontweight='bold', color=C_DARK, zorder=5)
    ax_b1.text(xi - w_bar/2 - 0.02, 2.2, f'n={nn}', ha='center', va='bottom', fontsize=5.8, color='#DCEBF7', zorder=5)
    ax_b1.text(xi + w_bar/2 + 0.02, 2.2, f'n={no}', ha='center', va='bottom', fontsize=5.8, color='#22445A', zorder=5)

y_br1 = ci_nmd[0][1] + 4.5
ax_b1.plot([x_grp[0] - w_bar/2 - 0.02, x_grp[0] - w_bar/2 - 0.02, x_grp[0] + w_bar/2 + 0.02, x_grp[0] + w_bar/2 + 0.02],
           [y_br1 - 2.0, y_br1, y_br1, y_br1 - 2.0], color=C_DARK, lw=0.75)
ax_b1.text(x_grp[0], y_br1 + 1.2, f'OR = {stop_or:.2f}\n$p = {stop_pval:.4f}$',
           ha='center', va='bottom', fontsize=6.3, color=C_DARK)

y_br2 = ci_nmd[1][1] + 5.5
ax_b1.plot([x_grp[1] - w_bar/2 - 0.02, x_grp[1] - w_bar/2 - 0.02, x_grp[1] + w_bar/2 + 0.02, x_grp[1] + w_bar/2 + 0.02],
           [y_br2 - 2.0, y_br2, y_br2, y_br2 - 2.0], color=C_DARK, lw=0.75)
ax_b1.text(x_grp[1], y_br2 + 1.2, f'OR = {all_or:.2f}\n$p = 9.98\\times10^{{-4}}$',
           ha='center', va='bottom', fontsize=6.3, color=C_DARK)

ax_b1.set_xticks(x_grp)
ax_b1.set_xticklabels(['Multi-exon\npremature stop', 'Premature stop\n+ frameshift'], fontsize=7.1)
ax_b1.set_ylabel('Downregulated lesions (%)')
ax_b1.set_ylim(0, 88)
ax_b1.set_yticks([0, 20, 40, 60, 80])
ax_b1.set_xlim(-0.52, 1.67)
ax_b1.yaxis.grid(True, linestyle=':', linewidth=0.5, color='#DDDDDD', zorder=0)
ax_b1.legend(loc='upper right', frameon=True, facecolor='white', edgecolor='#CCCCCC',
             fontsize=6.2, handletextpad=0.35, borderpad=0.28)
ax_b1.set_title('NMD downregulation', fontsize=8.3, fontweight='bold', pad=16, loc='left')

# ══════════════════════════════════════════════════════════════════════════════
# PANEL B2 (right) — Local-eQTL independence (1,185 significant lesions)
# ══════════════════════════════════════════════════════════════════════════════
n_top   = int(df_eqtl.loc['lof_is_top', 'n'])
n_prox  = int(df_eqtl.loc['top_variant_is_LoF_proxy(r2>=0.8)', 'n'])
n_indep = int(df_eqtl.loc['stronger_eqtl_lof_independent', 'n'])
n_expl  = int(df_eqtl.loc['stronger_eqtl_lof_explained', 'n'])
n_tot   = n_top + n_prox + n_indep + n_expl

segs = [
    (n_expl,  C_MUTE,  C_DARK, 'Explained by\nstronger eQTL'),
    (n_indep, C_TEAL,  'white', 'Independent\nof lead eQTL'),
    (n_prox,  C_SKY,   C_DARK, 'LoF proxy\n($r^2 \\geq 0.8$)'),
    (n_top,   C_BLUE,  'white', 'Top $\\it{cis}$\nvariant'),
]

bot = 0.0
bar_x = 0.0
bar_w = 0.42
mids = []
for cnt, col, txt_col, lbl in segs:
    pct = cnt / n_tot * 100.0
    ax_b2.bar(bar_x, pct, width=bar_w, bottom=bot, color=col, edgecolor='white', linewidth=0.9, zorder=3)
    mid = bot + pct / 2.0
    mids.append((mid, pct, cnt, lbl))
    ax_b2.text(bar_x, mid, f'{pct:.1f}%\n({cnt})', ha='center', va='center',
               fontsize=6.3, fontweight='bold', color=txt_col, zorder=4)
    bot += pct

for mid, pct, cnt, lbl in mids:
    ax_b2.text(bar_x + bar_w/2 + 0.06, mid, lbl, ha='left', va='center', fontsize=6.2, color=C_DARK)

p_expl = n_expl / n_tot * 100.0
bx = bar_x - bar_w/2 - 0.07
ax_b2.plot([bx + 0.04, bx, bx, bx + 0.04], [p_expl + 0.6, p_expl + 0.6, 99.4, 99.4], color=C_BLUE, lw=1.1)
ax_b2.text(bx - 0.04, (p_expl + 100.0) / 2.0, '73.6%\nnot explained\nby non-proxy\neQTL',
           ha='right', va='center', fontsize=6.2, fontweight='bold', color=C_BLUE)

ax_b2.set_xlim(-0.88, 0.94)
ax_b2.set_ylim(0, 105)
ax_b2.set_xticks([0])
ax_b2.set_xticklabels([f'Sig. lesions\n(n={n_tot:,})'], fontsize=7.1)
ax_b2.set_yticks([])
ax_b2.spines['left'].set_visible(False)
ax_b2.set_title('Local-eQTL independence', fontsize=8.3, fontweight='bold', pad=16, loc='left')

fig.text(0.015, 0.492, 'b', fontsize=11.5, fontweight='bold', va='top', ha='left')

# ══════════════════════════════════════════════════════════════════════════════
# PANEL C — Reference-based rare-variant SKAT-O conditioning collapse
# ══════════════════════════════════════════════════════════════════════════════
cats_c = ['Chr6\nMa1/Dw2', 'Chr1\nY1 region', 'Novel\nSKAT-only']
pre_c  = [ma1_pre, y1_pre, nov_pre]
post_c = [ma1_post, y1_post, nov_post]
xc = np.arange(len(cats_c))
wc = 0.34

ax_c.bar(xc - wc/2 - 0.02, pre_c, width=wc, color=C_VERM, edgecolor='white', linewidth=0.5,
         label='Unconditioned', zorder=3)
ax_c.bar(xc + wc/2 + 0.02, post_c, width=wc, color=C_BLUE, edgecolor='white', linewidth=0.5,
         label='Major-locus conditioned', zorder=3)

for i, (b_pre, b_post) in enumerate(zip(pre_c, post_c)):
    ax_c.text(xc[i] - wc/2 - 0.02, b_pre + 0.4, str(b_pre), ha='center', va='bottom',
              fontsize=7.3, fontweight='bold', color=C_VERM)
    ax_c.text(xc[i] + wc/2 + 0.02, b_post + 0.4, str(b_post), ha='center', va='bottom',
              fontsize=7.3, fontweight='bold', color=C_BLUE)
    y_top = max(b_pre, b_post) + 2.5
    ax_c.text(xc[i], y_top, f'{b_pre} → {b_post}', ha='center', va='bottom',
              fontsize=6.9, fontweight='bold', color=C_DARK,
              bbox=dict(boxstyle='round,pad=0.18', facecolor='#FFF8F0' if b_post == 0 else '#F0F7FB',
                        edgecolor=C_VERM if b_post == 0 else C_BLUE, linewidth=0.6))

ax_c.set_xticks(xc)
ax_c.set_xticklabels(cats_c, fontsize=7.2)
ax_c.set_ylabel('Per-trait Bonferroni SKAT-O hits')
ax_c.set_ylim(0, 30.5)
ax_c.set_yticks([0, 5, 10, 15, 20, 25])
ax_c.set_xlim(-0.55, 2.60)
ax_c.yaxis.grid(True, linestyle=':', linewidth=0.5, color='#DDDDDD', zorder=0)

# Clean horizontal legend ABOVE Panel c (zero overlap with bars or callout!)
ax_c.legend(loc='lower left', bbox_to_anchor=(-0.03, 0.995), ncol=2, frameon=False,
            handletextpad=0.25, columnspacing=0.75, fontsize=6.4, borderaxespad=0.1)

# Clean calibration & Tan1/Tan2 missed callout box in spacious upper area (y = 23..30)
ax_c.text(
    0.985, 0.97,
    f'{n_cal} calibrated traits (median $\\lambda = {med_cal:.2f}$)\n'
    f'{n_inf} inflated traits (median $\\lambda = {med_inf:.2f}$)\n'
    '$\\it{Tan1}$ & $\\it{Tan2}$ missed completely',
    transform=ax_c.transAxes, ha='right', va='top', fontsize=6.2, color=C_DARK,
    bbox=dict(boxstyle='round,pad=0.28', facecolor='#F8F9FA', edgecolor='#BBBBBB', linewidth=0.6)
)

fig.text(0.618, 0.492, 'c', fontsize=11.5, fontweight='bold', va='top', ha='left')
ax_c.set_title('Reference SKAT-O conditioning collapse', fontsize=8.3, fontweight='bold', pad=16, loc='left')

os.makedirs(os.path.dirname(OUT_PDF), exist_ok=True)
fig.savefig(OUT_PDF, dpi=300)
plt.close(fig)
print('Saved:', OUT_PDF)
