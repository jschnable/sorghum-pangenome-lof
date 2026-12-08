#!/usr/bin/env python3
"""
Build Main Figure 6: Genome-wide pangenome LoF census overview.
Output: <SORGHUM_FIGURES_DIR>/fig_census_overview.pdf

Panels:
  a: Evolutionary constraint across PACMAD outgroup conservation (101 cultivated assemblies)
  b: Empirical resequencing confirmation across 62 matched assembly-panel pairs
  c: Genome-wide pangenome LoF burden GWAS (20 traits) vs. reference-only VCF coding scan
"""
import os
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from matplotlib.lines import Line2D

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
    'axes.labelsize': 8.5,
    'xtick.labelsize': 7.5,
    'ytick.labelsize': 7.5,
    'legend.fontsize': 7.0,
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
C_ORANGE = '#E69F00'
C_SKY    = '#56B4E9'
C_TEAL   = '#009E73'
C_BLUE   = '#0072B2'
C_VERM   = '#D55E00'
C_DARK   = '#222222'
C_MID    = '#555555'

BASE = str(data_path('v5_downstream', 'lof_census_results'))
OUT_PDF = str(fig_path('fig_census_overview.pdf'))

# ── Load data ─────────────────────────────────────────────────────────────────
df4_asm = pd.read_csv(f'{BASE}/items2_4/results_final_v39/item4/item4_per_assembly_LoF_rate_by_support.tsv', sep='\t')
df4_prev = pd.read_csv(f'{BASE}/items2_4/results_final_v39/item4/item4_prevalence_by_support.tsv', sep='\t')
df4_sup = df4_prev[df4_prev['grouping'] == 'support'].set_index('level')

df2 = pd.read_csv(f'{BASE}/items2_4/results_final_v39/item2/item2_error_rates_by_lesion.tsv', sep='\t')

gl = pd.read_csv(
    f'{BASE}/item5_assoc/results_final_v39/classified/gene_level_all.tsv.gz',
    sep='\t', usecols=['trait', 'kind', 'unit', 'n_LoF', 'p_lrt']
)
gl['gene'] = gl['unit'].str.split('#').str[0]
gh = gl[gl['kind'] == 'G_headline'][['trait', 'gene', 'n_LoF', 'p_lrt']].rename(columns={'p_lrt': 'p_B'})
ga = gl[gl['kind'] == 'G_scanA'][['trait', 'gene', 'p_lrt']].rename(columns={'p_lrt': 'p_A'})
df5 = gh.merge(ga, on=['trait', 'gene'], how='left')

ab = pd.read_csv(f'{BASE}/item5_assoc/results_final_v39/classified/AB/AB_gene_sets.tsv', sep='\t')
ab_h = ab[ab['B_coding'] == 'G_headline'][['trait', 'gene', 'set', 'BTx623_LoF', 'v51_model']]
df5 = df5.merge(ab_h, on=['trait', 'gene'], how='left')
df5['set'] = df5['set'].fillna('ns')
df5['BTx623_LoF'] = df5['BTx623_LoF'].astype('boolean').fillna(False).astype(bool)
df5['mlogB'] = -np.log10(df5['p_B'].clip(lower=1e-300))
df5['mlogA'] = -np.log10(df5['p_A'].clip(lower=1e-300))

# ── Figure layout (7.5 x 6.65 inches) ─────────────────────────────────────────
fig = plt.figure(figsize=(7.5, 6.65))
gs_outer = GridSpec(2, 1, figure=fig, height_ratios=[1.02, 1.28], hspace=0.36,
                    left=0.075, right=0.985, top=0.94, bottom=0.072)

gs_top = GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[0], width_ratios=[1.0, 1.22], wspace=0.39)
ax_a = fig.add_subplot(gs_top[0, 0])
ax_b = fig.add_subplot(gs_top[0, 1])

# Broken y-axis for Panel c (upper strip for Y1 2025 hits, lower linear region 0-23.5)
gs_c = GridSpecFromSubplotSpec(2, 1, subplot_spec=gs_outer[1], height_ratios=[0.23, 0.77], hspace=0.06)
ax_c_top = fig.add_subplot(gs_c[0, 0])
ax_c_bot = fig.add_subplot(gs_c[1, 0], sharex=ax_c_top)

# ══════════════════════════════════════════════════════════════════════════════
# PANEL A — Evolutionary constraint across outgroup conservation
# ══════════════════════════════════════════════════════════════════════════════
bins = ['0-2', '3-4', '5-6', '7']
bin_labels = [
    f"0–2\n({int(df4_sup.loc['0-2', 'genes']):,})",
    f"3–4\n({int(df4_sup.loc['3-4', 'genes']):,})",
    f"5–6\n({int(df4_sup.loc['5-6', 'genes']):,})",
    f"7\n({int(df4_sup.loc['7', 'genes']):,})",
]
bin_colors = [C_VERM, C_ORANGE, C_SKY, C_BLUE]

rng = np.random.default_rng(42)
positions = np.arange(len(bins))

for i, b in enumerate(bins):
    vals = df4_asm[b].values * 100.0
    ep = df4_asm['error_prone'].values == 1
    jitter = rng.uniform(-0.18, 0.18, size=len(vals))
    ax_a.scatter(positions[i] + jitter[~ep], vals[~ep],
                 s=10, color=bin_colors[i], alpha=0.45, edgecolors='none', zorder=2)
    ax_a.scatter(positions[i] + jitter[ep], vals[ep],
                 s=10, facecolor='none', edgecolor=bin_colors[i], linewidth=0.55, alpha=0.65, zorder=2)

bp = ax_a.boxplot(
    [df4_asm[b].values * 100.0 for b in bins],
    positions=positions, widths=0.44, showfliers=False, patch_artist=True, zorder=3,
    boxprops=dict(linewidth=0.85, color=C_DARK),
    whiskerprops=dict(linewidth=0.8, color=C_DARK),
    capprops=dict(linewidth=0.8, color=C_DARK),
    medianprops=dict(linewidth=1.6, color=C_DARK),
)
for patch, col in zip(bp['boxes'], bin_colors):
    patch.set_facecolor(col)
    patch.set_alpha(0.28)

ax_a.set_xticks(positions)
ax_a.set_xticklabels(bin_labels)
ax_a.set_xlabel('Conserved PACMAD outgroup species (genes)', labelpad=4)
ax_a.set_ylabel('Cultivated LoF rate per assembly (%)')
ax_a.set_xlim(-0.55, 3.65)
ax_a.set_ylim(-0.2, 15.0)
ax_a.set_yticks([0, 2, 4, 6, 8, 10, 12, 14])
ax_a.yaxis.grid(True, linestyle=':', linewidth=0.5, color='#DDDDDD', zorder=0)

# Bracket comparing 0-2 vs 7 (cleanly above the max 11.5% assembly)
y_br = 12.15
ax_a.plot([0, 0, 3, 3], [y_br - 0.35, y_br, y_br, y_br - 0.35], color=C_DARK, lw=0.85)
ax_a.text(1.5, y_br + 0.25, '3.34× median ratio (101/101 assemblies)\nWilcoxon $p = 2.67\\times10^{-18}$',
          ha='center', va='bottom', fontsize=6.8, color=C_DARK)

# Conserved well-supported callout box cleanly above 5-6 and 7 bins
ax_a.text(
    3.52, 8.9,
    '1,487 well-supported\nevents in 1,083 deeply\nconserved genes',
    ha='right', va='top', fontsize=6.5, color=C_DARK,
    bbox=dict(boxstyle='round,pad=0.3', facecolor='#F5F8FB', edgecolor='#B8C9DA', linewidth=0.65)
)

ax_a.text(-0.20, 1.09, 'a', transform=ax_a.transAxes, fontsize=11.5, fontweight='bold', va='top', ha='left')
ax_a.set_title('Evolutionary constraint across outgroups', fontsize=8.8, fontweight='bold', pad=13, loc='left')

# ══════════════════════════════════════════════════════════════════════════════
# PANEL B — Empirical resequencing confirmation across 62 matched pairs
# ══════════════════════════════════════════════════════════════════════════════
lesion_order = [
    ('all', 'All lesions'),
    ('start_lost', 'Start-loss'),
    ('stop_gained', 'Premature stop'),
    ('exon_deletion', 'Exon deletion'),
    ('frameshift', 'Frameshift'),
    ('splice_site', 'Splice-site'),
    ('insertion_ge50', 'Large insertion (≥50 bp)'),
    ('gene_absent', 'Whole-gene absence'),
]

sub2 = df2[df2['carrier_class'].isin(['single', 'multi', 'ge20'])].copy()
sub2['pct'] = sub2['confirmed_rate'] * 100.0
piv2 = sub2.pivot(index='b_class', columns='carrier_class', values='pct')

y_pos = np.array([8.35, 6.9, 5.9, 4.9, 3.9, 2.9, 1.9, 0.9])
y_labels = [lbl for _, lbl in lesion_order]

for idx, (code, lbl) in enumerate(lesion_order):
    y = y_pos[idx]
    v_s = piv2.loc[code, 'single']
    v_c = piv2.loc[code, 'ge20']
    lw = 1.6 if code == 'all' else 1.1
    ax_b.plot([v_s, v_c], [y, y], color='#CCCCCC', lw=lw, zorder=1)

s_vals = [piv2.loc[c, 'single'] for c, _ in lesion_order]
m_vals = [piv2.loc[c, 'multi'] for c, _ in lesion_order]
c_vals = [piv2.loc[c, 'ge20'] for c, _ in lesion_order]

ax_b.scatter(s_vals, y_pos, s=34, color=C_VERM, marker='o', edgecolor='white', linewidth=0.5,
             label='Single', zorder=3)
ax_b.scatter(m_vals, y_pos, s=36, color=C_BLUE, marker='s', edgecolor='white', linewidth=0.5,
             label='Multi (≥2)', zorder=4)
ax_b.scatter(c_vals, y_pos, s=34, color=C_TEAL, marker='D', edgecolor='white', linewidth=0.5,
             label='Common (≥20)', zorder=5)

ax_b.axhline(7.62, color='#BBBBBB', linestyle='--', linewidth=0.7, zorder=0)
ax_b.axhspan(7.62, 9.05, color='#F8F9FA', zorder=0)

for idx, (code, lbl) in enumerate(lesion_order):
    y = y_pos[idx]
    vs, vm, vc = s_vals[idx], m_vals[idx], c_vals[idx]
    if code == 'all':
        ax_b.text(vs - 2.6, y, f'{vs:.1f}%', ha='right', va='center', fontsize=6.9, fontweight='bold', color=C_VERM)
        ax_b.text(vm - 3.0, y, f'{vm:.1f}%', ha='right', va='center', fontsize=6.9, fontweight='bold', color=C_BLUE)
        ax_b.text(vc + 2.6, y, f'{vc:.1f}%', ha='left', va='center', fontsize=6.9, fontweight='bold', color=C_TEAL)
    else:
        ax_b.text(vs - 2.6, y, f'{vs + 1e-9:.1f}%', ha='right', va='center', fontsize=6.4, color='#9A4200')
        ax_b.text(max(vm, vc) + 2.6, y, f'{vm + 1e-9:.1f}%', ha='left', va='center', fontsize=6.4, color='#004E7C')

ax_b.set_yticks(y_pos)
ax_b.set_yticklabels(y_labels)
ax_b.get_yticklabels()[0].set_fontweight('bold')
ax_b.set_xlim(0, 115)
ax_b.set_xticks([0, 20, 40, 60, 80, 100])
ax_b.set_ylim(0.2, 9.1)
ax_b.set_xlabel('Empirical resequencing confirmation (%)', labelpad=4)
ax_b.xaxis.grid(True, linestyle=':', linewidth=0.5, color='#DDDDDD', zorder=0)

# Clean single-row horizontal legend right above Panel b (zero overlap with data!)
ax_b.legend(loc='lower left', bbox_to_anchor=(-0.02, 0.995), ncol=3, frameon=False,
            handletextpad=0.2, columnspacing=0.85, fontsize=6.7, borderaxespad=0.1)
ax_b.text(113, 7.28, '≥2 asm.', ha='right', va='center', fontsize=6.1, color='#004E7C', style='italic')

ax_b.text(-0.34, 1.09, 'b', transform=ax_b.transAxes, fontsize=11.5, fontweight='bold', va='top', ha='left')
ax_b.set_title('Resequencing confirmation (62 matched pairs)', fontsize=8.8, fontweight='bold', pad=16, loc='left')

# ══════════════════════════════════════════════════════════════════════════════
# PANEL C — Genome-wide LoF burden GWAS (20 traits) vs. Reference-only VCF scan
# ══════════════════════════════════════════════════════════════════════════════
X_UNTEST_CENTER = -1.55
rng_c = np.random.default_rng(7)
untested_mask = df5['p_A'].isna()
df5['x_plot'] = df5['mlogA'].copy()
df5.loc[untested_mask, 'x_plot'] = X_UNTEST_CENTER + rng_c.uniform(-0.48, 0.48, size=untested_mask.sum())

# Deterministic non-overlapping x positions for highlighted untested Tan1 hits
df5.loc[(df5['gene'] == 'Sobic.004G280800') & (df5['trait'] == 'seed_L_NE2025'), 'x_plot'] = X_UNTEST_CENTER - 0.12
df5.loc[(df5['gene'] == 'Sobic.004G280800') & (df5['trait'] == 'seed_PC1_NE2025'), 'x_plot'] = X_UNTEST_CENTER + 0.22

ns_df = df5[df5['set'] == 'ns']
aonly_df = df5[df5['set'] == 'A_only']
both_df = df5[df5['set'] == 'both']
bonly_norm = df5[(df5['set'] == 'B_only') & (~df5['BTx623_LoF'])]
bonly_btx  = df5[(df5['set'] == 'B_only') & (df5['BTx623_LoF'])]

bg_low = ns_df[(ns_df['mlogB'] < 2.2) & (ns_df['mlogA'].fillna(0) < 2.2)]
bg_hi  = ns_df[~ns_df.index.isin(bg_low.index)]
bg_low_sub = bg_low.sample(n=min(3500, len(bg_low)), random_state=11)
bg_plot = pd.concat([bg_low_sub, bg_hi], ignore_index=True)

THR_B = -np.log10(0.05 / 2430.0)   # ~4.69
THR_A = -np.log10(0.05 / 5755.0)   # ~5.06

for ax in (ax_c_top, ax_c_bot):
    ax.axvspan(-2.45, -0.65, color='#F3F4F6', zorder=0)
    ax.axvline(-0.65, color='#999999', linestyle='-', linewidth=0.7, zorder=1)
    ax.yaxis.grid(True, linestyle=':', linewidth=0.5, color='#E4E4E4', zorder=0)
    ax.xaxis.grid(True, linestyle=':', linewidth=0.5, color='#E4E4E4', zorder=0)

    ax.scatter(bg_plot['x_plot'], bg_plot['mlogB'], s=6, color='#C9CED4', alpha=0.35, edgecolors='none', zorder=1, rasterized=True)
    ax.scatter(aonly_df['x_plot'], aonly_df['mlogB'], s=22, color=C_SKY, alpha=0.85,
               edgecolor='#2C5F7C', linewidth=0.45, zorder=3)
    ax.scatter(both_df['x_plot'], both_df['mlogB'], s=30, color=C_BLUE, alpha=0.92,
               edgecolor='white', linewidth=0.5, zorder=4)
    ax.scatter(bonly_norm['x_plot'], bonly_norm['mlogB'], s=34, color=C_VERM, alpha=0.95,
               edgecolor='white', linewidth=0.5, zorder=5)
    ax.scatter(bonly_btx['x_plot'], bonly_btx['mlogB'], s=54, color=C_VERM, marker='D', alpha=0.98,
               edgecolor=C_DARK, linewidth=0.65, zorder=6)

ax_c_bot.plot([0, 16.5], [0, 16.5], color='#888888', linestyle=':', linewidth=0.85, zorder=2)
ax_c_bot.axhline(THR_B, color=C_VERM, linestyle='--', linewidth=0.75, alpha=0.75, zorder=2)
ax_c_bot.axvline(THR_A, color=C_MID, linestyle='--', linewidth=0.75, alpha=0.65, zorder=2)
ax_c_top.axvline(THR_A, color=C_MID, linestyle='--', linewidth=0.75, alpha=0.65, zorder=2)

ax_c_top.set_ylim(33.2, 37.6)
ax_c_top.set_yticks([34, 36])
ax_c_bot.set_ylim(-0.6, 23.2)
ax_c_bot.set_yticks([0, 5, 10, 15, 20])
ax_c_bot.set_xlim(-2.45, 16.6)
ax_c_bot.set_xticks([X_UNTEST_CENTER, 0, 2, 4, 6, 8, 10, 12, 14, 16])
ax_c_bot.set_xticklabels(['Untested\nin ref. VCF', '0', '2', '4', '6', '8', '10', '12', '14', '16'])

ax_c_top.spines['bottom'].set_visible(False)
ax_c_top.tick_params(axis='x', which='both', bottom=False, labelbottom=False)
d = 0.008
ax_c_top.plot((-d, +d), (-3*d, +3*d), transform=ax_c_top.transAxes, color=C_DARK, clip_on=False, lw=0.8)
ax_c_bot.plot((-d, +d), (1 - d, 1 + d), transform=ax_c_bot.transAxes, color=C_DARK, clip_on=False, lw=0.8)

# Clean threshold labels in unobstructed open space
ax_c_bot.text(0.42, THR_B - 0.55, 'Pangenome gene-Bonferroni', ha='left', va='top',
              fontsize=6.4, color=C_VERM, style='italic')
ax_c_bot.text(THR_A + 0.18, 0.35, 'Ref. VCF\nBonf.', ha='left', va='bottom',
              fontsize=6.3, color=C_MID, style='italic')
ax_c_bot.text(15.2, 15.85, '$y = x$', ha='left', va='bottom', fontsize=6.6, color='#666666', style='italic')

# ── Spotlights with clean non-overlapping leader arrows ───────────────────────
def get_pt(gene, trait):
    r = df5[(df5['gene'] == gene) & (df5['trait'] == trait)].iloc[0]
    return float(r['x_plot']), float(r['mlogB'])

# 1. Y1 (top axis)
xy_y1 = get_pt('Sobic.001G398100', 'seed_PC1_NE2025')
ax_c_top.annotate(
    '$\\mathbfit{Y1}$ (disrupted BTx623 remnant; seed PC1, $L^*$, $a^*$ 2025)\n'
    'Pangenome $p = 1.8\\times10^{-36}$ vs. ref. VCF $p = 0.04$',
    xy=xy_y1, xytext=(2.6, 35.4),
    fontsize=6.9, color=C_DARK, va='center', ha='left',
    arrowprops=dict(arrowstyle='->', color=C_DARK, lw=0.75, connectionstyle='arc3,rad=-0.08'),
    bbox=dict(boxstyle='round,pad=0.22', facecolor='#FFF7F2', edgecolor=C_VERM, lw=0.65)
)

# 2. Y1 2021 cluster
xy_y1_21 = get_pt('Sobic.001G398100', 'seed_a_NE2021')
ax_c_bot.annotate(
    '$\\it{Y1}$ (2021 color,\n$p = 4.4\\times10^{-22}$)',
    xy=xy_y1_21, xytext=(2.0, 20.4),
    fontsize=6.6, color=C_DARK, va='center', ha='left',
    arrowprops=dict(arrowstyle='->', color='#666666', lw=0.65, connectionstyle='arc3,rad=0.05')
)

# 3. Tan1 (untested in ref VCF)
xy_tan1 = get_pt('Sobic.004G280800', 'seed_L_NE2025')
ax_c_bot.annotate(
    '$\\mathbfit{Tan1}$ (seed $L^*$ 2025,\n$p = 6.4\\times10^{-11}$; BTx623 LoF)',
    xy=xy_tan1, xytext=(0.45, 14.3),
    fontsize=6.7, color=C_DARK, va='center', ha='left',
    arrowprops=dict(arrowstyle='->', color=C_DARK, lw=0.7, connectionstyle='arc3,rad=-0.12')
)

# 4. SbLAC14 (seed a* 2025)
xy_lac = get_pt('Sobic.004G236000', 'seed_a_NE2025')
ax_c_bot.annotate(
    '$\\mathbfit{SbLAC14}$ (seed $a^*$ 2025,\n$p = 7.0\\times10^{-13}$ vs. $4.0\\times10^{-7}$)',
    xy=xy_lac, xytext=(8.6, 13.7),
    fontsize=6.7, color=C_DARK, va='center', ha='left',
    arrowprops=dict(arrowstyle='->', color=C_BLUE, lw=0.7, connectionstyle='arc3,rad=0.14')
)

# 5. Non-color #1: Sobic.009G254600 (Flowering time 2021)
xy_ft1 = get_pt('Sobic.009G254600', 'FT_NE2021')
ax_c_bot.annotate(
    'Sobic.009G254600 ($\\alpha/\\beta$-hydrolase)\nFlowering time 2021 ($p = 7.2\\times10^{-20}$)',
    xy=xy_ft1, xytext=(7.2, 20.6),
    fontsize=6.6, color=C_DARK, va='center', ha='left',
    arrowprops=dict(arrowstyle='->', color=C_BLUE, lw=0.7, connectionstyle='arc3,rad=-0.08')
)

# 6. Non-color #2: Sobic.009G250000 (Flowering time 2021, missed by VCF)
xy_ft2 = get_pt('Sobic.009G250000', 'FT_NE2021')
ax_c_bot.annotate(
    'Sobic.009G250000 (bHLH TF)\nFlowering time 2021 ($p = 3.6\\times10^{-12}$)',
    xy=xy_ft2, xytext=(5.55, 17.0),
    fontsize=6.6, color=C_DARK, va='center', ha='left',
    arrowprops=dict(arrowstyle='->', color=C_VERM, lw=0.7, connectionstyle='arc3,rad=-0.10')
)

# 7. Non-color #3: Sobic.001G341700 (AT1/GS3, Seed length 2025, missed by VCF)
xy_at1 = get_pt('Sobic.001G341700', 'seed_length_NE2025')
ax_c_bot.annotate(
    'Sobic.001G341700 ($\\it{AT1/GS3}$)\nSeed length 2025 ($p = 6.8\\times10^{-8}$)',
    xy=xy_at1, xytext=(0.70, 9.2),
    fontsize=6.6, color=C_DARK, va='center', ha='left',
    arrowprops=dict(arrowstyle='->', color=C_VERM, lw=0.7, connectionstyle='arc3,rad=-0.12')
)

# Legend in lower-right open space below y = x diagonal
legend_handles = [
    Line2D([0], [0], marker='o', color='w', markerfacecolor=C_VERM, markersize=5.6,
           label='Pangenome-only hit (50 hits; 24 genes missed by ref. VCF)'),
    Line2D([0], [0], marker='D', color='w', markerfacecolor=C_VERM, markeredgecolor=C_DARK,
           markeredgewidth=0.65, markersize=5.6, label='Disrupted BTx623 remnant (4 of 24 missed genes)'),
    Line2D([0], [0], marker='o', color='w', markerfacecolor=C_BLUE, markersize=5.6,
           label='Significant in both scans (20 hits; 70 pangenome hits total)'),
    Line2D([0], [0], marker='o', color='w', markerfacecolor=C_SKY, markeredgecolor='#2C5F7C',
           markeredgewidth=0.45, markersize=5.0, label='Ref.-VCF-only hit (tested in pangenome)'),
]
ax_c_bot.legend(handles=legend_handles, loc='lower right', frameon=True, facecolor='white',
                edgecolor='#CCCCCC', framealpha=0.96, fontsize=6.4, handletextpad=0.35,
                borderpad=0.38, labelspacing=0.30, bbox_to_anchor=(0.995, 0.02))

ax_c_bot.set_xlabel('Reference-only VCF coding burden ($-\\log_{10} p$)', labelpad=4)
fig.text(0.018, 0.285, 'Pangenome LoF burden ($-\\log_{10} p$)', va='center', ha='center',
         rotation='vertical', fontsize=8.5)

ax_c_top.text(-0.082, 1.25, 'c', transform=ax_c_top.transAxes, fontsize=11.5, fontweight='bold', va='top', ha='left')
ax_c_top.set_title('Genome-wide LoF burden GWAS across 20 traits vs. reference-only VCF scan',
                   fontsize=8.8, fontweight='bold', pad=7, loc='left')

os.makedirs(os.path.dirname(OUT_PDF), exist_ok=True)
fig.savefig(OUT_PDF, dpi=300)
plt.close(fig)
print('Saved:', OUT_PDF)
