#!/usr/bin/env python3
"""Summary tables for item 6 (LoF vs own-gene leaf expression, v3.8 census).
Writes results/summary_*.tsv and prints them."""
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats

from pathlib import Path
_HERE = Path(__file__).resolve().parent
_REPO_ROOT = _HERE.parents[2]
for _p in (str(_REPO_ROOT), str(_HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)
from paths import data_path
import lmmx

O = str(data_path('v5_downstream', 'lof_census_results', 'item6_expression'))
pd.set_option('display.width', 250)
pd.set_option('display.max_columns', 30)

R = pd.read_csv(f'{O}/results/lesion_tests.tsv', sep='\t', low_memory=False)
G = pd.read_csv(f'{O}/results/gene_tests.tsv', sep='\t', low_memory=False)
C = pd.read_csv(f'{O}/results/control_tests.tsv', sep='\t')
N = pd.read_csv(f'{O}/results/trans_null_tests.tsv', sep='\t')
LQ = pd.read_csv(f'{O}/results/local_eqtl_vs_lof.tsv', sep='\t')

T = R[R.status == 'tested'].copy()
TG = G[G.status == 'tested'].copy()
PC = float(T.p[T.q < 0.05].max()) if (T.q < 0.05).any() else np.nan
out = {}


def rate(d, q='q', b='beta'):
    fin = d[q].notna() & d[b].notna()
    s = fin & (d[q] < 0.05)
    n_est = int(fin.sum())
    denom = max(n_est, 1)
    return pd.Series(dict(
        n=len(d), n_estimable=n_est, n_genes=d.gene.nunique(), sig=int(s.sum()),
        frac_sig=s.sum() / denom, frac_down=(s & (d[b] < 0)).sum() / denom,
        frac_up=(s & (d[b] > 0)).sum() / denom,
        median_log2fc_all=d.loc[fin, b].median() if n_est else np.nan,
        median_log2fc_sig_down=d.loc[s & (d[b] < 0), b].median() if (s & (d[b] < 0)).any() else np.nan,
    ))


# ---------- 0. counts ----------
lo = pd.read_csv(f'{O}/results/line_overlap.tsv', sep='\t')
c0 = pd.DataFrame([
    ('SG2021 leaf genotypes', len(lo)),
    ('matched to 916 panel (exact)', int((lo.match == 'exact').sum())),
    ('matched via SD2 alias', int((lo.match == 'SD2_alias').sum())),
    ('unmatched', int((lo.match == 'none').sum())),
    ('lesion rows with v5.1 gene', len(R)),
    ('lesions gene_not_in_tpm', int((R.status == 'gene_not_in_tpm').sum())),
    ('lesions too few carriers/REF (<5)', int((R.status == 'too_few').sum())),
    ('lesions not expressed (median REF TPM<1)', int((R.status == 'not_expressed').sum())),
    ('lesions tested', len(T)),
    ('genes with >=1 tested lesion', T.gene.nunique()),
    ('gene-level units tested', len(TG)),
    ('nominal p at lesion BH 0.05', PC),
], columns=['item', 'value'])
out['counts'] = c0

# ---------- 1. headline ----------
h = []
for nm, d, q, b in [
    ('lesion primary lmm_e10', T, 'q', 'beta'),
    ('lesion lmm_e0 (no ePCs)', T, 'q_e0', 'beta_e0'),
    ('lesion lmm_e10 rankINT', T, 'q_int', 'beta_int'),
    ('gene pooled lmm_e10', TG, 'q', 'beta'),
    ('gene pooled lmm_e0', TG, 'q_e0', 'beta_e0'),
    ('gene pooled rankINT', TG, 'q_int', 'beta_int'),
]:
    h.append(rate(d, q, b).rename(nm))
gs = T.groupby('gene').apply(lambda d: pd.Series(dict(
    any_sig=(d.q < 0.05).any(),
    any_down=((d.q < 0.05) & (d.beta < 0)).any(),
    any_up=((d.q < 0.05) & (d.beta > 0)).any(),
)))
H = pd.DataFrame(h)
out['headline'] = H
out['headline_genes_any_lesion'] = pd.DataFrame([dict(
    genes=len(gs), any_sig=gs.any_sig.mean(), any_down=gs.any_down.mean(), any_up=gs.any_up.mean(),
)])

eff = []
for thr in (0, 0.5, 1):
    s = (T.q < 0.05) & (T.beta.abs() >= thr)
    eff.append(dict(
        min_abs_log2fc=thr, frac_sig=s.mean(),
        frac_down=(s & (T.beta < 0)).mean(), frac_up=(s & (T.beta > 0)).mean(),
    ))
out['headline_by_effect_threshold'] = pd.DataFrame(eff)

# ---------- 2. breakdowns ----------
T['af_bin'] = pd.cut(T.panel_carrier_freq, [0, .02, .05, .1, .2, .5, 1.0001], right=False)
T['hp_class'] = np.select(
    [T.hp_panel_supported_this_lesion == 1, T.homopolymer_indel == 1],
    ['homopolymer_rescued_panel_supported', 'homopolymer_indel_other'],
    'not_homopolymer',
)
T['flag_class'] = np.select(
    [(T.lesion_type == 'gene_absent') & (T.rows_rare_absence > 0), T.lesion_type == 'gene_absent',
     (T.lesion_type == 'insertion_ge50') & (T.rows_insertion_full_length_orf > 0), T.lesion_type == 'insertion_ge50'],
    ['gene_absent_rare', 'gene_absent_other', 'insertion_ge50_full_length_orf', 'insertion_ge50_other'],
    'other_LoF',
)
T['btx623_state'] = np.select(
    [T.BTx623_assembly_call == 1, T.BTx623_assembly_call == 0],
    ['BTx623_carries_LoF', 'BTx623_REF'],
    'BTx623_NA',
)
T['nmd_simple'] = np.where(T.lesion_type.isin(['stop_gained', 'frameshift']), T.nmd_call, 'other_type')
T['position'] = np.select([T.terminal_5pct == 1, T.terminal_5pct == 0], ['terminal_5pct', 'internal'], 'gene_absent')

for col in ['lesion_type', 'nmd_simple', 'af_bin', 'hp_class', 'flag_class', 'btx623_state', 'call_scope', 'position']:
    out[f'by_{col}'] = T.groupby(col, observed=True).apply(rate)

# NMD x type
nm = T[T.lesion_type.isin(['stop_gained', 'frameshift']) & T.nmd_call.isin(['NMD', 'escape_last_exon_or_50nt', 'single_exon'])]
out['by_type_x_nmd'] = nm.groupby(['lesion_type', 'nmd_call']).apply(rate)
a = nm[nm.nmd_call == 'NMD']
b = nm[nm.nmd_call != 'NMD']
dn = lambda d: ((d.q < 0.05) & (d.beta < 0))
ft = stats.fisher_exact([[int(dn(a).sum()), int((~dn(a)).sum())], [int(dn(b).sum()), int((~dn(b)).sum())]])
mw = stats.mannwhitneyu(a.beta.dropna(), b.beta.dropna()) if len(a) and len(b) else None

logit_or, logit_p, logit_status = np.nan, np.nan, 'ok'
try:
    import statsmodels.formula.api as smf
    nm2 = nm.assign(
        is_stop=(nm.lesion_type == 'stop_gained').astype(int),
        dec=dn(nm).astype(int),
        nmd=(nm.nmd_call == 'NMD').astype(int),
        laf=np.log10(nm.panel_carrier_freq.clip(1e-3)),
    ).dropna(subset=['dec', 'nmd', 'laf', 'is_stop'])
    lg = smf.logit('dec ~ nmd + laf + is_stop', nm2).fit(disp=0)
    logit_or = float(np.exp(lg.params['nmd']))
    logit_p = float(lg.pvalues['nmd'])
except Exception as exc:
    logit_status = f'failed:{type(exc).__name__}'

out['nmd_test'] = pd.DataFrame([dict(
    test='decreased NMD vs non-NMD (escape+single exon), stop_gained+frameshift',
    n_nmd=len(a), n_non=len(b), frac_dec_nmd=dn(a).mean(), frac_dec_non=dn(b).mean(),
    fisher_OR=ft[0], fisher_p=ft[1], median_beta_nmd=a.beta.median(), median_beta_non=b.beta.median(),
    mwu_p_beta=mw.pvalue if mw is not None else np.nan,
    logit_OR_nmd_adj_af_type=logit_or, logit_p=logit_p, logit_status=logit_status,
)])

ga = T[T.lesion_type == 'gene_absent']
out['gene_absent_detail'] = ga[[
    'lesion_id', 'gene', 'flag_class', 'n_carrier', 'n_ref',
    'median_tpm_ref', 'median_tpm_carrier', 'frac_carrier_tpm0', 'beta', 'p', 'q',
]].sort_values('flag_class')

# ---------- 3. null comparison (clearly contrasting LoF vs intragenic / low-LD cis controls & trans null) ----------
C = C.merge(T[['lesion_id', 'lesion_type', 'p', 'q', 'beta']].rename(
    columns={'p': 'lof_p', 'q': 'lof_q', 'beta': 'lof_beta'}), on='lesion_id')
C['sig'] = C.p <= PC
C['q_ctrl'] = lmmx.bh(C.p.values)
C['r2_bin'] = pd.cut(C.r2_with_lesion, [0.0, 0.1, 0.5, 0.8], right=False, include_lowest=True)
Tc = T[T.lesion_id.isin(C.lesion_id)]
per = C.groupby('lesion_id').agg(
    ctrl_rate=('sig', 'mean'),
    ctrl_med_abs_beta=('beta', lambda x: x.abs().median()),
    ctrl_min_p=('p', 'min'),
)
pp = Tc.set_index('lesion_id').join(per)
w_stat = stats.wilcoxon(pp.beta.abs(), pp.ctrl_med_abs_beta) if len(pp) else None


def null_row(label, df, p_col='p', b_col='beta', q_col=None, extra=None):
    fin = df[p_col].notna() & df[b_col].notna()
    d = df[fin]
    sig = d[p_col] <= PC
    rec = dict(
        set=label, n=len(df), n_estimable=len(d),
        frac_sig=sig.mean() if len(d) else np.nan,
        frac_down=(sig & (d[b_col] < 0)).mean() if len(d) else np.nan,
        frac_up=(sig & (d[b_col] > 0)).mean() if len(d) else np.nan,
        median_abs_log2fc=d[b_col].abs().median() if len(d) else np.nan,
        frac_sig_ownBH=(d[q_col] < 0.05).mean() if q_col and len(d) else np.nan,
        paired_wilcoxon_p=np.nan,
    )
    if extra:
        rec.update(extra)
    return rec


C_intra = C[C.cls.isin(['intronic', 'utr', 'synonymous'])]
C_intra_lowld = C_intra[C_intra.r2_with_lesion < 0.1]
C_lowld = C[C.r2_with_lesion < 0.1]

nul = [
    null_row('LoF lesions (all tested)', T, q_col='q'),
    null_row('LoF lesions with >=1 control', Tc, q_col='q',
             extra=dict(paired_wilcoxon_p=w_stat.pvalue if w_stat is not None else np.nan)),
    null_row('matched cis controls (all)', C, q_col='q_ctrl'),
    null_row('matched cis controls (intragenic: intronic+utr+synonymous)', C_intra),
    null_row('matched cis controls (intragenic, r2 < 0.1)', C_intra_lowld),
    null_row('matched cis controls (all, r2 < 0.1)', C_lowld),
]
for k, d in C.groupby('cls'):
    nul.append(null_row(f'controls {k}', d))
for k, d in C.groupby('r2_bin', observed=True):
    nul.append(null_row(f'controls r2 with LoF {k}', d))
nul.append(dict(
    set='lesion-weighted mean matched control rate', n=len(pp), n_estimable=len(pp),
    frac_sig=float(pp.ctrl_rate.mean()) if len(pp) else np.nan,
    frac_down=np.nan, frac_up=np.nan,
    median_abs_log2fc=float(pp.ctrl_med_abs_beta.median()) if len(pp) else np.nan,
    frac_sig_ownBH=np.nan,
    paired_wilcoxon_p=w_stat.pvalue if w_stat is not None else np.nan,
))
nul.append(null_row('trans null (other-chromosome lesion, focal-gene LOCO)', N))
NU = pd.DataFrame(nul)
out['null_comparison'] = NU

bt = []
for k, d in Tc.groupby('lesion_type'):
    cc = C[C.lesion_type == k]
    bt.append(dict(
        lesion_type=k, n_lof=len(d), lof_frac_sig=(d.p <= PC).mean(),
        lof_frac_down=((d.p <= PC) & (d.beta < 0)).mean(),
        lof_med_abs=d.beta.abs().median(), n_ctrl=len(cc), ctrl_frac_sig=cc.sig.mean(),
        ctrl_frac_sig_r2lt0p1=cc[cc.r2_with_lesion < 0.1].sig.mean(),
        ctrl_med_abs=cc.beta.abs().median(),
    ))
out['null_by_type'] = pd.DataFrame(bt)

mg = []
for thr in (0.5, 1, 2):
    mg.append(dict(
        min_abs_log2fc=thr,
        lof_frac=((Tc.p <= PC) & (Tc.beta.abs() >= thr)).mean(),
        lof_frac_down=((Tc.p <= PC) & (Tc.beta <= -thr)).mean(),
        ctrl_frac=(C.sig & (C.beta.abs() >= thr)).mean(),
        ctrl_lowld_frac=(C_lowld.sig & (C_lowld.beta.abs() >= thr)).mean(),
        trans_null_frac=((N.p <= PC) & (N.beta.abs() >= thr)).mean(),
    ))
out['null_by_magnitude'] = pd.DataFrame(mg)

# ---------- 4. local eQTL (explicitly separating proxies from explained) ----------
LQ = LQ.merge(T[['lesion_id', 'lesion_type', 'beta', 'p']], on='lesion_id')
if 'class2' not in LQ.columns:
    LQ['class2'] = np.where(
        LQ['class'] == 'lof_is_top', 'lof_is_top',
        np.where(LQ.r2_best_lof >= 0.8, 'top_variant_is_LoF_proxy(r2>=0.8)', LQ['class']),
    )

lq_tbl = LQ.groupby('class2').apply(lambda d: pd.Series(dict(
    n=len(d),
    frac_of_sig=len(d) / max(len(LQ), 1),
    frac_of_tested=len(d) / max(len(T), 1),
    frac_lof_down=(d.beta < 0).mean(),
    median_r2_best_lof=d.r2_best_lof.median(),
    median_beta=d.beta.median(),
    median_beta_given_best=d.lof_beta_given_best.median(),
)))
# Explicit rollup separating proxy-supported/independent from genuinely explained by a non-proxy local eQTL
not_exp_mask = LQ.class2.isin(['lof_is_top', 'top_variant_is_LoF_proxy(r2>=0.8)', 'stronger_eqtl_lof_independent'])
exp_mask = LQ.class2 == 'stronger_eqtl_lof_explained'
unres_mask = ~(not_exp_mask | exp_mask)
rollup_rows = []
for lbl, mask in [
    ('not_explained_by_stronger_local_eqtl (top + proxy + independent)', not_exp_mask),
    ('explained_by_stronger_nonproxy_local_eqtl', exp_mask),
    ('unresolved_or_no_local_variants', unres_mask),
]:
    d = LQ[mask]
    rollup_rows.append(dict(
        group=lbl, n=len(d),
        frac_of_sig=len(d) / max(len(LQ), 1),
        frac_of_tested=len(d) / max(len(T), 1),
        frac_lof_down=(d.beta < 0).mean() if len(d) else np.nan,
        median_r2_best_lof=d.r2_best_lof.median() if len(d) else np.nan,
    ))
out['local_eqtl'] = lq_tbl
out['local_eqtl_rollup'] = pd.DataFrame(rollup_rows)
out['local_eqtl_by_type'] = pd.crosstab(LQ.lesion_type, LQ.class2, normalize='index').round(3).assign(
    n=LQ.lesion_type.value_counts())

# ---------- 5. sanity: known genes ----------
KG = {'Sobic.001G398100': 'Y1', 'Sobic.004G280800': 'Tan1', 'Sobic.002G076600': 'Tan2', 'Sobic.004G236000': 'SbLAC14'}
ez = np.load(f'{O}/data/expr.npz', allow_pickle=True)
gl = list(ez['genes'].astype(str))
T_expr = ez['T']
kk = []
for g, nmg in KG.items():
    mt = float(np.median(T_expr[:, gl.index(g)])) if g in gl else np.nan
    sub = R[R.gene == g]
    if len(sub) == 0:
        kk.append(dict(gene=g, name=nmg, median_tpm_all_lines=mt, lesion_id='(no lesion row)'))
    for _, r in sub.iterrows():
        kk.append(dict(
            gene=g, name=nmg, median_tpm_all_lines=mt, lesion_id=r.lesion_id, lesion_type=r.lesion_type,
            status=r.status, n_carrier=r.n_carrier, n_ref=r.n_ref, median_tpm_ref=r.median_tpm_ref,
            median_tpm_carrier=r.median_tpm_carrier, beta=r.beta, p=r.p, q=r.q,
        ))
    gg = G[G.gene == g]
    for _, r in gg.iterrows():
        kk.append(dict(
            gene=g, name=nmg, median_tpm_all_lines=mt, lesion_id='GENE_POOLED', lesion_type=r.lesion_types,
            status=r.status, n_carrier=r.n_carrier, n_ref=r.n_ref, median_tpm_ref=r.median_tpm_ref,
            median_tpm_carrier=r.median_tpm_carrier, beta=r.beta, p=r.p, q=r.q,
        ))
out['known_genes'] = pd.DataFrame(kk)

for k, v in out.items():
    v.to_csv(f'{O}/results/summary_{k}.tsv', sep='\t', float_format='%.4g')
    print(f'\n=== {k} ===\n{v.to_string(float_format=lambda x: f"{x:.3g}")}')

# ---------- 6. extra tests ----------
ex = []
for lt in ['stop_gained', 'frameshift']:
    d = T[(T.lesion_type == lt) & T.nmd_call.isin(['NMD', 'escape_last_exon_or_50nt'])]
    a = d[d.nmd_call == 'NMD']
    b = d[d.nmd_call != 'NMD']
    for nmx, f in [('sig_down', lambda z: (z.q < 0.05) & (z.beta < 0)),
                   ('sig_down_ge1log2', lambda z: (z.q < 0.05) & (z.beta <= -1))]:
        o = stats.fisher_exact([[int(f(a).sum()), int((~f(a)).sum())], [int(f(b).sum()), int((~f(b)).sum())]])
        ex.append(dict(test=f'{lt}: NMD vs escape (multi-exon), {nmx}', n_nmd=len(a), n_escape=len(b),
                       frac_nmd=f(a).mean(), frac_escape=f(b).mean(), OR=o[0], p=o[1]))

ra = T[T.flag_class == 'gene_absent_rare']
oa = T[T.flag_class == 'gene_absent_other']
ol = T[T.flag_class == 'other_LoF']
f_dn = lambda z: (z.q < 0.05) & (z.beta < 0)
for nmx, x1, x2 in [
    ('rare absence vs other absence', ra, oa),
    ('rare absence vs other LoF classes', ra, ol),
    ('insertion_ge50 full-length ORF vs other insertion_ge50',
     T[T.flag_class == 'insertion_ge50_full_length_orf'], T[T.flag_class == 'insertion_ge50_other']),
    ('insertion_ge50 full-length ORF vs other LoF classes',
     T[T.flag_class == 'insertion_ge50_full_length_orf'], ol),
    ('homopolymer rescued vs not homopolymer',
     T[T.hp_class == 'homopolymer_rescued_panel_supported'], T[T.hp_class == 'not_homopolymer']),
    ('BTx623 carries LoF vs BTx623 REF',
     T[T.btx623_state == 'BTx623_carries_LoF'], T[T.btx623_state == 'BTx623_REF']),
]:
    o = stats.fisher_exact([[int(f_dn(x1).sum()), int((~f_dn(x1)).sum())],
                            [int(f_dn(x2).sum()), int((~f_dn(x2)).sum())]])
    ex.append(dict(test=f'{nmx}: sig_down', n_nmd=len(x1), n_escape=len(x2),
                   frac_nmd=f_dn(x1).mean(), frac_escape=f_dn(x2).mean(), OR=o[0], p=o[1]))

EX = pd.DataFrame(ex).rename(columns={
    'n_nmd': 'n_group1', 'n_escape': 'n_group2', 'frac_nmd': 'frac_group1', 'frac_escape': 'frac_group2',
})
EX = pd.concat([EX, pd.DataFrame([
    dict(test='tested lesions significant AND not explained by a stronger local eQTL',
         n_group1=len(T), frac_group1=not_exp_mask.sum() / max(len(T), 1)),
    dict(test='... of which decreased',
         n_group1=len(T), frac_group1=(not_exp_mask & (LQ.beta < 0)).sum() / max(len(T), 1)),
])], ignore_index=True)
EX.to_csv(f'{O}/results/summary_extra_tests.tsv', sep='\t', index=False, float_format='%.4g')
print('\n=== extra_tests ===\n' + EX.to_string(float_format=lambda x: f'{x:.3g}'))
