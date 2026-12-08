#!/usr/bin/env python3
"""Local summary of the trans-expression outputs (results/scan, results/split, results/setperm; SG2021 field leaf only).
Tier 1 fixes (2026-12-07):
  - Explicitly separates strictly inter-chromosomal trans hits (chr != locus_chr) from same-chromosome
    outside-5 Mb hits (chr == locus_chr, |midpoint - locus_pos| > 5 Mb, which are unprotected by LOCO kinship),
    while retaining all legacy columns and rows for verifier/figure compatibility.
  - Explicitly exposes ePC_max_abs_r_index (1-based) and signed ePC10_r_with_predictor (highlighting strong
    ePC10 correlation with chr1:67.95 and chr8:64.44 predictors).
  - Efficiency improvements: loads SG2021_leaf expression once (slicing hit columns before float64 conversion),
    reuses loaded scan DataFrames for earlier-analysis comparisons, computes QQ CIs only at plotted ranks,
    and validates 1-to-1 merges on (analysis, gene).
Writes:
  results/summary_by_analysis.tsv       scan, sensitivity, inter-chromosomal vs same-chr (>5 Mb) counts & ePC10 r
  results/trans_hits.tsv                primary trans hits (BH q < 0.05) with interchromosomal & same_chr annotations
  results/focal_genes.tsv               locus (cis) candidate genes per analysis
  results/set_tests.tsv                 curated-set permutation tests (all models/schemes)
  results/consistency_with_earlier.tsv  comparison with earlier ad hoc per-locus SG2021 analyses
and figure data tables under figures/<fig>/."""
import os, sys, json, glob
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

_HERE = Path(__file__).resolve().parent
_REPO_ROOT = _HERE.parents[2]
for _p in (str(_REPO_ROOT), str(_HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)
from paths import data_path
import transexpr_lib as T

W = T.W
CF = str(data_path('candidate_followup'))
cfg = json.load(open(f'{W}/config/loci.json'))
AN = [a['id'] for a in cfg['analyses']]
LAB = {a['id']: a['label'] for a in cfg['analyses']}
P = 'lmm_e10'

# Load expression archive once (reused for ePC5 sensitivity on hit genes without re-reading full 659 x 17,883 matrix)
E_LEAF = T.load_ds('SG2021_leaf')
E_GENES = pd.Index(E_LEAF['genes'])
E_LINES = pd.Index(E_LEAF['lines'].astype(str))
SCAN_CACHE = {}

summ, hits, focal, sets, qq, manh, splits = [], [], [], [], [], [], []
for a in cfg['analyses']:
    aid = a['id']
    locus_chr = int(a['chr'])
    locus_pos = int(a['pos'])
    log = json.load(open(f'{W}/results/scan/{aid}.log.json'))
    row = dict(
        analysis=aid, locus=a['locus'], locus_chr=locus_chr, locus_pos=locus_pos, label=a['label'],
        n=log['n'], n_class0=log['n_ref_or_WT'], n_het=log['n_het'], n_class1=log['n_alt_or_LoF'],
        genes_tested=log['genes_tested'], status=log['status'],
    )
    if log['status'] != 'ok':
        summ.append(row)
        continue
    d = pd.read_csv(f'{W}/results/scan/{aid}.tsv.gz', sep='\t', index_col=0)
    SCAN_CACHE[aid] = d
    t = d[d.pass_filter & ~d.cis]
    for m in ['lmm_e10', 'lmm_e0', 'lmm_e10_int', 'ols_pc5']:
        row[f'lambda_{m}'] = log[f'lambda_{m}']
        row[f'cisFDR_{m}'] = log[f'nFDR05_cis_{m}']
        row[f'transFDR_{m}'] = log[f'nFDR05_trans_{m}']

    pq = pd.read_csv(f'{W}/results/setperm/{aid}_permq_top500.tsv', sep='\t')
    pq = pq[(pq.model == P) & (pq.scheme == 'free')].set_index('gene')
    cal = pd.read_csv(f'{W}/results/setperm/{aid}_calib.tsv', sep='\t').set_index(['model', 'scheme'])
    row['empirical_FDR_at_BH05_primary'] = cal.loc[(P, 'free'), 'empirical_FDR']
    row['mean_null_hits_at_BH05_primary'] = cal.loc[(P, 'free'), 'mean_null_hits']
    row['emmax_vs_reml_r'] = cal.loc[(P, 'free'), 'r_z_emmax_vs_reml']

    h = t[t[f'q_{P}'] < 0.05].copy()
    h['q_perm'] = pq.q_perm.reindex(h.index).values
    h['primary_trans_hit'] = True
    h['permutation_calibrated_trans_hit'] = h['q_perm'].lt(0.05).fillna(False)

    # Geographic partition of outside-5 Mb hits: strictly inter-chromosomal vs same-chromosome (>5 Mb, unprotected by LOCO)
    h['locus_chr'] = locus_chr
    h['locus_pos'] = locus_pos
    chr_num = pd.to_numeric(h['chr'], errors='coerce')
    h['same_chr'] = chr_num.eq(locus_chr)
    h['interchromosomal_trans'] = chr_num.notna() & chr_num.ne(locus_chr)
    h['dist_from_locus_bp'] = h['dist_to_locus_bp'] if 'dist_to_locus_bp' in h.columns else np.where(
        h['same_chr'], np.abs(h['start'] - locus_pos), np.nan
    )
    h['interchromosomal_primary_hit'] = h['primary_trans_hit'] & h['interchromosomal_trans']
    h['interchromosomal_perm_cal_hit'] = h['permutation_calibrated_trans_hit'] & h['interchromosomal_trans']

    h['beta_lmm_e5'] = np.nan
    h['p_lmm_e5'] = np.nan
    if len(h):
        lines, predictor, _, covariates, _ = T.design(aid, 'SG2021_leaf', 5)
        indices = E_GENES.get_indexer(h.index)
        line_ix = E_LINES.get_indexer(lines)
        if (indices < 0).any() or (line_ix < 0).any() or len(lines) != log['n']:
            raise ValueError(f'{aid}: prepared data do not match the existing scan')
        kinship = T.kinship(aid, lines)
        expr_sub = E_LEAF['Y'][np.ix_(line_ix, indices)].astype(np.float64)
        beta, _, pvalue, _ = T.lmm(expr_sub, predictor, covariates, kinship)
        h['beta_lmm_e5'] = beta
        h['p_lmm_e5'] = pvalue

    h['p_fwer_minp'] = pq.p_fwer_minp.reindex(h.index).values
    h['robust_INT_q05'] = h['q_lmm_e10_int'] < 0.05
    h['same_sign_p05_noePC'] = (np.sign(h.beta_lmm_e0) == np.sign(h[f'beta_{P}'])) & (h.p_lmm_e0 < 0.05)

    row['trans_hits_primary'] = len(h)
    row['trans_hits_primary_interchr'] = int(h['interchromosomal_primary_hit'].sum())
    row['trans_hits_primary_same_chr_gt5Mb'] = int(h['same_chr'].sum())
    row['trans_hits_permutation_calibrated'] = int(h['permutation_calibrated_trans_hit'].sum())
    row['trans_hits_perm_cal_interchr'] = int(h['interchromosomal_perm_cal_hit'].sum())
    row['trans_hits_perm_cal_same_chr_gt5Mb'] = int((h['permutation_calibrated_trans_hit'] & h['same_chr']).sum())
    row['transFDR_primary_and_INT'] = int(h.robust_INT_q05.sum())
    row['trans_qperm05'] = int((pq.loc[[g for g in pq.index if g in t.index], 'q_perm'] < 0.05).sum())
    row['trans_fwer05'] = int((pq.loc[[g for g in pq.index if g in t.index], 'p_fwer_minp'] < 0.05).sum())

    sr = pd.read_csv(f'{W}/results/split/{aid}_splits.tsv', sep='\t')
    for c in ['trans_FDR_hits_A', 'hitsA_same_sign_B', 'hitsA_same_sign_p05_B', 'top200A_same_sign_B',
              'top200A_same_sign_p05_B', 'baseline_same_sign_all_trans', 'binom_p_top200']:
        row[f'split_{c}_mean'] = sr[c].mean()
    row['split_top200_same_sign_min'] = sr.top200A_same_sign_B.min()
    row['split_top200_same_sign_max'] = sr.top200A_same_sign_B.max()
    row['median_se_log2'] = log['median_se_primary']
    row['mde_log2_80pct_bonferroni'] = log['mde_log2_80pct_bonferroni']

    epc_r = np.asarray(log['ePC_r_with_predictor'], dtype=float)
    fin_epc = np.flatnonzero(np.isfinite(epc_r))
    if len(fin_epc):
        top_epc_i = int(fin_epc[np.argmax(np.abs(epc_r[fin_epc]))])
        row['ePC_max_abs_r_with_predictor'] = float(abs(epc_r[top_epc_i]))
        row['ePC_max_abs_r_index'] = top_epc_i + 1
    else:
        row['ePC_max_abs_r_with_predictor'] = np.nan
        row['ePC_max_abs_r_index'] = pd.NA
    row['ePC10_r_with_predictor'] = float(epc_r[9]) if len(epc_r) >= 10 and np.isfinite(epc_r[9]) else np.nan
    summ.append(row)

    if 'split_same_sign_frac' not in h:
        h['split_same_sign_frac'] = np.nan
        h['split_both_p05_frac'] = np.nan
    h.insert(0, 'analysis', aid)
    hits.append(h[[
        'analysis', 'preferred_name', 'function', 'chr', 'start', 'locus_chr', 'locus_pos',
        'same_chr', 'dist_from_locus_bp', 'interchromosomal_trans',
        'mean_tpm', 'mean_log2_class0', 'mean_log2_class1',
        f'beta_{P}', f'se_{P}', f'ci95_lo_{P}', f'ci95_hi_{P}', f'p_{P}', f'q_{P}', 'q_perm', 'p_fwer_minp',
        'primary_trans_hit', 'permutation_calibrated_trans_hit',
        'interchromosomal_primary_hit', 'interchromosomal_perm_cal_hit',
        'beta_lmm_e10_int', 'q_lmm_e10_int', 'robust_INT_q05', 'beta_lmm_e0', 'p_lmm_e0', 'q_lmm_e0',
        'same_sign_p05_noePC', 'beta_lmm_e5', 'p_lmm_e5',
        'split_same_sign_frac', 'split_both_p05_frac',
    ]].reset_index())

    f = d[d.focal].copy()
    f.insert(0, 'analysis', aid)
    focal.append(f[[
        'analysis', 'preferred_name', 'function', 'pass_filter', 'mean_tpm', 'mean_log2_class0', 'mean_log2_class1',
        'n_class0', 'n_class1', f'beta_{P}', f'se_{P}', f'ci95_lo_{P}', f'ci95_hi_{P}', f'p_{P}', 'p_lmm_e0', 'p_lmm_e10_int',
    ]].reset_index())
    st = pd.read_csv(f'{W}/results/setperm/{aid}_sets.tsv', sep='\t')
    sets.append(st)

    # figure data: QQ (trans genes, primary), thinned — compute Beta CIs only at plotted ranks
    p = np.sort(t[f'p_{P}'].values)
    n = len(p)
    if n > 0:
        keep = np.unique(np.r_[np.arange(min(n, 300)), np.linspace(0, n - 1, 600).astype(int)])
        ranks = keep + 1
        e = (ranks - 0.5) / n
        lo = stats.beta.ppf(0.025, ranks, n - keep)
        hi = stats.beta.ppf(0.975, ranks, n - keep)
        qq.append(pd.DataFrame(dict(
            analysis=aid, expected_mlog10=-np.log10(e), observed_mlog10=-np.log10(p[keep]),
            ci_lo_mlog10=-np.log10(hi), ci_hi_mlog10=-np.log10(lo),
        )))

    # manhattan (all filtered genes, primary): keep p < 0.05 plus every 10th other gene
    g = d[d.pass_filter].copy()
    g = g[g.chr.notna()]
    sel = (g[f'p_{P}'] < 0.05) | (np.arange(len(g)) % 10 == 0)
    g = g[sel]
    manh.append(pd.DataFrame(dict(
        analysis=aid, gene=g.index, chr=g.chr.astype(int), start=g.start.astype(int),
        mlog10p=-np.log10(g[f'p_{P}']), beta=g[f'beta_{P}'], q=g[f'q_{P}'], cis=g.cis,
    )))
    sr.insert(0, 'analysis', aid)
    splits.append(sr)

S = pd.DataFrame(summ)
H = pd.concat(hits, ignore_index=True) if hits else pd.DataFrame()

# merge later robustness checks when present: local-eQTL conditioning (06) and Y1-class-adjusted model (07)
cl = f'{W}/results/trans_hits_conditional_local.tsv'
if os.path.exists(cl) and len(H):
    c = pd.read_csv(cl, sep='\t')[['analysis', 'gene', 'top_local_snp', 'r2_locus_vs_top_local', 'beta_cond_local', 'p_cond_local']]
    H = H.merge(c, on=['analysis', 'gene'], how='left', validate='one_to_one')
yq = []
for aid in AN:
    f = f'{W}/results/y1cond/{aid}_scan.tsv.gz'
    if os.path.exists(f):
        y_df = pd.read_csv(f, sep='\t', index_col=0)
        yq.append(pd.DataFrame(dict(analysis=aid, gene=y_df.index, beta_y1adj=y_df.beta.values, q_y1adj=y_df.q.values)))
if yq and len(H):
    H = H.merge(pd.concat(yq, ignore_index=True), on=['analysis', 'gene'], how='left', validate='one_to_one')

if len(H):
    # Replicate the historical missing-adjustment convention for backward comparisons.
    H['robust_all'] = (
        H['permutation_calibrated_trans_hit']
        & H['robust_INT_q05']
        & (H.get('p_cond_local', pd.Series(0.0, index=H.index)) < 1e-3)
        & (H.get('q_y1adj', pd.Series(0.0, index=H.index)).fillna(0.0) < 0.05)
    )
    H['robust_all_interchr'] = H['robust_all'] & H['interchromosomal_trans']
    strict_counts = H.groupby('analysis')['robust_all'].sum()
    strict_inter_counts = H.groupby('analysis')['robust_all_interchr'].sum()
else:
    strict_counts = pd.Series(dtype=int)
    strict_inter_counts = pd.Series(dtype=int)

S['trans_hits_legacy_robust_all'] = S['analysis'].map(strict_counts).fillna(0).where(S['status'].eq('ok'))
S['trans_hits_legacy_robust_all_interchr'] = S['analysis'].map(strict_inter_counts).fillna(0).where(S['status'].eq('ok'))
for column in (
    'trans_hits_primary', 'trans_hits_primary_interchr', 'trans_hits_primary_same_chr_gt5Mb',
    'trans_hits_permutation_calibrated', 'trans_hits_perm_cal_interchr', 'trans_hits_perm_cal_same_chr_gt5Mb',
    'trans_hits_legacy_robust_all', 'trans_hits_legacy_robust_all_interchr', 'ePC_max_abs_r_index',
):
    if column in S.columns:
        S[column] = S[column].astype('Int64')

S.to_csv(f'{W}/results/summary_by_analysis.tsv', sep='\t', index=False, float_format='%.4g')
H.to_csv(f'{W}/results/trans_hits.tsv', sep='\t', index=False, float_format='%.4g')
F = pd.concat(focal, ignore_index=True) if focal else pd.DataFrame()
F.to_csv(f'{W}/results/focal_genes.tsv', sep='\t', index=False, float_format='%.4g')
ys = [pd.read_csv(f, sep='\t') for f in sorted(glob.glob(f'{W}/results/y1cond/*_sets.tsv'))]
ST = pd.concat(sets + ys, ignore_index=True) if (sets or ys) else pd.DataFrame()
ST.to_csv(f'{W}/results/set_tests.tsv', sep='\t', index=False, float_format='%.4g')

# ---- consistency with earlier per-locus analyses (SG2021 leaf only) ----
cons = []


def cmp(aid, old, col_beta, col_p, label, model=P):
    d = SCAN_CACHE.get(aid)
    if d is None:
        d = pd.read_csv(f'{W}/results/scan/{aid}.tsv.gz', sep='\t', index_col=0)
    j = d.join(old, how='inner', rsuffix='_old')
    j = j[j.pass_filter]
    zn = np.sign(j[f'beta_{model}']) * stats.norm.isf(j[f'p_{model}'] / 2)
    zo = np.sign(j[col_beta]) * stats.norm.isf(j[col_p].clip(1e-300, 1) / 2)
    ok = np.isfinite(zn) & np.isfinite(zo)
    cons.append(dict(
        analysis=aid, earlier=label, this_model=model, n_genes=int(ok.sum()),
        r_signed_z=float(np.corrcoef(zn[ok], zo[ok])[0, 1]) if ok.sum() > 2 else np.nan,
        sign_agreement=float((np.sign(zn[ok]) == np.sign(zo[ok])).mean()) if ok.sum() else np.nan,
    ))


o = pd.read_csv(f'{CF}/chr2_bed_trans/results/trans_all_SG2021_leaf.tsv.gz', sep='\t', index_col=0)
for m in ('lmm10', 'lmm0'):
    cmp('chr2_5892_marker', o[[f'beta_{m}', f'p_{m}']].rename(columns={f'beta_{m}': 'b_old', f'p_{m}': 'p_old'}),
        'b_old', 'p_old', f'chr2_bed_trans 03_trans_eqtl.py {m} (FS_HAP; same LMM code)',
        model={'lmm10': 'lmm_e10', 'lmm0': 'lmm_e0'}[m])
for mk, aid in (('tag_64393650', 'chr8_6444_tag'), ('lead_64437921', 'chr8_6444_marker')):
    f = f'{CF}/chr8_644/results/trans/gata179800_transeqtl_{mk}_SG2021_leaf.tsv.gz'
    o = pd.read_csv(f, sep='\t', index_col=0).rename(columns={'r': 'b_old', 'p': 'p_old'})
    cmp(aid, o[['b_old', 'p_old']], 'b_old', 'p_old', 'chr8_644 trans.py (OLS partial r, 5 gPC + 10 ePC, no kinship)')
C = pd.DataFrame(cons)
C.to_csv(f'{W}/results/consistency_with_earlier.tsv', sep='\t', index=False, float_format='%.4g')


# ---- figure data tables ----
def fd(name, df):
    os.makedirs(f'{W}/figures/{name}', exist_ok=True)
    df.to_csv(f'{W}/figures/{name}/data.tsv', sep='\t', index=False, float_format='%.5g')


fd('fig1_trans_counts', S[
    ['analysis', 'label', 'n_class0', 'n_het', 'n_class1', 'status']
    + [c for c in S.columns if c.startswith(('transFDR', 'cisFDR', 'lambda', 'trans_qperm', 'trans_hits_', 'empirical_FDR', 'ePC'))]
])
fd('fig2_set_tests', ST[(ST.n_genes > 0)][[
    'analysis', 'model', 'scheme', 'set', 'n_genes', 'n_negative', 'mean_z', 'null_sd', 'p_self', 'q_self',
    'mean_z_competitive', 'p_competitive', 'q_competitive', 'mean_log2fc', 'null_log2fc_lo', 'null_log2fc_hi',
]])
fd('fig3_qq', pd.concat(qq, ignore_index=True) if qq else pd.DataFrame())
fd('fig4_manhattan', pd.concat(manh, ignore_index=True) if manh else pd.DataFrame())
fd('fig5_focal_genes', F)
fd('fig6_split_half', pd.concat(splits, ignore_index=True) if splits else pd.DataFrame())

pd.set_option('display.width', 250)
pd.set_option('display.max_columns', 60)
print(S[['analysis', 'status', 'trans_hits_primary', 'trans_hits_primary_interchr', 'trans_hits_primary_same_chr_gt5Mb',
         'trans_hits_permutation_calibrated', 'trans_hits_perm_cal_interchr', 'trans_hits_perm_cal_same_chr_gt5Mb',
         'trans_hits_legacy_robust_all', 'trans_hits_legacy_robust_all_interchr',
         'ePC_max_abs_r_with_predictor', 'ePC_max_abs_r_index', 'ePC10_r_with_predictor']].to_string(index=False))
print(C.to_string(index=False))
print(f'Totals: primary={int(S.trans_hits_primary.sum())} (interchr={int(S.trans_hits_primary_interchr.sum())}, '
      f'same_chr_gt5Mb={int(S.trans_hits_primary_same_chr_gt5Mb.sum())}); '
      f'perm_cal={int(S.trans_hits_permutation_calibrated.sum())} (interchr={int(S.trans_hits_perm_cal_interchr.sum())}, '
      f'same_chr_gt5Mb={int(S.trans_hits_perm_cal_same_chr_gt5Mb.sum())}); '
      f'legacy_robust_all={int(S.trans_hits_legacy_robust_all.sum())} (interchr={int(S.trans_hits_legacy_robust_all_interchr.sum())})')
