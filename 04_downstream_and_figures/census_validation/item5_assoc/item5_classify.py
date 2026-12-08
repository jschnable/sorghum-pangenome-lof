#!/usr/bin/env python3
# v5 Tier 1 fixes (2026-12-07):
#   1. Retired pejorative `(a) weak_reduced_testing` label. Replaced with neutral significance tiers
#      (`studywide_gene_bonf`, `per_trait_gene_bonf`) + neutral boolean `passes_snp_gwas_thr`, while exposing
#      allele structure (`collapsed`, `single_allele`, `max_lesion`, `scanA`) for ALL gene-Bonferroni hits.
#   2. Added `Tan2` conditional on `Tan1` positive-control analysis (both additive covariate `Tan2 | Tan1` on
#      complete cases with matched marginal `Tan2`, AND stratified in `Tan1`-functional lines, for both census
#      and curated `Tan1` calls) -> `controls_tan2_cond_tan1.tsv` + `SUMMARY.md` section.
#   3. Efficiency & memory fixes: trait-by-trait Model loading (bounded RAM, no holding 20 trait models),
#      single-pass chunked streaming of compressed GWAS files over collected windows (bounded RAM),
#      coding-specific rescue thresholds, and distinct GWAS window status labels.
"""Item 5 step 2b: thresholds, per-allele follow-up (masked LMM runs), neutral hit tiers & allele structure,
GWAS +-250 kb windows, BTx623-LoF subset, positive controls (incl. Tan2 | Tan1), summary.

Significance tiers (per trait x gene coding; LoF = 1 throughout):
  per_trait_gene_bonf     p_gene < alpha / (genes tested in that trait and coding)
  studywide_gene_bonf     p_gene < alpha / (total trait x gene tests in that coding across all traits)
  passes_snp_gwas_thr     neutral boolean: p_gene < GWAS marker threshold (default 7.78e-9 = 0.05/6,422,916)

Classes (`cls`, neutral tier x allele structure):
  studywide_collapsed / per_trait_collapsed          several alleles contribute (>=2 vsFunc or rest_vsFunc)
  studywide_single_allele / per_trait_single_allele  one allele drives the signal
  studywide_max_lesion / per_trait_max_lesion        M_* max-carrier single-lesion coding
  studywide_scanA / per_trait_scanA                  reference-only scan A coding
  allele_only_pooling_dilutes                        allele passes allele Bonferroni, gene not a gene hit

Usage: item5_classify.py --prep DIR --stage1 DIR --out DIR [--alpha 0.05 --gwas-thr 7.78e-9 --window 250000]
"""
import argparse, gc, json, os, sys
from pathlib import Path
import numpy as np, pandas as pd

_HERE = Path(__file__).resolve().parent
_REPO_ROOT = _HERE.parents[2]
for _p in (str(_REPO_ROOT), str(_HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)
from paths import data_path
from item5_panicle import model_inputs, run_gemma, set_prep

GWAS_DIR = str(data_path('gwas_panicle_lab_v24_20261114', 'gemma_layout'))

ap = argparse.ArgumentParser()
ap.add_argument('--prep', required=True)
ap.add_argument('--stage1', required=True)
ap.add_argument('--out', required=True)
ap.add_argument('--alpha', type=float, default=0.05)
ap.add_argument('--gwas-thr', type=float, default=0.05 / 6422916)
ap.add_argument('--window', type=int, default=250000)
ap.add_argument('--min-mac', type=int, default=5)
ap.add_argument('--label', default='DRY RUN')
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
set_prep(a.prep)
A = a.alpha

lines = [l.strip() for l in open(a.prep + '/lines.txt') if l.strip()]
line_pos = {s: i for i, s in enumerate(lines)}
P = pd.read_csv(a.prep + '/phenotypes.tsv', sep='\t', index_col=0)
genes = pd.read_csv(a.prep + '/genes.tsv', sep='\t')
alle = pd.read_csv(a.prep + '/alleles.tsv', sep='\t')
mk = pd.read_csv(a.prep + '/markers.tsv', sep='\t')
G = np.load(a.prep + '/genotypes.npy')
TR = pd.read_csv(a.prep + '/traits.tsv', sep='\t')
traits = list(TR.trait)

R = pd.concat([pd.read_csv(f'{a.stage1}/{t}/{t}.lof_assoc.tsv.gz', sep='\t') for t in traits], ignore_index=True)
runinfo = {t: json.load(open(f'{a.stage1}/{t}/{t}.run.json')) for t in traits}
gi = genes.set_index('unit')
R = R.merge(genes[['unit', 'gene', 'chr', 'start', 'end', 'in_headline', 'n_alleles', 'n_nonspecific_assays',
                   'BTx623_status', 'BTx623_LoF_lofcalls_primary', 'BTx623_LoF_any_scope',
                   'BTx623_allele_assayed', 'template_basis']], on='unit', how='left')
if os.path.exists(a.prep + '/scanA_genes.tsv'):
    sg = pd.read_csv(a.prep + '/scanA_genes.tsv', sep='\t').set_index('gene')
    m = R.kind == 'G_scanA'
    gname = R.unit[m].str.replace('#primary', '', regex=False)
    R.loc[m, 'chr'] = gname.map(sg.chr).values
    R.loc[m, 'start'] = gname.map(sg.start).values
    R.loc[m, 'end'] = gname.map(sg.end).values
    R.loc[m, 'gene'] = gname.values
T = R[R.tested].copy()


# ---------------------------------------------------------------- gene-level codings and neutral thresholds
def coding(kind):
    if not kind.endswith('_nsx'):
        return T[T.kind == kind].copy()
    base = kind.replace('_nsx', '')
    b = T[T.kind == base]
    x = T[T.kind == kind]
    drop = set(genes.unit[genes.n_nonspecific_assays > 0])
    return pd.concat([b[~b.unit.isin(drop)], x], ignore_index=True).assign(kind=kind)


CODINGS = ['G_headline', 'G_assoc', 'G_headline_nsx', 'G_assoc_nsx', 'M_headline', 'M_assoc'] + (
    ['G_scanA'] if (T.kind == 'G_scanA').any() else []
)
GL = []
for c in CODINGS:
    d = coding(c)
    if len(d) == 0:
        continue
    assert not d.duplicated(['trait', 'unit']).any(), f'Duplicate (trait, unit) in coding {c}'
    n_trait = d.groupby('trait').marker.transform('count')
    n_study = len(d)
    d['n_genes_tested'] = n_trait
    d['bonf_gene'] = A / n_trait
    d['n_tests_studywide'] = n_study
    d['bonf_studywide'] = A / n_study
    d['gene_hit'] = d.p_lrt < d.bonf_gene
    d['studywide_gene_hit'] = d.p_lrt < d.bonf_studywide
    d['passes_snp_gwas_thr'] = d.p_lrt < a.gwas_thr
    d['tier'] = np.where(~d.gene_hit, '', np.where(d.studywide_gene_hit, 'studywide_gene_bonf', 'per_trait_gene_bonf'))
    GL.append(d)
GL = pd.concat(GL, ignore_index=True)

AL = T[T.kind == 'allele'].copy()
AL['n_alleles_tested_trait'] = AL.groupby('trait').marker.transform('count')
AL['bonf_allele'] = A / AL.n_alleles_tested_trait
AL['allele_hit'] = AL.p_lrt < AL.bonf_allele

# ---------------------------------------------------------------- stage 2: per-allele vsFunc + rescue + Tan2|Tan1 (trait-by-trait bounded RAM)
LES = np.load(a.prep + '/lesions.npy')
assert LES.shape[0] == len(alle)
ALLELE_V = {k: LES[i] for i, k in enumerate(alle.allele)}

hits_s2 = GL[GL.gene_hit & GL.kind.isin(['G_headline', 'G_assoc', 'G_headline_nsx', 'G_assoc_nsx'])][['trait', 'unit']].drop_duplicates()
s2_by_trait = hits_s2.groupby('trait')['unit'].apply(list).to_dict()

# Rescue/Ultima-skew flagged alleles
flg_set = set()
if 'rescue_only' in alle:
    flg_set = set(alle.allele[alle.rescue_only.astype(bool) | alle.ultima_skew_only.astype(bool)])
rescue_by_trait = {}
if flg_set:
    for (t, u), d in GL[GL.gene_hit & GL.kind.isin(['G_headline', 'G_assoc'])].groupby(['trait', 'unit']):
        fl = [k for k in alle.allele[alle.unit == u] if k in flg_set]
        if fl:
            rescue_by_trait.setdefault(t, []).append((u, d.copy()))

# Tan2 | Tan1 positive control vectors
CTRL = {'Y1': 'Sobic.001G398100', 'Tan1': 'Sobic.004G280800', 'Tan2': 'Sobic.002G076600', 'SbLAC14': 'Sobic.004G236000'}
cur_c = {}
if os.path.exists(f'{a.prep}/curated_allele_indicators_916.tsv'):
    ai = pd.read_csv(f'{a.prep}/curated_allele_indicators_916.tsv', sep='\t').set_index('line')
    cur_c['Y1'] = ai.y1_anyLoF
    cur_c['SbLAC14'] = ai.lac14_anyLoF
if os.path.exists(f'{a.prep}/curated_tan_calls_916.tsv'):
    tc = pd.read_csv(f'{a.prep}/curated_tan_calls_916.tsv', sep='\t').set_index('line')
    cur_c['Tan1'] = (tc.Tan1_status == 'LoF').astype(int).where(tc.Tan1_status.isin(['LoF', 'functional']))
    cur_c['Tan2'] = (tc.Tan2_status == 'LoF').astype(int).where(tc.Tan2_status.isin(['LoF', 'functional']))

tan_idx_1 = mk[(mk.kind == 'G_assoc') & (mk.unit == 'Sobic.004G280800#primary')].index
tan_idx_2 = mk[(mk.kind == 'G_assoc') & (mk.unit == 'Sobic.002G076600#primary')].index
v_tan1_census = G[tan_idx_1[0]] if len(tan_idx_1) else None
v_tan2_census = G[tan_idx_2[0]] if len(tan_idx_2) else None
v_tan1_curated = np.where(cur_c['Tan1'].reindex(lines) == 1, 1,
                          np.where(cur_c['Tan1'].reindex(lines) == 0, 0, -1)) if 'Tan1' in cur_c else None
TAN_TRAITS = {t for t in traits if t.startswith(('seed_L_', 'seed_PC1_', 'seed_a_', 'seed_b_'))}

need_traits = sorted(set(s2_by_trait) | set(rescue_by_trait) | (TAN_TRAITS if v_tan2_census is not None else set()))
S2 = []
RS = []
TAN2_COND = []

for t in need_traits:
    keep, y, Ks, cov, _c = model_inputs(lines, P[t].to_dict(), t)
    kix = np.array([line_pos[s] for s in keep])

    # (a) Per-allele vsFunc masked runs
    for u in s2_by_trait.get(t, []):
        al = list(alle.allele[alle.unit == u])
        V = {k: ALLELE_V[k][kix] for k in al}
        carriers = {k: V[k] == 1 for k in al}
        present = [k for k in al if carriers[k].sum() >= 1]
        if len(present) >= 2:
            va = R[(R.trait == t) & (R.allele.isin(present)) & (R.kind == 'allele') & R.tested].sort_values('p_lrt')
            best = va.allele.iat[0] if len(va) else None
            for k in present:
                other = np.any([carriers[j] for j in present if j != k], axis=0) & ~carriers[k]
                yy = np.where(other, np.nan, y)
                n1 = int(((V[k] == 1) & np.isfinite(yy)).sum())
                n0 = int(((V[k] == 0) & np.isfinite(yy)).sum())
                rec = dict(trait=t, unit=u, allele=k, test='vsFunc', n_LoF=n1, n_intact=n0, is_best_vsAll=(k == best))
                if min(n1, n0) >= 2:
                    r = run_gemma(None, [(k, V[k])], yy, Ks, gi.chr.get(u), tag='vsFunc').iloc[0]
                    rec.update(effect_LoF=r.effect_LoF, se_effect=r.se_effect, p_lrt=r.p_lrt, R2_LR=r.R2_LR, n_pheno=r.n_pheno)
                S2.append(rec)
            if best is not None:
                rest = [j for j in present if j != best]
                rv = np.where(np.any([carriers[j] for j in rest], axis=0), 1,
                              np.where(np.all([V[j] == 0 for j in rest], axis=0), 0, -1)).astype(np.int8)
                yy = np.where(carriers[best] & (rv != 1), np.nan, y)
                n1 = int(((rv == 1) & np.isfinite(yy)).sum())
                n0 = int(((rv == 0) & np.isfinite(yy)).sum())
                rec = dict(trait=t, unit=u, allele='rest_without_' + best, test='rest_vsFunc', n_LoF=n1, n_intact=n0, is_best_vsAll=False)
                if min(n1, n0) >= 2:
                    r = run_gemma(None, [('rest', rv)], yy, Ks, gi.chr.get(u), tag='rest').iloc[0]
                    rec.update(effect_LoF=r.effect_LoF, se_effect=r.se_effect, p_lrt=r.p_lrt, R2_LR=r.R2_LR, n_pheno=r.n_pheno)
                S2.append(rec)

    # (b) Rescue / Ultima-skew lesion sensitivity (per-coding threshold)
    for u, d_u in rescue_by_trait.get(t, []):
        al = list(alle.allele[alle.unit == u])
        fl = [k for k in al if k in flg_set]
        rest = [k for k in al if k not in flg_set]
        def pl(ks):
            M_k = np.stack([ALLELE_V[k][kix] for k in ks])
            return np.where((M_k == 1).any(0), 1, np.where((M_k == 0).any(0), 0, -1)).astype(np.int8)
        vv = [('all_lesions', pl(al))] + ([('without_flagged', pl(rest))] if rest else [])
        vv = [(n_v, v_v) for n_v, v_v in vv if min((v_v == 1).sum(), (v_v == 0).sum()) >= a.min_mac]
        rr = run_gemma(None, vv, y, Ks, gi.chr.get(u), tag='resc').set_index('marker') if vv else pd.DataFrame()
        pw = rr.p_lrt.get('without_flagged', np.nan) if len(rr) else np.nan
        n_wo = int((vv[-1][1] == 1).sum()) if vv and vv[-1][0] == 'without_flagged' else 0
        for _, dr in d_u.iterrows():
            RS.append(dict(
                trait=t, kind=dr.kind, unit=u, n_lesions=len(al), n_flagged=len(fl),
                flagged_rescue_only=int(alle.rescue_only[alle.allele.isin(fl)].astype(bool).sum()),
                flagged_ultima_skew_only=int(alle.ultima_skew_only[alle.allele.isin(fl)].astype(bool).sum()),
                p_gene=dr.p_lrt, bonf_gene=dr.bonf_gene,
                p_all_lesions_repooled=rr.p_lrt.get('all_lesions', np.nan) if len(rr) else np.nan,
                p_without_flagged=pw,
                still_hit_without_flagged=bool(pd.notna(pw) and pw < dr.bonf_gene),
                n_LoF_without_flagged=n_wo,
            ))

    # (c) Positive control: Tan2 conditional on Tan1 (complete-case additive + Tan1-functional stratum)
    if t in TAN_TRAITS and v_tan2_census is not None:
        t2 = v_tan2_census[kix]
        sources = []
        if v_tan1_census is not None:
            sources.append(('census_G_assoc', v_tan1_census[kix]))
        if v_tan1_curated is not None:
            sources.append(('curated_Tan1', v_tan1_curated[kix]))
        for src_name, t1 in sources:
            cc = (t1 >= 0) & (t2 >= 0) & np.isfinite(y)
            n00 = int(((t1 == 0) & (t2 == 0) & cc).sum())
            n01 = int(((t1 == 0) & (t2 == 1) & cc).sum())
            n10 = int(((t1 == 1) & (t2 == 0) & cc).sum())
            n11 = int(((t1 == 1) & (t2 == 1) & cc).sum())
            y_cc = np.where(cc, y, np.nan)
            t1_cov = np.where(cc, np.where(t1 == 1, 2.0, 0.0), np.nan)
            rec = dict(
                trait=t, tan1_source=src_name, n_complete=int(cc.sum()),
                n_tan1WT_tan2WT=n00, n_tan1WT_tan2LoF=n01, n_tan1LoF_tan2WT=n10, n_tan1LoF_tan2LoF=n11,
                effect_marginal_cc=np.nan, se_marginal_cc=np.nan, p_marginal_cc=np.nan,
                effect_cond_tan1=np.nan, se_cond_tan1=np.nan, p_cond_tan1=np.nan,
                n_tan1_wt=n00 + n01, n_tan2_lof_in_tan1_wt=n01,
                effect_in_tan1_wt=np.nan, se_in_tan1_wt=np.nan, p_in_tan1_wt=np.nan,
            )
            if min(n01 + n11, n00 + n10) >= 2:
                rm_cc = run_gemma(None, [('Tan2', t2)], y_cc, Ks, '2', tag='t2_cc').iloc[0]
                rec.update(effect_marginal_cc=rm_cc.effect_LoF, se_marginal_cc=rm_cc.se_effect, p_marginal_cc=rm_cc.p_lrt)
                rc_cc = run_gemma(None, [('Tan2|Tan1', t2)], y_cc, Ks, '2', tag='t2_c1', extra_cov=[t1_cov]).iloc[0]
                rec.update(effect_cond_tan1=rc_cc.effect_LoF, se_cond_tan1=rc_cc.se_effect, p_cond_tan1=rc_cc.p_lrt)
            if min(n01, n00) >= 2:
                y_wt = np.where(cc & (t1 == 0), y, np.nan)
                rw = run_gemma(None, [('Tan2_in_Tan1WT', t2)], y_wt, Ks, '2', tag='t2_wt').iloc[0]
                rec.update(effect_in_tan1_wt=rw.effect_LoF, se_in_tan1_wt=rw.se_effect, p_in_tan1_wt=rw.p_lrt)
            TAN2_COND.append(rec)

    del Ks
    gc.collect()

S2 = pd.DataFrame(S2, columns=['trait', 'unit', 'allele', 'test', 'n_LoF', 'n_intact', 'is_best_vsAll',
                               'effect_LoF', 'se_effect', 'p_lrt', 'R2_LR', 'n_pheno'])
S2.to_csv(f'{a.out}/per_allele_vsFunc.tsv', sep='\t', index=False, float_format='%.6g')
TAN2_DF = pd.DataFrame(TAN2_COND)
TAN2_DF.to_csv(f'{a.out}/controls_tan2_cond_tan1.tsv', sep='\t', index=False, float_format='%.6g')


# ---------------------------------------------------------------- allele structure per gene hit
def structure(row):
    t, u = row.trait, row.unit
    if row.kind == 'G_scanA':
        return pd.Series(dict(
            n_alleles_unit=np.nan, n_alleles_with_carriers=np.nan, n_alleles_tested=np.nan,
            best_allele='', p_best_allele_vsAll=np.nan, R2_best_allele=np.nan,
            n_alleles_sig_vsFunc=np.nan, p_rest_vsFunc=np.nan,
            allele_structure='n/a(scan A, reference-only)',
        ))
    al = alle[alle.unit == u]
    va = R[(R.trait == t) & (R.unit == u) & (R.kind == 'allele')]
    if row.kind.startswith('M_'):
        tested = va[va.tested].sort_values('p_lrt')
        withc = int((va.n_LoF > 0).sum())
        return pd.Series(dict(
            n_alleles_unit=len(al), n_alleles_with_carriers=withc, n_alleles_tested=len(tested),
            best_allele=tested.allele.iat[0] if len(tested) else (al.allele.iat[0] if len(al) == 1 else ''),
            p_best_allele_vsAll=tested.p_lrt.iat[0] if len(tested) else row.p_lrt,
            R2_best_allele=tested.R2_LR.iat[0] if len(tested) else row.R2_LR,
            n_alleles_sig_vsFunc=np.nan, p_rest_vsFunc=np.nan,
            allele_structure='max_lesion(single_max_carrier_lesion_coding)',
        ))
    if len(al) == 1:
        nt = int(row.MAC >= a.min_mac)
        return pd.Series(dict(
            n_alleles_unit=1, n_alleles_with_carriers=1, n_alleles_tested=nt, best_allele=al.allele.iat[0],
            p_best_allele_vsAll=row.p_lrt, R2_best_allele=row.R2_LR, n_alleles_sig_vsFunc=np.nan, p_rest_vsFunc=np.nan,
            allele_structure='single_allele(only_one_assayed_allele)',
        ))
    tested = va[va.tested].sort_values('p_lrt')
    withc = int((va.n_LoF > 0).sum())
    s2 = S2[(S2.trait == t) & (S2.unit == u)]
    sgn = np.sign(row.effect_LoF)
    vf = s2[(s2.test == 'vsFunc') & s2.p_lrt.notna()]
    nsig = int(((vf.p_lrt < A / max(len(vf), 1)) & (np.sign(vf.effect_LoF) == sgn)).sum()) if len(vf) else 0
    rs = s2[s2.test == 'rest_vsFunc']
    prest = rs.p_lrt.iat[0] if len(rs) and pd.notna(rs.p_lrt.iat[0]) else np.nan
    rest_sig = bool(len(rs) and pd.notna(prest) and prest < A and np.sign(rs.effect_LoF.iat[0]) == sgn)
    if len(tested) == 0:
        st = 'collapsed(no_single_allele_passed_stage1_gates)'
    elif withc <= 1:
        st = 'single_allele(one_allele_with_carriers)'
    elif nsig >= 2 or rest_sig:
        st = 'collapsed'
    else:
        st = 'single_allele'
    return pd.Series(dict(
        n_alleles_unit=len(al), n_alleles_with_carriers=withc, n_alleles_tested=len(tested),
        best_allele=tested.allele.iat[0] if len(tested) else '',
        p_best_allele_vsAll=tested.p_lrt.iat[0] if len(tested) else np.nan,
        R2_best_allele=tested.R2_LR.iat[0] if len(tested) else np.nan,
        n_alleles_sig_vsFunc=nsig, p_rest_vsFunc=prest, allele_structure=st,
    ))


H = GL[GL.gene_hit].copy()
if len(H):
    H = pd.concat([H.reset_index(drop=True), H.reset_index(drop=True).apply(structure, axis=1)], axis=1)
    H['pooling_gain_log10'] = -np.log10(H.p_lrt) + np.log10(H.p_best_allele_vsAll)
    H['pooling'] = np.where(
        H.n_alleles_unit.isna(), 'n/a',
        np.where(H.n_alleles_unit == 1, 'n/a(one allele)',
                 np.where(H.kind.str.startswith('M_'), 'n/a(max_lesion)',
                          np.where(H.pooling_gain_log10 > 0, 'raises', 'lowers'))),
    )
    prefix = np.where(H.studywide_gene_hit, 'studywide', 'per_trait')
    struct_tag = np.where(
        H.kind == 'G_scanA', 'scanA',
        np.where(H.kind.str.startswith('M_'), 'max_lesion',
                 np.where(H.allele_structure.str.startswith('collapsed'), 'collapsed', 'single_allele')),
    )
    H['cls'] = [f'{p}_{s}' for p, s in zip(prefix, struct_tag)]
    H['LoF_majority'] = H.LoF_freq > 0.5
    H['direction'] = np.where(H.effect_LoF > 0, 'LoF_increases', 'LoF_decreases')

# allele-only: allele passes allele Bonferroni, gene not a hit (assoc coding)
gh = set(map(tuple, GL[GL.gene_hit & (GL.kind == 'G_assoc')][['trait', 'unit']].values))
AO = AL[AL.allele_hit & ~pd.Series([(t, u) in gh for t, u in zip(AL.trait, AL.unit)], index=AL.index, dtype=bool)].copy()
AO['cls'] = 'allele_only_pooling_dilutes'
gp = GL[GL.kind == 'G_assoc'].set_index(['trait', 'unit']).p_lrt
AO['p_gene_assoc'] = [gp.get((t, u), np.nan) for t, u in zip(AO.trait, AO.unit)]

# ---------------------------------------------------------------- BTx623 LoF subset (built before GWAS streaming so one pass serves all)
BT = GL[GL.kind.isin(['G_headline', 'G_assoc']) & GL.BTx623_LoF_lofcalls_primary.astype(bool)].copy()
if len(BT):
    BT['n_btx_tested'] = BT.groupby(['trait', 'kind']).marker.transform('count')
    BT['bonf_subset'] = A / BT.n_btx_tested
    BT['hit_subset'] = BT.p_lrt < BT.bonf_subset
btx_units = genes[genes.BTx623_LoF_lofcalls_primary.astype(bool)]
BTH_raw = BT[BT.hit_subset | BT.gene_hit].copy() if len(BT) else BT


# ---------------------------------------------------------------- GWAS marker scan in +-window (single-pass chunked streaming per trait)
def clean_chr(c):
    if pd.isna(c):
        return ''
    s = str(c).replace('.0', '').strip()
    return '' if s.lower() == 'nan' else s


def collect_windows(dfs):
    wins = set()
    for D in dfs:
        if not len(D):
            continue
        for t, c, s, e in zip(D.trait, D.chr, D.start, D.end):
            cc = clean_chr(c)
            if cc and pd.notna(s) and pd.notna(e):
                wins.add((t, cc, int(s), int(e)))
    return wins


def stream_gwas_windows(wins):
    """Stream each compressed GWAS file once in chunks to find best marker in each requested +-window."""
    by_trait = {}
    for t, c, s, e in wins:
        by_trait.setdefault(t, []).append((c, s, e))
    res = {}
    for t, wlist in sorted(by_trait.items()):
        f = f'{GWAS_DIR}/{t}.assoc.txt.gz'
        if not os.path.exists(f):
            for c, s, e in wlist:
                res[(t, c, s, e)] = (np.nan, '', 0, 'no_marker_GWAS_for_trait')
            continue
        # Group windows by chromosome
        by_chr = {}
        for c, s, e in wlist:
            by_chr.setdefault(c, []).append((s, e, s - a.window, e + a.window))
        acc = {(c, s, e): [np.inf, '', 0] for c, s, e in wlist}
        for chunk in pd.read_csv(f, sep='\t', usecols=['chr', 'rs', 'ps', 'p_lrt'], dtype={'chr': str}, chunksize=250000):
            for c, sub_wins in by_chr.items():
                gc_df = chunk[chunk.chr == c]
                if not len(gc_df):
                    continue
                ps_arr = gc_df.ps.values
                p_arr = gc_df.p_lrt.values
                rs_arr = gc_df.rs.values
                for s, e, lo, hi in sub_wins:
                    mask = (ps_arr >= lo) & (ps_arr <= hi)
                    cnt = int(mask.sum())
                    if cnt == 0:
                        continue
                    cur = acc[(c, s, e)]
                    cur[2] += cnt
                    pm = p_arr[mask]
                    fin = np.isfinite(pm)
                    if fin.any():
                        idx_min = int(np.argmin(np.where(fin, pm, np.inf)))
                        val = float(pm[idx_min])
                        if val < cur[0]:
                            cur[0] = val
                            cur[1] = str(rs_arr[mask][idx_min])
        for c, s, e in wlist:
            bp, bm, cnt = acc[(c, s, e)]
            if cnt == 0:
                res[(t, c, s, e)] = (np.nan, '', 0, 'no_markers_in_window')
            elif not np.isfinite(bp):
                res[(t, c, s, e)] = (np.nan, '', cnt, 'no_finite_p_in_window')
            else:
                res[(t, c, s, e)] = (bp, bm, cnt, 'yes' if bp < a.gwas_thr else 'no')
    return res


gw_lookup = stream_gwas_windows(collect_windows([H, AO, BTH_raw]))


def lookup_gwas(t, c, s, e):
    cc = clean_chr(c)
    if not cc or pd.isna(s) or pd.isna(e):
        return (np.nan, '', 0, 'missing_coordinates')
    return gw_lookup.get((t, cc, int(s), int(e)), (np.nan, '', 0, 'no_marker_GWAS_for_trait'))


for D in (H, AO):
    if len(D):
        bm = [lookup_gwas(t, c, s, e) for t, c, s, e in zip(D.trait, D.chr, D.start, D.end)]
        D['gwas_best_p_window'] = [x[0] for x in bm]
        D['gwas_best_marker'] = [x[1] for x in bm]
        D['gwas_n_markers_window'] = [x[2] for x in bm]
        D['gwas_caught'] = [x[3] for x in bm]

# ---------------------------------------------------------------- sensitivity: non-specific assays removed
sens = []
if len(H):
    for c in ('G_headline', 'G_assoc'):
        for _, r in H[H.kind == c].iterrows():
            x = GL[(GL.kind == c + '_nsx') & (GL.trait == r.trait) & (GL.unit == r.unit)]
            sens.append(dict(
                trait=r.trait, unit=r.unit, coding=c, cls=r.cls, p=r.p_lrt,
                n_nonspecific_assays=r.n_nonspecific_assays,
                p_nsx=x.p_lrt.iat[0] if len(x) else np.nan,
                hit_nsx=bool(x.gene_hit.iat[0]) if len(x) else False,
            ))
    for c in ('G_headline', 'G_assoc'):
        x = GL[(GL.kind == c + '_nsx') & GL.gene_hit]
        base = set(map(tuple, H[H.kind == c][['trait', 'unit']].values))
        for _, r in x.iterrows():
            if (r.trait, r.unit) not in base:
                sens.append(dict(
                    trait=r.trait, unit=r.unit, coding=c, cls='new_hit_only_without_nonspecific', p=np.nan,
                    n_nonspecific_assays=r.n_nonspecific_assays, p_nsx=r.p_lrt, hit_nsx=True,
                ))
SENS = pd.DataFrame(sens)

RS = pd.DataFrame(RS, columns=[
    'trait', 'kind', 'unit', 'n_lesions', 'n_flagged', 'flagged_rescue_only', 'flagged_ultima_skew_only',
    'p_gene', 'bonf_gene', 'p_all_lesions_repooled', 'p_without_flagged', 'still_hit_without_flagged', 'n_LoF_without_flagged',
])
if len(H):
    H = H.merge(RS[['trait', 'kind', 'unit', 'n_flagged', 'p_without_flagged', 'still_hit_without_flagged']],
                on=['trait', 'kind', 'unit'], how='left')
    H['depends_on_flagged_lesions'] = H.n_flagged.fillna(0).gt(0) & ~H.still_hit_without_flagged.fillna(False).astype(bool)

# Finalize BTx623 LoF hits table
BTH = pd.DataFrame()
if len(BTH_raw):
    rows = []
    for _, r in BTH_raw.iterrows():
        al = alle[alle.unit == r.unit]
        va = R[(R.trait == r.trait) & (R.unit == r.unit) & (R.kind == 'allele') & R.tested].sort_values('p_lrt')
        btxal = list(al.allele[al.btx623_carries.astype(bool)])
        bp = va[va.allele.isin(btxal)].p_lrt.min() if len(va) else (r.p_lrt if len(al) == 1 and len(btxal) else np.nan)
        driver = ('BTx623_allele' if len(va) and va.allele.iat[0] in btxal else
                  'other_LoF_allele' if len(va) else ('BTx623_allele(only allele)' if len(al) == 1 and btxal else
                                                    'other_LoF_allele(only allele)' if len(al) == 1 else 'unresolved'))
        bm = lookup_gwas(r.trait, r.chr, r.start, r.end)
        rows.append(dict(
            trait=r.trait, coding=r.kind, unit=r.unit, n_LoF=r.n_LoF, n_intact=r.n_intact, LoF_freq=r.LoF_freq,
            LoF_majority=r.LoF_freq > 0.5, effect_LoF=r.effect_LoF, p_lrt=r.p_lrt, R2_LR=r.R2_LR,
            bonf_subset=r.bonf_subset, hit_subset=r.hit_subset, bonf_all=r.bonf_gene, hit_all_genes=r.gene_hit,
            n_alleles=len(al), btx623_alleles=','.join(btxal), p_btx623_allele_vsAll=bp,
            best_allele=va.allele.iat[0] if len(va) else '', p_best_allele=va.p_lrt.iat[0] if len(va) else np.nan,
            driver=driver, gwas_best_p_window=bm[0], gwas_best_marker=bm[1], gwas_caught=bm[3],
        ))
    BTH = pd.DataFrame(rows)

# ---------------------------------------------------------------- positive controls
ctrl = []
cur_p = {}
for f in ('curated_pooled_gemma_all.tsv', 'curated_tan_gemma_all.tsv'):
    p_path = f'{a.prep}/{f}'
    if os.path.exists(p_path):
        c = pd.read_csv(p_path, sep='\t')
        c = c[(c.scenario == 'all') & (c.variable == 'anyLoF')]
        for _, r in c.iterrows():
            tr, yr = r.trait.split('_')
            cur_p[({'LAC14': 'SbLAC14'}.get(r.gene, r.gene), f'seed_{tr}_NE{yr}')] = (r.p_lrt, r.n_carriers, r.carrier_effect_2beta)

conc = []
for nm, g in CTRL.items():
    u = g + '#primary'
    ga = mk[(mk.unit == u) & (mk.kind == 'G_assoc')]
    if nm in cur_c and len(ga):
        v = pd.Series(G[ga.index[0]], index=lines)
        cc = cur_c[nm].reindex(lines)
        ok = (v >= 0) & cc.notna()
        conc.append(dict(
            control=nm, gene=g, census_LoF=int((v == 1).sum()), census_0=int((v == 0).sum()), census_NA=int((v < 0).sum()),
            curated_LoF=int((cc == 1).sum()), both_called=int(ok.sum()),
            LoF_both=int(((v == 1) & (cc == 1)).sum()), census1_curated0=int(((v == 1) & (cc == 0)).sum()),
            census0_curated1=int(((v == 0) & (cc == 1)).sum()), census_NA_curated1=int(((v < 0) & (cc == 1)).sum()),
        ))
    elif nm in cur_c:
        conc.append(dict(control=nm, gene=g, census_LoF=0, census_0=0, census_NA=len(lines), curated_LoF=int((cur_c[nm] == 1).sum())))
    for t in traits:
        for c in ('G_headline', 'G_assoc', 'M_assoc'):
            x = GL[(GL.kind == c) & (GL.trait == t) & (GL.unit == u)]
            y_ = R[(R.kind == c) & (R.trait == t) & (R.unit == u)]
            cp = cur_p.get((nm, t), (np.nan, np.nan, np.nan))
            ctrl.append(dict(
                control=nm, gene=g, trait=t, coding=c, in_matrix=bool(len(y_)), tested=bool(len(x)),
                n_LoF=y_.n_LoF.iat[0] if len(y_) else np.nan, MAC=y_.MAC.iat[0] if len(y_) else np.nan,
                p_census=x.p_lrt.iat[0] if len(x) else np.nan, effect_census=x.effect_LoF.iat[0] if len(x) else np.nan,
                gene_hit=bool(x.gene_hit.iat[0]) if len(x) else False,
                studywide_gene_hit=bool(x.studywide_gene_hit.iat[0]) if len(x) else False,
                passes_snp_gwas_thr=bool(x.passes_snp_gwas_thr.iat[0]) if len(x) else False,
                p_curated_anyLoF=cp[0], n_curated_carriers=cp[1], effect_curated=cp[2],
            ))
CT = pd.DataFrame(ctrl)
CONC = pd.DataFrame(conc)


# ---------------------------------------------------------------- write outputs
def w(df, name):
    df.to_csv(f'{a.out}/{name}', sep='\t', index=False, float_format='%.6g')
    return df


GL.to_csv(f'{a.out}/gene_level_all.tsv.gz', sep='\t', index=False, float_format='%.6g')
AL.to_csv(f'{a.out}/allele_vsAll_all.tsv.gz', sep='\t', index=False, float_format='%.6g')

keepc = [
    'tier', 'cls', 'passes_snp_gwas_thr', 'studywide_gene_hit', 'trait', 'kind', 'unit', 'template_basis',
    'chr', 'start', 'end', 'n_LoF', 'n_intact', 'n_NA', 'LoF_freq', 'LoF_majority', 'direction',
    'effect_LoF', 'se_effect', 'p_lrt', 'R2_LR', 'bonf_gene', 'bonf_studywide', 'n_genes_tested',
    'n_alleles_unit', 'n_alleles_with_carriers', 'n_alleles_tested', 'best_allele', 'p_best_allele_vsAll',
    'R2_best_allele', 'pooling_gain_log10', 'pooling', 'n_alleles_sig_vsFunc', 'p_rest_vsFunc',
    'allele_structure', 'n_nonspecific_assays', 'n_flagged', 'p_without_flagged', 'depends_on_flagged_lesions',
    'BTx623_LoF_lofcalls_primary', 'gwas_best_p_window', 'gwas_best_marker', 'gwas_n_markers_window', 'gwas_caught',
]
if len(H):
    H = H.sort_values(['kind', 'p_lrt'])
    w(H[keepc], 'gene_hits_classified.tsv')
if len(AO):
    w(AO[['cls', 'trait', 'unit', 'allele', 'n_LoF', 'n_intact', 'LoF_freq', 'effect_LoF', 'p_lrt', 'R2_LR',
          'bonf_allele', 'p_gene_assoc', 'gwas_best_p_window', 'gwas_best_marker', 'gwas_caught']].sort_values('p_lrt'),
      'allele_only_hits.tsv')
if len(SENS):
    w(SENS, 'sensitivity_nonspecific.tsv')
w(RS, 'sensitivity_rescue_ultima_skew.tsv')
if len(BTH):
    w(BTH, 'btx623_lof_hits.tsv')
w(CT, 'controls_by_trait.tsv')
w(CONC, 'controls_carrier_concordance.tsv')

nt = GL.groupby(['trait', 'kind']).agg(
    n_tested=('marker', 'count'),
    bonf=('bonf_gene', 'first'),
    bonf_studywide=('bonf_studywide', 'first'),
    n_hits=('gene_hit', 'sum'),
    n_studywide=('studywide_gene_hit', 'sum'),
    n_per_trait_only=('tier', lambda s: (s == 'per_trait_gene_bonf').sum()),
    n_passes_snp_gwas_thr=('passes_snp_gwas_thr', 'sum'),
).reset_index()
w(nt, 'tests_per_trait.tsv')

# ---------------------------------------------------------------- summary markdown
L = [
    f'# Item 5 LoF association: {a.label}', '',
    (f'**{a.label}. These numbers are NOT results.** The census input is being rerun and re-reviewed.'
     if 'DRY' in a.label.upper() else f'**{a.label}.**'), '',
    f'- census prep: `{a.prep}`; gene Bonferroni alpha {A}; SNP-GWAS reference threshold {a.gwas_thr:.3g}; MAC >= {a.min_mac}',
    '- significance tiers: `studywide_gene_bonf` (alpha / all trait x gene tests in coding) and `per_trait_gene_bonf` (alpha / genes tested in trait); `passes_snp_gwas_thr` is reported as a neutral boolean alongside.',
    '',
]
L += ['## Tests per trait (gene codings)', '', nt.pivot(index='trait', columns='kind', values='n_tested').to_string(), '']
if len(H):
    tier_tbl = H.groupby(['kind', 'tier']).size().unstack(fill_value=0)
    snp_cnt = H.groupby('kind')['passes_snp_gwas_thr'].sum().rename('passes_snp_gwas_thr')
    tot_cnt = H.groupby('kind').size().rename('total_gene_bonf_hits')
    L += ['## Gene hits by neutral tier (trait x gene pairs)', '',
          pd.concat([tot_cnt, tier_tbl, snp_cnt], axis=1).to_string(), '']
    cc = H.groupby(['kind', 'cls']).size().unstack(fill_value=0)
    L += ['## Gene hits by tier x allele structure (trait x gene pairs)', '', cc.to_string(), '']
    L += ['## Distinct genes by tier x allele structure', '', H.groupby(['kind', 'cls']).unit.nunique().unstack(fill_value=0).to_string(), '']
    top = H[H.kind == 'G_headline'].sort_values('p_lrt').head(30)
    L += ['## Top headline-coding hits', '', top[[
        'tier', 'cls', 'passes_snp_gwas_thr', 'trait', 'unit', 'n_LoF', 'LoF_freq', 'effect_LoF', 'p_lrt', 'R2_LR',
        'n_alleles_unit', 'best_allele', 'p_best_allele_vsAll', 'pooling', 'allele_structure', 'gwas_caught',
    ]].to_string(index=False), '']
L += [f'## Allele-only hits (pooling dilutes): {len(AO)} trait x allele pairs, {AO.unit.nunique() if len(AO) else 0} genes', '']
L += ['## Rescue / Ultima-skew lesion sensitivity (hits in units with such lesions)', '',
      RS.to_string(index=False) if len(RS) else 'none', '']
if len(SENS):
    L += ['## Non-specific-assay sensitivity', '', SENS.groupby(['coding', 'cls']).hit_nsx.agg(['count', 'sum']).to_string(), '']
L += ['## BTx623-LoF genes', '',
      f'- lof_calls primary BTx623 LoF units: {len(btx_units)}; with a supported assay: {int((btx_units.n_supported_assays > 0).sum())}; '
      f'BTx623 allele itself assayed: {int(btx_units.BTx623_allele_assayed.astype(bool).sum())}', '']
if len(BT):
    L += [BT.groupby(['trait', 'kind']).agg(n_tested=('marker', 'count'), n_hit_subset=('hit_subset', 'sum'),
                                            n_hit_all=('gene_hit', 'sum')).to_string(), '']
L += ['## Positive controls', '', CONC.to_string(index=False), '',
      CT[CT.trait.str.startswith('seed_')].pivot_table(index=['control', 'trait'], columns='coding', values='p_census', aggfunc='first').to_string(), '']
if len(TAN2_DF):
    L += ['### Positive control epistasis check: Tan2 conditional on Tan1 (complete-case additive & Tan1-functional stratum)', '',
          TAN2_DF[['trait', 'tan1_source', 'n_complete', 'n_tan1WT_tan2WT', 'n_tan1WT_tan2LoF',
                   'n_tan1LoF_tan2WT', 'n_tan1LoF_tan2LoF', 'p_marginal_cc', 'p_cond_tan1',
                   'effect_in_tan1_wt', 'p_in_tan1_wt']].to_string(index=False), '']
open(f'{a.out}/SUMMARY.md', 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
