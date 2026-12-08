#!/usr/bin/env python3
# v5 (2026-11-14): copy of v4 item5_compare_AB.py. Changed only: engine. Model inputs come from item5_panicle (lmm_panicle
# PANICLE model: intercept + PANICLE's 5 PCs, LOCO VanRaden kinship) instead of GEMMA kin916 + pca1M; the section-5 LMM class
# is unchanged and is given K_LOCO of the locus's chromosome (single-locus models) or of chr1 (Y1, for the core4_joint model,
# whose loci span chr1/2/4). Coding-flip check runs through item5_panicle.run_gemma. Runs locally.
# v5 (2026-11-15): the LMM class's lambda grid is restricted to PANICLE's h2 range [0.001, 0.999] (was 1e-5..1e5), same Brent refinement.
"""Item 5 step 2c (HCC): scan A (reference-only VCF LoF, v5.1 genes) vs scan B (census gene matrix).

1. Gene sets per trait: testable / significant (own Bonferroni) in A only, B only, both. B = G_headline (primary) and G_assoc.
   B-only significant genes annotated: BTx623 LoF (assembly_calls), LoF alleles with no VCF record (allele types
   insertion_ge50 / exon_deletion / gene_absent / junction_family / exon_intron_boundary_unresolved), v5.1 model remnant or
   absent (template_basis A_disrupted_consensus = remnant; missing-in-BTx623 bases = absent; A_corrected_model listed).
2. Core loci (Y1, SbLAC14, Tan1, Tan2; single and joint): in-sample R2_LR and cross-year r2 under coding A, B and the
   curated section-3 allele classes, by the section-5 method (ML LMM = GEMMA -lmm 4 likelihood, kinship + intercept + 5 PCs;
   cross-year: effects fitted in year X predict year Y on shared lines; partial r2 after residualising on intercept + PCs).
   LMM class copied from v4_downstream/paper_figures/section5_multilocus/scripts/multilocus_models.py.
3. A peaks on remnant genes / tandem paralogs: A-significant genes whose census class is BTx623-LoF / disrupted / remnant,
   and A hits within +-window of a B hit at a different gene (same trait). Y1 worked case (001G398100 / 001G398200) listed.
4. Coding-flip invariance: one single-allele census variable run with LoF = 1 and with LoF = 0; p must be identical.
"""
import argparse, os, sys
import numpy as np, pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import chi2
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from item5_panicle import model_inputs, run_gemma, set_prep

ap = argparse.ArgumentParser()
ap.add_argument('--prep', required=True); ap.add_argument('--classified', required=True); ap.add_argument('--out', required=True)
ap.add_argument('--window', type=int, default=250000); ap.add_argument('--label', default='DRY RUN')
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
set_prep(a.prep)
lines = [l.strip() for l in open(a.prep + '/lines.txt') if l.strip()]
P = pd.read_csv(a.prep + '/phenotypes.tsv', sep='\t', index_col=0)
genes = pd.read_csv(a.prep + '/genes.tsv', sep='\t')
alle = pd.read_csv(a.prep + '/alleles.tsv', sep='\t')
mk = pd.read_csv(a.prep + '/markers.tsv', sep='\t')
G = np.load(a.prep + '/genotypes.npy')
GL = pd.read_csv(a.classified + '/gene_level_all.tsv.gz', sep='\t')
GL['gname'] = GL.unit.str.replace('#primary', '', regex=False)
GL['chr'] = pd.to_numeric(GL.chr, errors='coerce')
traits = list(pd.read_csv(a.prep + '/traits.tsv', sep='\t').trait)
L = [f'# Scan A (reference-only) vs scan B (census): {a.label}', '', (f'**{a.label}: not results.**' if 'DRY' in a.label.upper() else f'**{a.label}.**'), '']

# ---------------------------------------------------------------- 1. gene sets
STRUCT = {'insertion_ge50', 'exon_deletion', 'gene_absent', 'junction_family', 'exon_intron_boundary_unresolved'}
atypes = alle.groupby('unit').types.apply(lambda s: set(','.join(s).split(',')))
gi = genes.set_index('unit')
def model_state(u):
    tb = gi.template_basis.get(u, '')
    return {'A_disrupted_consensus': 'v5.1_model_remnant(BTx623_disrupted)', 'A_missing_in_btx623_consensus': 'absent_from_v5.1',
            'missing_no_A_consensus_single_outgroup_ortholog': 'absent_from_v5.1', 'A_corrected_model': 'v5.1_model_corrected'}.get(tb, tb or 'not_in_census_matrix')
rows = []; per = []
for bk in ('G_headline', 'G_assoc'):
    for t in traits:
        A_ = GL[(GL.kind == 'G_scanA') & (GL.trait == t)]; B_ = GL[(GL.kind == bk) & (GL.trait == t)]
        At, Bt = set(A_.gname), set(B_.gname); As, Bs = set(A_.gname[A_.gene_hit]), set(B_.gname[B_.gene_hit])
        per.append(dict(B_coding=bk, trait=t, testable_A=len(At), testable_B=len(Bt), testable_both=len(At & Bt),
                        sig_A=len(As), sig_B=len(Bs), sig_both=len(As & Bs), sig_A_only=len(As - Bs), sig_B_only=len(Bs - As),
                        bonf_A=A_.bonf_gene.iat[0] if len(A_) else np.nan, bonf_B=B_.bonf_gene.iat[0] if len(B_) else np.nan))
        for g in As | Bs:
            u = g + '#primary'
            ra = A_[A_.gname == g]; rb = B_[B_.gname == g]
            ty = atypes.get(u, set())
            rows.append(dict(B_coding=bk, trait=t, gene=g, set='both' if g in As and g in Bs else 'A_only' if g in As else 'B_only',
                             p_A=ra.p_lrt.iat[0] if len(ra) else np.nan, R2_A=ra.R2_LR.iat[0] if len(ra) else np.nan,
                             nLoF_A=ra.n_LoF.iat[0] if len(ra) else np.nan, testable_A=g in At,
                             p_B=rb.p_lrt.iat[0] if len(rb) else np.nan, R2_B=rb.R2_LR.iat[0] if len(rb) else np.nan,
                             nLoF_B=rb.n_LoF.iat[0] if len(rb) else np.nan, testable_B=g in Bt,
                             BTx623_LoF=gi.BTx623_status.get(u, '') == 'LoF', allele_types=','.join(sorted(ty)),
                             has_structural_allele=bool(ty & STRUCT), only_structural_alleles=bool(ty) and ty <= STRUCT,
                             v51_model=model_state(u)))
SETS = pd.DataFrame(rows); PER = pd.DataFrame(per)
SETS.to_csv(f'{a.out}/AB_gene_sets.tsv', sep='\t', index=False, float_format='%.4g')
PER.to_csv(f'{a.out}/AB_counts_per_trait.tsv', sep='\t', index=False, float_format='%.4g')
L += ['## 1. Gene sets (trait x gene, own Bonferroni)', '', PER.groupby('B_coding')[['testable_A', 'testable_B', 'sig_A', 'sig_B', 'sig_both', 'sig_A_only', 'sig_B_only']].sum().to_string(), '']
if len(SETS):
    bo = SETS[SETS.set == 'B_only'].drop_duplicates(['B_coding', 'gene'])
    L += ['### B-only significant genes (distinct genes, union over traits)', '',
          bo.groupby('B_coding').agg(n=('gene', 'count'), BTx623_LoF=('BTx623_LoF', 'sum'), testable_in_A=('testable_A', 'sum'),
                                     any_structural_allele=('has_structural_allele', 'sum'), only_structural_alleles=('only_structural_alleles', 'sum')).to_string(), '',
          bo.groupby(['B_coding', 'v51_model']).size().to_string(), '']

# ---------------------------------------------------------------- 3. A peaks on remnant / paralog genes
A_hits = GL[(GL.kind == 'G_scanA') & GL.gene_hit].copy()
B_hits = GL[GL.kind.isin(['G_headline', 'G_assoc']) & GL.gene_hit]
pk = []
for _, r in A_hits.iterrows():
    u = r.unit
    near = B_hits[(B_hits.trait == r.trait) & (B_hits.chr == r.chr) & (B_hits.gname != r.gname) &
                  (B_hits.start <= r.end + a.window) & (B_hits.end >= r.start - a.window)]
    pk.append(dict(trait=r.trait, gene_A=r.gname, p_A=r.p_lrt, census_model=model_state(u), census_BTx623_status=gi.BTx623_status.get(u, ''),
                   B_tested_same_gene=bool(((GL.kind == 'G_assoc') & (GL.trait == r.trait) & (GL.gname == r.gname)).any()),
                   B_hit_same_gene=bool(((B_hits.trait == r.trait) & (B_hits.gname == r.gname)).any()),
                   B_hits_nearby_other_gene=','.join(sorted(set(near.gname))), best_p_B_nearby=near.p_lrt.min() if len(near) else np.nan))
PK = pd.DataFrame(pk)
if len(PK):
    PK['flag'] = np.where(PK.census_model.str.contains('remnant') | (PK.census_BTx623_status == 'LoF'), 'A_peak_on_remnant/BTx623-LoF_model',
                          np.where((PK.B_hits_nearby_other_gene != '') & ~PK.B_hit_same_gene, 'A_peak_near_different_B_gene', ''))
    PK.to_csv(f'{a.out}/AB_A_peaks.tsv', sep='\t', index=False, float_format='%.4g')
    L += ['## 3. A peaks: remnant models / neighbouring B genes', '', PK.flag.value_counts().to_string(), '']
y1 = GL[GL.gname.isin(['Sobic.001G398100', 'Sobic.001G398200']) & GL.kind.isin(['G_scanA', 'G_headline', 'G_assoc']) & GL.trait.str.startswith('seed_')]
y1[['trait', 'kind', 'gname', 'n_LoF', 'n_intact', 'p_lrt', 'R2_LR', 'gene_hit']].to_csv(f'{a.out}/AB_Y1_worked_case.tsv', sep='\t', index=False, float_format='%.4g')
L += ['### Y1 worked case (001G398100 = exon-3 remnant in BTx623; 001G398200 = paralog)', '',
      y1.pivot_table(index='trait', columns=['kind', 'gname'], values='p_lrt', aggfunc='first').to_string(), '']

# ---------------------------------------------------------------- 2. core loci: R2_LR and cross-year (section-5 method)
class LMM:   # copied from section5_multilocus/scripts/multilocus_models.py
    def __init__(self, K=None, eig=None):
        S, U = eig if eig is not None else np.linalg.eigh(K)
        S = np.where(S < 1e-10, 0.0, S)
        self.S, self.U = S, U
    def _ll(self, loglam, yt, Xt):
        H = np.exp(loglam) * self.S + 1.0
        Xw = Xt / H[:, None]; XtX = Xt.T @ Xw
        b = np.linalg.solve(XtX, Xw.T @ yt); r = yt - Xt @ b; n = len(yt)
        s2 = (r * r / H).sum() / n
        return -0.5 * n * (np.log(2 * np.pi * s2) + 1) - 0.5 * np.log(H).sum(), b, s2, XtX
    def fit(self, y, X):
        yt, Xt = self.U.T @ y, self.U.T @ X
        LD = np.log(0.999 / 0.001)   # v5: PANICLE's h2 range [0.001, 0.999] (lambda = vg/ve in [0.001/0.999, 0.999/0.001])
        grid = np.linspace(-LD, LD, 41)
        lls = [self._ll(t, yt, Xt)[0] for t in grid]
        k = int(np.argmax(lls)); lo, hi = grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]
        res = minimize_scalar(lambda t: -self._ll(t, yt, Xt)[0], bounds=(lo, hi), method='bounded', options={'xatol': 1e-6})
        t = res.x if -res.fun > lls[k] else grid[k]
        ll, b, s2, XtX = self._ll(t, yt, Xt)
        return dict(ll=ll, beta=b)
def impute(X):
    X = X.copy()
    for j in range(X.shape[1]):
        m = np.isnan(X[:, j])
        if m.any(): X[m, j] = np.nanmean(X[~m, j]) if (~m).any() else 0.0
    return X
def ols_res(y, X):
    b, *_ = np.linalg.lstsq(X, y, rcond=None); return y - X @ b

CORE = {'Y1': 'Sobic.001G398100', 'SbLAC14': 'Sobic.004G236000', 'Tan1': 'Sobic.004G280800', 'Tan2': 'Sobic.002G076600'}
def vec(kind, gene):
    m = mk[(mk.kind == kind) & (mk.unit == gene + '#primary')]
    if not len(m): return None
    v = G[m.index[0]].astype(float); return np.where(v < 0, np.nan, 2 * v)
CUR = {}
ai = a.prep + '/curated_allele_indicators_916.tsv'; tc = a.prep + '/curated_tan_calls_916.tsv'
if os.path.exists(ai):
    d = pd.read_csv(ai, sep='\t').set_index('line').reindex(lines)
    CUR['Y1'] = 2.0 * d.y1_anyLoF.values; CUR['SbLAC14'] = 2.0 * d.lac14_anyLoF.values
if os.path.exists(tc):
    d = pd.read_csv(tc, sep='\t').set_index('line').reindex(lines)
    for k in ('Tan1', 'Tan2'):
        s = d[f'{k}_status']; CUR[k] = np.where(s == 'LoF', 2.0, np.where(s == 'functional', 0.0, np.nan))
CODES = {'A_scanA': lambda l: vec('G_scanA', CORE[l]), 'B_census_assoc': lambda l: vec('G_assoc', CORE[l]),
         'B_census_headline': lambda l: vec('G_headline', CORE[l]),
         'B_old_matrix_assoc': lambda l: vec('M_assoc', CORE[l]), 'curated_section3': lambda l: CUR.get(l)}
MODELS = [(k, [k]) for k in CORE] + [('core4_joint', list(CORE))]
pairs = [(f'seed_{x}_NE2021', f'seed_{x}_NE2025') for x in ('L', 'a', 'b')] + [('seed_PC1_NE2021', 'seed_PC1_NE2025')]
DATA = {}
CHROM = {'Y1': '1', 'SbLAC14': '4', 'Tan1': '4', 'Tan2': '2', 'core4_joint': '1'}
for t in sorted({x for p in pairs for x in p}):
    keep, y, Ks, cov, _ = model_inputs(lines, P[t].to_dict(), t)
    W = Ks.W.copy(); rx = np.array([lines.index(s) for s in keep])
    DATA[t] = (keep, y, W, rx, {c: LMM(K=Ks.K[c]) for c in set(CHROM.values())})
ins = []; cy = []
for cod, f in CODES.items():
    for key, loci in MODELS:
        cols = [f(l) for l in loci]
        if any(c is None for c in cols):
            ins.append(dict(coding=cod, model=key, note='locus not codable: ' + ','.join(l for l, c in zip(loci, cols) if c is None))); continue
        Xall = np.column_stack(cols)
        for t, (keep, y, W, rx, mm) in DATA.items():
            m = mm[CHROM[key]]
            X = impute(Xall[rx]); ok = X.std(0) > 0
            f0 = m.fit(y, W); f1 = m.fit(y, np.column_stack([W, X[:, ok]]))
            lrt = 2 * (f1['ll'] - f0['ll']); n = len(y)
            ins.append(dict(coding=cod, model=key, trait=t, n=n, df=int(ok.sum()), LRT=lrt, p=chi2.sf(lrt, int(ok.sum())) if ok.sum() else 1,
                            R2_LR=1 - np.exp(-lrt / n), n_carriers=int((Xall[rx] == 2).sum())))
        for t1, t2 in pairs:
            for tx, ty in ((t1, t2), (t2, t1)):
                kx, yx, Wx, rxx, mmx = DATA[tx]; ky, yy, Wy, ryy, _ = DATA[ty]; mx = mmx[CHROM[key]]
                posy = {s: i for i, s in enumerate(ky)}
                sh = [i for i, s in enumerate(kx) if s in posy]; shy = np.array([posy[kx[i]] for i in sh])
                X = impute(Xall[rxx]); ok = X.std(0) > 0
                fit = mx.fit(yx, np.column_stack([Wx, X[:, ok]]))
                pred = X[sh][:, ok] @ fit['beta'][Wx.shape[1]:]
                yo = yy[shy]; Wo = Wy[shy]
                r = np.corrcoef(pred, yo)[0, 1] if pred.std() > 0 else np.nan
                rp = np.corrcoef(ols_res(pred, Wo), ols_res(yo, Wo))[0, 1] if pred.std() > 0 else np.nan
                cy.append(dict(coding=cod, model=key, train=tx, test=ty, n_shared=len(sh), r=r, r2=r * r, r2_partial_PCs=rp * rp))
INS = pd.DataFrame(ins); CY = pd.DataFrame(cy)
INS.to_csv(f'{a.out}/AB_core_loci_insample.tsv', sep='\t', index=False, float_format='%.4g')
CY.to_csv(f'{a.out}/AB_core_loci_crossyear.tsv', sep='\t', index=False, float_format='%.4g')
if 'trait' in INS:
    L += ['## 2. Core loci: in-sample R2_LR (kinship + 5 PCs)', '', INS.dropna(subset=['trait']).pivot_table(index=['model', 'trait'], columns='coding', values='R2_LR').round(3).to_string(), '']
    L += [INS[INS.trait.isna()].to_string(index=False) if INS.trait.isna().any() else '', '']
if len(CY):
    L += ['## 2. Core loci: cross-year r2 (train -> test)', '', CY.pivot_table(index=['model', 'test'], columns='coding', values='r2').round(3).to_string(), '']

# ---------------------------------------------------------------- 4. coding-flip invariance
t = 'seed_L_NE2025' if 'seed_L_NE2025' in traits else traits[0]
keep, y, Ks, cov, _ = model_inputs(lines, P[t].to_dict(), t)
kix = np.array([lines.index(s) for s in keep])
GLt = GL[(GL.kind == 'G_headline') & (GL.trait == t)]
one = genes[genes.n_alleles == 1].unit
cand = GLt[GLt.unit.isin(one)].sort_values('p_lrt')
u = cand.unit.iat[0]
v = G[mk[(mk.kind == 'G_headline') & (mk.unit == u)].index[0]][kix]
flip = np.where(v < 0, -1, 1 - v).astype(np.int8)
r = run_gemma(None, [('LoF_is_1', v), ('LoF_is_0', flip)], y, Ks, genes.set_index('unit').chr.get(u), tag='flip')
r.to_csv(f'{a.out}/AB_coding_flip_invariance.tsv', sep='\t', index=False, float_format='%.6g')
L += ['## 4. Coding-flip invariance', '', f'trait {t}, unit {u} (one assayed allele; most significant such gene)', '', r[['marker', 'effect_LoF', 'p_wald', 'p_lrt']].to_string(index=False),
      '', f'identical p_lrt: {r.p_lrt.iat[0] == r.p_lrt.iat[1]} (relative difference {abs(r.p_lrt.iat[0] - r.p_lrt.iat[1]) / r.p_lrt.iat[0]:.2e}); effects opposite sign: {np.sign(r.effect_LoF.iat[0]) == -np.sign(r.effect_LoF.iat[1])}', '']
open(f'{a.out}/AB_SUMMARY.md', 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
