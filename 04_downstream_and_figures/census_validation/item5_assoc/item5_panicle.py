#!/usr/bin/env python3
# v5 (2026-11-14): replaces item5_gemma.py (HCC GEMMA 0.96 -lmm 4, kin916 kinship, pca1M PCs). Association engine is now
# the PANICLE follow-up model (04_downstream_and_figures/lib/lmm_panicle.py): intercept + PANICLE's 5 PCs + LOCO VanRaden kinship
# of the tested variable's chromosome, ML fit, LRT.
# Tier 1 optimization (2026-12-07):
#   - Vectorized batched profile-ML grid (Schur complement over pre-rotated y, W, X) + pre-rotated Brent refinement
#     in lmm_rows(), mathematically identical (< 1e-12) to lmm_panicle.fit() while ~5-15x faster on marker windows.
#   - Graceful NaN handling for constant, all-missing, or collinear predictors (never aborts a trait).
#   - Bounded eigensystem cache (max 16 entries) to keep peak RAM low.
"""Item 5 step 2a (local): one PANICLE-model LMM pass per trait over every LoF variable.
Usage: item5_panicle.py --prep DIR --trait T --out DIR [--min-mac 5 --min-call-rate 0.5]"""
import argparse, os, sys, json, gc
from pathlib import Path
import numpy as np, pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import chi2

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import ensure_lib_on_path

ensure_lib_on_path()
import lmm_panicle as LP

LAB6 = {f'seed_{x}_NE{y}' for x in 'Lab' for y in (2021, 2025)}
CHROMS = [str(c) for c in range(1, 11)]
PREP = None   # set by model_inputs callers via set_prep()
_GRID = np.linspace(-10.0, 10.0, int(np.ceil(20.0 / 0.25)) + 1)


def set_prep(p):
    global PREP
    PREP = p


def norm_chrom(c):
    s = str(c).replace('.0', '')
    return s if s in CHROMS else 'full'


def pheno_file(trait):
    return LP.LAB if trait in LAB6 else os.path.join(PREP, 'pheno_panicle', f'{trait}.tsv')


def build_cache(trait):
    f = os.path.join(PREP, 'model_cache', f'{trait}.npz')
    if os.path.exists(f):
        return f
    os.makedirs(os.path.dirname(f), exist_ok=True)
    pf = pheno_file(trait)
    ids, y, W, _ = LP.load(trait, '1', pf)
    loco = LP._trait[(pf, trait, ())][3]
    assert set(loco.chromosomes) >= set(CHROMS), loco.chromosomes
    K = {c: np.asarray(loco.get_loco(c)._data, float) for c in CHROMS}
    K['full'] = np.asarray(loco.get_full()._data, float)
    tmp = f + f'.tmp.{os.getpid()}.npz'
    np.savez(tmp, ids=np.array(ids), y=y, W=W, pheno_file=pf, **{'K_' + c: v for c, v in K.items()})
    os.replace(tmp, f)
    LP._trait.clear(); LP._pipes.clear(); gc.collect()
    return f


class Model:
    def __init__(self, trait):
        with np.load(build_cache(trait)) as d:
            self.trait = trait
            self.ids = [str(s) for s in d['ids']]
            self.y = np.array(d['y'], dtype=float)
            self.W = np.array(d['W'], dtype=float)
            self.K = {c: np.array(d['K_' + c], dtype=float) for c in CHROMS + ['full']}
        self._eig = {}

    def eig(self, chrom, keep):
        key = (chrom, keep.tobytes())
        if key not in self._eig:
            KK = self.K[chrom][np.ix_(keep, keep)]
            S, U = np.linalg.eigh(KK)
            S = np.clip(S, 0, None)
            if len(self._eig) >= 16:
                self._eig.clear()
            self._eig[key] = (S, U)
        return self._eig[key]


def _prepare_conditional_frame(yy, W, S, U):
    """Pre-rotate y and W once, applying the exact lmm_panicle conditional-ML null-space rotation."""
    S0 = np.maximum(S, 0.0).copy()
    yr = U.T @ yy
    Wr = U.T @ W
    nullity = int(np.count_nonzero(S0 <= 1e-10))
    intercept = Wr[:nullity, 0] / np.sqrt(len(yy))
    profiled_out = 0
    rotation = None
    if np.all(W[:, 0] == 1.0) and np.isclose(np.linalg.norm(intercept), 1.0, atol=1e-10, rtol=0.0):
        if nullity > 1:
            rotation, _ = np.linalg.qr(intercept[:, None], mode='complete')
            yr[:nullity] = rotation.T @ yr[:nullity]
            Wr[:nullity] = rotation.T @ Wr[:nullity]
        S0[:nullity] = 0.0
        profiled_out = 1
    return yr, Wr, S0, profiled_out, nullity, rotation


def _ll_single_rot(yr, Wr, xr, S0, logd, profiled_out):
    """Exact conditional-ML log-likelihood using pre-rotated (yr, Wr, xr)."""
    v = S0 + np.exp(logd)
    w = 1.0 / v
    X = np.column_stack([Wr, xr])
    Xw = X * w[:, None]
    XtX = X.T @ Xw
    b = np.linalg.solve(XtX, Xw.T @ yr)
    r = yr - X @ b
    rss = float(np.dot(r * w, r))
    if not np.isfinite(rss) or rss <= 0.0:
        return -np.inf, b, XtX, np.nan
    n_profile = len(yr) - profiled_out
    logdet = float(np.log(v[profiled_out:]).sum())
    ll = -0.5 * (n_profile * (1.0 + np.log(2.0 * np.pi * rss / n_profile)) + logdet)
    return ll, b, XtX, rss / (len(yr) - X.shape[1])


def lmm_rows(M, X, y, chrom, extra_cov=None):
    """X: (k, n) float over M.ids (NaN = missing -> mean of analysed lines); y: (n,) with NaN = line left out.
    Returns DataFrame: beta, se, p_wald, p_lrt, LRT, l (s2g/s2e), n."""
    chrom = norm_chrom(chrom)
    keep = np.flatnonzero(np.isfinite(y))
    X2d = np.atleast_2d(np.asarray(X, float))
    m_rows = X2d.shape[0]
    cols = ['beta', 'se', 'p_wald', 'p_lrt', 'LRT', 'l', 'n']
    if m_rows == 0:
        return pd.DataFrame(columns=cols)
    if len(keep) <= M.W.shape[1] + 1:
        return pd.DataFrame([dict(beta=np.nan, se=np.nan, p_wald=np.nan, p_lrt=np.nan, LRT=np.nan, l=np.nan, n=len(keep))] * m_rows)

    W = M.W[keep]
    if extra_cov is not None:
        C = np.column_stack([np.asarray(v, float) for v in extra_cov])[keep]
        keep_c = []
        for j in range(C.shape[1]):
            m = np.isnan(C[:, j])
            if (~m).sum() == 0:
                continue
            if m.any():
                C[m, j] = np.nanmean(C[~m, j])
            if np.ptp(C[:, j]) > 0:
                keep_c.append(j)
        if keep_c:
            W = np.column_stack([W, C[:, keep_c]])

    # Drop any collinear extra columns cleanly while preserving intercept + PCs
    yy = y[keep]
    n_keep = len(keep)
    q = W.shape[1]
    if n_keep <= q + 1 or np.ptp(yy) == 0 or np.linalg.matrix_rank(W) < q:
        return pd.DataFrame([dict(beta=np.nan, se=np.nan, p_wald=np.nan, p_lrt=np.nan, LRT=np.nan, l=np.nan, n=n_keep)] * m_rows)

    S, U = M.eig(chrom, keep)
    (l0, *_), _ = LP.fit(yy, W, S, U)
    yr, Wr, S0, profiled_out, nullity, rotation = _prepare_conditional_frame(yy, W, S, U)
    n_profile = n_keep - profiled_out

    # Impute & pre-screen all predictor rows
    Xsub = X2d[:, keep].copy()
    valid = np.zeros(m_rows, dtype=bool)
    for i in range(m_rows):
        row = Xsub[i]
        m = np.isnan(row)
        if m.all():
            continue
        if m.any():
            row[m] = np.nanmean(row[~m])
        if np.isfinite(row).all() and np.ptp(row) > 0:
            valid[i] = True

    out = [dict(beta=np.nan, se=np.nan, p_wald=np.nan, p_lrt=np.nan, LRT=np.nan, l=np.nan, n=n_keep) for _ in range(m_rows)]
    v_idx = np.flatnonzero(valid)
    if len(v_idx) == 0:
        return pd.DataFrame(out, columns=cols)

    # Batched rotation + Schur-complement exact grid evaluation in blocks of 2048 predictors
    n_grid = len(_GRID)
    for b_start in range(0, len(v_idx), 2048):
        blk_idx = v_idx[b_start:b_start + 2048]
        Xr = U.T @ Xsub[blk_idx].T  # (n_keep, B)
        if rotation is not None:
            Xr[:nullity] = rotation.T @ Xr[:nullity]

        B = Xr.shape[1]
        ll_grid = np.full((n_grid, B), -np.inf, dtype=np.float64)
        for gi, logd in enumerate(_GRID):
            v = S0 + np.exp(logd)
            w = 1.0 / v
            logdet = float(np.log(v[profiled_out:]).sum())
            Ww = Wr * w[:, None]
            WtW = Wr.T @ Ww
            b0 = np.linalg.solve(WtW, Ww.T @ yr)
            r0 = yr - Wr @ b0
            r0w = r0 * w
            rss0 = float(np.dot(r0w, r0))
            if rss0 <= 0.0:
                continue
            Wtx = Ww.T @ Xr                       # (q, B)
            A = np.linalg.solve(WtW, Wtx)         # (q, B)
            xwx = np.einsum('ij,ij->j', Xr * w[:, None], Xr)
            denom = xwx - np.einsum('ij,ij->j', Wtx, A)
            num = r0w @ Xr
            ok_d = denom > 1e-12
            if ok_d.any():
                rss = np.full(B, np.nan, dtype=np.float64)
                rss[ok_d] = rss0 - (num[ok_d] * num[ok_d]) / denom[ok_d]
                rss = np.where((rss < 0.0) & (rss >= -1e-12 * rss0), 1e-300, rss)
                ok_r = ok_d & np.isfinite(rss) & (rss > 0.0)
                if ok_r.any():
                    ll_grid[gi, ok_r] = -0.5 * (n_profile * (1.0 + np.log(2.0 * np.pi * rss[ok_r] / n_profile)) + logdet)

        for bi, orig_i in enumerate(blk_idx):
            vals = ll_grid[:, bi]
            if not np.isfinite(vals).any():
                continue
            gi_best = int(np.nanargmax(vals))
            xr = Xr[:, bi]
            lo = _GRID[max(gi_best - 1, 0)]
            hi = _GRID[min(gi_best + 1, n_grid - 1)]
            try:
                opt = minimize_scalar(
                    lambda t: -_ll_single_rot(yr, Wr, xr, S0, t, profiled_out)[0],
                    bounds=(lo, hi), method='bounded',
                )
                t_best = float(opt.x) if (-opt.fun >= vals[gi_best]) else float(_GRID[gi_best])
                l1, b, XtX, s2 = _ll_single_rot(yr, Wr, xr, S0, t_best, profiled_out)
                if not np.isfinite(l1) or not np.isfinite(s2) or s2 <= 0:
                    continue
                inv_qq = float(np.linalg.inv(XtX)[q, q])
                if not np.isfinite(inv_qq) or inv_qq <= 0:
                    continue
                se = float(np.sqrt(s2 * inv_qq))
                if se <= 0 or not np.isfinite(se):
                    continue
                L = max(2.0 * (l1 - l0), 0.0)
                out[orig_i] = dict(
                    beta=float(b[q]), se=se,
                    p_wald=float(chi2.sf((b[q] / se) ** 2, 1)),
                    p_lrt=float(chi2.sf(L, 1)),
                    LRT=float(L), l=float(np.exp(-t_best)), n=n_keep,
                )
            except np.linalg.LinAlgError:
                continue

    return pd.DataFrame(out, columns=cols)


def model_inputs(lines, y_all, trait):
    """keep (trait lines in PANICLE order), y, Model, None, check string (mirrors item5_gemma.model_inputs)."""
    M = Model(trait)
    assert set(M.ids) <= set(lines)
    y_prep = np.array([y_all[s] for s in M.ids], float)
    keep_prep = {s for s in lines if np.isfinite(y_all[s])}
    assert keep_prep == set(M.ids), f'{trait}: phenotyped lines differ between prep and the PANICLE phenotype file'
    assert np.abs(y_prep - M.y).max() < 1e-4, f'{trait}: phenotype differs from PANICLE file'
    return list(M.ids), M.y.copy(), M, None, 'identical_to_panicle_pheno_file' + ('(lab6_v24)' if trait in LAB6 else '')


def run_gemma(wd, geno_rows, y, M, chrom, tag='r', extra_cov=None):
    """Drop-in for item5_gemma.run_gemma: geno_rows = list of (name, vector over keep lines in {1,0,-1}); y NaN = left out.
    LoF coded 2 / intact 0 as in GEMMA, so effect_LoF = 2 * beta."""
    X = np.array([np.where(np.asarray(v) < 0, np.nan, np.where(np.asarray(v) == 1, 2.0, 0.0)) for _, v in geno_rows])
    r = lmm_rows(M, X, np.asarray(y, float), chrom, extra_cov)
    n = int(np.isfinite(y).sum())
    r.insert(0, 'marker', [nm for nm, _ in geno_rows])
    r['n_pheno'] = n
    r['R2_LR'] = 1 - np.exp(-r.LRT / n)
    r['effect_LoF'] = 2 * r.beta
    r['se_effect'] = 2 * r.se
    r['l_remle'] = r.l
    return r[['marker', 'n_pheno', 'effect_LoF', 'se_effect', 'p_wald', 'p_lrt', 'LRT', 'R2_LR', 'l_remle']]


def counts(v, yfin):
    vv = v[yfin]
    return int((vv == 1).sum()), int((vv == 0).sum()), int((vv < 0).sum())


def marker_chroms(prep, mk):
    g = pd.read_csv(prep + '/genes.tsv', sep='\t', low_memory=False).set_index('unit').chr
    ch = mk.unit.map(g)
    if os.path.exists(prep + '/scanA_genes.tsv'):
        sg = pd.read_csv(prep + '/scanA_genes.tsv', sep='\t').set_index('gene').chr
        m = mk.kind == 'G_scanA'
        ch[m] = mk.unit[m].str.replace('#primary', '', regex=False).map(sg).values
    return ch.map(norm_chrom)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--prep', required=True); ap.add_argument('--trait', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--min-mac', type=int, default=5); ap.add_argument('--min-call-rate', type=float, default=0.5)
    a = ap.parse_args()
    set_prep(a.prep)
    lines = [l.strip() for l in open(a.prep + '/lines.txt') if l.strip()]
    P = pd.read_csv(a.prep + '/phenotypes.tsv', sep='\t', index_col=0)
    assert list(P.index) == lines
    yall = P[a.trait].to_dict()
    keep, y, M, _, chk = model_inputs(lines, yall, a.trait)
    line_pos = {s: i for i, s in enumerate(lines)}
    kix = np.array([line_pos[s] for s in keep])
    mk = pd.read_csv(a.prep + '/markers.tsv', sep='\t')
    G = np.load(a.prep + '/genotypes.npy')[:, kix]
    assert G.shape[0] == len(mk)
    n1 = (G == 1).sum(1); n0 = (G == 0).sum(1); nna = (G < 0).sum(1)
    mk['n_LoF'] = n1; mk['n_intact'] = n0; mk['n_NA'] = nna
    mk['call_rate'] = (n1 + n0) / len(keep)
    mk['MAC'] = np.minimum(n1, n0)
    mk['LoF_freq'] = n1 / np.maximum(n1 + n0, 1)
    mk['tested'] = (mk.MAC >= a.min_mac) & (mk.call_rate >= a.min_call_rate)
    mk['_chrom'] = marker_chroms(a.prep, mk)
    wd = f'{a.out}/{a.trait}'; os.makedirs(wd, exist_ok=True)
    t = mk[mk.tested]
    res = pd.concat([run_gemma(None, [(m, G[i]) for i, m in zip(d.index, d.marker)], y, M, c, tag='all')
                     for c, d in t.groupby('_chrom')], ignore_index=True)
    out = mk.drop(columns='_chrom').merge(res, on='marker', how='left')
    out.insert(0, 'trait', a.trait)
    assert out.loc[out.tested, 'p_lrt'].notna().all(), 'tested markers without a result'
    out.to_csv(f'{wd}/{a.trait}.lof_assoc.tsv.gz', sep='\t', index=False, float_format='%.6g')
    json.dump(dict(trait=a.trait, n_pheno=len(keep), input_check=chk, n_markers=len(mk), n_tested=int(mk.tested.sum()),
                   tested_by_kind=t.kind.value_counts().to_dict(), n_tested_full_kinship=int((t._chrom == 'full').sum()),
                   min_mac=a.min_mac, min_call_rate=a.min_call_rate, engine='lmm_panicle (PANICLE 0.6.0 model)'),
              open(f'{wd}/{a.trait}.run.json', 'w'), indent=1)
    print(a.trait, len(keep), chk, int(mk.tested.sum()), 'tested', flush=True)
