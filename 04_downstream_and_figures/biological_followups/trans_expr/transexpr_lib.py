"""Shared library for the standardized trans-expression pipeline (paper_figures/trans_expr).
Per-gene REML LMM (GEMMA -lmm 1 equivalent Wald test; code from candidate_followup/chr2_bed_trans/scripts/lmmlib.py,
which reproduced GEMMA 0.96 p_wald), EMMAX/P3D permutation engine, BH FDR and rank-inverse-normal transform.
Works with numpy 1.20 / scipy 1.6 / pandas 1.2 (HCC python/3.9 module)."""
import os, sys, json, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from scipy import special, stats

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path

W = os.environ.get('TRANSEXPR_DIR', str(data_path('v5_downstream', 'paper_figures', 'trans_expr')))
MODEL = data_path('v5_downstream', 'lof_census_results', 'item6_expression', 'data', 'panicle_model.npz')
DATASETS = ['SG2021_leaf']   # published data only; SG2023 excluded (unpublished)
MODELS = {'lmm_e10': dict(k=10, int=False), 'lmm_e0': dict(k=0, int=False), 'lmm_e10_int': dict(k=10, int=True)}
PRIMARY = 'lmm_e10'


def cfg():
    return json.load(open(f'{W}/config/loci.json'))


def analysis(aid):
    return [a for a in cfg()['analyses'] if a['id'] == aid][0]


_cache = {}
def shared():
    if not _cache:
        with np.load(MODEL) as model:
            lines = model['ids']
            _cache['pcs'] = pd.DataFrame(model['pcs'], index=lines)
        _cache['K'] = {}
        _cache['P'] = pd.read_csv(f'{W}/data/predictors.tsv', sep='\t', index_col=0)
        _cache['genes'] = pd.read_csv(f'{W}/data/genes.tsv', sep='\t').set_index('gene')
    return _cache


def kinship(aid, lines):
    """Focal-chromosome PANICLE LOCO kinship in expression-design row order."""
    chrom = int(analysis(aid)['chr'])
    models = shared()['K']
    if chrom not in models:
        with np.load(MODEL) as model:
            ids = model['ids']
            models[chrom] = pd.DataFrame(model[f'K_{chrom}'], index=ids, columns=ids)
    return models[chrom].loc[lines, lines].values


def load_ds(ds):
    with np.load(f'{W}/data/expr_{ds}.npz', allow_pickle=True) as z:
        return {k: z[k] for k in z.files}


def design(aid, ds, k):
    """Lines with non-missing predictor in dataset ds; returns lines, x, Y (lines x genes), C (intercept+5 gPC+k ePC), E."""
    S = shared(); E = load_ds(ds)
    lines = pd.Index(E['lines'])
    x = S['P'].loc[lines, aid]
    ok = x.notna().values
    li = lines[ok]
    C = [np.ones(ok.sum()), S['pcs'].loc[li].values]
    if k: C.append(E['ePC'][ok, :k])
    return li, x.values[ok], E['Y'][ok].astype(np.float64), np.column_stack(C), E


from sorghum_stats import bh_fdr as _bh_fdr, rank_int as int_transform, reml_profile_contrasts as reml_profile


def bh(p):
    return _bh_fdr(p, nan_policy='propagate')


def lmm(Y, x, C, Kg):
    """Per-gene REML LMM y = x b + C a + g + e, g ~ N(0, sg2 Kg). Wald t test on b (df n - p).
    Returns beta, se, p, h2 (= sg2 / (sg2 + se2))."""
    S, U = np.linalg.eigh(Kg); S = np.clip(S, 0, None)
    X = np.column_stack([x, C]); n, p = X.shape
    Xr, Yr = U.T @ X, U.T @ Y
    G = Y.shape[1]

    profile = reml_profile(Yr, Xr, S)
    grid = np.linspace(np.log(1e-4), np.log(1e4), 41)
    LL = profile(grid)
    best = grid[LL.argmax(0)]
    step = grid[1] - grid[0]; fine = np.linspace(-step, step, 21)
    bestll = LL.max(0); bestd = best.copy()
    for c in np.unique(best):
        idx = np.where(best == c)[0]
        refinement = c + fine
        ll = profile(refinement, idx)
        j = ll.argmax(axis=0)
        better = ll[j, np.arange(len(idx))] > bestll[idx]
        bestd[idx[better]] = refinement[j[better]]
    beta = np.empty(G); se = np.empty(G); pv = np.empty(G)
    for c in np.unique(bestd):
        idx = np.where(bestd == c)[0]
        w = 1 / (S + np.exp(c))
        XtW = (Xr * w[:, None]).T
        XtWXi = np.linalg.pinv(XtW @ Xr)
        Yi = Yr[:, idx]
        B = XtWXi @ (XtW @ Yi)
        s2 = (w[:, None] * (Yi - Xr @ B) ** 2).sum(0) / (n - p)
        se[idx] = np.sqrt(s2 * XtWXi[0, 0]); beta[idx] = B[0]
        pv[idx] = 2 * stats.t.sf(np.abs(B[0] / se[idx]), n - p)
    return beta, se, pv, 1 / (1 + np.exp(bestd))


class Emmax:
    """EMMAX / P3D: per-gene null-model REML delta (161-point grid), genes grouped by delta so that the whitening and
    covariate projection are shared; vectorised Wald z for many permuted predictor columns at once."""
    def __init__(self, Y, C, Kg):
        S, U = np.linalg.eigh(Kg); S = np.clip(S, 0, None); n, p = C.shape
        Cr = U.T @ C; Yr = U.T @ Y
        log_grid = np.linspace(np.log(1e-4), np.log(1e4), 161)
        grid = np.exp(log_grid)
        bd = reml_profile(Yr, Cr, S)(log_grid).argmax(axis=0)
        self.U = U; self.df = n - p - 1; self.groups = []
        self.scores = np.empty_like(Yr)
        for i in np.unique(bd):
            idx = np.where(bd == i)[0]
            sw = np.sqrt(1 / (S + grid[i])); Q, _ = np.linalg.qr(Cr * sw[:, None])
            yw = Yr[:, idx] * sw[:, None]; yw = yw - Q @ (Q.T @ yw)
            self.scores[:, idx] = yw * sw[:, None]
            self.groups.append((idx, sw, Q, (yw ** 2).sum(0)))
        self.G = Y.shape[1]

    def z(self, Xp):
        """Xp: n x B predictor columns -> beta (G x B), z (G x B)."""
        Xr = self.U.T @ Xp
        # Residual expression is orthogonal to Q, so projecting the predictor
        # only changes its sum of squares. Compute all score numerators at once.
        scores = self.scores.T @ Xr
        Bt = np.empty_like(scores); Zt = np.empty_like(scores)
        for idx, sw, Q, yy in self.groups:
            gw = Xr * sw[:, None]; gw = gw - Q @ (Q.T @ gw)
            gg = (gw ** 2).sum(0); gg[gg < 1e-12] = np.nan
            b = scores[idx] / gg                     # genes x B
            s2 = (yy[:, None] - b ** 2 * gg) / self.df
            Bt[idx] = b
            Zt[idx] = b / np.sqrt(s2 / gg)

        def wald_z(t):
            t[:] = -np.sign(t) * special.ndtri(np.maximum(special.stdtr(self.df, -np.abs(t)), 1e-300))

        if Zt.size >= 1_000_000:
            # SciPy's tail ufuncs release the GIL. Large permutation batches
            # can use the same four cores as the BLAS operations above.
            with ThreadPoolExecutor(max_workers=4) as pool:
                list(pool.map(wald_z, np.array_split(Zt, 4, axis=0)))
        else:
            wald_z(Zt)
        return Bt, Zt
