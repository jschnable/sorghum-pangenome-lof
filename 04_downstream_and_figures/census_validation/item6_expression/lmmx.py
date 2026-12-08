"""PANICLE conditional-ML fits and Wald t tests for the item 6 expression cohort."""
from pathlib import Path
import sys

import numpy as np
from scipy import stats

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path, ensure_lib_on_path

ensure_lib_on_path()
from lmm_panicle import fit

MODEL = data_path('v5_downstream', 'lof_census_results', 'item6_expression', 'data', 'panicle_model.npz')


def cohort_model(lines):
    """Align the saved cohort to the expression matrix's row order."""
    with np.load(MODEL) as data:
        ids = data['ids'].tolist()
        if len(lines) != 659 or set(ids) != set(lines):
            raise ValueError('The expression lines must match the 659-line PANICLE model')
        row = {line: i for i, line in enumerate(ids)}
        take = [row[line] for line in lines]
        ix = np.ix_(take, take)
        kinship = {c: data[f'K_{c}'][ix] for c in range(1, 11)}
        kinship[None] = data['K_full'][ix]
        return kinship, data['pcs'][take]


def gene_chrom(gene):
    """Sobic v5.1 chromosome encoded in a mapped gene ID."""
    chrom = int(gene[6:9])
    return chrom if 1 <= chrom <= 10 else None


class LineSet:
    def __init__(self, Kg, C, eig=None):
        S, U = np.linalg.eigh(Kg) if eig is None else eig
        self.S = np.clip(S, 0, None)
        self.U = U
        self.C = C
        self.df = len(C) - C.shape[1] - 1

    def test(self, y, X):
        """Return beta, SE and Wald p for each predictor fitted with C."""
        out = np.full((X.shape[1], 3), np.nan)
        if self.df <= 0 or not np.isfinite(y).all() or np.ptp(y) == 0 or not np.isfinite(self.C).all():
            return out[:, 0], out[:, 1], out[:, 2]
        for j, x in enumerate(X.T):
            if not np.isfinite(x).all() or np.ptp(x) == 0:
                continue
            design = np.column_stack([self.C, x])
            if np.linalg.matrix_rank(design) != design.shape[1]:
                continue
            try:
                (_, beta, info, variance), _ = fit(y, design, self.S, self.U)
                if not np.isfinite(variance) or variance <= 0:
                    continue
                inv_last = np.linalg.inv(info)[-1, -1]
                if not np.isfinite(inv_last) or inv_last <= 0:
                    continue
                se = np.sqrt(variance * inv_last)
                if se <= 0 or not np.isfinite(se):
                    continue
                out[j] = beta[-1], se, 2 * stats.t.sf(abs(beta[-1] / se), self.df)
            except np.linalg.LinAlgError:
                continue
        return out[:, 0], out[:, 1], out[:, 2]

    def screen_prep(self, y):
        """Precompute EMMAX null whitening and covariate projection once per response."""
        if self.df <= 0 or not np.isfinite(y).all() or np.ptp(y) == 0 or not np.isfinite(self.C).all():
            return None
        _, logd = fit(y, self.C, self.S, self.U)
        scale = 1.0 / np.sqrt(self.S + np.exp(logd))
        Q, _ = np.linalg.qr((self.U.T @ self.C) * scale[:, None])
        yw = (self.U.T @ y) * scale
        yw -= Q @ (Q.T @ yw)
        yy = float(yw @ yw)
        if not np.isfinite(yy) or yy <= 1e-12:
            return None
        return scale, Q, yw, yy

    def screen_with_prep(self, prep, X):
        """Signed Wald z for columns of X using precomputed EMMAX null projection."""
        if prep is None or X.shape[1] == 0:
            return np.full(X.shape[1], np.nan)
        scale, Q, yw, yy = prep
        xw = (self.U.T @ X) * scale[:, None]
        xw -= Q @ (Q.T @ xw)
        xx = np.sum(xw ** 2, axis=0)
        xx = np.where(xx >= 1e-12, xx, np.nan)
        xy = yw @ xw
        rss = yy - (xy ** 2) / xx
        # Clamp tiny floating-point cancellation only; leave genuinely invalid values NaN
        rss = np.where((rss < 0.0) & (rss >= -1e-10 * yy), 0.0, rss)
        rss = np.where(rss > 0.0, rss, np.nan)
        s2 = rss / self.df
        t = xy / np.sqrt(xx * s2)
        return np.sign(t) * stats.norm.isf(np.clip(stats.t.sf(np.abs(t), self.df), 1e-300, 1.0))

    def screen(self, y, X):
        """Signed Wald z with the variance ratio fixed at the PANICLE null fit."""
        prep = self.screen_prep(y)
        return self.screen_with_prep(prep, X)


from sorghum_stats import bh_fdr as _bh_fdr, rank_int as int_transform


def bh(p):
    return _bh_fdr(p, nan_policy='propagate')
