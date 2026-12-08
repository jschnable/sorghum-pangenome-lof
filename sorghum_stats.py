"""Shared statistical, REML LMM, and binary NumPy streaming primitives.

Centralizes core numerical routines previously duplicated across modules:
  - ``bh_fdr``: Benjamini-Hochberg FDR (with explicit ``nan_policy='propagate'|'one'``)
  - ``rank_int``: Rank-based inverse normal transformation (Blom offset 0.5)
  - ``reml_ll_logdelta`` / ``lmm_wald_reml``: Exact rotated-eigenspace REML LMM + Wald F-test
  - ``reml_h2_grid``: Grid REML heritability estimator in rotated eigenspace
  - ``reml_profile_contrasts``: Orthonormal residual-contrast REML log-likelihood profiler
  - ``open_npy_meta`` / ``read_npy_rows_chunk``: Zero-mmap streaming reader for 2D ``.npy`` arrays
"""

from __future__ import annotations

from pathlib import Path
from typing import BinaryIO, Callable

import numpy as np
from numpy.lib.format import read_array_header_1_0, read_array_header_2_0, read_magic
from scipy import stats
from scipy.optimize import minimize_scalar

DEFAULT_REML_GRID = np.linspace(-8.0, 8.0, 65)


def bh_fdr(pvals: np.ndarray, *, nan_policy: str = "propagate") -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment.

    Parameters
    ----------
    pvals : array-like
        Raw p-values.
    nan_policy : {'propagate', 'one'}
        - ``'propagate'``: compute FDR over finite entries only; preserve NaN at non-finite positions.
        - ``'one'``: treat non-finite entries as ``1.0`` and retain them in the denominator ``n``
          (preserving Bonferroni/BH study-wide denominators when failed fits yield NA p-values).
    """
    p = np.asarray(pvals, dtype=np.float64)
    if p.size == 0:
        return np.array([], dtype=np.float64).reshape(p.shape)

    if nan_policy == "one":
        flat = p.ravel()
        clean = np.where(np.isfinite(flat), np.clip(flat, 0.0, 1.0), 1.0)
        n = len(clean)
        order = np.argsort(clean, kind="mergesort")
        ranked = clean[order] * n / np.arange(1, n + 1, dtype=np.float64)
        ranked = np.minimum.accumulate(ranked[::-1])[::-1]
        out = np.empty(n, dtype=np.float64)
        out[order] = np.minimum(ranked, 1.0)
        return out.reshape(p.shape)

    if nan_policy == "propagate":
        q = np.full(p.shape, np.nan, dtype=np.float64)
        ok = np.isfinite(p)
        pv = np.clip(p[ok], 0.0, 1.0)
        n = len(pv)
        if n == 0:
            return q
        order = np.argsort(pv, kind="mergesort")
        ranked = pv[order] * n / np.arange(1, n + 1, dtype=np.float64)
        ranked = np.minimum.accumulate(ranked[::-1])[::-1]
        out = np.empty(n, dtype=np.float64)
        out[order] = np.minimum(ranked, 1.0)
        q[ok] = out
        return q

    raise ValueError(f"Unsupported nan_policy={nan_policy!r}; expected 'propagate' or 'one'")


def rank_int(values: np.ndarray) -> np.ndarray:
    """Rank-based inverse normal transformation (Blom offset 0.5) over finite entries."""
    arr = np.asarray(values, dtype=np.float64)
    if arr.ndim == 1:
        out = np.full_like(arr, np.nan)
        ok = np.isfinite(arr)
        n = int(ok.sum())
        if n == 0:
            return out
        out[ok] = stats.norm.ppf((stats.rankdata(arr[ok]) - 0.5) / n)
        return out
    if arr.ndim == 2:
        out = np.empty_like(arr, dtype=np.float64)
        for j in range(arr.shape[1]):
            out[:, j] = rank_int(arr[:, j])
        return out
    raise ValueError(f"rank_int expects 1D or 2D array, got shape {arr.shape}")


def reml_ll_logdelta(
    yr: np.ndarray,
    Xr: np.ndarray,
    S: np.ndarray,
    logd: float,
) -> tuple[float, np.ndarray | None, np.ndarray | None, float | None]:
    """Evaluate exact REML log-likelihood at ``delta = exp(logd)`` in rotated K eigenbasis."""
    d = float(np.exp(logd))
    w = 1.0 / (S + d)
    XtX = Xr.T @ (Xr * w[:, None])
    sign, logdet_XtX = np.linalg.slogdet(XtX)
    if sign <= 0:
        return -1e30, None, None, None
    b = np.linalg.solve(XtX, Xr.T @ (yr * w))
    r = yr - Xr @ b
    n, p = Xr.shape
    s2 = float((r * r * w).sum()) / (n - p)
    if not np.isfinite(s2) or s2 <= 0:
        return -1e30, None, None, None
    ll = -0.5 * ((n - p) * np.log(2.0 * np.pi * s2) + np.log(S + d).sum() + logdet_XtX + (n - p))
    return float(ll), b, XtX, s2


def lmm_wald_reml(
    y: np.ndarray,
    W: np.ndarray,
    K: np.ndarray,
    X_test: np.ndarray,
    *,
    grid: np.ndarray = DEFAULT_REML_GRID,
    min_n: int = 30,
) -> tuple[int, float, float, float, float]:
    """Fit exact REML LMM ``y ~ W + X_test + u`` (``u ~ N(0, sg2 K)``) with Wald F-test on ``X_test``.

    Returns ``(n, beta0, se0, p_value, h2)``.
    """
    y = np.asarray(y, dtype=np.float64)
    W = np.asarray(W, dtype=np.float64)
    X_test = np.asarray(X_test, dtype=np.float64)
    if X_test.ndim == 1:
        X_test = X_test[:, None]
    ok = np.isfinite(y) & np.all(np.isfinite(W), axis=1) & np.all(np.isfinite(X_test), axis=1)
    y = y[ok]
    W = W[ok]
    X_test = X_test[ok]
    if len(y) < min_n or np.any(np.std(X_test, axis=0) < 1e-10):
        return int(len(y)), np.nan, np.nan, np.nan, np.nan
    Xfull = np.column_stack([W, X_test])
    if np.linalg.matrix_rank(Xfull) < Xfull.shape[1]:
        return int(len(y)), np.nan, np.nan, np.nan, np.nan

    KK = K[np.ix_(ok, ok)]
    S, U = np.linalg.eigh(KK)
    S = np.clip(S, 0.0, None)
    yr = U.T @ y
    Xr = U.T @ Xfull
    lls = np.array([reml_ll_logdelta(yr, Xr, S, float(t))[0] for t in grid])
    i = int(np.argmax(lls))
    lo, hi = float(grid[max(i - 1, 0)]), float(grid[min(i + 1, len(grid) - 1)])
    opt = minimize_scalar(lambda t: -reml_ll_logdelta(yr, Xr, S, float(t))[0], bounds=(lo, hi), method="bounded")
    t = float(opt.x) if -opt.fun >= lls[i] else float(grid[i])
    _, b, XtX, s2 = reml_ll_logdelta(yr, Xr, S, t)
    if b is None or XtX is None or s2 is None:
        return int(len(y)), np.nan, np.nan, np.nan, np.nan
    q = W.shape[1]
    k = X_test.shape[1]
    cov = s2 * np.linalg.inv(XtX)
    bt = b[q:]
    cov_t = cov[q:, q:]
    stat = float(bt.T @ np.linalg.solve(cov_t, bt))
    df2 = len(y) - Xfull.shape[1]
    p = float(stats.f.sf(stat / k, k, df2))
    h2 = 1.0 / (1.0 + np.exp(t))
    return int(len(y)), float(bt[0]), float(np.sqrt(cov_t[0, 0])), p, float(h2)


def reml_h2_grid(
    y: np.ndarray,
    X: np.ndarray,
    s: np.ndarray,
    Ut: np.ndarray,
    *,
    grid: np.ndarray | None = None,
) -> float:
    """Grid-search REML heritability ``h2 in [0, 0.99]`` given eigendecomposition ``K = U diag(s) U'``."""
    yt = Ut @ y
    Xt = Ut @ X
    n, q = Xt.shape
    best_ll = -np.inf
    best_h = 0.0
    if grid is None:
        grid = np.r_[np.arange(0.0, 0.99, 0.01), 0.99]
    for h in grid:
        v = h * s + (1.0 - h)
        wv = 1.0 / v
        XtWX = Xt.T @ (Xt * wv[:, None])
        sign, logdet = np.linalg.slogdet(XtWX)
        if sign <= 0 or not np.isfinite(logdet):
            continue
        bta = np.linalg.solve(XtWX, Xt.T @ (yt * wv))
        r = yt - Xt @ bta
        rss = float((r * r * wv).sum())
        if rss <= 0 or not np.isfinite(rss):
            continue
        ll = -0.5 * (np.log(v).sum() + logdet + (n - q) * np.log(rss))
        if ll > best_ll:
            best_ll = ll
            best_h = float(h)
    return best_h


def reml_profile_contrasts(Y: np.ndarray, X: np.ndarray, S: np.ndarray) -> Callable:
    """Return a vectorized REML profile log-likelihood evaluator using orthonormal residual contrasts."""
    Q, R = np.linalg.qr(X, mode="complete")
    if np.linalg.matrix_rank(R) != X.shape[1]:
        raise ValueError("Rank-deficient LMM design matrix")
    residual_basis = Q[:, X.shape[1]:]
    values, vectors = np.linalg.eigh(residual_basis.T @ (S[:, None] * residual_basis))
    contrasts_sq = ((residual_basis @ vectors).T @ Y) ** 2
    df = len(values)
    values = np.maximum(values, 0.0)

    def evaluate(logd, cols=slice(None)):
        v = values + np.exp(np.asarray(logd))[:, None]
        s2 = (1.0 / v) @ contrasts_sq[:, cols] / df
        with np.errstate(divide="ignore"):
            return -0.5 * (df * np.log(s2) + np.log(v).sum(axis=1)[:, None])

    return evaluate


def open_npy_meta(path: Path | str) -> tuple[tuple[int, ...], np.dtype, int]:
    """Read a C-contiguous ``.npy`` file header without mapping the array into process RSS."""
    path = Path(path)
    with open(path, "rb") as f:
        major, minor = read_magic(f)
        if (major, minor) == (1, 0):
            shape, fortran_order, dtype = read_array_header_1_0(f)
        elif (major, minor) == (2, 0):
            shape, fortran_order, dtype = read_array_header_2_0(f)
        else:
            raise ValueError(f"Unsupported .npy version {(major, minor)} in {path}")
        if fortran_order:
            raise ValueError(f"Expected C-contiguous .npy array in {path}")
        offset = f.tell()
    return shape, dtype, offset


def read_npy_rows_chunk(
    fh: BinaryIO,
    data_offset: int,
    n_cols_total: int,
    itemsize: int,
    dtype: np.dtype,
    row_indices: np.ndarray | range,
    col_start: int,
    col_len: int,
) -> np.ndarray:
    """Read ``[col_start : col_start + col_len]`` for selected ``row_indices`` via binary seek."""
    out = np.empty((len(row_indices), col_len), dtype=dtype)
    row_bytes = n_cols_total * itemsize
    col_byte_off = col_start * itemsize
    nbytes = col_len * itemsize
    for idx, r in enumerate(row_indices):
        fh.seek(data_offset + int(r) * row_bytes + col_byte_off)
        out[idx] = np.frombuffer(fh.read(nbytes), dtype=dtype, count=col_len)
    return out
