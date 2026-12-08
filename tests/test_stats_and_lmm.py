"""Synthetic-data unit tests for sorghum_stats.py and lmm_panicle.py."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import paths
import sorghum_stats as SS

paths.ensure_lib_on_path()
import lmm_panicle as LP


def test_bh_fdr_matches_scipy() -> None:
    rng = np.random.default_rng(42)
    p = np.concatenate([rng.uniform(0, 0.05, 10), rng.uniform(0.05, 1.0, 40)])
    q_ours = SS.bh_fdr(p, nan_policy="propagate")
    q_scipy = stats.false_discovery_control(p, method="bh")
    np.testing.assert_allclose(q_ours, q_scipy, rtol=1e-12, atol=1e-12)


def test_bh_fdr_nan_policies() -> None:
    p = np.array([0.01, np.nan, 0.04, 0.5])
    q_prop = SS.bh_fdr(p, nan_policy="propagate")
    assert np.isnan(q_prop[1])
    np.testing.assert_allclose(q_prop[[0, 2, 3]], [0.03, 0.06, 0.5], rtol=1e-12)

    q_one = SS.bh_fdr(p, nan_policy="one")
    assert q_one[1] == 1.0
    np.testing.assert_allclose(q_one[[0, 2, 3]], [0.04, 0.08, 2.0 / 3.0], rtol=1e-12)


def test_rank_int_1d_and_2d() -> None:
    x = np.array([10.0, np.nan, 1.0, 5.0, 20.0])
    z = SS.rank_int(x)
    assert np.isnan(z[1])
    assert z[2] < z[3] < z[0] < z[4]
    assert abs(np.nanmean(z)) < 1e-12

    M = np.column_stack([x, np.array([4.0, 3.0, 2.0, 1.0, 0.0])])
    Z = SS.rank_int(M)
    assert Z.shape == M.shape
    np.testing.assert_allclose(Z[:, 0], z, equal_nan=True)
    assert Z[4, 1] < Z[0, 1]


def test_npy_streaming_matches_np_load(tmp_path: Path) -> None:
    rng = np.random.default_rng(7)
    arr = rng.integers(0, 3, size=(25, 100), dtype=np.uint8)
    fpath = tmp_path / "hmm.npy"
    np.save(fpath, arr)

    shape, dtype, offset = SS.open_npy_meta(fpath)
    assert shape == (25, 100)
    assert dtype == np.uint8

    rows = np.array([0, 5, 12, 24])
    with open(fpath, "rb") as fh:
        sub = SS.read_npy_rows_chunk(fh, offset, shape[1], dtype.itemsize, dtype, rows, 17, 33)
    np.testing.assert_array_equal(sub, arr[rows, 17:50])


def test_reml_wald_and_h2_recovery() -> None:
    rng = np.random.default_rng(123)
    n = 120
    Z = rng.normal(size=(n, 40))
    K = (Z @ Z.T) / Z.shape[1]
    K = 0.5 * (K + K.T)
    S, U = np.linalg.eigh(K)
    S = np.clip(S, 0.0, None)

    W = np.column_stack([np.ones(n), rng.normal(size=(n, 2))])
    g = rng.binomial(2, 0.3, size=n).astype(float)
    u = U @ (np.sqrt(S) * rng.normal(scale=1.2, size=n))
    e = rng.normal(scale=0.8, size=n)
    y = 1.5 * g + W @ np.array([2.0, -0.5, 0.4]) + u + e

    # REML Wald should strongly recover beta ~= 1.5 and high h2
    n_fit, beta, se, p, h2 = SS.lmm_wald_reml(y, W, K, g)
    assert n_fit == n
    assert abs(beta - 1.5) < 3.5 * se
    assert p < 1e-10
    assert 0.25 < h2 < 0.95

    # Grid h2 on null covariates should be consistent with h2 > 0.2
    h2_grid = SS.reml_h2_grid(y, np.column_stack([W, g]), S, U.T)
    assert abs(h2_grid - h2) < 0.05


def test_reml_profile_contrasts_matches_reml_ll() -> None:
    rng = np.random.default_rng(99)
    n = 60
    Z = rng.normal(size=(n, 20))
    K = (Z @ Z.T) / 20.0
    S, U = np.linalg.eigh(K)
    S = np.clip(S, 0.0, None)
    X = np.column_stack([np.ones(n), rng.normal(size=(n, 2))])
    y = rng.normal(size=n)

    Xr = U.T @ X
    yr = U.T @ y
    prof = SS.reml_profile_contrasts(yr[:, None], Xr, S)
    grid = np.linspace(-4.0, 4.0, 17)
    ll_prof = prof(grid)[:, 0]
    ll_direct = np.array([SS.reml_ll_logdelta(yr, Xr, S, float(ld))[0] for ld in grid])
    # Exact REML profiles differ only by an additive constant independent of logd
    diffs = ll_prof - ll_direct
    np.testing.assert_allclose(diffs, diffs[0], rtol=1e-7, atol=1e-7)


def test_lmm_panicle_lrt_recovers_signal_and_matches_ols_when_K_zero() -> None:
    rng = np.random.default_rng(2026)
    n = 100
    W = np.column_stack([np.ones(n), rng.normal(size=(n, 2))])
    x = rng.binomial(2, 0.35, size=n).astype(float)
    y = 0.8 * x + W @ np.array([1.0, 0.5, -0.3]) + rng.normal(scale=0.6, size=n)

    # When K = 0, LMM reduces to exact OLS ML
    K0 = np.zeros((n, n))
    beta, p, h2 = LP.lmm_lrt(y, np.column_stack([W, x]), K0, method="conditional")
    ols_b = np.linalg.lstsq(np.column_stack([W, x]), y, rcond=None)[0]
    np.testing.assert_allclose(beta, ols_b[-1], rtol=1e-4, atol=1e-4)
    assert p < 1e-8
    assert 0.0 <= h2 <= 1.0
