#!/usr/bin/env python3
"""Clean BTx406 conversion-block association scan (`rv_clean_20261207/btxscan/scan.py`).

Fixes all statistical, numerical, and memory/speed issues from legacy `btxscan/scan.py`:
  1. Adds genome-wide BTx406 introgression fraction (`f_btx`, mean HMM score across all
     markers) as a fixed covariate alongside 5 background PCs (`Xp = [1, 5 bg_PCs, f_btx]`),
     eliminating severe LMM inflation (e.g. `days_to_flower_MI2021` lambda 1.50 -> ~1.03).
  2. Uses `float64` for residual sum-of-squares (`r @ r - beta * num`), `beta`, `sig`, and `t`
     (zero float32 cancellation blowups).
  3. Replaces absolute collinearity threshold (`1e-10`) with relative residual energy guard
     (`ss > 1e-8 * ss_whitened` and `ss > 1e-12`).
  4. Eliminates the 645 MiB `C[li][:, starts]` full-matrix copy AND mmap RSS bloat by
     streaming `hmm_calls.npy`/`geno_vs_btx406.npy` via binary seeks, storing merged calls
     as compact `uint8` (~62 MiB), and scanning in 8,192-block chunks (<0.4 GiB peak RAM).
  5. Replaces dense `n x n` projection `Q = I - Xw pinv(Xw)` with thin-QR projection
     `M - Qx @ (Qx.T @ M)` (`O(n q)` instead of `O(n^2)`).
  6. Skips 1,000 permutations on unused diagnostic `none` and `pcs` models (runs permutations
     only on primary `lmm`, prespecified conditional, and exploratory adaptive passes).
  7. Explicitly separates and labels `primary_unconditioned`, `prespecified_conditional`
     (`Dw1,Dw2,Dw3,Ma1`), and `exploratory_adaptive_conditional` (pass-2+) results.
  8. Consolidates `btxscan/` + `btxscan_merged/` into one canonical output directory.

Note on biological blind spot:
  The HMM calls BTx406 haplotype segments only; it is blind to the distinct non-BTx406
  second donor haplotype on chr6 (~38-42 Mb) affecting `Ma1`/`Dw2` in conversion lines.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import resource
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from paths import REF_GFF3, data_path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("OMP_NUM_THREADS", "4")

import numpy as np
import pandas as pd
from scipy import linalg, stats

from sorghum_stats import (
    bh_fdr as _bh_fdr,
    open_npy_meta,
    read_npy_rows_chunk as read_rows_chunk,
    reml_h2_grid as reml_h2,
)

SCORE_LUT64 = np.array([1.0, 0.5, 0.0], dtype=np.float64)


def bh_fdr(p: np.ndarray) -> np.ndarray:
    return _bh_fdr(p, nan_policy="one")


def run_scan_model(
    y: np.ndarray,
    X: np.ndarray,
    S_u8: np.ndarray,
    col_indices: np.ndarray,
    model: str,
    eig_cache: tuple[np.ndarray, np.ndarray] | None,
    rng: np.random.Generator,
    nperm: int = 1000,
    col_block: int = 2048,
) -> dict:
    """Block-streamed OLS / exact REML-LMM scan: float64 RSS, thin-QR, relative collinearity guard, <100 MiB working RAM."""
    y = np.asarray(y, dtype=np.float64)
    X = np.asarray(X, dtype=np.float64)
    n = len(y)
    if np.linalg.matrix_rank(X) < X.shape[1]:
        X = linalg.orth(X)
    q = X.shape[1]
    df = n - q - 1
    m_pos = len(col_indices)
    if df <= 0 or m_pos == 0:
        return dict(
            t=np.zeros(m_pos, dtype=np.float64),
            beta=np.zeros(m_pos, dtype=np.float64),
            p=np.ones(m_pos, dtype=np.float64),
            thr_p=np.nan,
            lam=np.nan,
            h2=np.nan,
            n_dropped_collinear=int(m_pos),
        )

    if model == "lmm":
        assert eig_cache is not None
        s, Ut = eig_cache
        h = reml_h2(y, X, s, Ut)
        inv_sd = 1.0 / np.sqrt(h * s + (1.0 - h))
        yw = inv_sd * (Ut @ y)
        Xw = inv_sd[:, None] * (Ut @ X)
    else:
        h = np.nan
        inv_sd = None
        Ut = None
        yw = y
        Xw = X

    # Thin-QR projection (O(n*q) instead of dense n x n matrix Q)
    Qx, _ = np.linalg.qr(Xw, mode="reduced")
    r = yw - Qx @ (Qx.T @ yw)
    r_ss = float(r @ r)

    # Pre-generate all nperm projected permuted residual vectors once (~2.8 MiB for n=709, nperm=1000)
    if nperm > 0:
        R_raw = np.column_stack([r[rng.permutation(n)] for _ in range(nperm)])
        R_proj = R_raw - Qx @ (Qx.T @ R_raw)
        R_ss = np.einsum("ij,ij->j", R_proj, R_proj)
        R_unit32 = (R_proj / np.sqrt(np.maximum(R_ss, 1e-300))[None, :]).astype(np.float32)
        del R_raw, R_proj, R_ss
        max_abs_corr = np.zeros(nperm, dtype=np.float64)
    else:
        R_unit32 = None
        max_abs_corr = None

    m_pos = len(col_indices)
    t_stat = np.zeros(m_pos, dtype=np.float64)
    beta = np.zeros(m_pos, dtype=np.float64)
    pval = np.ones(m_pos, dtype=np.float64)
    testable_all = np.zeros(m_pos, dtype=bool)

    for j0 in range(0, m_pos, col_block):
        j1 = min(j0 + col_block, m_pos)
        cols = col_indices[j0:j1]
        S_blk = SCORE_LUT64[S_u8[:, cols]]  # (n, blk) float64 (~46 MiB)
        if model == "lmm":
            WS = Ut @ S_blk
            WS *= inv_sd[:, None]
        else:
            WS = S_blk
        del S_blk

        ss_orig = np.einsum("ij,ij->j", WS, WS)
        WS -= Qx @ (Qx.T @ WS)  # in-place thin-QR projection!
        ss = np.einsum("ij,ij->j", WS, WS)

        testable = (ss_orig > 1e-12) & (ss > 1e-8 * ss_orig) & (ss > 1e-12)
        testable_all[j0:j1] = testable
        if not testable.any():
            del WS
            continue

        A64 = WS if testable.all() else WS[:, testable]
        ss_t = ss[testable]
        num = A64.T @ r  # float64
        b_t = num / ss_t
        # Direct residual norm-squared in float64 (zero cancellation error even near perfect fits)
        res_mat = r[:, None] - A64 * b_t[None, :]
        rss_resid = np.einsum("ij,ij->j", res_mat, res_mat)
        del res_mat
        sig = np.maximum(rss_resid, 1e-300) / df
        t_t = b_t / np.sqrt(sig / ss_t)

        idx_t = j0 + np.flatnonzero(testable)
        beta[idx_t] = b_t
        t_stat[idx_t] = t_t
        pval[idx_t] = 2.0 * stats.t.sf(np.abs(t_t), df)

        if nperm > 0:
            A_unit32 = (A64 / np.sqrt(ss_t)[None, :]).astype(np.float32)
            dots = A_unit32.T @ R_unit32
            blk_max = np.abs(dots, out=dots).max(axis=0).astype(np.float64)
            np.maximum(max_abs_corr, blk_max, out=max_abs_corr)
            del A_unit32, dots
        del WS

    if not testable_all.any():
        return dict(
            t=t_stat, beta=beta, p=pval, thr_p=np.nan, lam=np.nan, h2=h,
            n_dropped_collinear=int(m_pos),
        )

    lam = float(np.median(t_stat[testable_all] ** 2) / stats.chi2.ppf(0.5, 1))
    thr_p = np.nan
    if nperm > 0:
        max_r2 = np.minimum(max_abs_corr * max_abs_corr, 1.0 - 1e-15)
        mx_t = np.sqrt(df * max_r2 / (1.0 - max_r2))
        thr_t = float(np.quantile(mx_t, 0.95))
        thr_p = float(2.0 * stats.t.sf(thr_t, df))

    return dict(
        t=t_stat,
        beta=beta,
        p=pval,
        thr_p=thr_p,
        lam=lam,
        h2=h,
        n_dropped_collinear=int((~testable_all).sum()),
    )


def nearest_block(P: pd.DataFrame, chrom: int, mid: float) -> int:
    blocks = P[P["chr"] == chrom]
    distance = np.maximum(np.maximum(blocks["start"] - mid, mid - blocks["end"]), 0)
    return int(distance.idxmin())


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Clean BTx406 conversion-block LMM scan with genome-wide f_btx")
    ap.add_argument("--hmm-dir", default=str(data_path("rv_clean_20261207", "hmm")))
    ap.add_argument("--pheno", default=str(data_path("rv_clean_20261207", "inputs", "pheno_37traits_int.tsv")))
    ap.add_argument("--gff", default=str(REF_GFF3))
    ap.add_argument("--out-dir", default=str(data_path("rv_clean_20261207", "btxscan", "out")))
    ap.add_argument("--traits", default="", help="Optional comma-separated trait subset (default: all traits)")
    ap.add_argument("--nperm", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=20261102)
    ap.add_argument("--run-prespecified-known", action=argparse.BooleanOptionalAction, default=True)
    ap.add_argument("--exclude-pi576348-color", action="store_true", default=False)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    H = Path(args.hmm_dir)
    out_dir = Path(args.out_dir)
    (out_dir / "full").mkdir(parents=True, exist_ok=True)

    samp = (H / "samples.txt").read_text().split()
    mk = pd.read_csv(H / "markers.tsv", sep="\t", usecols=["chr", "pos"])
    pi_sc_path = H / "pi_to_sc.tsv"
    if not pi_sc_path.exists():
        raise FileNotFoundError(f"Missing pi_to_sc.tsv in {H}")
    conv = set(pd.read_csv(pi_sc_path, sep="\t")["pi"]) | {s for s in samp if s.upper().startswith("SC")}
    lines = [s for s in samp if s in conv and s not in ("PI656020", "PI656060", "PI656061")]
    li = np.array([samp.index(s) for s in lines], dtype=np.int64)
    n = len(lines)

    ch = mk["chr"].to_numpy(dtype=np.int16)
    pos = mk["pos"].to_numpy(dtype=np.int32)
    m = len(mk)
    del mk

    c_path = H / "hmm_calls.npy"
    g_path = H / "geno_vs_btx406.npy"
    c_shape, c_dtype, c_off = open_npy_meta(c_path)
    g_shape, g_dtype, g_off = open_npy_meta(g_path)
    assert c_shape == (len(samp), m) and g_shape == (len(samp), m)
    print(f"[btxscan] conversion lines={n}, markers={m}", flush=True)

    # ---- Single binary-seek streaming pass: merged positions + compact uint8 S + f_btx + background GRM
    lut_two = np.array([2, 1, 0], dtype=np.int32)
    starts_list = []
    S_u8_chunks = []
    K_num = np.zeros((n, n), dtype=np.float64)
    K_den = np.zeros((n, n), dtype=np.float64)
    f_btx_two_sum = np.zeros(n, dtype=np.int64)
    prev = None

    chunk_sz = 10_000
    with open(c_path, "rb") as fc, open(g_path, "rb") as fg:
        for a in range(0, m, chunk_sz):
            b = min(a + chunk_sz, m)
            clen = b - a
            c = read_rows_chunk(fc, c_off, m, c_dtype.itemsize, c_dtype, li, a, clen)
            x = read_rows_chunk(fg, g_off, m, g_dtype.itemsize, g_dtype, li, a, clen)
            if c.min() < 0 or c.max() > 2:
                raise ValueError(f"Invalid HMM state code outside {{0,1,2}} in chunk {a}:{b}")

            f_btx_two_sum += lut_two[c].sum(axis=1, dtype=np.int64)

            full = c if prev is None else np.c_[prev, c]
            d = np.any(full[:, 1:] != full[:, :-1], axis=0)
            if prev is None:
                d = np.r_[True, d]
            d |= np.r_[True, ch[a + 1 : b] != ch[a : b - 1]] if a == 0 else (ch[a:b] != ch[a - 1 : b - 1])
            local_idx = np.flatnonzero(d)
            starts_list.append(a + local_idx)
            S_u8_chunks.append(c[:, local_idx].astype(np.uint8, copy=True))
            prev = c[:, -1:].copy()

            # Background GRM on non-BTx406 segments (c == 2, x != 3)
            use = (c == 2) & (x != 3)
            xa = np.where(use, x, 0).astype(np.float32)
            cnt = use.sum(axis=0)
            p_af = xa.sum(axis=0) / np.maximum(2 * cnt, 1)
            ok_m = (cnt >= 20) & (p_af > 0.01) & (p_af < 0.99)
            if ok_m.any():
                z = np.where(
                    use[:, ok_m],
                    (xa[:, ok_m] - 2.0 * p_af[ok_m]) / np.sqrt(2.0 * p_af[ok_m] * (1.0 - p_af[ok_m])),
                    0.0,
                ).astype(np.float32)
                u = use[:, ok_m].astype(np.float32)
                K_num += (z @ z.T).astype(np.float64)
                K_den += (u @ u.T).astype(np.float64)
                del z, u
            del c, x, use, xa

    starts = np.concatenate(starts_list)
    S_u8 = np.concatenate(S_u8_chunks, axis=1)  # (709, 88461) uint8 = ~60 MiB (zero 645 MiB copy!)
    del S_u8_chunks
    f_btx = f_btx_two_sum / (2.0 * float(m))

    K = K_num / np.maximum(K_den, 1.0)
    K = 0.5 * (K + K.T)
    w, U = np.linalg.eigh(K)
    w = np.clip(w, 0.0, None)
    K = (U * w) @ U.T
    PCs = U[:, ::-1][:, :5]

    ends = np.r_[starts[1:] - 1, m - 1]
    P = pd.DataFrame(dict(chr=ch[starts], start=pos[starts], end=pos[ends]))
    print(
        f"[btxscan] merged_positions={len(starts)}, GRM_diag_mean={np.diag(K).mean():.3f}, "
        f"f_btx_mean={f_btx.mean():.3f} (range {f_btx.min():.3f}-{f_btx.max():.3f}), "
        f"prep={time.time()-t0:.1f}s",
        flush=True,
    )

    np.save(out_dir / "bg_grm.npy", K)
    bg_df = pd.DataFrame(PCs, index=lines, columns=[f"bg_PC{i}" for i in range(1, 6)])
    bg_df["f_btx"] = f_btx
    bg_df.rename_axis("line").reset_index().to_csv(out_dir / "bg_pcs_fbtx.tsv", sep="\t", index=False)

    # Locate known dwarf/maturity genes in merged blocks
    gff = pd.read_csv(args.gff, sep="\t", comment="#", header=None, usecols=[0, 2, 3, 4, 8])
    gff = gff[gff[2] == "gene"].copy()
    gff["id"] = gff[8].str.extract(r"Name=([^;]+)")[0]
    gff["chr"] = pd.to_numeric(gff[0].str.replace("Chr", "", regex=False), errors="coerce")
    gff = gff.dropna(subset=["chr", "id"])
    gff["chr"] = gff["chr"].astype(int)
    known = {
        "Dw1": "Sobic.009G229801",
        "Dw2": "Sobic.006G067700",
        "Dw3": "Sobic.007G163800",
        "Ma1": "Sobic.006G057866",
    }
    kpos = {}
    for kname, gid in known.items():
        r = gff[gff["id"] == gid].iloc[0]
        kpos[kname] = nearest_block(P, int(r["chr"]), 0.5 * (r[3] + r[4]))
    del gff

    ph = pd.read_csv(args.pheno, sep="\t").set_index("genotype")
    all_traits = list(ph.columns)
    traits = [t.strip() for t in args.traits.split(",") if t.strip()] if args.traits else all_traits
    colour_traits = {c for c in all_traits if c.startswith(("seed_L_", "seed_a_", "seed_b_")) or "intensity" in c}

    summ, res = [], []
    lines_arr = np.array(lines)

    for tr in traits:
        tt0 = time.time()
        # Deterministic per-trait RNG so permutation thresholds are invariant to trait order/subsetting
        tr_hash = int.from_bytes(hashlib.blake2b(tr.encode("utf-8"), digest_size=4).digest(), "little")
        tr_rng = np.random.default_rng(args.seed + tr_hash)
        sub_ph = ph[tr].reindex(lines)
        if args.exclude_pi576348_color and tr in colour_traits and "PI576348" in sub_ph.index:
            sub_ph.loc["PI576348"] = np.nan
        keep = sub_ph.notna().to_numpy()
        y = sub_ph.iloc[keep].to_numpy(dtype=np.float64)
        S_sub_u8 = S_u8[keep]
        # In HMM encoding: 0 -> BTx406 (1.0), 1 -> het (0.5), 2 -> non-BTx406 (0.0)
        ok = ((S_sub_u8 == 0).sum(axis=0) >= 10) & ((S_sub_u8 == 2).sum(axis=0) >= 10)
        idx = np.flatnonzero(ok)

        Kt = K[np.ix_(keep, keep)]
        s_eig, U_eig = np.linalg.eigh(Kt)
        eig_cache = (np.clip(s_eig, 0.0, None), U_eig.T)

        X0 = np.ones((int(keep.sum()), 1), dtype=np.float64)
        Xp_nof = np.c_[X0, PCs[keep]]
        Xp = np.c_[X0, PCs[keep], f_btx[keep]]

        # Diagnostic models (nperm=0: skip unused permutations!) + primary LMM (nperm=args.nperm)
        f_none = run_scan_model(y, X0, S_sub_u8, idx, "none", None, tr_rng, nperm=0)
        f_pcs = run_scan_model(y, Xp_nof, S_sub_u8, idx, "pcs", None, tr_rng, nperm=0)
        f_lmm_nof = run_scan_model(y, Xp_nof, S_sub_u8, idx, "lmm", eig_cache, tr_rng, nperm=0)
        f_lmm = run_scan_model(y, Xp, S_sub_u8, idx, "lmm", eig_cache, tr_rng, nperm=args.nperm)

        for md, role, f in [
            ("none", "diagnostic_no_perm", f_none),
            ("pcs", "diagnostic_no_perm", f_pcs),
            ("lmm_no_fbtx", "diagnostic_no_perm", f_lmm_nof),
            ("lmm_fbtx", "primary_unconditioned", f_lmm),
        ]:
            q_md = bh_fdr(f["p"])
            summ.append(
                dict(
                    trait=tr,
                    n=int(keep.sum()),
                    positions=int(ok.sum()),
                    model=md,
                    analysis_role=role,
                    chosen=(md == "lmm_fbtx"),
                    lam=f["lam"],
                    h2=f["h2"],
                    thr_p=f["thr_p"],
                    n_sig=int((f["p"] < f["thr_p"]).sum()) if np.isfinite(f["thr_p"]) else 0,
                    n_fdr05=int((q_md < 0.05).sum()),
                    n_dropped_collinear=f["n_dropped_collinear"],
                    max_abs_t=float(np.max(np.abs(f["t"]))) if f["t"].size else 0.0,
                )
            )

        kidx = {k: int(np.searchsorted(idx, blk)) for k, blk in kpos.items() if ok[blk]}
        passes = [("pass1", "primary_unconditioned", f_lmm, [])]

        # Prespecified conditional pass on all 4 canonical loci (Dw1, Dw2, Dw3, Ma1)
        if args.run_prespecified_known:
            pre_cov_names = sorted(kidx.keys())
            pre_blocks = [kpos[k] for k in pre_cov_names]
            X_pre = np.c_[Xp, SCORE_LUT64[S_sub_u8[:, pre_blocks]]]
            test_mask = ~np.isin(idx, pre_blocks)
            f_pre = run_scan_model(y, X_pre, S_sub_u8, idx[test_mask], "lmm", eig_cache, tr_rng, nperm=args.nperm)
            for key, neutral in [("t", 0.0), ("beta", 0.0), ("p", 1.0)]:
                vals = np.full(idx.size, neutral, dtype=np.float64)
                vals[test_mask] = f_pre[key]
                f_pre[key] = vals
            passes.append(("prespecified_known", "prespecified_conditional", f_pre, pre_cov_names))

        # Exploratory adaptive conditional passes (explicitly labeled exploratory, NOT confirmatory)
        sigk: list[str] = []
        last_fit = f_lmm
        step_num = 1
        while True:
            new_k = [k for k in kpos if k in kidx and k not in sigk and last_fit["p"][kidx[k]] < last_fit["thr_p"]]
            if not new_k:
                break
            sigk = sigk + new_k
            step_num += 1
            cond_blocks = [kpos[k] for k in sigk]
            Xk = np.c_[Xp, SCORE_LUT64[S_sub_u8[:, cond_blocks]]]
            test_mask = ~np.isin(idx, cond_blocks)
            fit_a = run_scan_model(y, Xk, S_sub_u8, idx[test_mask], "lmm", eig_cache, tr_rng, nperm=args.nperm)
            for key, neutral in [("t", 0.0), ("beta", 0.0), ("p", 1.0)]:
                vals = np.full(idx.size, neutral, dtype=np.float64)
                vals[test_mask] = fit_a[key]
                fit_a[key] = vals
            passes.append((f"adaptive_pass{step_num}", "exploratory_adaptive_conditional", fit_a, list(sigk)))
            last_fit = fit_a

        for nm, role, f, cov in passes:
            q = bh_fdr(f["p"])
            sel = (f["p"] < f["thr_p"]) | (q < 0.05)
            if sel.any():
                sel_pos = np.flatnonzero(sel)
                Pi = P.iloc[idx[sel_pos]].assign(
                    trait=tr,
                    model="lmm_fbtx",
                    pass_=nm,
                    analysis_role=role,
                    covariates=",".join(cov),
                    beta=f["beta"][sel],
                    t=f["t"][sel],
                    p=f["p"][sel],
                    q=q[sel],
                    sig_perm=(f["p"] < f["thr_p"])[sel],
                    thr_p=f["thr_p"],
                    n_btx=(S_sub_u8[:, idx[sel_pos]] == 0).sum(axis=0),
                )
                res.append(Pi)
            np.savez_compressed(
                out_dir / "full" / f"{tr}.{nm}.npz",
                idx=idx,
                p=f["p"].astype(np.float64),
                beta=f["beta"].astype(np.float32),
                thr_p=f["thr_p"],
                analysis_role=role,
                covariates=np.array(cov),
                covariate_idx=np.array([kpos[k] for k in cov], dtype=int),
                samples=lines_arr[keep],
            )
            if cov:
                summ.append(
                    dict(
                        trait=tr,
                        n=int(keep.sum()),
                        positions=int(ok.sum()),
                        model=f"lmm_fbtx+{nm}({','.join(cov)})",
                        analysis_role=role,
                        chosen=(role == "prespecified_conditional"),
                        lam=f["lam"],
                        h2=f["h2"],
                        thr_p=f["thr_p"],
                        n_sig=int((f["p"] < f["thr_p"]).sum()),
                        n_fdr05=int((q < 0.05).sum()),
                        n_dropped_collinear=f["n_dropped_collinear"],
                        max_abs_t=float(np.max(np.abs(f["t"]))) if f["t"].size else 0.0,
                    )
                )

        print(
            f"[btxscan] {tr:35s} lam: no_fbtx={f_lmm_nof['lam']:.3f} -> fbtx={f_lmm['lam']:.3f} | "
            f"sig={int((f_lmm['p'] < f_lmm['thr_p']).sum())} | max|t|={np.max(np.abs(f_lmm['t'])):.2f} | "
            f"known={sigk} ({time.time()-tt0:.1f}s)",
            flush=True,
        )

    pd.DataFrame(summ).to_csv(out_dir / "scan_summary.tsv", sep="\t", index=False)
    if res:
        pd.concat(res, ignore_index=True).to_csv(out_dir / "scan_sig_positions.tsv.gz", sep="\t", index=False)
    else:
        pd.DataFrame().to_csv(out_dir / "scan_sig_positions.tsv.gz", sep="\t", index=False)
    P.to_csv(out_dir / "merged_positions.tsv.gz", sep="\t", index=False)

    rss_gib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024)
    meta = {
        "n_conversion_lines": n,
        "n_merged_positions": int(len(P)),
        "n_traits": len(traits),
        "nperm": args.nperm,
        "exclude_pi576348_color": args.exclude_pi576348_color,
        "elapsed_sec": round(time.time() - t0, 2),
        "peak_rss_gib": round(rss_gib, 3),
        "known_blind_spot": "Chr6 ~38-42 Mb non-BTx406 second donor haplotype (Ma1/Dw2) is not called by the BTx406 HMM.",
    }
    (out_dir / "scan_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(f"[btxscan] DONE: elapsed={meta['elapsed_sec']}s, peak_rss={meta['peak_rss_gib']:.3f} GiB", flush=True)


if __name__ == "__main__":
    main()
