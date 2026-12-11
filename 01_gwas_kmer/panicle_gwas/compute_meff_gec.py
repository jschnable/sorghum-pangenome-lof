#!/usr/bin/env python3
"""Compute the LD-adjusted effective number of independent markers (M_eff) using the
Li et al. (2012) GEC eigenvalue method across contiguous 500-SNP windows per chromosome.

Why contiguous windows rather than PANICLE's default adjacent-correlation block builder:
PANICLE v0.6.0's default ``corr_cutoff=0.7`` adjacent-SNP block splitter shatters dense
6.42M-marker WGS data into ~76.5% singleton blocks (inflating M_eff to ~4.44M). Partitioning
each chromosome into contiguous 500-SNP blocks preserves intra-block LD and yields
M_eff ≈ 1.90M (29.6% of 6.42M markers; alpha = 0.05 -> p ≈ 2.63e-8; with --prune-thresh 0.9988,
M_eff = 1,864,693, p = 2.68e-8) on the 916-accession sorghum v4 VCF.
"""

from __future__ import annotations

import argparse
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import VCF_916, data_path  # noqa: E402

# Li et al. (2012) GEC 6th-order polynomial transforming |r| -> p-value correlation
GEC_POLY_COEFFS = (0.7723, -1.5659, 1.2010, -0.2355, 0.2184, 0.6086, 0.0)


def gec_block_meff(G_block: np.ndarray, prune_thresh: float | None = 0.9988) -> float:
    """Compute Li et al. (2012) GEC M_eff for one (n_samples, m_snps) genotype block."""
    X = G_block.astype(np.float64, copy=True)
    # Impute missing (-9 or NaN) to column mean
    miss = (X < 0) | (~np.isfinite(X))
    if miss.any():
        X[miss] = np.nan
        col_means = np.nanmean(X, axis=0)
        col_means = np.where(np.isfinite(col_means), col_means, 0.0)
        r_idx, c_idx = np.where(miss)
        X[r_idx, c_idx] = col_means[c_idx]
    std = X.std(axis=0)
    keep = std > 0
    if not np.any(keep):
        return 0.0
    X = X[:, keep]
    m = X.shape[1]
    if m == 1:
        return 1.0

    X = (X - X.mean(axis=0)) / std[keep]
    R = (X.T @ X) / X.shape[0]
    R2 = np.clip(R * R, 0.0, 1.0)
    # Li et al. (2012) 6th-order polynomial transform of r^2 -> p-value correlation
    C = np.polyval(GEC_POLY_COEFFS, R2)
    np.clip(C, 0.0, 1.0, out=C)
    np.fill_diagonal(C, 1.0)

    if prune_thresh is not None and m > 1:
        keep_mask = np.ones(m, dtype=bool)
        for i in range(m):
            if not keep_mask[i]:
                continue
            dup = np.where((C[i, i + 1:] >= prune_thresh) & keep_mask[i + 1:])[0]
            if dup.size:
                keep_mask[i + 1 + dup] = False
        C = C[np.ix_(keep_mask, keep_mask)]
        m = C.shape[0]
        if m <= 1:
            return float(m)

    C = 0.5 * (C + C.T)
    ev = np.linalg.eigvalsh(C)
    excess = ev[ev > 1.0] - 1.0
    return float(m - excess.sum())


def _process_chrom(
    G, chrom: str, idx: np.ndarray, window_snps: int, prune_thresh: float | None
) -> dict:
    me_sum = 0.0
    n_blocks = 0
    for start in range(0, len(idx), window_snps):
        sl = idx[start : start + window_snps]
        block = G.get_columns(sl) if hasattr(G, "get_columns") else G[:, sl]
        me_sum += gec_block_meff(np.asarray(block), prune_thresh=prune_thresh)
        n_blocks += 1
    return {
        "chrom": str(chrom),
        "n_markers": int(len(idx)),
        "n_blocks": n_blocks,
        "M_eff": round(me_sum, 2),
        "ratio": round(me_sum / max(len(idx), 1), 4),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--vcf", type=Path, default=VCF_916, help="Input VCF (or PANICLE-cached VCF)")
    ap.add_argument("--window-snps", type=int, default=500, help="Contiguous SNPs per GEC window")
    ap.add_argument("--prune-thresh", type=float, default=0.0, help="Optional redundant-SNP pruning cutoff (0 disables; 0.9988 matches PANICLE prune)")
    ap.add_argument("--threads", type=int, default=8, help="Chromosome worker threads")
    ap.add_argument(
        "--out", type=Path,
        default=data_path("v5_downstream", "methods_facts", "meff_gec_500snp.tsv"),
        help="Output per-chromosome + genome-wide M_eff summary TSV",
    )
    args = ap.parse_args()

    from panicle.data.loaders import load_genotype_file

    G, _ids, gmap = load_genotype_file(str(args.vcf), force_recache=False)
    df_map = gmap.to_dataframe() if hasattr(gmap, "to_dataframe") else pd.DataFrame(
        {"CHROM": gmap.chromosomes, "POS": gmap.positions}
    )
    chrom_col = "CHROM" if "CHROM" in df_map.columns else df_map.columns[0]
    prune = args.prune_thresh if args.prune_thresh > 0 else None

    tasks = []
    for chrom, sub in df_map.groupby(chrom_col, sort=False):
        tasks.append((str(chrom), sub.index.to_numpy(dtype=np.int64)))

    with ThreadPoolExecutor(max_workers=max(1, args.threads)) as pool:
        futs = [pool.submit(_process_chrom, G, c, idx, args.window_snps, prune) for c, idx in tasks]
        rows = [f.result() for f in futs]

    tot_m = sum(r["n_markers"] for r in rows)
    tot_me = sum(r["M_eff"] for r in rows)
    rows.append({
        "chrom": "TOTAL",
        "n_markers": tot_m,
        "n_blocks": sum(r["n_blocks"] for r in rows),
        "M_eff": round(tot_me, 2),
        "ratio": round(tot_me / max(tot_m, 1), 4),
    })
    out_df = pd.DataFrame(rows)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(args.out, sep="\t", index=False)
    print(out_df.to_string(index=False))
    print(f"\nM_eff = {round(tot_me):,} -> alpha=0.05 threshold p = {0.05 / tot_me:.3e}")


if __name__ == "__main__":
    main()
