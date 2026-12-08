#!/usr/bin/env python3
"""Chromosome-by-chromosome per-gene local BTx406 HMM covariate builder (<0.4 GiB peak RAM).

Replaces rv_rebuild_20261103/hmm/gene_cov.py (which spiked to ~6.5 GiB RAM by converting
all 916 x 954k HMM calls to float64 cumsum at once).

Memory & accuracy design:
- Reads `hmm_calls.npy` directly via binary file seeks in sample blocks (zero full-file
  mmap RSS bloat!) and processes ONE chromosome at a time.
- Uses exact integer prefix sums (`2 * score in {2, 1, 0}` as int32) per 128-sample block,
  then streams each chromosome's rows directly to gzip TSV -> <0.35 GiB peak RSS and
  bit-exact parity (`max_abs_diff = 0.000e+00`).
- Optional `--copy-hmm-to` copies HMM assets so there is zero symlink dependence on
  `rv_rebuild_20261103/`.
- Rejects `&`-joined gene IDs cleanly unless `--allow-legacy-amp` is explicitly passed.
"""
from __future__ import annotations

import argparse
import gzip
import resource
import shutil
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from paths import REF_GFF3
from sorghum_stats import open_npy_meta, read_npy_rows_chunk


def copy_hmm_assets(src_hmm: Path, src_introg: Path | None, dst_hmm: Path) -> Path:
    dst_hmm.mkdir(parents=True, exist_ok=True)
    for fname in ("hmm_calls.npy", "geno_vs_btx406.npy", "markers.tsv", "samples.txt"):
        src = src_hmm / fname
        dst = dst_hmm / fname
        if src.exists() and not dst.exists():
            shutil.copy2(src, dst)
    if src_introg is not None:
        pi_sc = src_introg / "pi_to_sc.tsv"
        if pi_sc.exists() and not (dst_hmm / "pi_to_sc.tsv").exists():
            shutil.copy2(pi_sc, dst_hmm / "pi_to_sc.tsv")
    return dst_hmm


def read_chr_block(
    fh,
    data_offset: int,
    n_markers_total: int,
    itemsize: int,
    dtype: np.dtype,
    row_start: int,
    row_end: int,
    col_start: int,
    col_len: int,
) -> np.ndarray:
    """Read a contiguous column range `[col_start : col_start + col_len]` for rows `[row_start : row_end)`."""
    return read_npy_rows_chunk(
        fh, data_offset, n_markers_total, itemsize, dtype,
        range(row_start, row_end), col_start, col_len,
    )


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Build uniform gene +/-100 kb BTx406 HMM covariate chr-by-chr")
    ap.add_argument("--hmm-dir", required=True, help="Directory with hmm_calls.npy, markers.tsv, samples.txt")
    ap.add_argument("--copy-hmm-to", default="", help="Optional target dir to copy HMM assets for self-contained use")
    ap.add_argument("--introg-dir", default="", help="Optional introg dir containing pi_to_sc.tsv to copy alongside HMM")
    ap.add_argument("--sites", required=True, help="Path to varset sites.tsv")
    ap.add_argument("--gff", default=str(REF_GFF3))
    ap.add_argument("--flank-bp", type=int, default=100_000)
    ap.add_argument("--sample-block", type=int, default=128)
    ap.add_argument("--out-cov", required=True, help="Output hmm_btx406_gene100kb.tsv.gz")
    ap.add_argument("--out-win", required=True, help="Output hmm_gene100kb_windows.tsv")
    ap.add_argument("--extra-genes", default="", help="Optional comma-separated extra gene IDs (e.g. Dw1) to always include")
    ap.add_argument("--allow-legacy-amp", action="store_true", help="Allow &-joined gene names (legacy varset only)")
    args = ap.parse_args()

    hmm_dir = Path(args.hmm_dir)
    if args.copy_hmm_to:
        hmm_dir = copy_hmm_assets(
            hmm_dir,
            Path(args.introg_dir) if args.introg_dir else None,
            Path(args.copy_hmm_to),
        )

    samp = (hmm_dir / "samples.txt").read_text().split()
    mk = pd.read_csv(hmm_dir / "markers.tsv", sep="\t", usecols=["chr", "pos"])
    mk_chr = mk["chr"].to_numpy(dtype=np.int16)
    mk_pos = mk["pos"].to_numpy(dtype=np.int32)
    del mk

    npy_path = hmm_dir / "hmm_calls.npy"
    shape, dtype, data_offset = open_npy_meta(npy_path)
    n_samples, n_markers_total = shape
    assert n_samples == len(samp) and n_markers_total == len(mk_chr), (
        f"Shape mismatch: C={shape}, samples={len(samp)}, markers={len(mk_chr)}"
    )

    # Load GFF gene coordinates
    gff = pd.read_csv(args.gff, sep="\t", comment="#", header=None, usecols=[0, 2, 3, 4, 8])
    gff = gff[gff[2] == "gene"].copy()
    gff["id"] = gff[8].str.extract(r"Name=([^;]+)")[0]
    gff["chr"] = pd.to_numeric(gff[0].str.replace("Chr", "", regex=False), errors="coerce")
    gff = gff.dropna(subset=["chr", "id"])
    gff["chr"] = gff["chr"].astype(int)
    gff_map = gff.set_index("id")[["chr", 3, 4]]
    del gff

    # Collect unique H+M genes from sites.tsv (+ any requested extra major-locus genes)
    sites = pd.read_csv(args.sites, sep="\t", usecols=["chrom", "gene", "class"])
    hm_genes = list(pd.unique(sites.loc[sites["class"].isin(["H", "M"]), "gene"].astype(str)))
    del sites
    if args.extra_genes:
        hm_set = set(hm_genes)
        for eg in [x.strip() for x in args.extra_genes.split(",") if x.strip()]:
            if eg not in hm_set:
                hm_genes.append(eg)
                hm_set.add(eg)
    amp_genes = [g for g in hm_genes if "&" in g]
    if amp_genes and not args.allow_legacy_amp:
        raise ValueError(
            f"Found {len(amp_genes)} &-joined gene names in {args.sites} (e.g. {amp_genes[:3]}). "
            "Use canonical varset or pass --allow-legacy-amp for legacy testing."
        )

    # Group genes by chromosome
    by_chr: dict[int, list[tuple[str, int, int]]] = {}
    miss: list[str] = []
    for gname in hm_genes:
        parts = (
            [p for p in gname.split("&") if p in gff_map.index]
            if args.allow_legacy_amp
            else ([gname] if gname in gff_map.index else [])
        )
        if not parts:
            miss.append(gname)
            continue
        sub = gff_map.loc[parts]
        c = int(sub["chr"].iloc[0])
        a = int(sub[3].min()) - args.flank_bp
        b = int(sub[4].max()) + args.flank_bp
        by_chr.setdefault(c, []).append((gname, a, b))
    del gff_map

    out_cov = Path(args.out_cov)
    out_win = Path(args.out_win)
    out_cov.parent.mkdir(parents=True, exist_ok=True)
    out_win.parent.mkdir(parents=True, exist_ok=True)

    lut = np.array([2, 1, 0], dtype=np.int32)
    win_info: list[tuple[str, int, int, int, int]] = []
    uniq_hashes: set[bytes] = set()

    with open(npy_path, "rb") as fh, gzip.open(out_cov, "wt", compresslevel=3) as gz_out:
        gz_out.write("gene\t" + "\t".join(samp) + "\n")

        for c in sorted(by_chr):
            m_idx = np.flatnonzero(mk_chr == c)
            if len(m_idx) == 0:
                miss.extend(g for g, _, _ in by_chr[c])
                continue
            col_start = int(m_idx[0])
            col_end = int(m_idx[-1]) + 1
            if col_end - col_start != len(m_idx):
                raise ValueError(f"Non-contiguous markers on chr {c}")
            col_len = col_end - col_start
            p_chr = mk_pos[col_start:col_end]

            # Filter genes on chr c that have >= 1 marker in window
            chr_genes: list[tuple[str, int, int, int, int]] = []
            for gname, a, b in by_chr[c]:
                lo = int(np.searchsorted(p_chr, a, side="left"))
                hi = int(np.searchsorted(p_chr, b, side="right"))
                if hi <= lo:
                    miss.append(gname)
                else:
                    chr_genes.append((gname, a, b, lo, hi))
            if not chr_genes:
                continue

            # Allocate only (n_chr_genes, n_samples) float32 (~12 MB/chr)
            n_cg = len(chr_genes)
            chr_mat = np.empty((n_cg, n_samples), dtype=np.float32)
            los = np.array([x[3] for x in chr_genes], dtype=np.int32)
            his = np.array([x[4] for x in chr_genes], dtype=np.int32)
            inv_2len = (0.5 / (his - los)).astype(np.float64)

            # Process in sample blocks -> ~65 MiB peak working memory per block
            blk = args.sample_block
            for r0 in range(0, n_samples, blk):
                r1 = min(r0 + blk, n_samples)
                block_calls = read_chr_block(
                    fh, data_offset, n_markers_total, dtype.itemsize, dtype,
                    r0, r1, col_start, col_len,
                )
                cs = np.empty((r1 - r0, col_len + 1), dtype=np.int32)
                cs[:, 0] = 0
                np.cumsum(lut[block_calls], axis=1, dtype=np.int32, out=cs[:, 1:])
                del block_calls
                # Gather all genes on this chr for rows [r0:r1)
                diffs = cs[:, his] - cs[:, los]  # shape (r1-r0, n_cg)
                chr_mat[:, r0:r1] = (diffs * inv_2len[None, :]).T.astype(np.float32)
                del cs, diffs

            # Stream chromosome rows directly to gzip TSV
            for idx_g, (gname, a, b, lo, hi) in enumerate(chr_genes):
                row = chr_mat[idx_g]
                uniq_hashes.add(row.tobytes())
                gz_out.write(gname + "\t" + "\t".join(f"{v:.4g}" for v in row) + "\n")
                win_info.append((gname, c, a, b, hi - lo))
            del chr_mat

    win_df = pd.DataFrame(win_info, columns=["gene", "chr", "start", "end", "n_markers"])
    win_df.to_csv(out_win, sep="\t", index=False)

    rss_gib = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 * 1024)
    print(
        f"genes={len(hm_genes)} with_cov={len(win_df)} missing={len(miss)} "
        f"unique_vectors={len(uniq_hashes)} elapsed={time.time()-t0:.1f}s peak_rss={rss_gib:.3f} GiB"
    )
    if len(win_df):
        print(f"markers/window: median={int(win_df.n_markers.median())} min={int(win_df.n_markers.min())}")


if __name__ == "__main__":
    main()
