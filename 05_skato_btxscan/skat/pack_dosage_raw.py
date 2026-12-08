#!/usr/bin/env python3
"""Stream selected variant IDs from varset dosage.tsv.gz into a compact column-major raw byte file.

Encoding: 0 -> 0, 1 -> 1, 2 -> 2, NA -> 255 (1 byte per genotype).
Writes directly to output path (or stdout) so R loads the entire HM dosage matrix
via a single `readBin(..., what='raw')` call with ZERO R CHARSXP string-pool bloat.
"""
from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path


def main() -> None:
    ap = argparse.ArgumentParser(description="Pack selected HM dosage rows into column-major raw bytes")
    ap.add_argument("--dosage", required=True, help="Path to dosage.tsv.gz (or .tsv)")
    ap.add_argument("--ids-file", required=True, help="File with ordered unique HM variant IDs (one per line)")
    ap.add_argument("--n-samples", type=int, required=True)
    ap.add_argument("--out-bin", required=True, help="Output raw byte file (n_samples * n_variants bytes)")
    args = ap.parse_args()

    keep_ids = [line.strip() for line in Path(args.ids_file).read_text().splitlines() if line.strip()]
    id_to_col = {vid: idx for idx, vid in enumerate(keep_ids)}
    n_keep = len(keep_ids)
    n_samp = args.n_samples

    # Allocate flat bytearray (for 335k x 916 = ~306 MiB)
    buf = bytearray(n_samp * n_keep)
    found = bytearray(n_keep)
    lut = {"0": 0, "1": 1, "2": 2, "NA": 255, ".": 255, "": 255}

    opener = gzip.open if str(args.dosage).endswith(".gz") else open
    n_found = 0
    with opener(args.dosage, "rt") as fh:
        for line in fh:
            tab = line.find("\t")
            if tab == -1:
                continue
            vid = line[:tab]
            col = id_to_col.get(vid)
            if col is None:
                continue
            vals = line[tab + 1 :].rstrip("\n").split("\t")
            if len(vals) != n_samp:
                raise ValueError(f"Expected {n_samp} samples for {vid}, got {len(vals)}")
            if found[col]:
                raise ValueError(f"Duplicate variant ID in {args.dosage}: {vid}")
            off = col * n_samp
            row_bytes = bytearray(n_samp)
            for i_v, v in enumerate(vals):
                code = lut.get(v)
                if code is None:
                    raise ValueError(f"Invalid dosage token {v!r} at {vid} sample index {i_v}")
                row_bytes[i_v] = code
            buf[off : off + n_samp] = row_bytes
            found[col] = 1
            n_found += 1

    if n_found != n_keep:
        raise ValueError(f"Missing {n_keep - n_found} requested HM variant IDs in {args.dosage}")

    Path(args.out_bin).write_bytes(buf)


if __name__ == "__main__":
    main()
