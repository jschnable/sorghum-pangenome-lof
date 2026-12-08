#!/usr/bin/env python3
"""Chromosome 8 (64.44 Mb and 65.1 Mb) haplotype and lead-marker LMM follow-up tests.

Tests lead markers, hapA/hapB structural haplotypes, and hapB-dropped sensitivity
models under the PANICLE LOCO-ML LMM (chr8 kinship + 5 PCs) on v2.4 seed L* and a*.
"""

from __future__ import annotations

import gc
import sys
from pathlib import Path

import numpy as np
import pandas as pd

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path, ensure_lib_on_path

ensure_lib_on_path()
import lmm_panicle


def _test(tr: str, yr: str, x, ids, drop=()):
    res = lmm_panicle.test(f"seed_{tr}_NE{yr}", x, ids, chrom=8, drop=drop)
    for k in [k for k in lmm_panicle._pipes if k != lmm_panicle.LAB]:
        lmm_panicle._pipes.pop(k)
    gc.collect()
    return res


def main() -> None:
    v4_dir = data_path("v4_downstream", "candidate_followup", "chr8_644_v4")
    out_dir = data_path("v5_downstream", "candidate_followup", "chr8_644_v4")
    hap_path = data_path("candidate_followup", "chr8_644_v2", "data", "hap_calls_925.tsv")
    out_dir.mkdir(parents=True, exist_ok=True)

    # Part 1: 64.44 Mb lead markers and hapA/hapB
    with open(out_dir / "tests_v5.txt", "w") as out:
        def pr(*a):
            print(*a)
            print(*a, file=out)

        g = pd.read_csv(v4_dir / "leads_gt.tsv", sep="\t", index_col=0).T
        d = g.map(lambda x: np.nan if "." in str(x) else sum(int(t) for t in str(x).replace("|", "/").split("/"))) / 2
        h = pd.read_csv(hap_path, sep="\t", index_col=0).reindex(d.index)
        sw = ["PI576385", "PI534087", "PI533859", "SC0249", "PI576335"]
        h.loc[sw, ["carrier", "hapA", "hapB"]] = np.nan
        b_lines = h.index[h.hapB == 1].tolist()
        pr("hapB lines", b_lines, "hapA n", int((h.hapA == 1).sum()), "carriers", int((h.carrier == 1).sum()))
        newc = d["8:64345868:T:C"]
        other = ((newc == 1) & (h.carrier == 0)).astype(float).where(newc.notna() & h.carrier.notna())
        vmap = {
            "lead_v4 8:64345868": newc, "lead_v3 8:64437921": d["8:64437921:C:G"],
            "hap_any (A or B)": h.carrier, "hapA": h.hapA, "hapB": h.hapB, "newlead_alt_not_hapAB": other,
        }
        ids = list(d.index)
        pr("trait year variable n carriers beta se p")
        for tr in "La":
            for yr in ("2025", "2021"):
                for k, v in vmap.items():
                    n, b, se, p, c = _test(tr, yr, v.values, ids)
                    pr(tr, yr, k, n, c, f"{b:.2f}", f"{se:.2f}", f"{p:.2g}")
                for k in ["lead_v4 8:64345868", "hap_any (A or B)"]:
                    n, b, se, p, c = _test(tr, yr, vmap[k].values, ids, drop=b_lines)
                    pr(tr, yr, k + " | hapB lines dropped", n, c, f"{b:.2f}", f"{se:.2f}", f"{p:.2g}")

    # Part 2: 65.1 Mb markers
    with open(out_dir / "tests_65_v5.txt", "w") as out:
        def pr(*a):
            print(*a)
            print(*a, file=out)

        g = pd.read_csv(v4_dir / "chr8_65_gt.tsv", sep="\t", index_col=0).T
        d = g.map(lambda x: np.nan if "." in str(x) else sum(int(t) for t in str(x).replace("|", "/").split("/"))) / 2
        h = pd.read_csv(hap_path, sep="\t", index_col=0).reindex(d.index)
        b_lines = h.index[h.hapB == 1].tolist()
        ids = list(d.index)
        for col_name in d.columns:
            v = d[col_name]
            pr(col_name, "alt", int((v == 1).sum()), "het", int((v == 0.5).sum()),
               "miss", int(v.isna().sum()), "alt among hapB", int((v[b_lines] == 1).sum()))
            for tr in "La":
                for yr in ("2025", "2021"):
                    n, b, se, p, k = _test(tr, yr, v.values, ids)
                    n2, b2, se2, p2, k2 = _test(tr, yr, v.values, ids, drop=b_lines)
                    pr(" ", tr, yr, "n", n, "carriers", k, f"b {b:.2f} p {p:.2g}", "| hapB dropped:", k2, f"b {b2:.2f} p {p2:.2g}")


if __name__ == "__main__":
    main()
