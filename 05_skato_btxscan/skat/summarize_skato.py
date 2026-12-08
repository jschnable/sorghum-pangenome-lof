#!/usr/bin/env python3
"""Summarize clean Mode A SKAT-O results across all 37 traits.

Implements James's approved statistical & reporting policy:
  1. All 37 traits retained (no ad-hoc `nosize` exclusion).
  2. Objective calibration tiering:
       - `Primary_well_calibrated`: lambda_GC <= 1.30
       - `Supplement_inflated`:     lambda_GC >  1.30
  3. Failed/NA fits are retained in Bonferroni and study-wide denominators (never dropped).
  4. Reports per-trait Bonferroni, study-wide Bonferroni (~4.7e-8), per-trait BH FDR,
     and study-wide BH FDR.
  5. Trait-specific 1 Mb PANICLE GWAS overlap using dynamic per-trait thresholds from
     `gwas_panicle_v24_20261114/results/GWAS_summary_by_traits_methods.csv` and
     `GWAS_<trait>_significant.csv` (never hardcodes 6,422,916 or collapses across traits).
  6. Pre-clumping QC gate (`n_var_postqc >= 2` and `n_carriers_postqc >= 10`) for novel
     SKAT-only claims.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from paths import GENE_FUNCTIONS_DB, data_path
from sorghum_stats import bh_fdr as _bh_fdr

KNOWN_LOCI = {
    "Sobic.001G398100": "Y1",
    "Sobic.004G236000": "SbLAC14",
    "Sobic.006G057866": "Ma1",
    "Sobic.006G067700": "Dw2",
    "Sobic.007G163800": "Dw3",
    "Sobic.009G229801": "Dw1",
    "Sobic.004G280800": "Tan1",
    "Sobic.002G076600": "Tan2",
}


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR across all N tests (treating NA/invalid p as 1.0)."""
    return _bh_fdr(pvals, nan_policy="one")


def clump_genes(df: pd.DataFrame, clump_bp: int = 100_000) -> pd.DataFrame:
    """Greedy clumping by p-value within `clump_bp` on the same chromosome."""
    if df.empty:
        return df.copy()
    kept_idx = []
    kept_coords: list[tuple[int, int]] = []
    for idx, row in df.sort_values("p", ascending=True).iterrows():
        c = int(row["chrom"])
        pos = int(row["pos"])
        if not any((kc == c and abs(kp - pos) <= clump_bp) for kc, kp in kept_coords):
            kept_idx.append(idx)
            kept_coords.append((c, pos))
    return df.loc[kept_idx].copy()


def load_panicle_gwas_sig(gwas_dir: Path) -> tuple[dict[str, float], dict[str, pd.DataFrame]]:
    """Load dynamic per-trait Bonferroni thresholds and significant SNP positions from PANICLE GWAS."""
    summ_path = gwas_dir / "GWAS_summary_by_traits_methods.csv"
    thresholds: dict[str, float] = {}
    sig_tables: dict[str, pd.DataFrame] = {}
    if not summ_path.exists():
        raise FileNotFoundError(f"Missing PANICLE GWAS summary: {summ_path}")
    gs = pd.read_csv(summ_path)
    for _, row in gs.iterrows():
        tr = str(row["Trait"])
        n_mk = float(row["N_Markers"])
        thr = float(row["Threshold"]) if pd.notna(row["Threshold"]) else (0.05 / n_mk)
        thresholds[tr] = thr
        sig_file = gwas_dir / f"GWAS_{tr}_significant.csv"
        if sig_file.exists():
            sdf = pd.read_csv(sig_file, usecols=["CHROM", "POS", "MLM_P"])
            sdf = sdf[sdf["MLM_P"] < thr].copy()
            sdf["CHROM"] = pd.to_numeric(sdf["CHROM"], errors="coerce")
            sdf["POS"] = pd.to_numeric(sdf["POS"], errors="coerce")
            sdf = sdf.dropna(subset=["CHROM", "POS"])
            sig_tables[tr] = sdf
        else:
            sig_tables[tr] = pd.DataFrame(columns=["CHROM", "POS", "MLM_P"])
    return thresholds, sig_tables


def check_gwas_overlap(chrom: int, pos: int, sig_df: pd.DataFrame, window_bp: int = 1_000_000) -> bool:
    if sig_df.empty:
        return False
    sub = sig_df[sig_df["CHROM"] == chrom]
    if sub.empty:
        return False
    return bool(((sub["POS"] - pos).abs() <= window_bp).any())


def main() -> None:
    ap = argparse.ArgumentParser(description="Summarize clean Mode A SKAT-O results across 37 traits")
    ap.add_argument("--skato", required=True, help="Input SKAT-O results .tsv.gz from skato_exact_modeA.R")
    ap.add_argument("--panicle-gwas-dir", default=str(data_path("gwas_panicle_v24_20261114", "results")))
    ap.add_argument("--gene-fn", default=str(GENE_FUNCTIONS_DB))
    ap.add_argument("--out-dir", required=True, help="Output directory for summary TSV/JSON tables")
    ap.add_argument("--lam-tier-cutoff", type=float, default=1.30)
    ap.add_argument("--min-var-novel", type=int, default=2)
    ap.add_argument("--min-car-novel", type=int, default=10)
    ap.add_argument("--clump-bp", type=int, default=100_000)
    ap.add_argument("--gwas-window-bp", type=int, default=1_000_000)
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.skato, sep="\t")
    required = {"trait", "gene", "chrom", "pos", "n_var_postqc", "n_carriers_postqc", "p", "fit_status"}
    missing_cols = required - set(df.columns)
    if missing_cols:
        raise ValueError(f"Missing required columns in {args.skato}: {sorted(missing_cols)}")

    # Load dynamic PANICLE GWAS hits + gene annotations
    gwas_thr, gwas_sig = load_panicle_gwas_sig(Path(args.panicle_gwas_dir))
    fn_map: dict[str, str] = {}
    if Path(args.gene_fn).exists():
        fn_df = pd.read_csv(args.gene_fn, sep="\t", usecols=["gene_id", "function_phrase"]).dropna(subset=["gene_id"])
        fn_map = dict(zip(fn_df["gene_id"].astype(str), fn_df["function_phrase"].fillna("").astype(str)))

    # Study-wide denominators retain ALL attempted tests (including failed/NA fits)
    n_total_tests = len(df)
    thr_study_bonf = 0.05 / n_total_tests if n_total_tests > 0 else np.nan
    df["q_study"] = bh_fdr(df["p"].to_numpy(dtype=float))
    df["mlog10p"] = np.where(df["p"].notna() & (df["p"] > 0), -np.log10(df["p"].clip(lower=1e-300)), np.nan)
    df["passes_novel_qc"] = (df["n_var_postqc"] >= args.min_var_novel) & (df["n_carriers_postqc"] >= args.min_car_novel)

    trait_rows = []
    all_clumped_hits = []
    novel_skatonly_hits = []

    for tr, sub in df.groupby("trait", sort=True):
        sub = sub.copy()
        n_att = len(sub)
        ok_mask = (sub["fit_status"] == "ok") & sub["p"].notna() & (sub["p"] > 0)
        n_ok = int(ok_mask.sum())
        n_fail = n_att - n_ok
        thr_trait_bonf = 0.05 / n_att if n_att > 0 else np.nan
        sub["q_trait"] = bh_fdr(sub["p"].to_numpy(dtype=float))
        sub["thr_trait_bonf"] = thr_trait_bonf
        sub["thr_study_bonf"] = thr_study_bonf
        sub["passes_trait_bonf"] = ok_mask & (sub["p"] < thr_trait_bonf)
        sub["passes_study_bonf"] = ok_mask & (sub["p"] < thr_study_bonf)

        if n_ok > 0:
            lam_gc = float(np.median(chi2.isf(sub.loc[ok_mask, "p"].clip(lower=1e-300), 1)) / chi2.ppf(0.5, 1))
        else:
            lam_gc = np.nan
        cal_tier = (
            "Primary_well_calibrated"
            if (np.isfinite(lam_gc) and lam_gc <= args.lam_tier_cutoff)
            else "Supplement_inflated"
        )
        sub["lambda_GC"] = lam_gc
        sub["calibration_tier"] = cal_tier

        sig_df = gwas_sig.get(tr, pd.DataFrame(columns=["CHROM", "POS", "MLM_P"]))
        hits_raw = sub[sub["passes_trait_bonf"]].copy()
        if not hits_raw.empty:
            hits_raw["gwas_1Mb_trait"] = [
                check_gwas_overlap(int(c), int(p), sig_df, args.gwas_window_bp)
                for c, p in zip(hits_raw["chrom"], hits_raw["pos"])
            ]
            hits_raw["known_locus"] = hits_raw["gene"].map(KNOWN_LOCI).fillna("")
            hits_raw["function_phrase"] = hits_raw["gene"].map(lambda g: fn_map.get(str(g), "")[:60])

            # Standard clumping of all per-trait Bonferroni hits
            clumped_all = clump_genes(hits_raw, args.clump_bp)
            all_clumped_hits.append(clumped_all)

            # Pre-clumping QC gate for novel SKAT-only claims
            novel_cand = hits_raw[(~hits_raw["gwas_1Mb_trait"]) & hits_raw["passes_novel_qc"]]
            clumped_novel = clump_genes(novel_cand, args.clump_bp)
            if not clumped_novel.empty:
                novel_skatonly_hits.append(clumped_novel)
        else:
            clumped_all = pd.DataFrame()
            clumped_novel = pd.DataFrame()

        trait_rows.append(
            dict(
                trait=tr,
                n_samples=int(sub["n_samples"].iloc[0]) if "n_samples" in sub.columns else np.nan,
                n_genes_attempted=n_att,
                n_genes_ok=n_ok,
                n_failed=n_fail,
                lambda_GC=round(lam_gc, 4) if np.isfinite(lam_gc) else np.nan,
                calibration_tier=cal_tier,
                gwas_bonf_thr=gwas_thr.get(tr, np.nan),
                thr_trait_bonf=thr_trait_bonf,
                thr_study_bonf=thr_study_bonf,
                n_trait_bonf_raw=int(hits_raw.shape[0]),
                n_trait_bonf_clumped=int(clumped_all.shape[0]),
                n_study_bonf_clumped=int(clumped_all["passes_study_bonf"].sum()) if not clumped_all.empty else 0,
                n_fdr05_study=int((ok_mask & (sub["q_study"] < 0.05)).sum()),
                n_skat_only_novel_qc_clumped=int(clumped_novel.shape[0]),
            )
        )

    trait_df = pd.DataFrame(trait_rows).sort_values(["calibration_tier", "lambda_GC", "trait"])
    trait_df.to_csv(out_dir / "skato_trait_summary.tsv", sep="\t", index=False)

    if all_clumped_hits:
        hits_all_df = pd.concat(all_clumped_hits, ignore_index=True).sort_values(["calibration_tier", "p"])
    else:
        hits_all_df = pd.DataFrame()
    hits_all_df.to_csv(out_dir / "skato_hits_all_bonf.tsv", sep="\t", index=False)

    if novel_skatonly_hits:
        novel_df = pd.concat(novel_skatonly_hits, ignore_index=True).sort_values(["calibration_tier", "p"])
        novel_primary_df = novel_df[novel_df["calibration_tier"] == "Primary_well_calibrated"].copy()
    else:
        novel_df = pd.DataFrame()
        novel_primary_df = pd.DataFrame()
    novel_df.to_csv(out_dir / "skato_hits_all_novel_skatonly.tsv", sep="\t", index=False)
    novel_primary_df.to_csv(out_dir / "skato_hits_primary_novel_skatonly.tsv", sep="\t", index=False)

    meta = {
        "n_traits": int(len(trait_df)),
        "n_primary_well_calibrated_traits": int((trait_df["calibration_tier"] == "Primary_well_calibrated").sum()),
        "n_supplement_inflated_traits": int((trait_df["calibration_tier"] == "Supplement_inflated").sum()),
        "lam_tier_cutoff": args.lam_tier_cutoff,
        "n_total_tests": int(n_total_tests),
        "thr_study_bonf": thr_study_bonf,
        "n_clumped_bonf_hits_all": int(len(hits_all_df)),
        "n_clumped_bonf_hits_primary": int((hits_all_df["calibration_tier"] == "Primary_well_calibrated").sum()) if len(hits_all_df) else 0,
        "n_novel_skatonly_primary_qc": int(len(novel_primary_df)),
        "novel_qc_rule": f"n_var_postqc >= {args.min_var_novel} and n_carriers_postqc >= {args.min_car_novel}",
    }
    (out_dir / "skato_summary_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
