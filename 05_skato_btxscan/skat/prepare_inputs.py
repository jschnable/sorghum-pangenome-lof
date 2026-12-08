#!/usr/bin/env python3
"""Prepare self-contained PANICLE K_full + 5 PCs and 37-trait rank-INT phenotypes
for rv_clean_20261207/ with ZERO symlinks to rv_rebuild_20261103/.

Sources:
  - PANICLE K_full & 5 PCs: v5_downstream/candidate_followup/grin_descriptors/data/panicle_model.npz
  - NE2025 & NE2021 BLUEs (26 traits, incl. FVSU-clean TKW once updated): blues_v24/BLUEs_v24.tsv
  - NE2025 Lab seed color (3 traits): blues_v24/lab/NE2025_seed_Lab_BLUEs.tsv
  - Remaining 8 unchanged NE2021/QC traits + leaf_number_NE2025_QC: rv_rerun_v24_20261114/skat/pheno_int.tsv
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm, rankdata

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from paths import DATA_DIR, data_path, dataset_path


def rank_int(series: pd.Series) -> pd.Series:
    valid = series.dropna()
    if len(valid) == 0:
        return pd.Series(np.nan, index=series.index)
    vals = norm.ppf((rankdata(valid.to_numpy(dtype=float)) - 0.5) / len(valid))
    return pd.Series(vals, index=valid.index).reindex(series.index)


def main() -> None:
    ap = argparse.ArgumentParser(description="Export self-contained PANICLE kinship/PCs and 37-trait INT phenotypes")
    ap.add_argument("--project-root", default=str(DATA_DIR))
    ap.add_argument("--out-dir", default=str(data_path("rv_clean_20261207", "inputs")))
    args = ap.parse_args()

    proj = Path(args.project_root)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    # 1. Export PANICLE VanRaden K_full + 5 PCs
    def _res(*parts: str) -> Path:
        return data_path(*parts) if proj.resolve() == DATA_DIR.resolve() else proj.joinpath(*parts)

    npz_path = _res("v5_downstream", "candidate_followup", "grin_descriptors", "data", "panicle_model.npz")
    pm = np.load(npz_path, allow_pickle=True)
    ids = [str(x) for x in pm["ids"]]
    K_full = np.asarray(pm["K_full"], dtype=np.float64)
    K_full = 0.5 * (K_full + K_full.T)
    pcs = np.asarray(pm["pcs"], dtype=np.float64)

    eig_min = float(np.linalg.eigvalsh(K_full).min())
    (out / "panicle_ids.txt").write_text("\n".join(ids) + "\n")
    pd.DataFrame(K_full, index=ids, columns=ids).to_csv(
        out / "panicle_K_full.tsv.gz", sep="\t", float_format="%.10g"
    )
    pc_cols = [f"PC{i}" for i in range(1, pcs.shape[1] + 1)]
    pd.DataFrame(pcs, index=ids, columns=pc_cols).rename_axis("genotype").reset_index().to_csv(
        out / "panicle_pcs.tsv", sep="\t", index=False, float_format="%.10g"
    )
    print(f"Exported PANICLE K_full ({K_full.shape}, min_eig={eig_min:.3e}) and {pcs.shape[1]} PCs for {len(ids)} lines.")

    # 2. Build clean 37-trait rank-INT phenotype table over the 899 phenotyped cohort lines
    base_pi = pd.read_csv(_res("rv_rerun_v24_20261114", "skat", "pheno_int.tsv"), sep="\t").set_index("genotype")
    v24 = pd.read_csv(_res("blues_v24", "BLUEs_v24.tsv"), sep="\t").set_index("genotype")
    lab25 = pd.read_csv(_res("blues_v24", "lab", "NE2025_seed_Lab_BLUEs.tsv"), sep="\t").set_index("genotype")

    # Canonical 37 traits (leaf_number_NE2025 uses QC refit; leaf_thickness dropped)
    traits_37 = [
        c for c in base_pi.columns
        if c not in ("leaf_number_NE2025_QC", "leaf_thickness_mm_NE2025")
    ]
    assert len(traits_37) == 37, f"Expected 37 traits, got {len(traits_37)}"

    pheno = pd.DataFrame(index=base_pi.index)
    manifest_rows = []
    for tr in traits_37:
        if tr == "leaf_number_NE2025":
            pheno[tr] = base_pi["leaf_number_NE2025_QC"]
            src = "baseline_pheno_int:leaf_number_NE2025_QC"
        elif tr in lab25.columns:
            pheno[tr] = rank_int(lab25[tr].reindex(base_pi.index))
            src = "blues_v24/lab/NE2025_seed_Lab_BLUEs.tsv"
        elif tr in v24.columns:
            pheno[tr] = rank_int(v24[tr].reindex(base_pi.index))
            src = "blues_v24/BLUEs_v24.tsv"
        else:
            pheno[tr] = base_pi[tr]
            src = "baseline_pheno_int"
        n_non_na = int(pheno[tr].notna().sum())
        has_pi576348 = bool(pheno.loc["PI576348", tr] == pheno.loc["PI576348", tr]) if "PI576348" in pheno.index else False
        manifest_rows.append(dict(trait=tr, n_non_na=n_non_na, pi576348_present=has_pi576348, source=src))

    pheno.reset_index().to_csv(out / "pheno_37traits_int.tsv", sep="\t", index=False, na_rep="NA", float_format="%.10g")
    pd.DataFrame(manifest_rows).to_csv(out / "trait_manifest_37.tsv", sep="\t", index=False)
    meta = {
        "n_panicle_lines": len(ids),
        "n_pheno_lines": len(pheno),
        "n_traits": len(traits_37),
        "K_full_min_eig": eig_min,
        "panicle_model_source": str(npz_path),
    }
    (out / "inputs_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(f"Wrote {out / 'pheno_37traits_int.tsv'} ({pheno.shape}) and trait_manifest_37.tsv.")


if __name__ == "__main__":
    main()
