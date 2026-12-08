"""Compare chr5 k-mer and Y1-region SNP tests on the same called lines.

All four models use PANICLE's v2.4 Lab phenotype, five PCs and chr1 LOCO
kinship. Complete cases are primary. Panel-modal imputation is shown for
comparison. The same retained rows are used for marginal and conditional fits.
"""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from paths import data_path, ensure_lib_on_path

ensure_lib_on_path()
import lmm_panicle as LP

SNP = '1:72487507:A:C'
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    '--presence',
    type=Path,
    default=data_path('v5_downstream', 'chr5_kmer', 'hcc', 'chr5_lead_kmer_presence.tsv'),
)
args = parser.parse_args()
presence = pd.read_csv(args.presence, sep='\t', index_col='line').iloc[:, 0]
dosage, samples = LP.called_marker(SNP)
raw = pd.Series(dosage, index=samples)
imputed = pd.Series(LP.impute_panel_dosage(dosage), index=samples)
for trait in ('seed_L_NE2025', 'seed_a_NE2025', 'seed_L_NE2021', 'seed_a_NE2021'):
    model = LP.load_cached_lab(trait, 1)
    ids = model[0]
    kmer = presence.loc[ids].to_numpy(dtype=float)
    marker = raw.loc[ids].to_numpy()
    called = np.isfinite(marker) & np.isfinite(kmer)
    full = np.isfinite(kmer)
    for label, mask, vector, method in [('complete_case', called, marker, 'conditional'),
                                        ('panel_modal', full, imputed.loc[ids].to_numpy(), 'panicle')]:
        use_ids = np.asarray(ids)[mask]
        k, g = kmer[mask], vector[mask]
        r2 = np.corrcoef(k, g)[0, 1] ** 2
        print(f'{trait} {label} n={len(g)} missing_SNP={len(ids) - called.sum()} r2={r2:.6f}')
        for tag, x, covar in [
            ('kmer_alone', k, None), ('kmer_given_chr1marker', k, g),
            ('chr1marker_alone', g, None), ('chr1marker_given_kmer', g, k),
        ]:
            _, beta, se, p, _ = LP.test_model(model, x, use_ids, covar, method=method)
            print(f'  {tag:24} -log10 p_lrt {-np.log10(p):.4f} p={p:.6g} beta={beta:.6g} se={se:.6g}')
