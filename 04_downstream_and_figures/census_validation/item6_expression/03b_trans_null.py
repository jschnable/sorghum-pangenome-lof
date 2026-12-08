#!/usr/bin/env python3
"""Calibration check of the primary model: for each tested lesion, test the gene's expression against the calls of a
lesion on ANOTHER chromosome with a similar carrier count (0.5-2x) — a trans null, expected uniform p if the model
(PANICLE LOCO + 5 gPCs + 10 ePCs) controls structure. 2 draws per tested lesion.
Fixes vs earlier version:
  - Uses the FOCAL gene's chromosome LOCO kinship (matching the primary cis model) instead of the null lesion's chromosome.
  - Standalone lightweight data loading (no longer imports 03_test.py or 4.68 GB variants.npz).
  - Validates exact lesion_tests.tsv <-> lesion_calls.npz ID alignment.
  - Groups draws by (focal_chrom, exact analyzed-line mask) so each eigensystem is computed once.
Output: results/trans_null_tests.tsv"""
import os
import sys

WORKERS = int(os.environ.get('ITEM6_WORKERS', '4'))
if WORKERS > 1:
    os.environ['OPENBLAS_NUM_THREADS'] = '1'
    os.environ['OMP_NUM_THREADS'] = '1'
    os.environ['MKL_NUM_THREADS'] = '1'

from collections import defaultdict
from multiprocessing import get_context
import numpy as np
import pandas as pd
from scipy.stats import chi2

from pathlib import Path
_HERE = Path(__file__).resolve().parent
_REPO_ROOT = _HERE.parents[2]
for _p in (str(_REPO_ROOT), str(_HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)
from paths import data_path
import lmmx

O = str(data_path('v5_downstream', 'lof_census_results', 'item6_expression'))
TE = str(data_path('v4_downstream', 'paper_figures', 'trans_expr'))

_S = {}


def run_group(args):
    chrom, mask_bytes, items = args
    ok = np.frombuffer(mask_bytes, dtype=bool)
    K = _S['K']
    PCS = _S['PCS']
    EPC = _S['EPC']
    Y = _S['Y']

    eig = np.linalg.eigh(K[chrom][np.ix_(ok, ok)])
    C = np.column_stack([np.ones(int(ok.sum())), PCS[ok], EPC[ok]])
    ls = lmmx.LineSet(None, C, eig)

    out = []
    for k, g, gi, focal_lid, null_lid, focal_chr, null_chr, x, n1, n0 in items:
        y = Y[ok, gi]
        b, se, p = ls.test(y, x[:, None])
        out.append(dict(
            k=k, gene=g, focal_lesion=focal_lid, null_lesion=null_lid,
            focal_chrom=focal_chr, null_chrom=null_chr,
            n=int(ok.sum()), n_carrier_null=n1, n_ref_null=n0,
            beta=b[0], se=se[0], p=p[0],
        ))
    return out


def main():
    ez = np.load(f'{O}/data/expr.npz', allow_pickle=True)
    lines = list(ez['lines'].astype(str))
    Y = ez['Y'].astype(np.float64)
    gidx = {str(g): i for i, g in enumerate(ez['genes'])}

    pz = np.load(f'{TE}/data/expr_SG2021_leaf.npz', allow_pickle=True)
    assert list(pz['lines'].astype(str)) == lines
    EPC = pz['ePC'][:, :10].astype(np.float64)
    K, PCS = lmmx.cohort_model(lines)

    LC = dict(np.load(f'{O}/data/lesion_calls.npz', allow_pickle=True))
    R = pd.read_csv(f'{O}/results/lesion_tests.tsv', sep='\t', low_memory=False)
    assert (R.lesion_id.values == LC['ids']).all(), 'lesion_tests.tsv does not match lesion_calls.npz'

    tested = np.where(R.status == 'tested')[0]
    chrs = np.array([lmmx.gene_chrom(str(gene)) or 0 for gene in R.gene])
    nc = np.nansum(LC['X'] == 1, axis=1)

    _S.update(K=K, PCS=PCS, EPC=EPC, Y=Y)

    # Pre-draw all null pairs deterministically, then group by (focal_chrom, ok_mask)
    groups = defaultdict(list)
    for k in tested:
        rng = np.random.default_rng(1000 + int(k))
        g = str(R.gene.iat[k])
        gi = gidx[g]
        focal_chr = int(chrs[k])
        tgt = R.n_carrier.iat[k]
        eligible = (chrs[tested] != focal_chr) & (chrs[tested] != 0)
        cand = tested[eligible & (0.5 * tgt <= nc[tested]) & (nc[tested] <= 2 * tgt)]
        if len(cand) == 0:
            continue
        for j in rng.choice(cand, size=min(2, len(cand)), replace=False):
            x0 = LC['X'][j]
            ok = (~np.isnan(x0)) & np.isfinite(Y[:, gi])
            x = x0[ok].astype(np.float64)
            n1 = int((x == 1).sum())
            n0 = int((x == 0).sum())
            if n1 < 5 or n0 < 5:
                continue
            k_chrom = focal_chr if 1 <= focal_chr <= 10 else None
            groups[(k_chrom, ok.tobytes())].append((
                int(k), g, gi, str(R.lesion_id.iat[k]), str(R.lesion_id.iat[j]),
                focal_chr, int(chrs[j]), x, n1, n0,
            ))

    jobs = [(chrom, mb, items) for (chrom, mb), items in groups.items()]
    Pool = get_context('fork').Pool
    if WORKERS > 1 and jobs:
        with Pool(WORKERS) as pool:
            res = pool.map(run_group, jobs, chunksize=8)
    else:
        res = [run_group(j) for j in jobs]

    cols = ['k', 'gene', 'focal_lesion', 'null_lesion', 'focal_chrom', 'null_chrom',
            'n', 'n_carrier_null', 'n_ref_null', 'beta', 'se', 'p']
    D = pd.DataFrame([r for o in res for r in o], columns=cols)
    if len(D):
        D = D.sort_values(['k', 'null_lesion']).reset_index(drop=True)
    D.to_csv(f'{O}/results/trans_null_tests.tsv', sep='\t', index=False, float_format='%.8g')
    p = D.p.dropna()
    lam = np.median(chi2.isf(p, 1)) / chi2.ppf(0.5, 1) if len(p) else np.nan
    print(f'{len(D)} draws; {len(p)} estimable; p<0.05 {(p < 0.05).mean() if len(p) else np.nan:.4f}; '
          f'lambda {lam:.4f}; eigensystems {len(jobs)}')


if __name__ == '__main__':
    main()
