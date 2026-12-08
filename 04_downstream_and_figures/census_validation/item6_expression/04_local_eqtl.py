#!/usr/bin/env python3
"""For each FDR-significant LoF lesion (primary model), is there a stronger local eQTL for the same gene, and does the
LoF effect survive conditioning on it?
Scan: all biallelic v4 VCF variants within +-250 kb of the BTx623 v5.1 gene, called in >= 70% of the lesion's tested
lines, minor homozygous-line count >= 5 there (missing mean-imputed); EMMAX (null conditional-ML delta, primary
covariates intercept + 5 gPCs + 10 ePCs, PANICLE LOCO). Then conditional-ML LMM: LoF | best variant, best variant | LoF.
Classes:
  - lof_is_top
  - stronger_eqtl_lof_independent (stronger variant exists; LoF p | best < 0.05)
  - stronger_eqtl_lof_explained (stronger variant exists; estimable LoF p | best >= 0.05)
  - conditional_unestimable (stronger variant exists; conditional fit singular/NaN)
  - no_local_variants / no_estimable_local_variants
Optimizations & guards:
  - Groups significant lesions by gene (~29% fewer bcftools window queries).
  - Verifies bcftools -S sample order once at startup and checks subprocess exit status.
  - Vectorized call-rate/MAC filter, mean imputation, and blockwise row r^2.
  - Single EMMAX null projection per lesion (screens LoF + local variants together).
  - 1 BLAS thread per forked worker to avoid thread oversubscription."""
import os
import sys

WORKERS = int(os.environ.get('ITEM6_WORKERS', '4'))
if WORKERS > 1:
    os.environ['OPENBLAS_NUM_THREADS'] = '1'
    os.environ['OMP_NUM_THREADS'] = '1'
    os.environ['MKL_NUM_THREADS'] = '1'

from collections import defaultdict
from multiprocessing import get_context
import subprocess
import numpy as np
import pandas as pd
from scipy import stats

from pathlib import Path
_HERE = Path(__file__).resolve().parent
_REPO_ROOT = _HERE.parents[2]
for _p in (str(_REPO_ROOT), str(_HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)
from paths import VCF_916, data_path
import lmmx

O = str(data_path('v5_downstream', 'lof_census_results', 'item6_expression'))
TE = str(data_path('v4_downstream', 'paper_figures', 'trans_expr'))
VCF = str(VCF_916)
MOD = str(data_path('comparative_v6', 'data', 'std'))
FLANK = 250000
GM = {'0/0': 0.0, '0|0': 0.0, '0/1': 0.5, '0|1': 0.5, '1|0': 0.5, '1/1': 1.0, '1|1': 1.0}

_S = {}


def window(g):
    r = _S['mods'].loc[g]
    c = str(r.chr)
    a = max(1, int(r.gene_start) - FLANK)
    b = int(r.gene_end) + FLANK
    cmd = (
        f"set -o pipefail; bcftools view -r {c}:{a}-{b} -S {O}/data/expr_lines.txt -m2 -M2 {VCF} -Ou "
        f"| bcftools query -f '%CHROM:%POS:%REF:%ALT[\\t%GT]\\n'"
    )
    res = subprocess.run(['bash', '-c', cmd], capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f'bcftools failed for {g} ({c}:{a}-{b}): {res.stderr.strip()}')
    lines_out = res.stdout.splitlines()
    if not lines_out:
        return np.empty(0, dtype=object), np.empty((0, _S['n_lines']), dtype=np.float32)
    n_expected = _S['n_lines']
    ids = []
    G = []
    for l in lines_out:
        f = l.split('\t')
        if len(f) != 1 + n_expected:
            raise ValueError(f'{g}: expected {1 + n_expected} fields, got {len(f)}')
        ids.append(f[0])
        G.append([GM.get(x, np.nan) for x in f[1:]])
    return np.array(ids, dtype=object), np.array(G, dtype=np.float32)


def run_gene(args):
    """Scan one gene window once and evaluate all significant lesions for that gene."""
    g, ks = args
    R = _S['R']
    LC_X = _S['LC_X']
    Y = _S['Y']
    gi = _S['gidx'][g]
    K = _S['K']
    PCS = _S['PCS']
    EPC = _S['EPC']
    chrom = lmmx.gene_chrom(g)

    ids_all, G_all = window(g)
    eig_cache = {}
    results = []

    for k in ks:
        row = R.iloc[k]
        x0 = LC_X[k]
        ok = (~np.isnan(x0)) & np.isfinite(Y[:, gi])
        x = x0[ok].astype(np.float64)
        y = Y[ok, gi]
        n_ok = int(ok.sum())

        mb = ok.tobytes()
        if mb not in eig_cache:
            eig_cache[mb] = np.linalg.eigh(K[chrom][np.ix_(ok, ok)])
        eig = eig_cache[mb]
        C = np.column_stack([np.ones(n_ok), PCS[ok], EPC[ok]])
        ls = lmmx.LineSet(None, C, eig)
        prep = ls.screen_prep(y)
        zl = float(ls.screen_with_prep(prep, x[:, None])[0])

        out = dict(
            k=int(k), lesion_id=row.lesion_id, gene=g, n_local_variants=0,
            lof_emmax_p=float(2.0 * stats.norm.sf(abs(zl))) if np.isfinite(zl) else np.nan,
            best_variant='', best_p=np.nan, n_variants_stronger_than_lof=0,
            r2_best_lof=np.nan, max_r2_any_variant_lof=np.nan,
            lof_beta_given_best=np.nan, lof_p_given_best=np.nan, best_p_given_lof=np.nan,
            proxy_r2_ge_0p8=False,
        )
        if len(ids_all) == 0:
            out['class'] = 'no_local_variants'
            out['class2'] = 'no_local_variants'
            results.append(out)
            continue

        Gsub = G_all[:, ok]
        called = ~np.isnan(Gsub)
        n_called = called.sum(axis=1)
        n_alt = (Gsub >= 0.75).sum(axis=1)
        n_ref = (Gsub <= 0.25).sum(axis=1)
        keep = np.flatnonzero((n_called >= 0.7 * n_ok) & (np.minimum(n_alt, n_ref) >= 5))
        out['n_local_variants'] = int(len(keep))
        if len(keep) == 0:
            out['class'] = 'no_local_variants'
            out['class2'] = 'no_local_variants'
            results.append(out)
            continue

        ids = ids_all[keep]
        G = Gsub[keep].astype(np.float64)
        miss = np.isnan(G)
        if miss.any():
            mu = np.nanmean(G, axis=1)
            np.copyto(G, mu[:, None], where=miss)

        # Screen local variants in blocks using precomputed EMMAX null projection
        z = np.empty(len(keep), dtype=np.float64)
        r2_all = np.full(len(keep), np.nan, dtype=np.float64)
        xc = x - x.mean()
        x_ss = float(xc @ xc)
        for st in range(0, len(keep), 1024):
            en = min(st + 1024, len(keep))
            blk = G[st:en]
            z[st:en] = ls.screen_with_prep(prep, blk.T)
            bc = blk - blk.mean(axis=1, keepdims=True)
            b_ss = np.einsum('ij,ij->i', bc, bc)
            denom = b_ss * x_ss
            valid = denom > 0
            r2_blk = np.full(en - st, np.nan, dtype=np.float64)
            if valid.any():
                dots = bc[valid] @ xc
                r2_blk[valid] = np.clip((dots * dots) / denom[valid], 0.0, 1.0)
            r2_all[st:en] = r2_blk

        if not np.isfinite(z).any() or not np.isfinite(zl):
            out['class'] = 'no_estimable_local_variants'
            out['class2'] = 'no_estimable_local_variants'
            results.append(out)
            continue

        j = int(np.nanargmax(np.abs(z)))
        best = G[j]
        r2_best = float(r2_all[j])
        max_r2 = float(np.nanmax(r2_all)) if np.isfinite(r2_all).any() else np.nan
        n_stronger = int(np.sum(np.isfinite(z) & (np.abs(z) > abs(zl))))
        out.update(
            best_variant=str(ids[j]),
            best_p=float(2.0 * stats.norm.sf(abs(z[j]))),
            n_variants_stronger_than_lof=n_stronger,
            r2_best_lof=r2_best,
            max_r2_any_variant_lof=max_r2,
            proxy_r2_ge_0p8=bool(np.isfinite(r2_best) and r2_best >= 0.8),
        )

        ls2 = lmmx.LineSet(None, np.column_stack([C, best]), (ls.S, ls.U))
        b, se, p = ls2.test(y, x[:, None])
        out.update(lof_beta_given_best=b[0], lof_p_given_best=p[0])

        ls3 = lmmx.LineSet(None, np.column_stack([C, x]), (ls.S, ls.U))
        b, se, p = ls3.test(y, best[:, None])
        out.update(best_p_given_lof=p[0])

        if n_stronger == 0:
            cls = 'lof_is_top'
        elif not np.isfinite(out['lof_p_given_best']):
            cls = 'conditional_unestimable'
        elif out['lof_p_given_best'] < 0.05:
            cls = 'stronger_eqtl_lof_independent'
        else:
            cls = 'stronger_eqtl_lof_explained'
        out['class'] = cls
        if cls == 'lof_is_top':
            out['class2'] = 'lof_is_top'
        elif out['proxy_r2_ge_0p8']:
            out['class2'] = 'top_variant_is_LoF_proxy(r2>=0.8)'
        else:
            out['class2'] = cls
        results.append(out)
    return results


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
    mods = pd.read_csv(f'{MOD}/Sbicolor.models.tsv', sep='\t').set_index('gene')

    # Verify bcftools -S sample order once up front
    hdr_proc = subprocess.run(
        ['bash', '-euo', 'pipefail', '-c', f'bcftools view -h -S {O}/data/expr_lines.txt {VCF} | tail -n 1'],
        capture_output=True, text=True, check=True,
    )
    hdr = hdr_proc.stdout.rstrip('\n').split('\t')[9:]
    assert hdr == lines, 'bcftools -S sample order mismatch'

    _S.update(R=R, LC_X=LC['X'], Y=Y, gidx=gidx, K=K, PCS=PCS, EPC=EPC, mods=mods, n_lines=len(lines))

    sig = np.where((R.status == 'tested') & (R.q < 0.05))[0]
    by_gene = defaultdict(list)
    for k in sig:
        by_gene[str(R.gene.iat[k])].append(int(k))
    jobs = sorted(by_gene.items())
    print(f'significant lesions {len(sig)} across {len(jobs)} unique genes '
          f'({100 * (1 - len(jobs) / max(len(sig), 1)):.1f}% fewer VCF window queries)', flush=True)

    Pool = get_context('fork').Pool
    if WORKERS > 1 and jobs:
        with Pool(WORKERS) as pool:
            out = pool.map(run_gene, jobs, chunksize=2)
    else:
        out = [run_gene(j) for j in jobs]

    cols = ['lesion_id', 'gene', 'n_local_variants', 'lof_emmax_p', 'best_variant', 'best_p',
            'n_variants_stronger_than_lof', 'r2_best_lof', 'max_r2_any_variant_lof',
            'lof_beta_given_best', 'lof_p_given_best', 'best_p_given_lof', 'proxy_r2_ge_0p8', 'class', 'class2']
    flat = sorted([r for o in out for r in o], key=lambda d: d['k'])
    D = pd.DataFrame(flat, columns=['k'] + cols).drop(columns='k')
    D.to_csv(f'{O}/results/local_eqtl_vs_lof.tsv', sep='\t', index=False, float_format='%.8g')
    print('Raw class:\n' + D['class'].value_counts().to_string())
    print('Proxy-aware class2:\n' + D['class2'].value_counts().to_string())


if __name__ == '__main__':
    main()
