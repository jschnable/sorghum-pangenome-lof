"""Follow-up association tests under the PANICLE GWAS model (replaces lmm4.py / GEMMA kin916 tests; James 2026-11-14).

Model: y = intercept + PANICLE's 5 PCs + [extra covariates] + x + u + e, with u ~ N(0, s2g K_LOCO), where K_LOCO is PANICLE's
VanRaden kinship leaving out the chromosome of the tested variant. ML LRT for x (1 df, or k df for k columns). For a centered singular K, condition on the
intercept-only direction of the data for both fits. This gives a regular profile without comparing
REML values from different fixed-effect designs. Use method='panicle' to compare with the discovery
GWAS's bounded, eigenvalue-floored full-data ML.

PCs and LOCO kinship come from PANICLE's own pipeline objects for the same phenotype file, so they are identical to those of
the GWAS run on that file:
  - PCs: PCA on all lines with any phenotype in the file, subset to the trait's lines.
  - Kinship: the trait's lines, MAC >= 10 markers, read from the .panicle.v2.loco disk cache the GWAS wrote.

Missing x values are mean-imputed. `drop` lines are removed from the trait as a PANICLE run without them would remove them;
their kinship is computed once and cached to disk.

Usage:
    from lmm_panicle import test
    n, beta, se, p, n_carriers = test('seed_a_NE2025', x, ids_x, chrom=1)
"""
import contextlib
import hashlib
import importlib.util
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import warnings
import numpy as np, pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import chi2

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import VCF_916, PANICLE_DIR, data_path

VCF = str(VCF_916)
LAB = str(data_path('gwas_panicle_lab_v24_20261114', 'pheno_lab6_v24.tsv'))
N_PCS, MIN_MAC = 5, 10
# panicle-gwas CLI defaults (a different set makes PANICLE rebuild the genotype cache with other filters)
LOADER = dict(drop_monomorphic=True, max_missing=1.0, min_maf=0.0, include_indels=True, split_multiallelic=True,
              compute_effective_tests=False)
_pipes, _trait = {}, {}
DROP_DIR = str(data_path('v5_downstream', 'panicle_drop_pheno'))


def _panicle_import_path():
    if importlib.util.find_spec('panicle') is None and PANICLE_DIR is not None:
        sys.path.insert(0, str(PANICLE_DIR))


def _pipeline(pheno_file):
    if pheno_file not in _pipes:
        _panicle_import_path()
        from panicle.pipelines.gwas import GWASPipeline
        p = GWASPipeline(output_dir=tempfile.mkdtemp(prefix='lmm_panicle_'))
        with contextlib.redirect_stdout(io.StringIO()):
            p.load_data(phenotype_file=pheno_file, phenotype_id_column='genotype', genotype_file=VCF, genotype_format='vcf',
                        loader_kwargs=LOADER)
            p.align_samples()
            p.compute_population_structure(n_pcs=N_PCS, calculate_kinship=False)
        _pipes[pheno_file] = p
    return _pipes[pheno_file]

def _pheno_with_drop(pheno_file, trait, drop):
    """Copy of the phenotype file with the trait set missing for `drop` (other traits kept, so the PCA line set is unchanged)."""
    key = (os.path.abspath(pheno_file), trait, tuple(sorted(set(drop))))
    digest = hashlib.sha256(json.dumps(key).encode('utf-8')).hexdigest()[:16]
    os.makedirs(DROP_DIR, exist_ok=True)
    f = os.path.join(DROP_DIR, f'{trait}__drop_{digest}.tsv')
    if not os.path.exists(f):
        d = pd.read_csv(key[0], sep='\t', dtype={'genotype': str}, float_precision='round_trip')
        d.loc[d.genotype.isin(key[2]), trait] = np.nan
        with tempfile.NamedTemporaryFile(dir=DROP_DIR, mode='w', delete=False) as stream:
            staged = stream.name
            try:
                d.to_csv(stream, sep='\t', index=False)
                stream.close()
                os.replace(staged, f)
            finally:
                if os.path.exists(staged):
                    os.unlink(staged)
    return f

def load(trait, chrom, pheno_file=LAB, drop=()):
    """Returns ids, y, W (intercept + PCs), K (LOCO for chrom) for the trait's lines."""
    pheno_file = os.path.abspath(pheno_file)
    drop = tuple(sorted(set(drop)))
    key = (pheno_file, trait, drop)
    if key not in _trait:
        pf = _pheno_with_drop(pheno_file, trait, drop) if drop else pheno_file
        p = _pipeline(pf)
        with contextlib.redirect_stdout(io.StringIO()):
            pr = p._prepare_trait(trait, n_pcs=N_PCS, need_kinship=False, min_mac=MIN_MAC)
            scan = p._association_genotype(pr.genotype, pr.keep_indices)
            loco = p._get_or_create_loco_kinship(scan, pr.sample_indices, maxLine=5000, map_data=pr.geno_map,
                                                 keep_indices=pr.keep_indices)
        ids = [str(v) for v in np.asarray(p.individual_ids)[pr.sample_indices]]
        y = pr.phenotype[:, 1].astype(float)
        W = np.column_stack([np.ones(len(y)), pr.covariates])
        assert len(ids) == len(y) == W.shape[0]
        _trait[key] = (ids, y, W, loco)
    ids, y, W, loco = _trait[key]
    return ids, y, W, np.asarray(loco.get_loco(str(chrom))._data, dtype=float)


def panicle_kinship_and_pcs(pheno_file, *, verify_full=False):
    """Return IDs, K_full, K_LOCO (keys 1–10), and five PCs for the exact file cohort.

    K_full uses the population-structure marker set, as with
    calculate_kinship=True. LOCO follows the association scan's cohort MAC filter.
    """

    pheno_file = os.path.abspath(pheno_file)
    expected = pd.read_csv(pheno_file, sep='\t', dtype=str)['genotype']
    if expected.isna().any() or not expected.is_unique:
        raise ValueError(f'{Path(pheno_file)}: expected unique, non-missing genotype IDs')
    p = _pipeline(pheno_file)
    from panicle.matrix.kinship import PANICLE_K_VanRaden

    indices = p._structure_indices
    ids = np.asarray(p.individual_ids)[indices].astype(str)
    if set(ids) != set(expected):
        raise ValueError(f'{pheno_file}: PANICLE did not align the exact requested cohort')
    full = np.asarray(PANICLE_K_VanRaden(p._structure_genotype, verbose=False)._data, dtype=float)
    if verify_full:
        p.compute_population_structure(n_pcs=N_PCS, calculate_kinship=True)
        np.testing.assert_array_equal(full, p.kinship._data)
        W = np.column_stack([np.ones(len(ids)), p.pcs])
        S, U = np.linalg.eigh(full)
        y = np.random.default_rng(0).normal(size=len(ids))
        (ll, beta, XtX, variance), logd = fit(y, W, S, U)
        assert np.isfinite([ll, *beta, variance, logd]).all()
        np.linalg.cholesky(XtX)
        print(f'K_full exactly matches PANICLE calculate_kinship=True; fit passed (n={len(ids)})')
    with contextlib.redirect_stdout(io.StringIO()):
        pr = p._prepare_sample_subset(indices, N_PCS, False, MIN_MAC, 2.0)
        scan = p._association_genotype(pr.genotype, pr.keep_indices)
        loco = p._get_or_create_loco_kinship(scan, indices, map_data=pr.geno_map,
                                             keep_indices=pr.keep_indices)
    by_chrom = {c: np.asarray(loco.get_loco(str(c))._data, dtype=float) for c in range(1, 11)}
    return ids, full, by_chrom, p.pcs


def save_cohort_model(pheno_file, output, *, verify_full=False):
    """Write aligned cohort arrays atomically for downstream jobs without the VCF."""
    ids, full, loco, pcs = panicle_kinship_and_pcs(pheno_file, verify_full=verify_full)
    output = Path(output)
    with tempfile.NamedTemporaryFile(dir=output.parent, suffix='.npz', delete=False) as stream:
        staged = Path(stream.name)
        try:
            np.savez_compressed(stream, ids=ids, pcs=pcs, K_full=full,
                                **{f'K_{c}': K for c, K in loco.items()})
            stream.close()
            os.replace(staged, output)
        finally:
            staged.unlink(missing_ok=True)


def _ll(y, X, S, logd, *, profiled_out=0):
    v = S + np.exp(logd)
    w = 1.0 / v
    XtX = X.T @ (X * w[:, None])
    b = np.linalg.solve(XtX, X.T @ (y * w))
    residual = y - X @ b
    rss = np.dot(residual * w, residual)
    n_profile = len(y) - profiled_out
    logdet = np.log(v[profiled_out:]).sum()
    ll = -0.5 * (n_profile * (1 + np.log(2 * np.pi * rss / n_profile)) + logdet)
    return ll, b, XtX, rss / (len(y) - X.shape[1])


LD = float(np.log(0.999 / 0.001))


def _profile(y, X, S, U, method):
    yr, Xr = U.T @ y, U.T @ X
    if method == 'panicle':
        return lambda logd: _ll(yr, Xr, np.maximum(S, 1e-6), logd)
    if method != 'conditional':
        raise ValueError(f'Unknown likelihood method: {method}')
    S = np.maximum(S, 0)
    # The normalized constant lies in the numerical null space for centered K.
    # It has its own free intercept, so its residual is zero for all delta.
    # Conditioning on this component removes its log(delta) and one observation.
    # Keep its design row in GLS to recover the original intercept and covariance.
    nullity = np.count_nonzero(S <= 1e-10)
    intercept = Xr[:nullity, 0] / np.sqrt(len(y))
    profiled_out = 0
    if np.all(X[:, 0] == 1) and np.isclose(np.linalg.norm(intercept), 1, atol=1e-10, rtol=0):
        if nullity > 1:
            rotation, _ = np.linalg.qr(intercept[:, None], mode='complete')
            yr[:nullity] = rotation.T @ yr[:nullity]
            Xr[:nullity] = rotation.T @ Xr[:nullity]
        S[:nullity] = 0
        profiled_out = 1
    return lambda logd: _ll(yr, Xr, S, logd, profiled_out=profiled_out)


def fit(y, X, S, U, *, method='conditional'):
    """Profile ML on a grid and refine the best bracket. Return unbiased residual variance for SEs."""
    profile = _profile(y, X, S, U, method)
    lo, hi = (-LD, LD) if method == 'panicle' else (-10., 10.)
    grid = np.linspace(lo, hi, int(np.ceil((hi - lo) / 0.25)) + 1)
    values = np.array([profile(t)[0] for t in grid])
    i = int(np.argmax(values))
    bracket = grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]
    optimum = minimize_scalar(lambda t: -profile(t)[0], bounds=bracket, method='bounded')
    t = optimum.x if -optimum.fun >= values[i] else grid[i]
    return profile(t), t


def _align(ids, ids_x, x):
    pos = {s: i for i, s in enumerate(ids_x)}
    keep = [i for i, s in enumerate(ids) if s in pos]
    X = np.asarray(x, float); X = X[:, None] if X.ndim == 1 else X
    Xs = X[[pos[ids[i]] for i in keep]].copy()
    for j in range(Xs.shape[1]):
        m = np.isnan(Xs[:, j])
        if m.any(): Xs[m, j] = np.nanmean(Xs[~m, j])
    return keep, Xs

def load_cached_lab(trait, chrom):
    """Read saved PANICLE v2.4 Lab model pieces without loading the genotype cache."""
    cache = data_path('v5_downstream', 'lof_census_results', 'item5_assoc', 'results_final', 'prep', 'model_cache')
    with np.load(cache / f'{trait}.npz') as data:
        if Path(str(data['pheno_file'])).name != Path(LAB).name:
            raise ValueError(f'{trait}: expected cached model for {Path(LAB).name}')
        return data['ids'].astype(str).tolist(), data['y'], data['W'], data[f'K_{chrom}']


def test(trait, x, ids_x, chrom, covar=None, ids_covar=None, drop=(), pheno_file=LAB, *, method='conditional'):
    """x: (n,) or (n, k) aligned to ids_x; covar: optional extra covariates (n, c) aligned to ids_covar (default ids_x).
    Lines missing from ids_x (or ids_covar) are left out. Returns n, beta (first x column), se, LRT p (k df), n with x > 0.5."""
    return test_model(load(trait, chrom, pheno_file, drop), x, ids_x, covar, ids_covar, method=method)


def test_model(model, x, ids_x, covar=None, ids_covar=None, *, method='conditional'):
    """Test a marker using already loaded (ids, y, W, K) in PANICLE order."""
    ids, y, W, K = model
    keep, Xs = _align(ids, ids_x, x)
    Ws = W[keep]
    if covar is not None:
        ic = ids_x if ids_covar is None else ids_covar
        kc, C = _align([ids[i] for i in keep], ic, covar)
        keep = [keep[i] for i in kc]; Xs, Ws = Xs[kc], np.column_stack([Ws[kc], C])
    yy, KK = y[keep], K[np.ix_(keep, keep)]
    S, U = np.linalg.eigh(KK); S = np.clip(S, 0, None)
    if method == 'conditional':
        (l0, *_), _ = fit(yy, Ws, S, U)
        (l1, b, XtX, s2), _ = fit(yy, np.column_stack([Ws, Xs]), S, U)
    else:
        (l0, *_), _ = fit(yy, Ws, S, U, method=method)
        (l1, b, XtX, s2), _ = fit(yy, np.column_stack([Ws, Xs]), S, U, method=method)
    q = Ws.shape[1]
    se = np.sqrt(s2 * np.linalg.inv(XtX)[q, q])
    return len(keep), b[q], se, chi2.sf(max(2 * (l1 - l0), 0), Xs.shape[1]), int((Xs[:, 0] > 0.5).sum())

def marker(chrom, pos, pheno_file=LAB, *, ref=None, alt=None):
    """Return ALT dosage and aligned sample IDs from PANICLE's imputed v4 cache.

    The loader fills missing calls with the most common panel genotype (ties
    favor the smaller dosage). Read raw VCF GT for complete-case analyses.
    Pass ref and alt to select a specific record at multiallelic coordinates.
    """
    p = _pipeline(pheno_file)
    indices = p.geno_map.get_chromosome_groups().get(str(chrom), np.array([], dtype=int))
    hits = indices[np.asarray(p.geno_map.positions)[indices] == int(pos)]
    alleles = p.geno_map.to_dataframe_at(hits)
    if ref is not None:
        alleles = alleles.loc[alleles.REF == ref]
    if alt is not None:
        alleles = alleles.loc[alleles.ALT == alt]
    if alleles.empty:
        raise KeyError(f'No v4 marker at {chrom}:{pos} for REF={ref}, ALT={alt}')
    if len(alleles) > 1:
        warnings.warn(f'Multiple v4 markers at {chrom}:{pos}; using the first. Specify ref and alt.',
                      RuntimeWarning, stacklevel=2)
    hit = hits[alleles.index[0]]
    g = np.asarray(p.genotype_matrix[:, int(hit)], dtype=float).ravel()
    return g, [str(v) for v in p.individual_ids]


def called_marker(key):
    """Read raw v4 ALT dosage for CHROM:POS:REF:ALT, with missing calls as NaN."""
    chrom, pos, ref, alt = key.split(':')
    command = ['bcftools', 'query', '-r', f'{chrom}:{pos}', '-f', r'%POS\t%REF\t%ALT[\t%GT]\n', VCF]
    records = subprocess.check_output(command, text=True).splitlines()
    hits = []
    for record in records:
        at, reference, alternatives, *calls = record.split('\t')
        alternatives = alternatives.split(',')
        if at == pos and reference == ref and alt in alternatives:
            hits.append((str(alternatives.index(alt) + 1), calls))
    if len(hits) != 1:
        raise ValueError(f'{key}: expected one matching v4 record, found {len(hits)}')
    allele, gt = hits[0]
    ids = subprocess.check_output(['bcftools', 'query', '-l', VCF], text=True).splitlines()
    genotypes = [g.replace('|', '/').split('/') for g in gt]
    dosage = np.array([g.count(allele) if set(g) <= {'0', allele} else np.nan for g in genotypes])
    if len(dosage) != len(ids):
        raise ValueError(f'{key}: genotype count differs from VCF sample count')
    return dosage, ids


def impute_panel_dosage(dosage):
    """Match PANICLE's v4 cache by imputing to the modal called panel dosage."""
    dosage = np.asarray(dosage, dtype=float)
    called = dosage[np.isfinite(dosage)]
    if not len(called):
        raise ValueError('Cannot impute a marker with no called genotypes')
    mode = np.bincount(called.astype(int), minlength=3).argmax()
    return np.where(np.isfinite(dosage), dosage, mode)


def lmm_lrt(y, X, K, *, method='conditional'):
    """Test the last column of X by conditional-ML LRT given kinship K. Return (beta, p, h2)."""
    if np.linalg.matrix_rank(X) != X.shape[1] or np.ptp(y) == 0:
        return np.nan, np.nan, np.nan
    S, U = np.linalg.eigh(K)
    (null_ll, *_), _ = fit(y, X[:, :-1], S, U, method=method)
    (alt_ll, beta, *_), logd = fit(y, X, S, U, method=method)
    return float(beta[-1]), float(chi2.sf(max(0.0, 2.0 * (alt_ll - null_ll)), 1)), float(1.0 / (1.0 + np.exp(logd)))

