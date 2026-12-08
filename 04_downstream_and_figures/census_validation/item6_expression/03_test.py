#!/usr/bin/env python3
"""Item 6: cis expression of LoF lesions (v3.8 census) in SG2021 field leaf, with matched non-LoF control variants.
Model (primary 'lmm_e10'): per-line mean log2(TPM+1) ~ x + intercept + 5 PANICLE PCs + 10 expression PCs
+ g, g ~ N(0, s2g PANICLE LOCO); conditional ML per test, Wald t.
Sensitivity: lmm_e0 (no ePCs) and lmm_e10_rankINT (rank-inverse-normal y).
Testable: >= 5 carriers and >= 5 REF lines with finite expression; gene median TPM >= 1 among REF lines.
Controls (per testable lesion): v4 VCF variants of the same gene (v5.1 span) that are intronic, UTR or synonymous,
tested on the same lines (call rate >= 0.7; missing mean-imputed), minor homozygous-line count within 0.5-2x of
min(n_carrier, n_REF), r2 with the lesion < 0.8; up to 5 closest in count; filled from +-10 kb flank if < 5.
Optimizations:
  - Lazy data loading (importing this module does not load variants.npz).
  - Supports compact deduplicated int8 variants.npz (~15x less RAM).
  - Groups testable lesion & gene units by (chrom, exact analyzed-line mask) so each eigensystem is computed once.
  - Uses 1 BLAS thread per forked worker to avoid thread oversubscription."""
import os
import sys

# Set single-threaded BLAS per worker when multiprocessing is active (before importing numpy)
WORKERS = int(os.environ.get('ITEM6_WORKERS', '4'))
if WORKERS > 1:
    os.environ['OPENBLAS_NUM_THREADS'] = '1'
    os.environ['OMP_NUM_THREADS'] = '1'
    os.environ['MKL_NUM_THREADS'] = '1'

from collections import defaultdict
from multiprocessing import get_context
import numpy as np
import pandas as pd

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
MIN_N, MIN_TPM, NCTRL = 5, 1.0, 5
OKCLS = {'intronic', 'utr', 'synonymous'}

# Populated in main() before fork() so workers share read-only memory via COW
_S = {}


def _load_variants():
    V = np.load(f'{O}/data/variants.npz', allow_pickle=True)
    if 'G_int8' in V:
        G_int8 = V['G_int8']
        ids_uniq = V['ids_uniq']
        var_idx = V['var_idx']
        vgene = V['gene']
        vcls = V['cls']
        vby = defaultdict(list)
        for row_i, g in enumerate(vgene):
            vby[str(g)].append((int(var_idx[row_i]), str(vcls[row_i])))
        return dict(compact=True, G_int8=G_int8, ids_uniq=ids_uniq, vby=dict(vby))
    else:
        VG, VID, VGENE, VCLS = V['G'], V['ids'], V['gene'], V['cls']
        vby = defaultdict(list)
        for i, g in enumerate(VGENE):
            vby[str(g)].append(i)
        return dict(compact=False, VG=VG, VID=VID, VCLS=VCLS, vby=dict(vby))


def pick_controls(x, ok, g, seed):
    t = min(int((x == 1).sum()), int((x == 0).sum()))
    var = _S['var']
    cand = []
    if var['compact']:
        G_int8 = var['G_int8']
        entries = var['vby'].get(g, ())
        if entries:
            idxs = np.array([e[0] for e in entries], dtype=np.int32)
            sub = G_int8[idxs][:, ok]  # int8 in {-1, 0, 1, 2}
            called = sub >= 0
            n_ok = sub.shape[1]
            call_ok = called.sum(axis=1) >= 0.7 * n_ok
            n_alt = (sub == 2).sum(axis=1)
            n_ref = (sub == 0).sum(axis=1)
            mc = np.minimum(n_alt, n_ref)
            pass_ix = np.flatnonzero(call_ok & (mc >= 3) & (mc >= 0.5 * t) & (mc <= 2.0 * t))
            for pi in pass_ix:
                row = sub[pi]
                c = row >= 0
                dc = row[c].astype(np.float64) * 0.5
                xc = x[c]
                sd = dc.std()
                sx = xc.std()
                if sd > 0 and sx > 0:
                    r = np.corrcoef(dc, xc)[0, 1]
                else:
                    r = 0.0
                if not np.isfinite(r) or r * r >= 0.8:
                    continue
                ui, cls = entries[pi]
                mci = int(mc[pi])
                cand.append((ui, abs(np.log(mci / t)), cls in OKCLS, mci, float(r * r), cls))
    else:
        VG, VCLS = var['VG'], var['VCLS']
        for i in var['vby'].get(g, ()):
            d = VG[i][ok]
            c = ~np.isnan(d)
            if c.mean() < 0.7:
                continue
            mc = int(min((d[c] >= 0.75).sum(), (d[c] <= 0.25).sum()))
            if mc < 3 or not (0.5 * t <= mc <= 2 * t):
                continue
            r = np.corrcoef(d[c], x[c])[0, 1] if d[c].std() > 0 and x[c].std() > 0 else 0.0
            if not np.isfinite(r) or r * r >= 0.8:
                continue
            cls = str(VCLS[i])
            cand.append((i, abs(np.log(mc / t)), cls in OKCLS, mc, float(r * r), cls))

    rng = np.random.default_rng(seed)
    out = []
    for prim in (True, False):
        pool = [c for c in cand if c[2] == prim and c[5] in (OKCLS if prim else {'flank'})]
        rng.shuffle(pool)
        pool.sort(key=lambda c: c[1])
        out += pool[:NCTRL - len(out)]
        if len(out) >= NCTRL:
            break
    return out


def run_group(args):
    """Run all testable lesion/gene units sharing the exact same (chrom, ok_mask) with one eigendecomposition."""
    chrom, mask_bytes, items = args
    ok = np.frombuffer(mask_bytes, dtype=bool)
    K = _S['K']
    PCS = _S['PCS']
    EPC = _S['EPC']
    Y = _S['Y']
    var = _S['var']
    A_ids = _S['A_ids']

    eig = np.linalg.eigh(K[chrom][np.ix_(ok, ok)])
    n_ok = int(ok.sum())
    C10 = np.column_stack([np.ones(n_ok), PCS[ok], EPC[ok]])
    C0 = np.column_stack([np.ones(n_ok), PCS[ok]])
    L10 = lmmx.LineSet(None, C10, eig)
    L0 = lmmx.LineSet(None, C0, eig)

    results = []
    controls = []
    for kind, k, g, gi, x, base_res in items:
        y = Y[ok, gi]
        res = dict(base_res)
        res['raw_log2fc'] = float(y[x == 1].mean() - y[x == 0].mean())
        b, se, p = L10.test(y, x[:, None])
        res.update(beta=b[0], se=se[0], p=p[0])
        b, se, p = L0.test(y, x[:, None])
        res.update(beta_e0=b[0], p_e0=p[0])
        b, se, p = L10.test(lmmx.int_transform(y), x[:, None])
        res.update(beta_int=b[0], p_int=p[0])
        results.append(res)

        if kind == 'lesion':
            cs = pick_controls(x, ok, g, k)
            if cs:
                if var['compact']:
                    G_int8 = var['G_int8']
                    raw = G_int8[[c[0] for c in cs]][:, ok]
                    Xc = np.where(raw < 0, np.nan, raw.astype(np.float64) * 0.5).T
                    vid_lookup = var['ids_uniq']
                else:
                    Xc = np.column_stack([var['VG'][c[0]][ok] for c in cs]).astype(np.float64)
                    vid_lookup = var['VID']
                for j in range(Xc.shape[1]):
                    m = np.isnan(Xc[:, j])
                    if m.any():
                        Xc[m, j] = np.nanmean(Xc[:, j])
                b, se, p = L10.test(y, Xc)
                n1, n0 = res['n_carrier'], res['n_ref']
                lid = A_ids[k]
                for c, bb, pp in zip(cs, b, p):
                    controls.append(dict(
                        k=k, lesion_id=lid, gene=g, variant=str(vid_lookup[c[0]]), cls=c[5],
                        minor_count=c[3], target_count=min(n1, n0), r2_with_lesion=c[4], beta=bb, p=pp,
                    ))
    return results, controls


def main():
    ez = np.load(f'{O}/data/expr.npz', allow_pickle=True)
    lines = list(ez['lines'].astype(str))
    Y = ez['Y'].astype(np.float64)
    T = ez['T'].astype(np.float64)
    gidx = {str(g): i for i, g in enumerate(ez['genes'])}

    pz = np.load(f'{TE}/data/expr_SG2021_leaf.npz', allow_pickle=True)
    assert list(pz['lines'].astype(str)) == lines
    EPC = pz['ePC'][:, :10].astype(np.float64)
    K, PCS = lmmx.cohort_model(lines)

    LC = dict(np.load(f'{O}/data/lesion_calls.npz', allow_pickle=True))
    GC = dict(np.load(f'{O}/data/gene_calls.npz', allow_pickle=True))
    A = pd.read_csv(f'{O}/data/lesion_annot.tsv', sep='\t', low_memory=False)
    GA = pd.read_csv(f'{O}/data/gene_annot.tsv', sep='\t')
    assert (A.lesion_id.values == LC['ids']).all() and (GA.gene.values == GC['ids']).all()

    _S.update(K=K, PCS=PCS, EPC=EPC, Y=Y, var=_load_variants(), A_ids=A.lesion_id.values)

    # Pre-screen eligibility and group testable units by (chrom, exact analyzed-line mask)
    non_tested = []
    groups = defaultdict(list)

    for kind, Xmat, genes_arr in (('lesion', LC['X'], A.gene.values), ('gene', GC['X'], GA.gene.values)):
        for k in range(len(genes_arr)):
            g = str(genes_arr[k])
            if g not in gidx:
                non_tested.append(dict(kind=kind, k=k, gene=g, status='gene_not_in_tpm'))
                continue
            gi = gidx[g]
            x0 = Xmat[k]
            ok = (~np.isnan(x0)) & np.isfinite(Y[:, gi]) & np.isfinite(T[:, gi])
            x = x0[ok].astype(np.float64)
            n1 = int((x == 1).sum())
            n0 = int((x == 0).sum())
            tref = T[ok, gi][x == 0]
            tcar = T[ok, gi][x == 1]
            base = dict(
                kind=kind, k=k, gene=g, n=int(ok.sum()), n_carrier=n1, n_ref=n0,
                median_tpm_ref=float(np.median(tref)) if n0 else np.nan,
                median_tpm_carrier=float(np.median(tcar)) if n1 else np.nan,
                mean_tpm_ref=float(tref.mean()) if n0 else np.nan,
                mean_tpm_carrier=float(tcar.mean()) if n1 else np.nan,
                frac_carrier_tpm0=float((tcar < 0.05).mean()) if n1 else np.nan,
            )
            if n1 < MIN_N or n0 < MIN_N:
                base['status'] = 'too_few'
                non_tested.append(base)
                continue
            if not (base['median_tpm_ref'] >= MIN_TPM):
                base['status'] = 'not_expressed'
                non_tested.append(base)
                continue
            base['status'] = 'tested'
            chrom = lmmx.gene_chrom(g)
            groups[(chrom, ok.tobytes())].append((kind, k, g, gi, x, base))

    jobs = [(chrom, mb, items) for (chrom, mb), items in groups.items()]
    n_testable = sum(len(items) for _, _, items in jobs)
    print(f'Testable units: {n_testable} grouped into {len(jobs)} unique (chrom, mask) eigensystems '
          f'({100 * (1 - len(jobs) / max(n_testable, 1)):.1f}% fewer eigendecompositions)', flush=True)

    Pool = get_context('fork').Pool
    if WORKERS > 1 and jobs:
        with Pool(WORKERS) as pool:
            out = pool.map(run_group, jobs, chunksize=4)
    else:
        out = [run_group(j) for j in jobs]

    all_res = non_tested + [r for res_list, _ in out for r in res_list]
    all_ctl = [c for _, ctl_list in out for c in ctl_list]

    R = pd.DataFrame(all_res)
    ctl_cols = ['k', 'lesion_id', 'gene', 'variant', 'cls', 'minor_count', 'target_count', 'r2_with_lesion', 'beta', 'p']
    CT = pd.DataFrame(all_ctl, columns=ctl_cols)

    RL = R[R.kind == 'lesion'].drop(columns='kind').set_index('k')
    RL = A.join(RL.drop(columns='gene'))
    RG = R[R.kind == 'gene'].drop(columns='kind').set_index('k')
    RG = GA.join(RG.drop(columns='gene'))
    for D in (RL, RG):
        t = D.status == 'tested'
        for c in ('p', 'p_e0', 'p_int'):
            qc = c.replace('p', 'q', 1)
            D[qc] = np.nan
            if t.any():
                D.loc[t, qc] = lmmx.bh(D.loc[t, c].values)

    RL.to_csv(f'{O}/results/lesion_tests.tsv', sep='\t', index=False, float_format='%.8g')
    RG.to_csv(f'{O}/results/gene_tests.tsv', sep='\t', index=False, float_format='%.8g')
    CT.to_csv(f'{O}/results/control_tests.tsv', sep='\t', index=False, float_format='%.8g')
    print(RL.status.value_counts().to_string())
    print(RG.status.value_counts().to_string())
    print('controls', len(CT))


if __name__ == '__main__':
    main()
