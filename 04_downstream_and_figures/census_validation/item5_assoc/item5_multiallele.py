#!/usr/bin/env python3
# v5 Tier 1 fixes (2026-12-07):
#   1. Noise-tolerant overlap rule: replace strict `both.any()` (which dropped Y1's 85-carrier Copia allele due to
#      1 overlapping line out of 916) with `overlap_frac = both.sum() / min(n_i, n_j) > 0.05 or r2 >= 0.2`.
#   2. Direction consistency evaluated via `vsFunc` (masking lines carrying only other kept LoF alleles) for all
#      Bonferroni / q_BH < 0.05 / named multi-allele candidates, fixing the majority-LoF reference-group sign flip
#      on Y1 (62% LoF) while still reporting `same_direction_vsAll` alongside `same_direction_vsFunc`.
#   3. Finite-only BH FDR, empty-window/collinearity guards, precomputed unit variables, trait-by-trait bounded RAM
#      (no holding 20 trait models simultaneously), and fast sorted-position window slicing + batched Schur LMM.
"""Item 5 follow-up: genes with >= 2 independent LoF alleles where pooling beats every single allele and best marker.
Usage: item5_multiallele.py --prep DIR --out DIR [--window 250000 --min-carriers 5 --max-overlap-frac 0.05]
"""
import argparse, gc, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from item5_panicle import model_inputs, set_prep, lmm_rows, norm_chrom
import lmm_panicle as LP

ap = argparse.ArgumentParser()
ap.add_argument('--prep', required=True)
ap.add_argument('--out', required=True)
ap.add_argument('--window', type=int, default=250000)
ap.add_argument('--min-carriers', type=int, default=5)
ap.add_argument('--max-overlap-frac', type=float, default=0.05)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
set_prep(a.prep)

lines = [l.strip() for l in open(a.prep + '/lines.txt') if l.strip()]
line_pos = {s: i for i, s in enumerate(lines)}
P = pd.read_csv(a.prep + '/phenotypes.tsv', sep='\t', index_col=0)
alle = pd.read_csv(a.prep + '/alleles.tsv', sep='\t')
LES = np.load(a.prep + '/lesions.npy')
genes = pd.read_csv(a.prep + '/genes.tsv', sep='\t').set_index('unit')
traits = list(pd.read_csv(a.prep + '/traits.tsv', sep='\t').trait)
GWT = 0.05 / 6422916


def bh(p):
    p = np.asarray(p, float)
    out = np.full(p.shape, np.nan, dtype=float)
    ok = np.isfinite(p)
    pv = p[ok]
    if len(pv) == 0:
        return out
    o = np.argsort(pv)
    q = pv[o] * len(pv) / np.arange(1, len(pv) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    res = np.empty_like(q)
    res[o] = np.minimum(q, 1.0)
    out[ok] = res
    return out


def gemma(wd, X, names, y, Ks, cov, tag, extra_cov=None, chroms=None):
    """X: rows = variables over keep lines (float, NaN = missing; LoF coded 0/2 or dosage). Ks = item5_panicle Model;
    chroms = chromosome per variable (LOCO kinship), or one chromosome for all."""
    if len(names) == 0:
        return pd.DataFrame(columns=['beta', 'se', 'p_wald', 'p_lrt', 'LRT', 'l', 'n', 'R2_LR'])
    X = np.atleast_2d(np.asarray(X, float))
    ch = [chroms] * len(names) if not isinstance(chroms, (list, tuple)) else list(chroms)
    ch = [norm_chrom(c) for c in ch]
    parts = []
    for c in dict.fromkeys(ch):
        ix = [i for i, x in enumerate(ch) if x == c]
        r = lmm_rows(Ks, X[ix], np.asarray(y, float), c, extra_cov)
        r.index = [names[i] for i in ix]
        parts.append(r)
    r = pd.concat(parts).reindex(names)
    n = int(np.isfinite(y).sum())
    r['R2_LR'] = 1.0 - np.exp(-r.LRT / max(n, 1))
    return r


# ---------------------------------------------------------------- 1. independent alleles per unit
sel = {}
sel_meta = []
for u, g in alle.groupby('unit'):
    counts_u = {i: int((LES[i] == 1).sum()) for i in g.index}
    idx = [i for i in g.index if counts_u[i] >= a.min_carriers]
    idx.sort(key=lambda i: -counts_u[i])
    kept = []
    max_ov_frac = 0.0
    max_both = 0
    for i in idx:
        ok = True
        ni = counts_u[i]
        cur_max_ov = 0.0
        cur_max_both = 0
        for j in kept:
            nj = counts_u[j]
            both = int(((LES[i] == 1) & (LES[j] == 1)).sum())
            ov_frac = both / min(ni, nj)
            c = (LES[i] >= 0) & (LES[j] >= 0)
            if c.sum() > 2 and LES[i][c].std() > 0 and LES[j][c].std() > 0:
                r2 = float(np.corrcoef(LES[i][c], LES[j][c])[0, 1] ** 2)
            else:
                r2 = 0.0
            if ov_frac > a.max_overlap_frac or r2 >= 0.2:
                ok = False
                break
            cur_max_ov = max(cur_max_ov, ov_frac)
            cur_max_both = max(cur_max_both, both)
        if ok:
            kept.append(i)
            max_ov_frac = max(max_ov_frac, cur_max_ov)
            max_both = max(max_both, cur_max_both)
    if len(kept) >= 2:
        sel[u] = kept
        sel_meta.append(dict(
            unit=u, n_alleles=len(kept),
            alleles=','.join(alle.allele[i].split(':')[-1] for i in kept),
            carriers=','.join(str(counts_u[i]) for i in kept),
            types=','.join(alle.types[i] for i in kept),
            max_pair_both=max_both,
            max_pair_overlap_frac=max_ov_frac,
        ))


def build_variables(u):
    kept = sel[u]
    M = LES[kept].astype(float)
    car = (M == 1)
    for k in range(len(kept)):
        other = car[[j for j in range(len(kept)) if j != k]].any(0)
        # Only fill NA focal calls to 0 when another kept allele is positive; preserve double carriers as 1
        M[k] = np.where((M[k] < 0) & other, 0.0, M[k])
    M[M < 0] = np.nan
    pooled = np.where(car.any(0), 1.0, np.where((M == 0).any(0), 0.0, np.nan))
    return pooled, M, car


VARS = {u: build_variables(u) for u in sel}
SEL = pd.DataFrame(sel_meta)
SEL.to_csv(f'{a.out}/independent_allele_genes.tsv', sep='\t', index=False, float_format='%.4g')
print(f'units with >= 2 independent alleles (max_overlap_frac={a.max_overlap_frac}): {len(sel)}', flush=True)

NAMED = {
    'Sobic.009G253500#primary': ['FT_NE2021', 'FT_NE2025'],
    'Sobic.001G515500#primary': ['seed_L_NE2021', 'seed_a_NE2021', 'seed_b_NE2021',
                                 'seed_L_NE2025', 'seed_a_NE2025', 'seed_b_NE2025'],
}
NAMED_BY_TRAIT = {}
for u_n, ts in NAMED.items():
    for t_n in ts:
        NAMED_BY_TRAIT.setdefault(t_n, set()).add(u_n)

# Shared marker table / mmap for extra covariates
_MK = pd.read_csv(a.prep + '/markers.tsv', sep='\t')
_G_MMAP = np.load(a.prep + '/genotypes.npy', mmap_mode='r')


def gene_vec(unit):
    r = _MK[(_MK.kind == 'G_assoc') & (_MK.unit == unit)]
    if not len(r):
        return None
    v = np.asarray(_G_MMAP[r.index[0]], float)
    return np.where(v < 0, np.nan, 2.0 * v)


EXTRA = {}
for u_e, cov_map in [
    ('Sobic.009G253500#primary', {'009G254600_LoF': gene_vec('Sobic.009G254600#primary')}),
    ('Sobic.001G515500#primary', {'Y1_census_LoF': gene_vec('Sobic.001G398100#primary')}),
]:
    EXTRA[u_e] = {k: v for k, v in cov_map.items() if v is not None}
cur = a.prep + '/curated_allele_indicators_916.tsv'
if os.path.exists(cur):
    c_df = pd.read_csv(cur, sep='\t').set_index('line').reindex(lines)
    if 'y1_anyLoF' in c_df:
        EXTRA.setdefault('Sobic.001G515500#primary', {})['Y1_curated_anyLoF'] = 2.0 * c_df.y1_anyLoF.values

# ---------------------------------------------------------------- 2. screen + per-trait vsFunc + follow-up (bounded RAM)
_GM = {}


def window_markers(ch, s, e, keep):
    if not _GM:
        p = LP._pipeline(LP.LAB)
        df = p.geno_map.to_dataframe()
        chrom_arr = df.CHROM.astype(str).values
        pos_arr = df.POS.astype(int).values
        snp_arr = df.SNP.astype(str).values
        by_chr = {}
        for c_val in pd.unique(chrom_arr):
            idx_c = np.flatnonzero(chrom_arr == c_val)
            # Positions per chrom are sorted in the VCF/map; verify and store
            p_c = pos_arr[idx_c]
            if len(p_c) > 1 and np.any(p_c[1:] < p_c[:-1]):
                ord_c = np.argsort(p_c)
                idx_c = idx_c[ord_c]
                p_c = p_c[ord_c]
            by_chr[str(c_val)] = (p_c, idx_c)
        _GM.update(p=p, snp=snp_arr, by_chr=by_chr, ids={str(v): i for i, v in enumerate(p.individual_ids)})
    entry = _GM['by_chr'].get(str(ch))
    if entry is None:
        return [], np.empty((0, len(keep)), dtype=float)
    p_c, idx_c = entry
    lo = int(np.searchsorted(p_c, max(1, s - a.window), side='left'))
    hi = int(np.searchsorted(p_c, e + a.window, side='right'))
    if hi <= lo:
        return [], np.empty((0, len(keep)), dtype=float)
    hit = idx_c[lo:hi]
    k_ids = [_GM['ids'][x] for x in keep]
    # Slice columns contiguously if possible, then subset rows BEFORE float64 conversion
    if hit[-1] - hit[0] + 1 == len(hit):
        D_raw = _GM['p'].genotype_matrix[k_ids, int(hit[0]):int(hit[-1]) + 1]
    else:
        D_raw = _GM['p'].genotype_matrix[np.ix_(k_ids, hit)]
    D = np.asarray(D_raw, dtype=float).T
    poly = D.std(1) > 0
    return [_GM['snp'][i] for i in hit[poly]], D[poly]


all_screen_rows = []
all_pooled_parts = []
fu_rows = []

for t in traits:
    keep, y, Ks, cov, _ = model_inputs(lines, P[t].to_dict(), t)
    kix = np.array([line_pos[s] for s in keep])

    X = []
    nm = []
    meta = []
    chs = []
    for u in sel:
        pooled, M, _ = VARS[u]
        pv = pooled[kix]
        if min(int(np.nansum(pv == 1)), int(np.nansum(pv == 0))) < 5:
            continue
        ch_u = genes.chr.get(u)
        X.append(2.0 * pv)
        nm.append(f'P|{u}')
        meta.append((u, 'pooled', '', int((pv == 1).sum())))
        chs.append(ch_u)
        for k, i in enumerate(sel[u]):
            v = M[k][kix]
            if min(int(np.nansum(v == 1)), int(np.nansum(v == 0))) >= 5:
                X.append(2.0 * v)
                nm.append(f'A|{alle.allele[i]}')
                meta.append((u, 'allele', alle.allele[i], int((v == 1).sum())))
                chs.append(ch_u)

    r = gemma(None, X, nm, y, Ks, cov, 'scr', chroms=chs)
    t_rows = []
    for (u, kind, al_id, n1), m in zip(meta, nm):
        t_rows.append(dict(trait=t, unit=u, kind=kind, allele=al_id, n_LoF=n1,
                           effect=2.0 * r.beta[m], p=r.p_lrt[m], R2_LR=r.R2_LR[m]))
    all_screen_rows.extend(t_rows)
    print(f'screen {t} {len(nm)}', flush=True)

    St = pd.DataFrame(t_rows)
    po = St[St.kind == 'pooled'].copy()
    if len(po) == 0:
        del Ks
        gc.collect()
        continue

    po['n_genes_tested'] = len(po)
    po['bonf'] = 0.05 / len(po)
    po['q_BH'] = bh(po.p.values)
    po['bonf_hit'] = po.p < po.bonf

    al = St[St.kind == 'allele']
    if len(al):
        agg = al.groupby('unit').apply(lambda d: pd.Series(dict(
            n_alleles_tested=len(d),
            p_best_allele=d.p.min(),
            best_allele=d.allele.loc[d.p.idxmin()].split(':')[-1] if d.p.notna().any() else '',
            allele_effects=';'.join(
                f'{x.split(":")[-1][:9]}:{e:.3g}(p={p:.2g},n={n})'
                for x, e, p, n in zip(d.allele, d.effect, d.p, d.n_LoF)
            ),
            signs=set(np.sign(d.effect.dropna())),
        ))).reset_index()
        po = po.merge(agg, on='unit', how='left')
    else:
        po['n_alleles_tested'] = 0
        po['p_best_allele'] = np.nan
        po['best_allele'] = ''
        po['allele_effects'] = ''
        po['signs'] = None

    po['n_alleles_tested'] = po['n_alleles_tested'].fillna(0).astype(int)
    po['same_direction_vsAll'] = [
        bool(isinstance(s, set) and len(s) == 1 and s == {np.sign(e)} and np.isfinite(e) and e != 0)
        for s, e in zip(po.signs, po.effect)
    ]
    po['pooled_beats_best_allele'] = po.p < po.p_best_allele

    # Evaluate vsFunc (masking lines carrying only OTHER kept LoF alleles) for all Bonferroni hits,
    # q_BH < 0.05 hits, and named candidates in this trait while Ks is loaded!
    eval_units = set(po.loc[po.bonf_hit | (po.q_BH < 0.05), 'unit']) | (NAMED_BY_TRAIT.get(t, set()) & set(po.unit))
    vf_records = {}
    for u in sorted(eval_units):
        pooled_u, M_u, car_u = VARS[u]
        Mk = M_u[:, kix]
        cark = car_u[:, kix]
        ch_u = genes.chr.get(u)
        vf_effs = []
        vf_ps = []
        vf_strs = []
        n_dbl_total = int((cark.sum(axis=0) > 1).sum())
        for k, idx_i in enumerate(sel[u]):
            v = Mk[k]
            other_only = cark[[j for j in range(len(sel[u])) if j != k]].any(0) & ~cark[k]
            yy = np.where(other_only, np.nan, y)
            n1 = int(((v == 1) & np.isfinite(yy)).sum())
            n0 = int(((v == 0) & np.isfinite(yy)).sum())
            if min(n1, n0) >= 2:
                rv = gemma(None, [2.0 * v], ['a'], yy, Ks, cov, 'vsFunc', chroms=ch_u).loc['a']
                ef = float(2.0 * rv.beta) if np.isfinite(rv.beta) else np.nan
                pv = float(rv.p_lrt) if np.isfinite(rv.p_lrt) else np.nan
                if np.isfinite(ef) and ef != 0:
                    vf_effs.append(ef)
                if np.isfinite(pv):
                    vf_ps.append(pv)
                vf_strs.append(f'{alle.allele[idx_i].split(":")[-1][:9]}:{ef:.3g}(p={pv:.2g},n={n1}/{n0})')
        sgn_p = np.sign(float(po.loc[po.unit == u, 'effect'].iat[0]))
        same_vf = (len(vf_effs) >= 2) and all(np.sign(e) == sgn_p for e in vf_effs)
        n_sig_vf = sum(1 for ef, pv in zip(vf_effs, vf_ps) if np.isfinite(pv) and pv < 0.05 and np.sign(ef) == sgn_p)
        vf_records[u] = dict(
            n_alleles_tested_vsFunc=len(vf_effs),
            n_alleles_sig_vsFunc=n_sig_vf,
            p_best_allele_vsFunc=min(vf_ps) if vf_ps else np.nan,
            same_direction_vsFunc=same_vf,
            n_double_carriers=n_dbl_total,
            allele_effects_vsFunc=';'.join(vf_strs),
        )

    po['n_alleles_tested_vsFunc'] = [vf_records[u]['n_alleles_tested_vsFunc'] if u in vf_records else np.nan for u in po.unit]
    po['n_alleles_sig_vsFunc'] = [vf_records[u]['n_alleles_sig_vsFunc'] if u in vf_records else np.nan for u in po.unit]
    po['p_best_allele_vsFunc'] = [vf_records[u]['p_best_allele_vsFunc'] if u in vf_records else np.nan for u in po.unit]
    po['same_direction_vsFunc'] = [vf_records[u]['same_direction_vsFunc'] if u in vf_records else np.nan for u in po.unit]
    po['n_double_carriers'] = [vf_records[u]['n_double_carriers'] if u in vf_records else np.nan for u in po.unit]
    po['allele_effects_vsFunc'] = [vf_records[u]['allele_effects_vsFunc'] if u in vf_records else '' for u in po.unit]

    # Primary direction check uses vsFunc where evaluated (fixes majority-LoF reference bias), falling back to vsAll elsewhere
    po['same_direction'] = [
        bool(vf) if pd.notna(vf) else bool(va)
        for vf, va in zip(po.same_direction_vsFunc, po.same_direction_vsAll)
    ]
    po['case_vsAll'] = po.pooled_beats_best_allele & po.same_direction_vsAll & (po.n_alleles_tested >= 2)
    po['case'] = po.pooled_beats_best_allele & po.same_direction & (po.n_alleles_tested >= 2)
    po = po.drop(columns=['signs', 'kind', 'allele'])
    all_pooled_parts.append(po)

    # 3. Follow-up for cases (Bonferroni) + named candidates in this trait (while Ks is already in memory!)
    cand_units = list(po.loc[po.case & po.bonf_hit, 'unit'])
    for u_n in sorted(NAMED_BY_TRAIT.get(t, set())):
        if u_n in sel and u_n not in cand_units:
            cand_units.append(u_n)

    for u in cand_units:
        pooled_u, _, _ = VARS[u]
        ch = str(genes.chr[u]).replace('.0', '')
        s0, e0 = int(genes.start[u]), int(genes.end[u])
        mn, D = window_markers(ch, s0, e0, keep)
        pv = 2.0 * pooled_u[kix]
        base = gemma(None, [pv], ['pooled'], y, Ks, cov, 'base', chroms=ch).loc['pooled']
        rec = dict(
            trait=t, unit=u, n_window_markers=len(mn),
            best_marker='', p_best_marker=np.nan, R2_best_marker=np.nan,
            p_pooled=base.p_lrt, effect_pooled=2.0 * base.beta, R2_pooled=base.R2_LR,
            p_pooled_cond_best_marker=np.nan, effect_cond_best_marker=np.nan,
            p_best_marker_cond_pooled=np.nan,
        )
        bd = None
        if len(mn):
            rm = gemma(None, D, mn, y, Ks, cov, 'win', chroms=ch)
            rm_fin = rm[rm.p_lrt.notna()]
            if len(rm_fin):
                best = rm_fin.p_lrt.idxmin()
                bd = D[mn.index(best)]
                rec.update(best_marker=best, p_best_marker=rm.p_lrt[best], R2_best_marker=rm.R2_LR[best])
                r_cb = gemma(None, [pv], ['pooled'], y, Ks, cov, 'cond_marker', extra_cov=[bd], chroms=ch).loc['pooled']
                rec.update(p_pooled_cond_best_marker=r_cb.p_lrt, effect_cond_best_marker=2.0 * r_cb.beta)
                r_mp = gemma(None, [bd], ['m'], y, Ks, cov, 'marker_cond_pooled', extra_cov=[pv], chroms=ch).loc['m']
                rec.update(p_best_marker_cond_pooled=r_mp.p_lrt)
        for k_ex, v_ex in EXTRA.get(u, {}).items():
            vv = v_ex[kix]
            r_e1 = gemma(None, [pv], ['pooled'], y, Ks, cov, 'cond_' + k_ex, extra_cov=[vv], chroms=ch).loc['pooled']
            rec[f'p_pooled_cond_{k_ex}'] = r_e1.p_lrt
            rec[f'effect_cond_{k_ex}'] = 2.0 * r_e1.beta
            if bd is not None:
                r_e2 = gemma(None, [pv], ['pooled'], y, Ks, cov, 'cond2_' + k_ex, extra_cov=[vv, bd], chroms=ch).loc['pooled']
                rec[f'p_pooled_cond_{k_ex}+best_marker'] = r_e2.p_lrt
        fu_rows.append(rec)
        print(f'follow-up {t} {u} (n_win={len(mn)}, p_pooled={rec["p_pooled"]:.2e}, p_best_m={rec["p_best_marker"]:.2e})', flush=True)

    del Ks
    gc.collect()

S = pd.DataFrame(all_screen_rows)
PO = pd.concat(all_pooled_parts, ignore_index=True) if all_pooled_parts else pd.DataFrame()
PO.to_csv(f'{a.out}/screen_pooled.tsv', sep='\t', index=False, float_format='%.6g')
S.to_csv(f'{a.out}/screen_all_variables.tsv.gz', sep='\t', index=False, float_format='%.6g')
FU = pd.DataFrame(fu_rows)
FU.to_csv(f'{a.out}/followup_conditional.tsv', sep='\t', index=False, float_format='%.6g')

# ---------------------------------------------------------------- 4. LD: 009G253500 alleles vs 009G254600
ld = []
u1 = 'Sobic.009G253500#primary'
if u1 in sel:
    for i in sel[u1]:
        for j in alle.index[alle.unit == 'Sobic.009G254600#primary']:
            x, z = LES[i], LES[j]
            c = (x >= 0) & (z >= 0)
            r_val = np.corrcoef(x[c], z[c])[0, 1] if c.sum() > 2 and x[c].std() > 0 and z[c].std() > 0 else np.nan
            ld.append(dict(
                allele_253500=alle.allele[i].split(':')[-1], n_253500=int((x == 1).sum()),
                allele_254600=alle.allele[j].split(':')[-1], n_254600=int((z == 1).sum()),
                both=int(((x == 1) & (z == 1)).sum()), only_253500=int(((x == 1) & (z == 0)).sum()),
                only_254600=int(((x == 0) & (z == 1)).sum()), neither=int(((x == 0) & (z == 0)).sum()),
                r2=r_val * r_val if pd.notna(r_val) else np.nan,
            ))
    pooled_1, _, _ = VARS[u1]
    gv_raw = gene_vec('Sobic.009G254600#primary')
    if gv_raw is not None:
        gv = gv_raw / 2.0
        c = ~np.isnan(pooled_1) & ~np.isnan(gv)
        ld.append(dict(
            allele_253500='POOLED', n_253500=int((pooled_1 == 1).sum()),
            allele_254600='GENE', n_254600=int((gv == 1).sum()),
            both=int(((pooled_1 == 1) & (gv == 1)).sum()),
            only_253500=int(((pooled_1 == 1) & (gv == 0)).sum()),
            only_254600=int(((pooled_1 == 0) & (gv == 1)).sum()),
            neither=int(((pooled_1 == 0) & (gv == 0)).sum()),
            r2=float(np.corrcoef(pooled_1[c], gv[c])[0, 1] ** 2),
        ))
pd.DataFrame(ld).to_csv(f'{a.out}/ld_009G253500_vs_009G254600.tsv', sep='\t', index=False, float_format='%.4g')
print(f'done: {int((PO.case & PO.bonf_hit).sum()) if len(PO) else 0} Bonferroni multi-allele pooling cases '
      f'({int((PO.case_vsAll & PO.bonf_hit).sum()) if len(PO) else 0} under legacy vsAll sign rule)')
