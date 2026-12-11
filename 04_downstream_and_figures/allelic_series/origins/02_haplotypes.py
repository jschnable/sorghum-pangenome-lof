#!/usr/bin/env python3
"""Flanking-haplotype analysis around Y1 (Sobic.001G398100) and SbLAC14 (Sobic.004G236000) LoF alleles.

Inputs: v3 VCF windows (data/y1_win.vcf.gz chr1:70.5-74.5 Mb, data/lac14_win.vcf.gz chr4:58.9-62.9 Mb; biallelic
records from sorghum_916genotypes_filtered_v4), carrier calls from ../results_v4/allele_indicators_916.tsv.
Hets are set to missing (inbred panel). Markers: MAF >= 0.01, call rate >= 0.8.

Per allele:
  * pairwise shared-haplotype length among carriers, extending outward from the lesion until the 3rd opposing
    homozygous marker on each side (tolerates 2 genotype errors); same for 2,000 random non-carrier pairs (baseline);
  * core haplotype = carrier genotypes at markers within +-20 kb of the gene; carriers clustered (complete linkage,
    distance = fraction of discordant called markers, cut 0.10); fraction of carriers in the main cluster, and
    fraction of non-carriers that match the main cluster's consensus (<=10% discordance);
  * per-carrier one-sided extent of the carrier-consensus haplotype (for the gamma-method age estimate).
Outputs in results/ and data/ (plot data: hapmatrix_* = match to carrier consensus; hapmarkers_* = per-marker panel ALT freq and consensus allele).
"""
import sys
from pathlib import Path
_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path  # noqa: E402
_ORIG_DIR = str(data_path("v4_downstream", "paper_figures", "section3", "origins"))
_S3_DIR = str(data_path("v4_downstream", "paper_figures", "section3"))
import gzip, sys, numpy as np, pandas as pd, os
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
rng = np.random.default_rng(1)
O = _ORIG_DIR
ind = pd.read_csv(O + '/../results_v4/allele_indicators_916.tsv', sep='\t').set_index('line')

ALLELES = [  # (gene, allele label, carrier mask, vcf, lesion bp, gene start, gene end)
 ('Y1', 'y1-ww', ind.y1_class_v2 == 'y1ww', 'y1', 72537400, 72536792, 72537993),
 ('Y1', 'Copia exon-3 ins', ind.y1_class_v2 == 'copia', 'y1', 72537400, 72536792, 72537993),
 ('Y1', 'RTx430 haplotype', ind.y1_class_v2 == 'rtx430', 'y1', 72537400, 72536792, 72537993),
 ('Y1', 'acc41del', ind.y1_class_v2 == 'acc41del', 'y1', 72537400, 72536792, 72537993),
 ('Y1', 'ins7759', ind.y1_class_v2 == 'ins7759', 'y1', 72537400, 72536792, 72537993),
 ('SbLAC14', 'Q216*', ind.lac14_Q216 == 1, 'lac14', 60907582, 60906144, 60909152),
 ('SbLAC14', 'W102*', ind.lac14_W102 == 1, 'lac14', 60907200, 60906144, 60909152),
 ('SbLAC14', 'A250fs', ind.lac14_A250fs == 1, 'lac14', 60907700, 60906144, 60909152),
 ('SbLAC14', 'ins12kb exon 2', ind.lac14_ins12kb == 1, 'lac14', 60908300, 60906144, 60909152),
 ('SbLAC14', 'K514*', ind.lac14_K514 == 1, 'lac14', 60908500, 60906144, 60909152),
 ('SbLAC14', 'Q459*', ind.lac14_Q459 == 1, 'lac14', 60908300, 60906144, 60909152),
]

def load(vcf):
    pos, G = [], []
    with gzip.open(vcf, 'rt') as f:
        for l in f:
            if l.startswith('##'): continue
            if l.startswith('#'): samples = l.rstrip().split('\t')[9:]; continue
            x = l.rstrip().split('\t'); gt = [s.split(':')[0] for s in x[9:]]
            g = np.array([0 if a in ('0/0', '0|0') else 2 if a in ('1/1', '1|1') else -1 for a in gt], np.int8)
            ok = g >= 0
            if ok.mean() < 0.8: continue
            af = (g[ok] == 2).mean()
            if min(af, 1 - af) < 0.01: continue
            pos.append(int(x[1])); G.append(g)
    return samples, np.array(pos), np.array(G).T  # samples x markers

def shared(Gi, Gj, li, tol=3):
    """Shared length (bp index span) of pairs; Gi: (m,), Gj: (n,m). Returns left index, right index per row."""
    d = (Gi[None, :] != Gj) & (Gi[None, :] >= 0) & (Gj >= 0)
    R = np.cumsum(d[:, li:], axis=1); L = np.cumsum(d[:, :li][:, ::-1], axis=1)
    m = Gj.shape[1]
    r = np.where((R >= tol).any(1), (R >= tol).argmax(1) + li, m - 1)
    l = np.where((L >= tol).any(1), li - 1 - (L >= tol).argmax(1), 0)
    return l, r

data = {k: load(f'{O}/data/{k}_win.vcf.gz') for k in ('y1', 'lac14')}
summ, pairs_out, persample = [], [], []
for gene, lab, mask, k, les, gs, ge in ALLELES:
    samples, pos, G = data[k]
    s_idx = {s: i for i, s in enumerate(samples)}
    car = [s for s in mask[mask].index if s in s_idx]
    non = [s for s in mask[~mask].index if s in s_idx]
    ci = np.array([s_idx[s] for s in car]); ni = np.array([s_idx[s] for s in non])
    li = np.searchsorted(pos, les)
    Gc = G[ci]
    # pairwise among carriers
    pl = []
    for a in range(len(ci)):
        if a + 1 >= len(ci): break
        l, r = shared(Gc[a], Gc[a + 1:], li)
        for b, (ll, rr) in enumerate(zip(l, r)):
            pl.append((pos[rr] - pos[ll]) / 1e6)
    # baseline: random non-carrier pairs
    bl = []
    for _ in range(2000):
        a, b = rng.choice(ni, 2, replace=False)
        l, r = shared(G[a], G[b][None, :], li); bl.append((pos[r[0]] - pos[l[0]]) / 1e6)
    for v in pl: pairs_out.append((gene, lab, 'carrier pairs', v))
    for v in bl: pairs_out.append((gene, lab, 'non-carrier pairs', v))
    # core haplotype
    core = (pos >= gs - 20000) & (pos <= ge + 20000)
    C = Gc[:, core].astype(float); C[C < 0] = np.nan
    def dist(A, B):
        ok = ~np.isnan(A) & ~np.isnan(B); return np.nan if ok.sum() == 0 else (A[ok] != B[ok]).mean()
    n = len(ci)
    if n > 1:
        D = np.zeros((n, n))
        for a in range(n):
            for b in range(a + 1, n):
                d = dist(C[a], C[b]); D[a, b] = D[b, a] = 0 if np.isnan(d) else d
        cl = fcluster(linkage(squareform(D), 'complete'), 0.10, 'distance')
    else:
        cl = np.array([1])
    main = pd.Series(cl).value_counts().index[0]
    cons = np.array([np.nan if np.all(np.isnan(C[cl == main][:, j])) else
                     pd.Series(C[cl == main][:, j]).mode().iloc[0] for j in range(C.shape[1])])
    Nc = G[ni][:, core].astype(float); Nc[Nc < 0] = np.nan
    nmatch = np.array([dist(row, cons) for row in Nc])
    frac_non = np.nanmean(nmatch <= 0.10)
    # per-carrier extent of carrier-consensus (whole-window majority among main-cluster carriers)
    M = Gc[cl == main].astype(float); M[M < 0] = np.nan
    wcons = np.array([np.nan if np.all(np.isnan(M[:, j])) else pd.Series(M[:, j]).mode().iloc[0] for j in range(M.shape[1])])
    wc = np.where(np.isnan(wcons), -1, wcons).astype(np.int8)
    l, r = shared(wc, Gc, li)
    for s, ll, rr, c in zip(car, l, r, cl):
        persample.append((gene, lab, s, c, c == main, (les - pos[ll]) / 1e6, (pos[rr] - les) / 1e6))
    summ.append(dict(gene=gene, allele=lab, n_carriers_in_vcf=n, n_core_markers=int(core.sum()),
                     n_core_clusters=len(set(cl)), main_cluster_n=int((cl == main).sum()),
                     main_cluster_frac=round((cl == main).mean(), 3),
                     noncarriers_matching_main_core_frac=round(frac_non, 3),
                     noncarriers_matching_main_core_n=int(np.nansum(nmatch <= 0.10)),
                     carrier_pair_shared_Mb_median=round(np.median(pl), 3) if pl else np.nan,
                     noncarrier_pair_shared_Mb_median=round(np.median(bl), 3),
                     consensus_extent_left_Mb_median=round(np.median([(les - pos[x]) / 1e6 for x in l]), 3),
                     consensus_extent_right_Mb_median=round(np.median([(pos[x] - les) / 1e6 for x in r]), 3)))
    # haplotype panel data: markers within +-1 Mb with MAF>=0.05 in panel, thinned to <=500
    w = (pos >= les - 1_000_000) & (pos <= les + 1_000_000)
    af = np.array([(G[:, j][G[:, j] >= 0] == 2).mean() for j in range(G.shape[1])])
    w &= (np.minimum(af, 1 - af) >= 0.05)
    idx = np.where(w)[0]
    if len(idx) > 500: idx = idx[np.linspace(0, len(idx) - 1, 500).astype(int)]
    rnd = rng.choice(ni, min(40, len(ni)), replace=False)
    rows = list(ci) + list(rnd)
    ref = wc[idx]
    mat = G[rows][:, idx].astype(float)
    out = np.where(mat < 0, np.nan, (mat == ref[None, :]).astype(float))
    out[:, ref < 0] = np.nan
    df = pd.DataFrame(out, columns=pos[idx]); df.insert(0, 'line', [samples[i] for i in rows])
    df.insert(1, 'group', ['carrier'] * len(ci) + ['non-carrier (random 40)'] * len(rnd))
    df.insert(2, 'core_cluster', list(cl) + [0] * len(rnd))
    df.insert(3, 'consensus_extent_Mb', [ (pos[rr] - pos[ll]) / 1e6 for ll, rr in zip(l, r)] + [np.nan] * len(rnd))
    tag = lab.split()[0].replace('*', 'stop').replace('-', '')
    df.to_csv(f'{O}/data/hapmatrix_{gene}_{tag}.tsv', sep='\t', index=False, na_rep='NA')
    pd.DataFrame({'pos': pos[idx], 'panel_alt_freq': af[idx].round(4),
                  'consensus_is_alt': np.where(ref < 0, np.nan, (ref == 2).astype(float))}).to_csv(
        f'{O}/data/hapmarkers_{gene}_{tag}.tsv', sep='\t', index=False, na_rep='NA')
    print(summ[-1], flush=True)

pd.DataFrame(summ).to_csv(O + '/results/haplotype_summary.tsv', sep='\t', index=False)
pd.DataFrame(pairs_out, columns=['gene', 'allele', 'pair_type', 'shared_Mb']).to_csv(O + '/data/pairwise_shared_haplotype.tsv.gz', sep='\t', index=False)
pd.DataFrame(persample, columns=['gene', 'allele', 'line', 'core_cluster', 'in_main_cluster', 'left_Mb', 'right_Mb']).to_csv(O + '/results/carrier_haplotype_extent.tsv', sep='\t', index=False)
