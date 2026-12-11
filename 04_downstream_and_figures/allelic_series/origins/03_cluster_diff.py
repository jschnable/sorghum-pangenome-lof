#!/usr/bin/env python3
"""Where do the core-haplotype clusters of one allele differ? For each allele with >1 cluster (from
results/carrier_haplotype_extent.tsv), compare each minor cluster's consensus with the main cluster's consensus at
markers within +-20 kb of the gene, and also within the gene body (+-1 kb). Output: results/core_cluster_differences.tsv
with discordance by 2-kb bin relative to the lesion (so it is clear whether clusters differ at the lesion or only
on one flank)."""
import sys
from pathlib import Path
_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path  # noqa: E402
_ORIG_DIR = str(data_path("v4_downstream", "paper_figures", "section3", "origins"))
_S3_DIR = str(data_path("v4_downstream", "paper_figures", "section3"))
import gzip, numpy as np, pandas as pd, os, sys
sys.path.insert(0, os.path.dirname(__file__))
O = _ORIG_DIR
import importlib.util
spec = importlib.util.spec_from_file_location('h', O + '/scripts/02_haplotypes.py')
src = open(O + '/scripts/02_haplotypes.py').read()
load_src = src[src.index('def load'):src.index('def shared')]
exec(load_src)
GENES = {'y1': (72536792, 72537993, 72537400), 'lac14': (60906144, 60909152, 60907582)}
ext = pd.read_csv(O + '/results/carrier_haplotype_extent.tsv', sep='\t')
out = []
for k, gname in (('y1', 'Y1'), ('lac14', 'SbLAC14')):
    samples, pos, G = load(f'{O}/data/{k}_win.vcf.gz'); si = {s: i for i, s in enumerate(samples)}
    gs, ge, les = GENES[k]
    core = np.where((pos >= gs - 20000) & (pos <= ge + 20000))[0]
    for a, g in ext[ext.gene == gname].groupby('allele'):
        if g.core_cluster.nunique() == 1: continue
        main = g.core_cluster.value_counts().index[0]
        def cons(lines):
            M = G[[si[s] for s in lines]][:, core].astype(float); M[M < 0] = np.nan
            return np.array([np.nan if np.isnan(M[:, j]).all() else pd.Series(M[:, j]).mode().iloc[0] for j in range(M.shape[1])])
        cm = cons(g[g.core_cluster == main].line)
        for c, gg in g.groupby('core_cluster'):
            if c == main: continue
            cc = cons(gg.line)
            ok = ~np.isnan(cm) & ~np.isnan(cc); d = ok & (cm != cc)
            rel = pos[core] - les
            gene_ok = ok & (pos[core] >= gs - 1000) & (pos[core] <= ge + 1000)
            bins = np.arange(-22000, 24001, 4000)
            h = np.histogram(rel[d], bins)[0]; n = np.histogram(rel[ok], bins)[0]
            out.append(dict(gene=gname, allele=a, cluster=c, n_lines=len(gg), lines=','.join(gg.line),
                            discord_core=f'{d.sum()}/{ok.sum()}',
                            discord_gene_pm1kb=f'{(d & gene_ok).sum()}/{gene_ok.sum()}',
                            nearest_discord_left_bp=int(rel[d & (rel < 0)].max()) if (d & (rel < 0)).any() else None,
                            nearest_discord_right_bp=int(rel[d & (rel > 0)].min()) if (d & (rel > 0)).any() else None,
                            discord_by_4kb_bin=';'.join(f'{b//1000}kb:{x}/{y}' for b, x, y in zip(bins[:-1], h, n))))
pd.DataFrame(out).to_csv(O + '/results/core_cluster_differences.tsv', sep='\t', index=False)
print(pd.DataFrame(out).drop(columns=['lines', 'discord_by_4kb_bin']).to_string())
