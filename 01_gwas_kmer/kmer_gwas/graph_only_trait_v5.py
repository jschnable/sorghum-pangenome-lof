#!/usr/bin/env python3
"""Bubble-anchor coordinates for the graph-only k-mers among each v4 trait's tested (top 1M) k-mers (v4 copy of
v3_patch/scripts/graph_only_trait.py). Writes v4_patch/graph_coord/<trait>_graph_only.tsv: rs, p_lrt, row, chr, lo, hi,
plot_pos, span, status. Rows are v4 full-table rows (pgfilter_v4/chunks/v4.chunk_*.fa ids)."""
import gzip, glob, os, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from paths import hpc_path

P = str(hpc_path('v4_patch'))  # v4 table, chunks, graph coords (read only)
P5 = str(hpc_path('v5_patch', 'kmer_lab25'))  # v5: NE2025 Lab rerun on v2.4 phenotypes; reads gwas_v5, writes graph_coord here
TR = sys.argv[1:] or ['seed_L_NE2025', 'seed_a_NE2025', 'seed_b_NE2025']
comp = str.maketrans('ACGT', 'TGCA')
canon = lambda s: min(s, s.translate(comp)[::-1])
need = {}
for t in TR:
    with gzip.open('%s/gwas_v5/%s/kmers/output/phenotype_value.assoc.txt.gz' % (P5, t), 'rt') as f:
        h = f.readline().rstrip('\n').split('\t'); ir, ip = h.index('rs'), h.index('p_lrt')
        for l in f:
            x = l.rstrip('\n').split('\t'); need.setdefault(canon(x[ir].rsplit('_', 1)[0]), []).append((t, x[ir], x[ip]))
print('distinct tested k-mers over traits:', len(need))
row_of = {}
for fn in glob.glob(P + '/pgfilter_v4/chunks/v4.chunk_*.fa'):
    it = iter(open(fn))
    for hd in it:
        s = next(it).strip()
        if s in need: row_of[hd[1:].strip()] = s
print('tested k-mers found among step-1 passers:', len(row_of))
os.makedirs(P5 + '/graph_coord', exist_ok=True)
out = {t: open('%s/graph_coord/%s_graph_only.tsv' % (P5, t), 'w') for t in TR}
for o in out.values(): o.write('rs\tp_lrt\trow\tchr\tlo\thi\tplot_pos\tspan\tstatus\n')
n = 0
with open(P + '/kmers_table_v4_pgfilt2/graph_only_coords.tsv') as f:
    f.readline()
    for l in f:
        x = l.rstrip('\n').split('\t')
        if x[0] in row_of:
            for t, rs, p in need[row_of[x[0]]]:
                out[t].write('%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' % (rs, p, x[0], x[1], x[2], x[3], x[4], x[5], x[9])); n += 1
for o in out.values(): o.close()
print('graph-only records written:', n)
