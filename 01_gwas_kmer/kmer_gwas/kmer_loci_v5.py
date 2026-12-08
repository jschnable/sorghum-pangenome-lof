"""Best k-mer p per seed-colour locus window (lead +-500 kb) and 1-Mb peaks of k-mers with p < 1e-6, from the top 1M k-mers
of each trait: Bowtie2/Giraffe placements (run_kmer_pipeline.sh) + graph-only bubble-anchor coordinates. v4 vs v3.1 (pg2)."""
# v5 (2026-11-17) copy of kmer_v4_build/summary/kmer_loci_v4.py, run locally. Changed only inputs/outputs:
#   - NE2025 traits: v5 k-mer GWAS on the v2.4 phenotypes (n = 879), pulled from HCC v5_patch/kmer_lab25 to
#     kmer_gwas_v5_20261116/hcc_results/ (pangenome/kmer_results_<tr>_v5/<tr>_v5_all_mapped_kmers.tsv, graph_coord/<tr>_graph_only.tsv).
#     Rows: version 'v5' (computed here) and version 'v4' (the previous run, copied from kmer_v4_build/summary/kmer_loci_v4.tsv).
#   - NE2021 traits: v4 placement files are not available locally; their rows (v3 and v4) are copied unchanged from the v4
#     output tables (kmer_loci_v4.tsv, kmer_peaks_v4.tsv). NE2021 phenotypes did not change.
#   - outputs: kmer_loci_v5.tsv, kmer_peaks_v5.tsv in v5_downstream/kmer_summary/.
#   Loci, windows, the p < 1e-6 / 1-Mb clustering rule and output columns are unchanged.
import csv, sys, collections
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from paths import data_path

B = data_path('kmer_gwas_v5_20261116', 'hcc_results')
V4 = data_path('kmer_v4_build', 'summary')
O = data_path('v5_downstream', 'kmer_summary')
O.mkdir(parents=True, exist_ok=True)
LOCI = {'Y1': (1, 72543914), 'SbLAC14': (4, 60898448), 'chr2_58.92': (2, 58919706), "SbF3'H3": (4, 57737075),
        'chr1_67.95': (1, 67960000), 'chr8_64.44': (8, 64390000), 'chr8_65.1': (8, 65105121), 'chr4_60.47': (4, 60470000),
        'chr1_26.1': (1, 26105319), 'chr5_5.29': (5, 5290000)}
TR = [f'seed_{t}_NE{y}' for y in (2025, 2021) for t in 'Lab']
def pts(tr):
    out = []
    for r in csv.DictReader(open(f'{B}/pangenome/kmer_results_{tr}_v5/{tr}_v5_all_mapped_kmers.tsv'), delimiter='\t'):
        if r['ref_chr'] in [str(i) for i in range(1, 11)]: out.append((int(r['ref_chr']), int(r['ref_pos']), float(r['p_value']), r['method']))
    for r in csv.DictReader(open(f'{B}/graph_coord/{tr}_graph_only.tsv'), delimiter='\t'):
        if r['status'] == 'anchored' and r['chr'] in [str(i) for i in range(1, 11)]:
            out.append((int(r['chr']), int(r['plot_pos']), float(r['p_lrt']), 'graph_only'))
    return out
old_loci = list(csv.reader(open(f'{V4}/kmer_loci_v4.tsv'), delimiter='\t'))[1:]
old_peaks = list(csv.reader(open(f'{V4}/kmer_peaks_v4.tsv'), delimiter='\t'))[1:]
w = csv.writer(open(f'{O}/kmer_loci_v5.tsv', 'w'), delimiter='\t'); w.writerow(['trait', 'version', 'locus', 'best_p', 'method', 'pos', 'n_p<1e-6'])
pk = csv.writer(open(f'{O}/kmer_peaks_v5.tsv', 'w'), delimiter='\t'); pk.writerow(['trait', 'chr', 'start', 'end', 'best_p', 'best_pos', 'n_kmers_p<1e-6', 'methods'])
for tr in TR:
    if tr.endswith('NE2021'):
        for r in old_loci:
            if r[0] == tr: w.writerow(r)
        for r in old_peaks:
            if r[0] == tr: pk.writerow(r)
        continue
    for r in old_loci:
        if r[0] == tr and r[1] == 'v4': w.writerow(r)
    P = pts(tr)
    for L, (c, x) in LOCI.items():
        s = [p for p in P if p[0] == c and abs(p[1] - x) <= 500000]
        b = min(s, key=lambda p: p[2]) if s else (c, 0, 1, '-')
        w.writerow([tr, 'v5', L, f'{b[2]:.3g}', b[3], b[1], sum(p[2] < 1e-6 for p in s)])
    s = sorted(p for p in P if p[2] < 1e-6); cl = []
    for p in s:
        if cl and cl[-1][-1][0] == p[0] and p[1] - cl[-1][-1][1] <= 1000000: cl[-1].append(p)
        else: cl.append([p])
    for k in cl:
        b = min(k, key=lambda p: p[2]); m = collections.Counter(p[3] for p in k)
        pk.writerow([tr, k[0][0], k[0][1], k[-1][1], f'{b[2]:.3g}', b[1], len(k), ';'.join(f'{a}:{n}' for a, n in m.items())])
