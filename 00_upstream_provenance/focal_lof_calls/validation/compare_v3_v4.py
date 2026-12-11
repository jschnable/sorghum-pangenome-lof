#!/usr/bin/env python3
"""Line-by-line comparison of the v4 (916-line) LoF call tables with the v3 (925-line) ones.
For every table: every column of every line present in both is compared as text. Lines are grouped as
dropped (9), swapped (5: different library), het-edited only (11; SC0249/PI534087 are both swapped and edited),
unchanged (900). Writes validation/diffs_all.tsv (every differing cell) and prints a summary.
Usage (from v4_lof_calls/): python3 validation/compare_v3_v4.py"""

import os as _os
_ENV_ROOTS = {
    "SORGHUM_HPC_DIR": _os.environ.get("SORGHUM_HPC_DIR", "data/hpc"),
    "SORGHUM_PANGENOME_DIR": _os.environ.get("SORGHUM_PANGENOME_DIR", "data/Common_Data/SorghumPanGenome"),
    "SORGHUM_RNASEQ_QC_DIR": _os.environ.get("SORGHUM_RNASEQ_QC_DIR", "data/hpc/Sorghum_RNAseq_QC"),
    "SORGHUM_VCF_FILTER_DIR": _os.environ.get("SORGHUM_VCF_FILTER_DIR", "data/hpc/sorghum_vcf_filter"),
    "SORGHUM_ULTIMA_DIR": _os.environ.get("SORGHUM_ULTIMA_DIR", "data/hpc/sorghum_ultima"),
    "SORGHUM_EXPRESSION_DIR": _os.environ.get("SORGHUM_EXPRESSION_DIR", "data/Common_Data/Expression/Sorghum"),
    "SORGHUM_HPC_ROOT": _os.environ.get("SORGHUM_HPC_ROOT", "data/hpc"),
    "SORGHUM_ARCHIVE_ROOT": _os.environ.get("SORGHUM_ARCHIVE_ROOT", "data/archive"),
    "SORGHUM_KGWAS_DIR": _os.environ.get("SORGHUM_KGWAS_DIR", "data/hpc/kgwas_sorghum_merged"),
    "SORGHUM_KMER_COUNT_DIR": _os.environ.get("SORGHUM_KMER_COUNT_DIR", "data/hpc/kmer_counting"),
    "SORGHUM_CONDA_ENV": _os.environ.get("SORGHUM_CONDA_ENV", "conda_env"),
    "SORGHUM_SNP_CALLING_DIR": _os.environ.get("SORGHUM_SNP_CALLING_DIR", "data/hpc/snp_calling"),
    "SORGHUM_KGWAS_PAPER_DIR": _os.environ.get("SORGHUM_KGWAS_PAPER_DIR", "data/hpc/kgwas_paper"),
    "SORGHUM_COLLAB_HPC_ROOT": _os.environ.get("SORGHUM_COLLAB_HPC_ROOT", "data/hpc"),
    "SORGHUM_JOINTCALL_DIR": _os.environ.get("SORGHUM_JOINTCALL_DIR", "data/hpc/jointcall"),
    "CONDA_ROOT": _os.environ.get("CONDA_ROOT", "/opt/conda"),
    "SORGHUM_DATA_DIR": _os.environ.get("SORGHUM_DATA_DIR", "data"),
    "SORGHUM_COMMON_DATA_DIR": _os.environ.get("SORGHUM_COMMON_DATA_DIR", "data/Common_Data"),
    "SORGHUM_KMERQC_DIR": _os.environ.get("SORGHUM_KMERQC_DIR", "data/hpc/kmerqc"),
    "HOME": _os.environ.get("HOME", "."),
}
def _p(s: str) -> str:
    return s.format(**_ENV_ROOTS)

import csv, collections, numpy as np
P = _p('{SORGHUM_DATA_DIR}')
DROP = 'PI533772 SC0412 PI534166 PI576366 PI533780 SC0615 PI533952 PI601552 PI533819'.split()
SWAP = 'PI576385 PI576335 PI533859 PI534087 SC0249'.split()
EDIT = 'SC0249 SC1024 PI605724 PI534093 PI576378 PI574397 PI534130 PI534087 PI534084 SC0400 PI153846 SC0266 PI554646'.split()
def grp(s): return 'swapped' if s in SWAP else 'edited' if s in EDIT else 'unchanged'
T = [  # name, v3 path, v4 path, key column
 ('tan_kmer_allele_calls', P + '/paper_figures/section3/tan1_tan2/results/kmer_allele_calls_925.tsv', 'tan1_tan2/results/kmer_allele_calls_916.tsv', 'line'),
 ('tan_calls', P + '/paper_figures/section3/tan1_tan2/results/tan_calls_925.tsv', 'tan1_tan2/results/tan_calls_916.tsv', 'line'),
 ('y1_alleles', P + '/candidate_followup/y1_fourth_allele/data/y1_alleles_925.tsv', 'y1/data/y1_alleles_916.tsv', 'line'),
 ('y1_acceptor_del', P + '/candidate_followup/y1_fourth_allele/data/acceptor_del_925.tsv', 'y1/data/acceptor_del_916.tsv', 'line'),
 ('y1_ins7759', P + '/candidate_followup/y1_fourth_allele/data/ins7759_925.tsv', 'y1/data/ins7759_916.tsv', 'line'),
 ('y1_allele_calls_v2', P + '/candidate_followup/y1_fourth_allele/results/y1_allele_calls_v2_925.tsv', 'y1/results/y1_allele_calls_v2_916.tsv', 'line'),
 ('y1_extra_indicators', P + '/candidate_followup/y1_fourth_allele/data/extra_indicators.tsv', 'y1/data/extra_indicators_916.tsv', 'line'),
 ('lac_kmer_calls', P + '/candidate_followup/lac14_chr4_60/gwas/kmer_calls_925.tsv', 'lac14/gwas/kmer_calls_916.tsv', 'line'),
 ('lac_q216_filled', P + '/candidate_followup/lac14_chr4_60/fill/q216_filled_calls.tsv', 'lac14/fill/q216_filled_calls.tsv', 'line'),
 ('allele_indicators', P + '/paper_figures/section3/results/allele_indicators_925.tsv', 'combined/results/allele_indicators_916.tsv', 'line'),
]
out = open('validation/diffs_all.tsv', 'w'); out.write('table\tline\tgroup\tcolumn\tv3\tv4\n')
summ = open('validation/summary_by_table.tsv', 'w'); summ.write('table\tn_v3\tn_v4\tcolumns_same\tlines_compared\tidentical_unchanged\tidentical_edited\tidentical_swapped\tlines_differing\n')
alldiff = collections.defaultdict(set)
for name, p3, p4, key in T:
    r3 = list(csv.DictReader(open(p3), delimiter='\t')); r4 = list(csv.DictReader(open(p4), delimiter='\t'))
    h3 = list(r3[0]); h4 = list(r4[0])
    d3 = {r[key]: r for r in r3}; d4 = {r[key]: r for r in r4}
    assert set(d3) - set(d4) == set(DROP) and not set(d4) - set(d3), name
    assert [s for s in d3 if s not in DROP] == list(d4), name + ' order'
    ident = collections.Counter(); ndiff = 0
    for s in d4:
        cols = [c for c in h4 if d3[s].get(c) != d4[s][c]]
        if cols:
            ndiff += 1; alldiff[s].add(name)
            for c in cols: out.write(f'{name}\t{s}\t{grp(s)}\t{c}\t{d3[s].get(c)}\t{d4[s][c]}\n')
        else: ident[grp(s)] += 1
    summ.write(f'{name}\t{len(r3)}\t{len(r4)}\t{h3 == h4}\t{len(d4)}\t{ident["unchanged"]}/900\t{ident["edited"]}/11\t{ident["swapped"]}/5\t{ndiff}\n')
# lesion typing (carrier lists)
def les(p):
    D = {}
    for l in list(open(p))[1:]:
        t = l.rstrip('\n').split('\t'); D[t[0]] = (t[2], t[3], set(t[5].split(',')) - {''} if len(t) > 5 else set())
    return D
L3 = les(P + '/candidate_followup/lac14_chr4_60/gwas/lesion_kmer_typing.tsv'); L4 = les('lac14/gwas/lesion_kmer_typing.tsv')
assert list(L3) == list(L4)
nd = 0
for k in L3:
    a = L3[k][2] - set(DROP); b = L4[k][2]
    if L3[k][:2] != L4[k][:2]: print('lesion k-mer counts differ', k, L3[k][:2], L4[k][:2])
    for s in sorted(a - b): out.write(f'lac_lesion_kmer_typing\t{s}\t{grp(s)}\t{k}\tcarrier\tnot carrier\n'); alldiff[s].add('lac_lesion'); nd += 1
    for s in sorted(b - a): out.write(f'lac_lesion_kmer_typing\t{s}\t{grp(s)}\t{k}\tnot carrier\tcarrier\n'); alldiff[s].add('lac_lesion'); nd += 1
    dropped_car = L3[k][2] & set(DROP)
    if dropped_car: print('lesion', k, 'dropped-line carriers in v3:', sorted(dropped_car))
summ.write(f'lac_lesion_kmer_typing\t-\t-\tTrue\t-\t-\t-\t-\t{nd} carrier changes\n')
out.close(); summ.close()
print(open('validation/summary_by_table.tsv').read())
print('lines with any difference:', {s: (grp(s), sorted(v)) for s, v in sorted(alldiff.items())})
