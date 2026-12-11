#!/usr/bin/env python3
"""Per-gene v3 -> v4 calls for the 5 library-swapped lines (prints; also writes validation/swapped_lines_v3_v4.tsv).
Usage (from v4_lof_calls/): python3 validation/swapped_lines_report.py"""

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

import csv
P = _p('{SORGHUM_DATA_DIR}')
def rd(p): return {r['line']: r for r in csv.DictReader(open(p), delimiter='\t')}
t3 = rd(P + '/paper_figures/section3/tan1_tan2/results/tan_calls_925.tsv'); t4 = rd('tan1_tan2/results/tan_calls_916.tsv')
i3 = rd(P + '/paper_figures/section3/results/allele_indicators_925.tsv'); i4 = rd('combined/results/allele_indicators_916.tsv')
y3 = rd(P + '/candidate_followup/y1_fourth_allele/results/y1_allele_calls_v2_925.tsv'); y4 = rd('y1/results/y1_allele_calls_v2_916.tsv')
q3 = rd(P + '/candidate_followup/lac14_chr4_60/fill/q216_filled_calls.tsv'); q4 = rd('lac14/fill/q216_filled_calls.tsv')
ALS = [c[:-7] for c in t3['BTx643'] if c.endswith('_source') and c != 'vcf_read_source']
o = open('validation/swapped_lines_v3_v4.tsv', 'w'); o.write('line\tfield\tv3\tv4\n')
def w(s, f, a, b, show=True):
    o.write(f'{s}\t{f}\t{a}\t{b}\n')
    if show: print(f'  {f}: {a} -> {b}' + ('' if a == b else '   *'))
for s in 'PI576385 PI576335 PI533859 PI534087 SC0249'.split():
    print('=====', s)
    w(s, 'kmer_platform/vcf_read_source', t3[s]['kmer_platform'] + '/' + t3[s]['vcf_read_source'], t4[s]['kmer_platform'] + '/' + t4[s]['vcf_read_source'])
    for k in ('Tan1_status', 'Tan1_LoF_alleles', 'Tan2_status', 'Tan2_LoF_alleles', 'Tan2_status_incl_tan2g'): w(s, k, t3[s][k], t4[s][k])
    for a in ALS:
        x, y = f"{t3[s][a]} ({t3[s][a + '_source']})", f"{t4[s][a]} ({t4[s][a + '_source']})"
        w(s, 'tan:' + a, x, y, show=x != y)
    for k in ('class', 'class_v2', 'structure', 'copia', 'A', 'B', 'C', 'J_btx', 'junction_frac', 'ins7759_left', 'ins7759_right', 'rtx_d157'):
        w(s, 'Y1:' + k, y3[s][k], y4[s][k], show=k == 'class_v2' or y3[s][k] != y4[s][k])
    w(s, 'y1_anyLoF', i3[s]['y1_anyLoF'], i4[s]['y1_anyLoF'])
    for k in q3[s]:
        if k != 'line': w(s, 'Q216:' + k, q3[s][k], q4[s][k], show=k in ('filled', 'source') or q3[s][k] != q4[s][k])
    for k in i3[s]:
        if k.startswith('lac14'): w(s, k, i3[s][k], i4[s][k], show=k == 'lac14_anyLoF' or i3[s][k] != i4[s][k])
o.close()
