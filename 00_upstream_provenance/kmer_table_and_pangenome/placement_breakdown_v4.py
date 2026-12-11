#!/usr/bin/env python3
"""Placement category of every v4 step-1 passer (the manuscript's breakdown of included k-mers): Bowtie2, graph-rescued,
graph-only, unplaceable; plus included k-mers absent from all assemblies. v3.1 statuses (pgfilter_v3_1/chunks/placed_*.tsv,
ids = v3.1 rows) are carried by k-mer key as in carry_v4.py; new k-mers take pgfilter_v4/new_chunks/placed_*.tsv."""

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

import glob
import numpy as np
P31 = _p('{SORGHUM_HPC_DIR}/v3_patch/pgfilter_v3_1')
O = _p('{SORGHUM_HPC_DIR}/v4_patch/pgfilter_v4')
CAT = {'bowtie2': 1, 'rescued': 2, 'fail_graph_perfect_unique_not_surjected': 3}  # 0 = unplaceable
r31 = np.fromfile(P31 + '/chunks/v31.step1_pass.u64', '<u8'); k31 = np.fromfile(O + '/v31_pass_keys.u64', '<u8')
c31 = np.zeros(len(r31), np.uint8); n = 0
for f in glob.glob(P31 + '/chunks/placed_*.tsv'):
    rows, cats = [], []
    for l in open(f):
        a, s = l.rstrip('\n').split('\t'); n += 1
        if s in CAT: rows.append(int(a)); cats.append(CAT[s])
    i = np.searchsorted(r31, np.array(rows, '<u8')); assert (r31[i] == np.array(rows, '<u8')).all()
    c31[i] = cats
assert n == len(r31), (n, len(r31))
r4 = np.fromfile(O + '/chunks/v4.step1_pass.u64', '<u8'); k4 = np.fromfile(O + '/v4_pass_keys.u64', '<u8')
i = np.searchsorted(k31, k4); ok = i < len(k31); ok[ok] = k31[i[ok]] == k4[ok]
c4 = np.full(len(r4), 255, np.uint8); c4[ok] = c31[i[ok]]
for f in glob.glob(O + '/new_chunks/placed_*.tsv'):
    rows, cats = [], []
    for l in open(f):
        a, s = l.rstrip('\n').split('\t'); rows.append(int(a)); cats.append(CAT.get(s, 0))
    j = np.searchsorted(r4, np.array(rows, '<u8')); c4[j] = cats
assert (c4 != 255).all()
s1 = dict(l.rstrip('\n').split('\t') for l in open(O + '/step1_counts.tsv'))
inc = int(s1['step0_pass_inclusion_any_trait']); absent = int(s1['step1_fail_absent_from_assemblies'])
names = {1: 'bowtie2', 2: 'graph_rescued', 3: 'graph_only', 0: 'unplaceable'}
with open(O + '/placement_breakdown.tsv', 'w') as o:
    o.write('category\tn\tpct_of_included\n')
    for k in (1, 2, 3, 0):
        m = int((c4 == k).sum()); o.write(f'{names[k]}\t{m}\t{100*m/inc:.1f}\n'); print(names[k], m, f'{100*m/inc:.1f}%')
    o.write(f'absent_from_assemblies\t{absent}\t{100*absent/inc:.1f}\n'); print('absent', absent, f'{100*absent/inc:.1f}%')
    o.write(f'included\t{inc}\t100\n')
    kept = int((c4 > 0).sum()); print('kept (GWAS table)', kept)
