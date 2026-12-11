#!/usr/bin/env python3
"""Look up designed allele k-mers in the full v4 k-mer presence table (916 lines; floor = k-mer present in >= 5 lines).
look() copied from v3_patch/scripts/y1_tile.py / lac_fill.py (unchanged logic; table read-only via memmap).
Usage: kmer_lookup.py kmer_design.tsv out.tsv"""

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

import sys, numpy as np
from multiprocessing import Pool
B = _p('{SORGHUM_HPC_DIR}/v4_patch'); prefix = B + '/kmers_table_v4/kmers_table'
names = [l.strip() for l in open(prefix + '.names') if l.strip()]; n = len(names); W = (n + 63) // 64; REC = 1 + W
V = {'A': 0, 'C': 1, 'G': 2, 'T': 3}; rc = lambda s: s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
def look(k):
    t = np.memmap(prefix + '.table', dtype='<u8', mode='r', offset=16); nrec = t.size // REC
    if len(k) != 31 or any(c not in V for c in k): return None
    for e in (lambda s: sum(V[c] << (2 * (len(s) - 1 - i)) for i, c in enumerate(s)), lambda s: sum(V[c] << (2 * i) for i, c in enumerate(s))):
        for s in (k, rc(k)):
            x = e(s); lo, hi = 0, nrec
            while lo < hi:
                mid = (lo + hi) // 2
                if int(t[mid * REC]) < x: lo = mid + 1
                else: hi = mid
            if lo < nrec and int(t[lo * REC]) == x:
                return np.unpackbits(np.ascontiguousarray(t[lo * REC + 1:lo * REC + REC]).view(np.uint8), bitorder='little')[:n]
    return None
rows = [l.rstrip('\n').split('\t') for l in open(sys.argv[1])]; h = rows[0]; rows = rows[1:]
ks = sorted(set(r[4] for r in rows))
with Pool(16) as p: res = dict(zip(ks, p.map(look, ks, chunksize=8)))
with open(sys.argv[2], 'w') as f:
    f.write('\t'.join(h) + '\tin_table\tn_lines_present\tpresence\n')
    for r in rows:
        v = res[r[4]]
        f.write('\t'.join(r) + (f'\t1\t{int(v.sum())}\t' + ''.join(map(str, v)) if v is not None else '\t0\t0\t') + '\n')
open(sys.argv[2] + '.names', 'w').write('\n'.join(names) + '\n')
print('kmers', len(ks), 'in table', sum(v is not None for v in res.values()))
