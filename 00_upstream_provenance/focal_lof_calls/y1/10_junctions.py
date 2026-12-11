#!/usr/bin/env python3
"""Genotype named junction sequences (TSV: name, sequence ~60 bp across a breakpoint) in all 916 lines: fraction of the
junction 31-mers not in Y1-rr that are present; also exact search of each junction core (central 40 bp) in the 108
assembly chr1 FASTAs. usage: 10_junctions.py junctions.tsv out_prefix"""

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

import sys, glob, os, numpy as np
B = _p('{SORGHUM_HPC_DIR}/v3_patch'); O = _p('{SORGHUM_HPC_DIR}/v4_patch/lof_calls/y1')
jf, outp = sys.argv[1], sys.argv[2]
exec(open(O + '/scripts/01_alleles.py').read().split("Y = B + '/y1_probe'")[0])
from multiprocessing import Pool
y1 = ''.join(l.strip() for l in open(B + '/y1_probe/AY860968.fa') if l[0] != '>').upper()
canon = lambda s: min(s, rc(s)); yk = set(canon(y1[i:i + 31]) for i in range(len(y1) - 30))
J = [l.rstrip('\n').split('\t') for l in open(jf) if l.strip()]
G = {}
for nm, s in J:
    ks = [s[i:i + 31] for i in range(len(s) - 30) if canon(s[i:i + 31]) not in yk]
    got = [r for r in map(look, ks) if r is not None]
    print(nm, 'junction k-mers', len(ks), 'in table', len(got))
    G[nm] = np.mean(got, axis=0) if got else np.full(n, np.nan)
with open(outp + '_916.tsv', 'w') as o:
    o.write('line\t' + '\t'.join(G) + '\n')
    for j, x in enumerate(names): o.write(x + '\t' + '\t'.join('%.2f' % G[k][j] for k in G) + '\n')
def scan(fa):
    s = ''.join(l.strip() for l in open(fa) if l[0] != '>').upper()
    return os.path.basename(fa)[:-3], [int(q[len(q) // 2 - 20:len(q) // 2 + 20] in s or rc(q[len(q) // 2 - 20:len(q) // 2 + 20]) in s) for _, q in J]
with Pool(16) as p: res = p.map(scan, sorted(glob.glob(_p('{SORGHUM_PANGENOME_DIR}/output/mc_assemblies/chr1/*.fa'))))
with open(outp + '_assemblies.tsv', 'w') as o:
    o.write('assembly\t' + '\t'.join(nm for nm, _ in J) + '\n')
    for a, v in res: o.write(a + '\t' + '\t'.join(map(str, v)) + '\n')
for k, (nm, _) in enumerate(J): print(nm, 'assemblies with junction core:', [a for a, v in res if v[k]])
