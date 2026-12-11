#!/usr/bin/env python3
"""Genotype the 41-bp Y1 deletion (Y1-rr 7131-7171: last 15 nt of intron 2 incl. the exon-3 splice acceptor AG, plus the
first 26 nt of exon 3), found by k-mer walk in the promoter-allele carriers (06_extend.py), in all 916 lines:
junction 31-mers (deletion allele) vs. intact-site 31-mers (Y1-rr form and assembly form over 7101-7171).
Also searches the 108 assembly chr1 FASTAs for the junction core. Output data/acceptor_del_916.tsv, data/acceptor_del_assemblies.tsv"""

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

import glob, os, numpy as np
B = _p('{SORGHUM_HPC_DIR}/v3_patch'); O = _p('{SORGHUM_HPC_DIR}/v4_patch/lof_calls/y1')
exec(open(O + '/scripts/01_alleles.py').read().split("Y = B + '/y1_probe'")[0])
from multiprocessing import Pool
y1 = ''.join(l.strip() for l in open(B + '/y1_probe/AY860968.fa') if l[0] != '>').upper()
contig = 'GTACTTACGTACTAACGTACTGTTTGCTCCCCGGCCGAACAGACAACGAGATCAAGA'
junc = [contig[i:i + 31] for i in range(len(contig) - 30)]
Z = np.load(O + '/data/asm_kmers.npz')
wt = [y1[i:i + 31] for i in range(7101 - 1, 7171)] + [k for k, p in zip(Z['kmers'], Z['pos']) if 7101 <= p <= 7171]
G = {}
for lab, ks in (('junction', junc), ('intact_site', wt)):
    got = [r for r in map(look, ks) if r is not None]
    print(lab, 'in table', len(got), '/', len(ks)); G[lab] = np.mean(got, axis=0)
with open(O + '/data/acceptor_del_916.tsv', 'w') as o:
    o.write('line\tjunction_frac\tintact_site_frac\n')
    for j, nm in enumerate(names): o.write('%s\t%.2f\t%.2f\n' % (nm, G['junction'][j], G['intact_site'][j]))
core = contig[15:45]; wtc = y1[7115:7160]
def scan(fa):
    s = ''.join(l.strip() for l in open(fa) if l[0] != '>').upper()
    return os.path.basename(fa)[:-3], int(core in s or rc(core) in s), int(y1[7172:7202] in s or rc(y1[7172:7202]) in s)
fas = sorted(glob.glob(_p('{SORGHUM_PANGENOME_DIR}/output/mc_assemblies/chr1/*.fa')))
with Pool(16) as p: res = p.map(scan, fas)
with open(O + '/data/acceptor_del_assemblies.tsv', 'w') as o:
    o.write('assembly\tjunction_core\texon3_flank\n')
    for r in res: o.write('%s\t%d\t%d\n' % r)
print('assemblies with junction:', [r[0] for r in res if r[1]], '; with exon3 flank:', sum(r[2] for r in res))
