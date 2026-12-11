#!/usr/bin/env python3
"""v4 copy of lac_fill.py, TRUNCATED to part 1 (filled Q216* calls -> fill/q216_filled_calls.tsv and the concordance prints).
Parts 2 (GEMMA) and 3 (PI656086 private-variant scan; PI656086's k-mer column is unchanged in v4) were removed.
Only paths changed: v4 full k-mer table and v4 VCF. Usage: lac_fill_calls.py locusdir"""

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

import sys, os, subprocess, collections, numpy as np
D = sys.argv[1]; O = D + '/fill'; os.makedirs(O, exist_ok=True)
B = _p('{SORGHUM_HPC_DIR}/v3_patch'); MC = _p('{SORGHUM_PANGENOME_DIR}/output/mc_assemblies/chr4')
VCF = _p('{SORGHUM_ARCHIVE_ROOT}/filtered_vcfs/sorghum_916genotypes_filtered_v4.vcf.gz')
GEMMA = _p('{SORGHUM_KGWAS_DIR}/scripts/external/kmers_gwas/external_programs/gemma_0_96')
GLIB = _p('{SORGHUM_CONDA_ENV}/7ac3439d6108de8abf6b55e209fc8710_/lib')
P2 = _p('{SORGHUM_HPC_DIR}/v4_patch/kmers_table_v4/kmers_table')
names = [l.strip() for l in open(P2 + '.names') if l.strip()]; n = len(names); W = (n + 63) // 64; REC = 1 + W
kcol = {s: i for i, s in enumerate(names)}
V = {'A': 0, 'C': 1, 'G': 2, 'T': 3}; rc = lambda s: s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
tab = np.memmap(P2 + '.table', dtype='<u8', mode='r', offset=16); nrec = tab.size // REC
def look(k):
    if len(k) != 31 or any(c not in V for c in k): return None
    for e in (lambda s: sum(V[c] << (2 * (len(s) - 1 - i)) for i, c in enumerate(s)), lambda s: sum(V[c] << (2 * i) for i, c in enumerate(s))):
        for s in (k, rc(k)):
            x = e(s); lo, hi = 0, nrec
            while lo < hi:
                mid = (lo + hi) // 2
                if int(tab[mid * REC]) < x: lo = mid + 1
                else: hi = mid
            if lo < nrec and int(tab[lo * REC]) == x:
                return np.unpackbits(np.ascontiguousarray(tab[lo * REC + 1:lo * REC + REC]).view(np.uint8), bitorder='little')[:n]
    return None
def readchr(a): return ''.join(l.strip() for l in open(f'{MC}/{a}.fa') if l[0] != '>').upper()
canon = lambda k: min(k, rc(k))

# ---- assemblies' laccase copies ----
import csv
pg = {r['assembly']: r for r in csv.DictReader(open(D + '/pg/lac_pg_by_assembly.tsv'), delimiter='\t')}
ALT = ['PI154844', 'PI154987', 'Grassl']
def copy_seq(seq, r, g, fl):
    h = r.get(g + '_hits')
    if not h or h in ('none', 'NA'): return None
    s, e = map(int, h.split(';')[0].split(':')[0].split('-')); return seq[max(0, s - fl):e + fl]
altk = collections.Counter(); otherk = set(); altseq = {}
for a, r in pg.items():
    try: seq = readchr(a)
    except FileNotFoundError: continue
    if a in ALT:
        s = copy_seq(seq, r, 'Sobic.004G236000', 2500); altseq[a] = s
        altk.update(set(canon(s[i:i + 31]) for i in range(len(s) - 30)))
    else:
        for g in ('Sobic.004G235900', 'Sobic.004G236000', 'Sobic.004G236100'):
            s = copy_seq(seq, r, g, 2500)
            if s: otherk |= set(canon(s[i:i + 31]) for i in range(len(s) - 30))
tag = [k for k, c in altk.items() if c >= 2 and k not in otherk and 'N' not in k]
tv = [v for v in map(look, tag) if v is not None]
hapf = np.mean(tv, axis=0) if tv else np.full(n, np.nan)
print('hap-tag k-mers', len(tag), 'in table', len(tv), flush=True)

# ---- Q216* k-mers, strict and relaxed ----
ctx_ref = 'CAGCTTTCGGACGCCAACACCATCAACGGC' + 'C' + 'AGCCCGGTGACTTCGCCCCGTGCTCCAAGA'
ctx_alt = ctx_ref[:30] + 'T' + ctx_ref[31:]
R = np.array([v for v in (look(ctx_ref[i:i + 31]) for i in range(31)) if v is not None])
A = np.array([v for v in (look(ctx_alt[i:i + 31]) for i in range(31)) if v is not None])
na, nr = A.sum(0), R.sum(0)
strict = np.full(n, np.nan); strict[(na / len(A) >= .7) & (nr / len(R) < .3)] = 2; strict[(nr / len(R) >= .7) & (na / len(A) < .3)] = 0
relax = np.full(n, np.nan); relax[(na >= 3) & (nr == 0)] = 2; relax[(nr >= 3) & (na == 0)] = 0
# VCF
samples = subprocess.run(f'bcftools query -l {VCF}', shell=True, capture_output=True, text=True).stdout.split()
GT = {'0/0': 0., '0|0': 0., '1/1': 2., '1|1': 2., '0/1': 1., '0|1': 1., '1|0': 1.}
vq = subprocess.run(f"bcftools query -r 4:60898448,4:60907582 -f '%POS[\\t%GT]\\n' {VCF}", shell=True, capture_output=True, text=True).stdout.splitlines()
vcf = {int(l.split('\t')[0]): dict(zip(samples, [GT.get(x, np.nan) for x in l.split('\t')[1:]])) for l in vq}
vstop = np.array([vcf[60907582].get(s, np.nan) for s in names]); vlead = np.array([vcf[60898448].get(s, np.nan) for s in names])
hapc = np.where(hapf >= 0.5, 2., np.where(hapf <= 0.1, 0., np.nan))
fill = strict.copy(); src = np.where(np.isnan(strict), '', 'strict').astype(object)
for v, lab in ((vstop, 'vcf'), (relax, 'relaxed'), (hapc, 'haptag')):
    m = np.isnan(fill) & ~np.isnan(v); fill[m] = v[m]; src[m] = lab
with open(O + '/q216_filled_calls.tsv', 'w') as f:
    f.write('line\tn_alt_kmers\tn_ref_kmers\tstrict\tvcf_60907582\trelaxed\thaptag_frac\tvcf_lead\tfilled\tsource\n')
    for i, s in enumerate(names):
        f.write(f'{s}\t{na[i]}\t{nr[i]}\t{strict[i]}\t{vstop[i]}\t{relax[i]}\t{hapf[i]:.3f}\t{vlead[i]}\t{fill[i]}\t{src[i]}\n')
miss = np.isnan(strict)
print('strict missing', miss.sum(), '-> filled by', collections.Counter(src[miss]), 'still missing', np.isnan(fill).sum())
ok = ~np.isnan(strict)
for v, lab in ((vstop, 'vcf'), (relax, 'relaxed'), (hapc, 'haptag')):
    m = ok & ~np.isnan(v); print(f'concordance strict vs {lab}: n={m.sum()} agree={np.mean(strict[m] == v[m]):.4f} stop-agree={np.sum((strict[m] == 2) & (v[m] == 2))}/{np.sum(strict[m] == 2)}')
print('filled stop calls among previously missing:', [(names[i], src[i], hapf[i].round(2)) for i in np.where(miss & (fill == 2))[0]])
print('hap-tag high (>=0.5) but Q216 ref (strict 0):', [(names[i], round(hapf[i], 2)) for i in np.where((hapf >= 0.5) & (strict == 0))[0]])

print('fill done')
