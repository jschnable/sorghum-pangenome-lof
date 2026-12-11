#!/usr/bin/env python3
"""v4 copy of lac_gwas.py, TRUNCATED to its genotyping part (Q216* k-mer call, lead k-mer, lesion junction k-mer typing),
which writes lesion_kmer_typing.tsv and kmer_calls_916.tsv. The LD / haplotype / GEMMA sections that followed are not part
of the allele calls and were removed. Only paths changed: v4 full k-mer table, v4 VCF (VCF markers are read but unused here).
Usage: lac_typing.py outdir"""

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

import sys, os, re, subprocess, collections, numpy as np
B = _p('{SORGHUM_HPC_DIR}/v3_patch')
O = sys.argv[1]; os.makedirs(O, exist_ok=True)
TASK = int(sys.argv[2]) if len(sys.argv) > 2 else -1
VCF = _p('{SORGHUM_ARCHIVE_ROOT}/filtered_vcfs/sorghum_916genotypes_filtered_v4.vcf.gz')
GEMMA = _p('{SORGHUM_KGWAS_DIR}/scripts/external/kmers_gwas/external_programs/gemma_0_96')
GLIB = _p('{SORGHUM_CONDA_ENV}/7ac3439d6108de8abf6b55e209fc8710_/lib')
TRAITS = {'L_2025': B + '/gemma_v3_snpK_lab/inputs/seed_L_NE2025', 'a_2025': B + '/gemma_v3_snpK_lab/inputs/seed_a_NE2025',
          'L_2021': B + '/gemma_v3_snpK_lab21/inputs/seed_L_NE2021', 'a_2021': B + '/gemma_v3_snpK_lab21/inputs/seed_a_NE2021',
          'b_2025': B + '/gemma_v3_snpK_lab/inputs/seed_b_NE2025', 'b_2021': B + '/gemma_v3_snpK_lab21/inputs/seed_b_NE2021'}
LO, HI = 60200000, 61500000

# ---------- VCF markers ----------
samples = subprocess.run(f'bcftools query -l {VCF}', shell=True, capture_output=True, text=True).stdout.split()
q = subprocess.run(f"bcftools query -r 4:{LO}-{HI} -f '%CHROM:%POS:%REF:%ALT[\\t%GT]\\n' {VCF}", shell=True, capture_output=True, text=True).stdout
GT = {'0/0': 0., '0|0': 0., '0/1': 1., '0|1': 1., '1|0': 1., '1/1': 2., '1|1': 2.}
M = collections.OrderedDict()
for l in q.splitlines():
    f = l.split('\t'); M[f[0]] = np.array([GT.get(x, np.nan) for x in f[1:]])
print('markers', len(M), 'samples', len(samples))
col = {s: i for i, s in enumerate(samples)}

# ---------- k-mer typed variants ----------
P2 = _p('{SORGHUM_HPC_DIR}/v4_patch/kmers_table_v4/kmers_table')
names = [l.strip() for l in open(P2 + '.names') if l.strip()]; n = len(names); W = (n + 63) // 64; REC = 1 + W
V = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
rc = lambda s: s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
tab = np.memmap(P2 + '.table', dtype='<u8', mode='r', offset=16); nrec = tab.size // REC
def look(k):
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
kcol = {s: i for i, s in enumerate(names)}
ctx_ref = 'CAGCTTTCGGACGCCAACACCATCAACGGC' + 'C' + 'AGCCCGGTGACTTCGCCCCGTGCTCCAAGA'
ctx_alt = ctx_ref[:30] + 'T' + ctx_ref[31:]
def kset(ctx): return [ctx[i:i + 31] for i in range(31)]
R = [v for v in map(look, kset(ctx_ref)) if v is not None]; A = [v for v in map(look, kset(ctx_alt)) if v is not None]
print('Q216* k-mers in table: ref', len(R), 'alt', len(A))
fr = np.mean(R, axis=0); fa = np.mean(A, axis=0)
stopk = np.full(n, np.nan); stopk[(fa >= .7) & (fr < .3)] = 2; stopk[(fr >= .7) & (fa < .3)] = 0; stopk[(fa >= .7) & (fr >= .7)] = 1
lead = look('ACTCTCTCTGTCCCAAAAAAAAAGAAAGATA')
custom = {'K:Q216*_kmer': stopk, 'K:leadK_60894383': None if lead is None else lead.astype(float) * 2}

# ---------- other laccase lesions found in assemblies (pg/lesion_contexts.tsv from lac_pg_detail.py) ----------
BT = ''.join(l.strip() for l in open(_p('{SORGHUM_PANGENOME_DIR}/output/mc_assemblies/chr4/BTx623.fa')) if l[0] != '>').upper()[60850000:60950000]
btk = set(BT[i:i + 31] for i in range(len(BT) - 30)); btk |= set(rc(k) for k in btk)
LES = {('PI297155', 'W102*'), ('PI329501', 'K514*'), ('PI574398', 'Q459*'), ('PI534133', 'del1@cds748'), ('Grassl', 'del1@cds489'),
       ('Ji2731', 'ins12043@cds1431'), ('PI276816', 'del1261@cds382'), ('Ji2731', 'del4@cds670'), ('Leoti', 'del1@cds800'),
       ('PI525695', 'ins5@cds934'), ('IS8525', 'ins17@cds596')}
les_rep = open(O + '/lesion_kmer_typing.tsv' + ('' if TASK <= 0 else '.%d' % TASK), 'w')
les_rep.write('lesion\tgene\tn_kmers\tn_in_table\tcarriers_925\tcarrier_lines\n')
lacnames = []
for l in list(open(_p('{SORGHUM_HPC_DIR}/v4_patch/lof_calls/lac14/pg/lesion_contexts.tsv')))[1:]:
    a, g, ev, tp, st, ctx, btc = l.rstrip('\n').split('\t')
    if (a, ev) not in LES: continue
    if ev.endswith('*'): ks = [ctx[i:i + 31] for i in range(31)]
    elif ev.startswith('del'): ks = [ctx[i:i + 31] for i in range(30)]
    else:
        L = int(re.match(r'ins(\d+)', ev).group(1)); ks = [ctx[i:i + 31] for i in range(30)] + [ctx[i:i + 31] for i in range(L, L + 30) if i + 31 <= len(ctx)]
    ks = [k for k in ks if len(k) == 31 and 'N' not in k and k not in btk]
    got = [v for v in map(look, ks) if v is not None]
    nm = f'K:{g[-7:]}_{a}_{ev}'
    if got:
        fr_ = np.mean(got, axis=0); v = np.where(fr_ >= 0.6, 2., np.where(fr_ <= 0.2, 0., np.nan))
        custom[nm] = v; lacnames.append((nm, g))
        car = [names[i] for i in np.where(v == 2)[0]]
        les_rep.write(f'{nm}\t{g}\t{len(ks)}\t{len(got)}\t{len(car)}\t{",".join(car)}\n')
    else: les_rep.write(f'{nm}\t{g}\t{len(ks)}\t0\tNA\t\n')
les_rep.close()
oth = [custom[nm] for nm, g in lacnames if g.endswith('236000') and 'Grassl' not in nm]
if oth:
    o2 = np.nanmax(np.vstack(oth), axis=0); o2[np.isnan(o2)] = 0; o2[stopk == 2] = np.nan  # Q216* carriers excluded
    custom['K:LAC14_otherLoF_any'] = o2
    o3 = o2.copy(); o3[np.isnan(o3)] = 0; custom['K:LAC14_otherLoF_cov'] = o3
    anyl = np.maximum(np.nan_to_num(o2, nan=0), np.nan_to_num(stopk, nan=0)); custom['K:LAC14_anyLoF'] = anyl
with open(O + '/kmer_calls_916.tsv' + ('' if TASK <= 0 else '.%d' % TASK), 'w') as f:
    f.write('line\tQ216_alt_frac\tQ216_ref_frac\tQ216_call\tleadK_60894383\n')
    for s in names:
        i = kcol[s]; c = {2: 'stop', 0: 'ref', 1: 'both'}.get(stopk[i], 'none')
        f.write(f'{s}\t{fa[i]:.2f}\t{fr[i]:.2f}\t{c}\t{"NA" if lead is None else lead[i]}\n')

print('typing done')
