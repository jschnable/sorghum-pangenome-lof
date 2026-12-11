#!/usr/bin/env python3
"""Recompute Y1 allele calls for ALL 916 lines from the full v4 k-mer table (same logic as
v3_patch/scripts/y1_alleles_lines.py, y1_ins.py and y1_lesions.py, copied, not edited):
  structure (Y1-rr segment A/B/C k-mer fractions, + BTx623 and intron-2 deletion junctions),
  exon-3 Copia insertion junction k-mers (vs. empty-site k-mers),
  RTx430/Tx436-type haplotype: lesion k-mers spanning four exon-3 in-frame deletions (Tx436 hap window).
Output: data/y1_alleles_916.tsv
"""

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

import numpy as np, collections, sys
from multiprocessing import Pool
B = _p('{SORGHUM_HPC_DIR}/v3_patch')   # v3 probe inputs (y1_probe), read-only
O = _p('{SORGHUM_HPC_DIR}/v4_patch/lof_calls/y1')
prefix = _p('{SORGHUM_HPC_DIR}/v4_patch/kmers_table_v4/kmers_table')
names = [l.strip() for l in open(prefix + '.names') if l.strip()]; n = len(names)
W = (n + 63) // 64; REC = 1 + W
V = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
comp = str.maketrans('ACGTN', 'TGCAN'); rc = lambda s: s.translate(comp)[::-1]
def enc_msb(s): return sum(V[c] << (2 * (len(s) - 1 - i)) for i, c in enumerate(s))
def enc_lsb(s): return sum(V[c] << (2 * i) for i, c in enumerate(s))
_T = None
def look(k):
    global _T
    if _T is None: _T = np.memmap(prefix + '.table', dtype='<u8', mode='r', offset=16)
    t = _T; nrec = t.size // REC
    if any(c not in V for c in k): return None
    for e in (enc_msb, enc_lsb):
        for s in (k, rc(k)):
            x = e(s); lo, hi = 0, nrec
            while lo < hi:
                mid = (lo + hi) // 2
                if int(t[mid * REC]) < x: lo = mid + 1
                else: hi = mid
            if lo < nrec and int(t[lo * REC]) == x:
                return np.unpackbits(np.ascontiguousarray(t[lo * REC + 1: lo * REC + REC]).view(np.uint8), bitorder='little')[:n]
    return None

Y = B + '/y1_probe'
y1 = ''.join(l.strip() for l in open(Y + '/AY860968.fa') if l[0] != '>').upper()
canon = lambda s: min(s, rc(s))
def k31(s): return [s[i:i + 31] for i in range(len(s) - 30) if 'N' not in s[i:i + 31]]
seqs = collections.defaultdict(str); nm = None
for l in open(Y + '/y1_haps_all.fa'):
    if l[0] == '>': nm = l[1:].split('_')[0]
    else: seqs[nm] += 'N' * 100 + l.strip().upper()
yk = set(k31(y1)) | set(k31(rc(y1)))

groups = {}
# --- structure (Y1-rr 1-based; BTx623 deletion 1279-4500, intron-2 deletion 3037-5929)
J1 = set(map(canon, k31(y1[1278 - 30:1278] + y1[4500:4530])))
J2 = set(map(canon, k31(y1[3036 - 30:3036] + y1[5929:5959])))
groups['A'] = sorted(set(map(canon, k31(y1[1278:3036]))) - J1 - J2)
groups['B'] = sorted(set(map(canon, k31(y1[3036:4500]))) - J1 - J2)
groups['C'] = sorted(set(map(canon, k31(y1[4500:5929]))) - J1 - J2)
groups['J_btx'] = sorted(J1); groups['J_i2'] = sorted(J2)
# --- exon-3 Copia insertion (Y1-rr 7484), junctions from PI561072 haplotype
ins = ''.join(l.strip() for l in open(Y + '/y1_cds3_insertion.fa') if l[0] != '>').upper()
h = seqs['PI561072']
i = h.find(ins[:40]); hs = h
if i < 0: hs = rc(h); i = hs.find(ins[:40])
assert i > 0, 'insertion not found'
j = i + len(ins)
groups['copia_junc'] = sorted(set(map(canon, k31(hs[i - 30:i + 30]) + k31(hs[j - 30:j + 30]))))
# empty site: Y1-rr window and BTx623-type window
empty = set(map(canon, k31(y1[7484 - 31:7484 + 30])))
for a, hh in seqs.items():
    for s in (hh, rc(hh)):
        L = s.find(y1[7484 - 41:7484 - 21])
        if L >= 0 and s.find(y1[7484 + 20:7484 + 40], L) - L == 61:
            empty |= set(map(canon, k31(s[L + 11:L + 71])))
groups['copia_empty'] = sorted(empty - set(groups['copia_junc']))
# --- RTx430 / Tx436-type exon-3 deletions; positions are Y1-rr coordinates (aa157 known = 7353)
def window(asm, p):
    hh = seqs[asm]
    for L in (20, 16, 12):
        f = y1[p - 1 - L:p - 1]
        for s in (hh, rc(hh)):
            q = s.find(f)
            if q >= 0 and s.count(f) == 1: return s[q + L - 30:q + L + 30]
    return None
rtx = {'d157': 7353, 'd172': 7398, 'd198': 7476, 'd285': 7737}
for lab, p in rtx.items():
    w = window('Tx436', p)
    if w is None: print('no window', lab); continue
    ks = [k for k in k31(w) if k not in yk]
    groups['rtx_' + lab] = sorted(set(map(canon, ks)))
    groups['rr_' + lab] = sorted(set(map(canon, k31(y1[p - 31:p + 30]))))
    print(lab, 'Tx436 window', w, 'lesion k-mers', len(ks),
          'asm with mid-kmer:', ' '.join(sorted(a for a, s in seqs.items() if ks and (ks[len(ks)//2] in s or rc(ks[len(ks)//2]) in s))))

allk = sorted(set(k for g in groups.values() for k in g))
with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 16) as p: res = p.map(look, allk, chunksize=20)
R = {k: r for k, r in zip(allk, res)}
frac = {}
for g, ks in groups.items():
    got = [R[k] for k in ks if R[k] is not None]
    print('%-14s k-mers %5d in table %5d' % (g, len(ks), len(got)))
    frac[g] = np.mean(got, axis=0) if got else np.full(n, np.nan)
A, Bf, C = frac['A'], frac['B'], frac['C']
struct = np.array(['ambiguous'] * n, dtype=object)
struct[(A > .7) & (Bf > .7) & (C > .7)] = 'intact'
struct[(A > .7) & (Bf < .2) & (C < .2)] = 'intron2_del'
struct[(A < .2) & (Bf < .2) & (C > .7)] = 'y1-ww'
ji, je = frac['copia_junc'], frac['copia_empty']
cop = np.where((ji > .5) & (je < .3), 'ins', np.where((ji < .2) & (je > .5), 'empty', np.where((ji > .5) & (je > .5), 'both', 'neither')))
rtxm = np.nanmean(np.vstack([frac['rtx_' + l] for l in rtx if 'rtx_' + l in frac]), axis=0)
d157 = frac['rtx_d157']
cls = np.array(['other'] * n, dtype=object)
for k in range(n):
    if ji[k] > .5: cls[k] = 'copia'
    elif struct[k] == 'y1-ww': cls[k] = 'y1ww'
    elif struct[k] == 'intron2_del': cls[k] = 'intron2_del'
    elif d157[k] > .7: cls[k] = 'rtx430'
    elif struct[k] == 'intact': cls[k] = 'intact'
    else: cls[k] = 'ambiguous'
with open(O + '/data/y1_alleles_916.tsv', 'w') as o:
    cols = ['A', 'B', 'C', 'J_btx', 'J_i2', 'copia_junc', 'copia_empty'] + [g for g in groups if g.startswith(('rtx_', 'rr_'))]
    o.write('line\tclass\tstructure\tcopia\trtx_mean\t' + '\t'.join(cols) + '\n')
    for k in range(n):
        o.write('%s\t%s\t%s\t%s\t%.2f\t%s\n' % (names[k], cls[k], struct[k], cop[k], rtxm[k], '\t'.join('%.2f' % frac[c][k] for c in cols)))
print(collections.Counter(cls))
