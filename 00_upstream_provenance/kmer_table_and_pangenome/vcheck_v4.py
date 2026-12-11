#!/usr/bin/env python3
"""v4 copy of v3_patch/scripts/vcheck_v3_1.py (paths only): k-mer presence vs v4 SNP calls for "old" = the v3.1
table and "new" = the v4 table. Original description: check that k-mer presence agrees with v3 SNP calls, for the old 937-sample table and the new
925-sample table (logic of sbft8_diag genomewide_fp.py). Random common v3 SNPs plus the SbFT8 lead
SNP (3:69061733); for each, the 31 reference and 31 alternative 31-mer tiles are looked up in the
table. Per sample: minority-allele rate = (homRef calls with >= half of validated alt tiles present
+ homAlt calls with >= half of validated ref tiles present) / tested calls.
Modes: select | tiles <old|new> | aggregate"""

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

import os, sys, random, subprocess
import numpy as np
P = _p('{SORGHUM_HPC_DIR}/v4_patch')
P31 = _p('{SORGHUM_HPC_DIR}/v3_patch')
OUT = P + '/verify_v4'; os.makedirs(OUT, exist_ok=True)
VCF = _p('{SORGHUM_ARCHIVE_ROOT}/filtered_vcfs/sorghum_916genotypes_filtered_v4.vcf.gz')
FA = _p('{SORGHUM_KGWAS_DIR}/config/data/Sbicolor_730_v5.0.fa')
TABLES = {'old': P31 + '/kmers_table_v3_1/kmers_table',
          'new': P + '/kmers_table_v4/kmers_table'}
NSNP, WIN, K, HDR = 500, 50000, 31, 16
prov = [l.rstrip('\n').split('\t') for l in open(OUT + '/column_provenance.tsv')][1:]  # sample, reason, old k-mer column
samples = [r[1] for r in prov]; n = len(samples)
reason = {r[1]: r[5] for r in prov}; oldcol = {r[1]: r[4] for r in prov}
fai = {l.split()[0]: [int(x) for x in l.split()[1:5]] for l in open(FA + '.fai')}
mode = sys.argv[1]

def gcode(g):
    a = g.replace('|', '/').split('/')
    if '.' in a: return 1
    return 3 if a == ['0', '0'] else (0 if a == ['1', '1'] else 2)

if mode == 'select':
    random.seed(20261020)
    sf = OUT + '/samples.txt'; open(sf, 'w').write('\n'.join(samples) + '\n')
    def query(reg, extra):
        cmd = ("bcftools view -r %s -S %s -m2 -M2 -v snps %s -Ou %s | "
               "bcftools query -f '%%CHROM\\t%%POS\\t%%REF\\t%%ALT[\\t%%GT]\\n'") % (reg, sf, extra, VCF)
        return [l.split('\t') for l in subprocess.run(cmd, shell=True, capture_output=True, text=True).stdout.split('\n') if l]
    out = open(OUT + '/snps.tsv', 'w')
    for l in query('3:69061733-69061733', ''):  # SbFT8 lead SNP, always included
        out.write('\t'.join(l[:4] + [str(gcode(g)) for g in l[4:]]) + '\n')
    kept = 0
    wins = [(c, random.randint(1_000_000, fai['Chr%02d' % c][0] - 1_000_000 - WIN)) for c in range(1, 11) for _ in range(80)]
    random.shuffle(wins)
    for c, s in wins:
        if kept >= NSNP: break
        lines = query('%d:%d-%d' % (c, s, s + WIN - 1), "-q 0.10:minor -i 'F_MISSING<0.15'")
        if not lines: continue
        l = random.choice(lines); assert len(l) - 4 == n
        out.write('\t'.join(l[:4] + [str(gcode(g)) for g in l[4:]]) + '\n'); kept += 1
    out.close(); print('selected', kept, 'random SNPs + SbFT8 lead')
    sys.exit()

ENC = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
def encode(s):
    b = 0
    for ch in s: b = (b << 2) | ENC[ch]
    return b
def revcomp_bits(x):
    x = ((x & 0xFFFFFFFF00000000) >> 32) | ((x & 0x00000000FFFFFFFF) << 32)
    x = ((x & 0xFFFF0000FFFF0000) >> 16) | ((x & 0x0000FFFF0000FFFF) << 16)
    x = ((x & 0xFF00FF00FF00FF00) >> 8) | ((x & 0x00FF00FF00FF00FF) << 8)
    x = ((x & 0xF0F0F0F0F0F0F0F0) >> 4) | ((x & 0x0F0F0F0F0F0F0F0F) << 4)
    x = ((x & 0xCCCCCCCCCCCCCCCC) >> 2) | ((x & 0x3333333333333333) << 2)
    return ((~x) & 0xFFFFFFFFFFFFFFFF) >> (64 - 2 * K)
def canon(s):
    if any(ch not in ENC for ch in s): return None
    b = encode(s); return min(b, revcomp_bits(b))
def ref(c, start, end):
    L, off, lb, lw = fai[c]
    with open(FA, 'rb') as f:
        a = off + ((start - 1) // lb) * lw + (start - 1) % lb; b = off + ((end - 1) // lb) * lw + (end - 1) % lb
        f.seek(a); raw = f.read(b - a + 1)
    return raw.replace(b'\n', b'').decode().upper()

if mode == 'tiles':
    lab = sys.argv[2]; T = TABLES[lab]
    with open(T + '.table', 'rb') as f:
        f.read(4); nt = int(np.frombuffer(f.read(8), '<u8')[0])
    W = (nt + 63) // 64; REC = 8 * (1 + W); N = (os.path.getsize(T + '.table') - HDR) // REC
    mm = np.memmap(T + '.table', dtype='<u8', mode='r', offset=HDR, shape=(N, 1 + W))
    names = [l.strip() for l in open(T + '.names')]; nidx = {x: i for i, x in enumerate(names)}
    tcol = np.array([nidx.get(s if lab == 'new' else oldcol[s], -1) for s in samples])
    snps = [l.rstrip('\n').split('\t') for l in open(OUT + '/snps.tsv')]
    keys, where = [], []
    for j, s in enumerate(snps):
        c, pos, rb, ab = 'Chr%02d' % int(s[0]), int(s[1]), s[2], s[3]
        seg = ref(c, pos - 30, pos + 30)
        if seg[30] != rb: continue
        alt = seg[:30] + ab + seg[31:]
        for a, sq in ((0, seg), (1, alt)):
            for i in range(31):
                k = canon(sq[i:i + 31])
                if k is not None: keys.append(k); where.append((j, a, i))
    keys = np.array(keys, dtype=np.uint64)
    lo, hi = np.zeros(len(keys), np.int64), np.full(len(keys), N, np.int64)
    while (lo < hi).any():                      # vectorised binary search on the k-mer column
        act = lo < hi; mid = (lo + hi) // 2
        v = np.asarray(mm[np.minimum(mid, N - 1), 0])
        go = act & (v < keys); lo = np.where(go, mid + 1, lo); hi = np.where(act & ~go, mid, hi)
    found = (lo < N) & (np.asarray(mm[np.minimum(lo, N - 1), 0]) == keys)
    pres = np.zeros((len(snps), 2, 31, n), bool)
    for q in np.where(found)[0]:
        p = lo[q]
        if True:
            w = np.ascontiguousarray(mm[p, 1:])
            bits = ((w[:, None] >> np.arange(64, dtype=np.uint64)) & np.uint64(1)).astype(bool).reshape(-1)[:nt]
            j, a, i = where[q]
            pres[j, a, i] = np.where(tcol >= 0, bits[np.maximum(tcol, 0)], False)
    np.savez_compressed(OUT + '/tiles_%s.npz' % lab, pres=pres, tcol=tcol)
    print(lab, 'tiles looked up:', len(keys), 'found:', int(found.sum()))
    sys.exit()

if mode == 'aggregate':
    snps = [l.rstrip('\n').split('\t') for l in open(OUT + '/snps.tsv')]
    S = np.array([[int(x) for x in s[4:]] for s in snps])
    res = {}
    for lab in ('old', 'new'):
        d = np.load(OUT + '/tiles_%s.npz' % lab); pres, tcol = d['pres'], d['tcol']
        Rm, Am = pres[:, 0], pres[:, 1]                     # (snp, tile, sample)
        has = tcol >= 0
        hr, ha = (S == 3) & has, (S == 0) & has
        def frac(M, mask): return (M & mask[:, None, :]).sum(2) / np.maximum(mask.sum(1), 1)[:, None]
        okc = (hr.sum(1) >= 20) & (ha.sum(1) >= 20)
        v_alt = (frac(Am, hr) < 0.05) & (frac(Am, ha) >= 0.80) & okc[:, None]   # (snp, tile)
        v_ref = (frac(Rm, ha) < 0.05) & (frac(Rm, hr) >= 0.80) & okc[:, None]
        na, nr = v_alt.sum(1), v_ref.sum(1)
        ualt = (Am & v_alt[:, :, None]).sum(1); uref = (Rm & v_ref[:, :, None]).sum(1)
        ok_a, ok_r = na >= 10, nr >= 10
        fp = (ualt >= np.ceil(na / 2)[:, None]) & hr & ok_a[:, None]
        rfp = (uref >= np.ceil(nr / 2)[:, None]) & ha & ok_r[:, None]
        den = (hr & ok_a[:, None]).sum(0) + (ha & ok_r[:, None]).sum(0)
        mix = np.where(has, (fp.sum(0) + rfp.sum(0)) / np.maximum(den, 1), np.nan)
        both = (ok_a & ok_r)[:, None]
        drop = ((Rm.sum(1) < 20) & (Am.sum(1) < 20) & both & has[None, :]).sum(0) / max(both.sum(), 1)
        drop = np.where(has, drop, np.nan)
        lead = [j for j, s in enumerate(snps) if s[0] == '3' and s[1] == '69061733']
        sb = np.zeros(n, bool)
        if lead:
            j = lead[0]; sb = (S[j] == 3) & has & (ualt[j] >= max(1, np.ceil(na[j] / 2)))
        res[lab] = (mix, drop, sb, int(ok_a.sum()), int(ok_r.sum()))
    with open(OUT + '/per_sample_old_vs_new.tsv', 'w') as f:
        f.write('sample\treason\tmix_old\tmix_new\tdropout_old\tdropout_new\tsbft8_fp_old\tsbft8_fp_new\n')
        for i, s in enumerate(samples):
            f.write('%s\t%s\t%.4f\t%.4f\t%.4f\t%.4f\t%d\t%d\n' % (s, reason[s], res['old'][0][i], res['new'][0][i],
                    res['old'][1][i], res['new'][1][i], res['old'][2][i], res['new'][2][i]))
    print('SNPs with >=10 validated alt/ref tiles: old %d/%d, new %d/%d' % (res['old'][3], res['old'][4], res['new'][3], res['new'][4]))
    groups = sorted(set(reason.values()))
    def q(x):
        x = x[~np.isnan(x)]
        return 'n=%3d median %.4f  90th %.4f  max %.4f  >0.05: %3d' % (len(x), np.median(x), np.percentile(x, 90), x.max(), (x > 0.05).sum()) if len(x) else 'n=0'
    for g in groups:
        idx = np.array([reason[s] == g for s in samples])
        print('\n%s' % g)
        print('  minority-allele rate  old: %s' % q(res['old'][0][idx]))
        print('  minority-allele rate  new: %s' % q(res['new'][0][idx]))
        print('  dropout rate          old: %s' % q(res['old'][1][idx]))
        print('  dropout rate          new: %s' % q(res['new'][1][idx]))
    ch = np.array([reason[s] == 'unchanged' for s in samples])
    dmix = np.abs(res['old'][0] - res['new'][0])[ch]
    print('\nunchanged columns: max |mix_new - mix_old| = %.4f, lines changing by > 0.01: %d' % (np.nanmax(dmix), (dmix > 0.01).sum()))
    print('SbFT8 lead SNP, lines GATK hom-ref with alt k-mers: old %d, new %d' % (res['old'][2].sum(), res['new'][2].sum()))
