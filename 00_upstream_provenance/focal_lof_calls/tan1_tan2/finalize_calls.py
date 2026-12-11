#!/usr/bin/env python3
"""Final per-line Tan1 / Tan2 allele and gene-status calls (916 lines), with explicit fill order and VCF comparison.

Per allele, in order:
 1. k-mer call (strict, then relaxed; see call_alleles.py).
 2. Ultima homopolymer rule: for 1-bp indels that change a homopolymer run (tan1-784delC, tan2-1214delC,
    tan2-1250delC), a 'conflict' with full REF support (pR/gR >= 0.9) in an Ultima-read line is called non-carrier:
    the ALT k-mers are the run-length error seen only in Ultima lines (0 Illumina lines carry them).
 3. tan1-a only (G6->G5 homopolymer; every ALT and REF k-mer spans the run): conflict / dropout lines are filled from
    the tag SNP c.798 G>T, first by tag k-mers (tan1-a_tag798), then by the VCF genotype at 4:64,848,274.
 4. tan1-c / tan1-dZL / tan2-a / tan2-g: remaining unresolved lines filled from the VCF records that represent them
    (tan1-dZL = 4:64848544 TC>T alt; tan1-c = 4:64848539 TA>T alt and 64848544 ref; tan2-a = 2:8022887;
    tan2-g = 2:8023130 C>CTGGTGG).
 5. Alleles with no ALT k-mer in the table (absent from the panel or < 5 carrier lines): lines without REF support stay
    'unresolved_rare'; in the main coding they count as non-carrier (cannot be typed), and a sensitivity drops them.
Gene status (pooled set = pooled_default 1 in allele_definitions.tsv): LoF if any pooled allele is carrier;
functional if none is and no pooled common allele is unresolved; NA otherwise.
Outputs: results/tan_calls_916.tsv, results/fill_summary.tsv, results/vcf_agreement_by_platform.tsv
Usage (from tan1_tan2/): python3 scripts/finalize_calls.py"""
import csv, collections
adef = {r['allele']: r for r in csv.DictReader(open('data/allele_definitions.tsv'), delimiter='\t')}
C = list(csv.DictReader(open('results/kmer_allele_calls_916.tsv'), delimiter='\t'))
LINES = [r['line'] for r in C]
src = {r['sample']: r for r in csv.DictReader(open('data/column_sources_v4.tsv'), delimiter='\t')}
def plat(s):
    r = src[s]; v = r['vcf_read_source']
    vs = 'Ultima2026' if '2026' in v else 'ExPVP_Illumina' if 'ExPVP' in v else 'SAP_Illumina' if 'Boatwright' in v else 'Ultima2025' if ('Ultima 2025' in v or 'gVCF' in v) else 'unresolved'
    return r['platform'], vs
vsamp = open('data/vcf_samples.txt').read().split()
VCF = {}
for l in open('data/vcf_tan_windows_gt.tsv'):
    t = l.rstrip('\n').split('\t'); VCF[(t[0], int(t[1]))] = dict(zip(vsamp, [x.replace('|', '/') for x in t[4:]]))
def vgt(s, chrom, pos):
    g = VCF[(chrom, pos)].get(s, './.')
    return {'0/0': 0, '1/1': 2, '0/1': 1}.get(g)
HOMO = {'tan1-784delC', 'tan2-1214delC', 'tan2-1250delC'}
VCFREP = {'tan2-a': lambda s: vgt(s, '2', 8022887), 'tan2-g': lambda s: vgt(s, '2', 8023130),
          'tan1-dZL': lambda s: vgt(s, '4', 64848544),
          'tan1-c': lambda s: (None if vgt(s, '4', 64848539) is None or vgt(s, '4', 64848544) is None else
                               (2 if vgt(s, '4', 64848539) == 2 and vgt(s, '4', 64848544) == 0 else 0 if vgt(s, '4', 64848539) == 0 else None)),
          'tan1-a': lambda s: vgt(s, '4', 64848274)}
ALLELES = [a for a in adef if a != 'tan1-a_tag798']
final = {a: {} for a in ALLELES}; fsrc = {a: {} for a in ALLELES}
for r in C:
    s = r['line']; pf = plat(s)[0]
    for a in ALLELES:
        c, why = r[a], r[a + '_src']
        if c in ('carrier', 'noncarrier'):
            final[a][s] = c; fsrc[a][s] = why; continue
        pR, gR = map(int, r[a + '_pR/gR'].split('/'))
        if a in HOMO and why == 'conflict' and gR and pR / gR >= 0.9 and pf == 'Ultima':
            final[a][s] = 'noncarrier'; fsrc[a][s] = 'homopolymer_rule'; continue
        if a == 'tan1-a':
            t = r['tan1-a_tag798']
            if t in ('carrier', 'noncarrier'):
                final[a][s] = t; fsrc[a][s] = 'tag798_kmer'; continue
        if a in VCFREP:
            v = VCFREP[a](s)
            if v in (0, 2):
                final[a][s] = 'carrier' if v == 2 else 'noncarrier'; fsrc[a][s] = 'tag798_vcf' if a == 'tan1-a' else 'vcf'; continue
        final[a][s] = 'unresolved_rare' if why == 'noALTkmers' else 'unresolved'; fsrc[a][s] = why

pooled = {g: [a for a in ALLELES if adef[a]['gene'] == g and adef[a]['pooled_default'] == '1'] for g in ('Tan1', 'Tan2')}
def status(s, g, extra=()):
    al = pooled[g] + list(extra)
    if any(final[a][s] == 'carrier' for a in al): return 'LoF'
    if any(final[a][s] == 'unresolved' for a in al): return 'NA'
    return 'functional'
with open('results/tan_calls_916.tsv', 'w') as f:
    f.write('line\tkmer_platform\tvcf_read_source\t' + '\t'.join(f'{a}\t{a}_source' for a in ALLELES) +
            '\tTan1_status\tTan2_status\tTan2_status_incl_tan2g\tTan1_rare_unresolved\tTan2_rare_unresolved\tTan1_LoF_alleles\tTan2_LoF_alleles\n')
    for s in LINES:
        p = plat(s)
        r1 = int(any(final[a][s] == 'unresolved_rare' for a in pooled['Tan1'])); r2 = int(any(final[a][s] == 'unresolved_rare' for a in pooled['Tan2']))
        l1 = ','.join(a for a in pooled['Tan1'] if final[a][s] == 'carrier') or '-'
        l2 = ','.join(a for a in pooled['Tan2'] + ['tan2-g'] if final[a][s] == 'carrier') or '-'
        f.write(f'{s}\t{p[0]}\t{p[1]}\t' + '\t'.join(f'{final[a][s]}\t{fsrc[a][s]}' for a in ALLELES) +
                f"\t{status(s, 'Tan1')}\t{status(s, 'Tan2')}\t{status(s, 'Tan2', ['tan2-g'])}\t{r1}\t{r2}\t{l1}\t{l2}\n")

# fill summary
with open('results/fill_summary.tsv', 'w') as f:
    f.write('allele\tgene\tpooled\tcarriers\tnoncarriers\tunresolved\tunresolved_rare_untypable\t' +
            'by_kmer_strict\tby_kmer_relaxed\tby_homopolymer_rule\tby_tag798_kmer\tby_tag798_vcf\tby_vcf\tcarriers_rescued_beyond_strict_kmer\n')
    for a in ALLELES:
        cnt = collections.Counter(final[a].values()); sc = collections.Counter(fsrc[a].values())
        resc = sum(1 for s in LINES if final[a][s] == 'carrier' and fsrc[a][s] != 'kmer_strict')
        f.write(f"{a}\t{adef[a]['gene']}\t{adef[a]['pooled_default']}\t{cnt['carrier']}\t{cnt['noncarrier']}\t{cnt['unresolved']}\t{cnt['unresolved_rare']}\t"
                f"{sc['kmer_strict']}\t{sc['kmer_relaxed']}\t{sc['homopolymer_rule']}\t{sc['tag798_kmer']}\t{sc['tag798_vcf']}\t{sc['vcf']}\t{resc}\n")

# agreement with the VCF where both exist (k-mer-only calls vs VCF), by platform
with open('results/vcf_agreement_by_platform.tsv', 'w') as f:
    f.write('allele\tvcf_record\tplatform(vcf_read_source)\tn_both_called\tagree\tdisagree\tcarriers_kmer\tcarriers_vcf\tcarriers_both\t'
            'vcf_missing_kmer_called\tvcf_missing_kmer_carrier\tvcf_het\n')
    REC = {'tan1-a': '4:64848274 G>T (tag SNP c.798; the c.580 G deletion itself has no VCF record)', 'tan1-c': '4:64848539 TA>T alt & 64848544 ref',
           'tan1-dZL': '4:64848544 TC>T', 'tan2-a': '2:8022887 G>GCCCTC', 'tan2-g': '2:8023130 C>CTGGTGG'}
    for a, rec in REC.items():
        rows = collections.defaultdict(lambda: collections.Counter())
        for r in C:
            s = r['line']; k = r[a] if a != 'tan1-a' else r['tan1-a']
            if k not in ('carrier', 'noncarrier'): k = None
            v = VCFREP[a](s); raw = VCF[{'tan1-a': ('4', 64848274), 'tan1-c': ('4', 64848539), 'tan1-dZL': ('4', 64848544), 'tan2-a': ('2', 8022887), 'tan2-g': ('2', 8023130)}[a]].get(s, './.')
            for P in (plat(s)[1], 'ALL'):
                c = rows[P]
                if raw == '0/1': c['het'] += 1
                if k and v in (0, 2):
                    c['both'] += 1; kk = k == 'carrier'; vv = v == 2
                    c['agree'] += kk == vv; c['dis'] += kk != vv; c['ck'] += kk; c['cv'] += vv; c['cb'] += kk and vv
                if k and raw == './.':
                    c['vm'] += 1; c['vmc'] += k == 'carrier'
        for P, c in sorted(rows.items()):
            f.write(f"{a}\t{rec}\t{P}\t{c['both']}\t{c['agree']}\t{c['dis']}\t{c['ck']}\t{c['cv']}\t{c['cb']}\t{c['vm']}\t{c['vmc']}\t{c['het']}\n")
import subprocess
print(open('results/fill_summary.tsv').read()); print(open('results/vcf_agreement_by_platform.tsv').read())
st = collections.Counter((r.split('\t')[-7], r.split('\t')[-6]) for r in open('results/tan_calls_916.tsv').read().splitlines()[1:])
print('Tan1 x Tan2 status', sorted(st.items()))
