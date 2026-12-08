#!/usr/bin/env python3
"""Step 1: standardise primary transcripts, CDS, proteins and BED for all 9 genomes.

For each genome:
  * parse the gene GFF3, choose one primary mRNA per gene
  * extract CDS from the genome using GFF3 CDS features (coding frame from GFF3)
  * build the spliced transcript from GFF3 exon features (genomic transcript)
  * compare against the provided primary-transcript FASTA (or rice CDS FASTA):
    - locate the GFF3 CDS inside the provided transcript (offset check)
    - longest ATG..stop ORF in the provided transcript
  * QC each CDS: ATG start, terminal stop, no internal stop, len % 3 == 0
  * write std/<sp>.{cds,pep,tx,gtx}.fa, std/<sp>.bed, std/<sp>.models.tsv, std/<sp>.qc.tsv
Usage: 01_prepare.py <species|all>
"""
import gzip, sys, os, re, json, collections
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from paths import data_path

BASE = str(data_path('comparative_v6'))
RAW = BASE + '/data/raw'
STD = BASE + '/data/std'
P12 = RAW + '/Phytozome/PhytozomeV12'
P13 = RAW + '/Phytozome/PhytozomeV13'

SPECIES = {
    'Sbicolor': dict(genome=RAW + '/sorghum/Sbicolor_730_v5.0.fa',
                     gff=RAW + '/sorghum/Sorghum_bicolorv5.Sb-BTX623-REFERENCE-JGI-5.1.gff3.gz',
                     tx=None, cds=None, prot=RAW + '/sorghum/btx623_primary.faa'),
    'Zmays': dict(genome=RAW + '/maize/Zmays_833_Zm-B73-REFERENCE-NAM-5.0.fa',
                  gff=RAW + '/maize/Zmays_833_Zm-B73-REFERENCE-NAM-5.0.55.gene.gff3',
                  tx=RAW + '/maize/Zmays_833_Zm-B73-REFERENCE-NAM-5.0.55.transcript.fa', cds=None, prot=None),
    'Msinensis': dict(genome=P12 + '/early_release/Msinensis_497_v7.1/assembly/Msinensis_497_v7.0.fa.gz',
                      gff=P12 + '/early_release/Msinensis_497_v7.1/annotation/Msinensis_497_v7.1.gene.gff3.gz',
                      tx=P12 + '/early_release/Msinensis_497_v7.1/annotation/Msinensis_497_v7.1.transcript_primaryTranscriptOnly.fa.gz',
                      cds=None, prot=P12 + '/early_release/Msinensis_497_v7.1/annotation/Msinensis_497_v7.1.protein_primaryTranscriptOnly.fa.gz'),
    'Sviridis': dict(genome=P13 + '/Sviridis/v4.1/assembly/Sviridis_726_v4.0.fa.gz',
                     gff=P13 + '/Sviridis/v4.1/annotation/Sviridis_726_v4.1.gene.gff3.gz',
                     tx=P13 + '/Sviridis/v4.1/annotation/Sviridis_726_v4.1.transcript_primaryTranscriptOnly.fa.gz',
                     cds=None, prot=P13 + '/Sviridis/v4.1/annotation/Sviridis_726_v4.1.protein_primaryTranscriptOnly.fa.gz'),
    'Phallii': dict(genome=P13 + '/Phallii/v3.2/assembly/Phallii_590_v3.0.fa.gz',
                    gff=P13 + '/Phallii/v3.2/annotation/Phallii_590_v3.2.gene.gff3.gz',
                    tx=P13 + '/Phallii/v3.2/annotation/Phallii_590_v3.2.transcript_primaryTranscriptOnly.fa.gz',
                    cds=None, prot=P13 + '/Phallii/v3.2/annotation/Phallii_590_v3.2.protein_primaryTranscriptOnly.fa.gz'),
    'Ufusca': dict(genome=P13 + '/Ufusca/v1.1/assembly/Ufusca_669_v1.0.hardmasked.fa.gz',
                   gff=P13 + '/Ufusca/v1.1/annotation/Ufusca_669_v1.1.gene.gff3.gz',
                   tx=P13 + '/Ufusca/v1.1/annotation/Ufusca_669_v1.1.transcript_primaryTranscriptOnly.fa.gz',
                   cds=None, prot=P13 + '/Ufusca/v1.1/annotation/Ufusca_669_v1.1.protein_primaryTranscriptOnly.fa.gz'),
    'Pvaginatum': dict(genome=P13 + '/Pvaginatum/v3.1/assembly/Pvaginatum_672_v3.0.fa.gz',
                       gff=P13 + '/Pvaginatum/v3.1/annotation/Pvaginatum_672_v3.1.gene.gff3.gz',
                       tx=P13 + '/Pvaginatum/v3.1/annotation/Pvaginatum_672_v3.1.transcript_primaryTranscriptOnly.fa.gz',
                       cds=None, prot=P13 + '/Pvaginatum/v3.1/annotation/Pvaginatum_672_v3.1.protein_primaryTranscriptOnly.fa.gz'),
    'Claxum': dict(genome=P13 + '/Claxum/v1.1/assembly/Claxum_690_v1.0.fa.gz',
                   gff=P13 + '/Claxum/v1.1/annotation/Claxum_690_v1.1.gene.gff3.gz',
                   tx=P13 + '/Claxum/v1.1/annotation/Claxum_690_v1.1.transcript_primaryTranscriptOnly.fa.gz',
                   cds=None, prot=P13 + '/Claxum/v1.1/annotation/Claxum_690_v1.1.protein_primaryTranscriptOnly.fa.gz'),
    'Osativa': dict(genome=P12 + '/Osativa/assembly/Osativa_323_v7.0.fa.gz',
                    gff=P12 + '/Osativa/annotation/Osativa_323_v7.0.gene.gff3.gz',
                    tx=None, cds=P12 + '/Osativa/annotation/Osativa_323_v7.0.cds_primaryTranscriptOnly.fa.gz',
                    prot=P12 + '/Osativa/annotation/Osativa_323_v7.0.protein_primaryTranscriptOnly.fa.gz'),
}

CODON = {}
_b = 'TCAG'
_aa = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
_i = 0
for a in _b:
    for b in _b:
        for c in _b:
            CODON[a + b + c] = _aa[_i]; _i += 1


def translate(s):
    s = s.upper()
    return ''.join(CODON.get(s[i:i + 3], 'X') for i in range(0, len(s) - 2, 3))


COMP = str.maketrans('ACGTNacgtnRYKMSWBDHVrykmswbdhv', 'TGCANtgcanYRMKSWVHDByrmkswvhdb')


def rc(s):
    return s.translate(COMP)[::-1]


def opn(p):
    return gzip.open(p, 'rt') if p.endswith('.gz') else open(p)


def read_fasta(p, keyfun=lambda h: h.split()[0]):
    d = {}; k = None; buf = []
    with opn(p) as f:
        for line in f:
            if line.startswith('>'):
                if k is not None: d[k] = ''.join(buf)
                k = keyfun(line[1:].strip()); buf = []
            else:
                buf.append(line.strip())
    if k is not None: d[k] = ''.join(buf)
    return d


def attrs(s):
    d = {}
    for kv in s.strip().split(';'):
        if '=' in kv:
            k, v = kv.split('=', 1); d[k] = v
    return d


def gene_id(sp, gid):
    """Strip annotation-version suffixes from gene IDs."""
    if sp == 'Sbicolor': return re.sub(r'\.v5\.1$', '', gid)
    if sp == 'Zmays': return gid.split('.')[0]
    if sp == 'Osativa': return re.sub(r'\.MSUv7\.0$', '', gid)
    return re.sub(r'\.v\d+\.\d+$', '', gid)


def tx_name(sp, tid):
    if sp == 'Sbicolor': return re.sub(r'\.v5\.1$', '', tid.replace('transcript:', ''))
    if sp == 'Zmays': return tid.split('.')[0]
    if sp == 'Osativa': return re.sub(r'\.MSUv7\.0$', '', tid)
    return re.sub(r'\.v\d+\.\d+$', '', tid)


def parse_gff(sp, path):
    genes = {}; mrnas = {}; exons = collections.defaultdict(list); cdss = collections.defaultdict(list); utrs = collections.defaultdict(list)
    with opn(path) as f:
        for line in f:
            if line.startswith('#') or not line.strip(): continue
            c = line.rstrip('\n').split('\t')
            if len(c) < 9: continue
            t = c[2]; a = attrs(c[8])
            if t == 'gene':
                genes[a['ID']] = dict(chr=c[0], start=int(c[3]), end=int(c[4]), strand=c[6])
            elif t == 'mRNA':
                mrnas[a['ID']] = dict(gene=a['Parent'], chr=c[0], start=int(c[3]), end=int(c[4]), strand=c[6],
                                      longest=a.get('longest'), canonical=a.get('canonical_transcript'))
            elif t in ('exon', 'CDS', 'five_prime_UTR', 'three_prime_UTR'):
                for p in a['Parent'].split(','):
                    p = p.replace('transcript:', '')
                    if t == 'exon': exons[p].append((int(c[3]), int(c[4]), c[7]))
                    elif t == 'CDS': cdss[p].append((int(c[3]), int(c[4]), c[7]))
                    else: utrs[p].append((int(c[3]), int(c[4]), '.'))
    # Phytozome GFF3s carry no exon features: build exons by merging CDS + UTR pieces
    # that touch or overlap (end + 1 >= next start).
    n_built = 0
    for mid in mrnas:
        if mid in exons or mid not in cdss: continue
        iv = sorted([(s, e) for s, e, _ in cdss[mid]] + [(s, e) for s, e, _ in utrs.get(mid, [])])
        merged = []
        for s, e in iv:
            if merged and s <= merged[-1][1] + 1:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        exons[mid] = [(s, e, '.') for s, e in merged]; n_built += 1
    sys.stderr.write(f'[{sp}] exons built from CDS+UTR for {n_built} mRNAs\n')
    return genes, mrnas, exons, cdss


def longest_orf(s):
    s = s.upper(); best = (0, 0, 0)
    for fr in range(3):
        i = fr
        while i + 3 <= len(s):
            if s[i:i + 3] == 'ATG':
                j = i
                while j + 3 <= len(s) and CODON.get(s[j:j + 3]) != '*': j += 3
                end = j + 3 if j + 3 <= len(s) else j
                if end - i > best[1] - best[0]: best = (i, end, fr)
                i = j + 3
            else:
                i += 3
    return best


def main(sp):
    cfg = SPECIES[sp]
    os.makedirs(STD, exist_ok=True)
    sys.stderr.write(f'[{sp}] parsing GFF\n')
    genes, mrnas, exons, cdss = parse_gff(sp, cfg['gff'])
    # primary transcript choice
    prim_src = {}
    if sp == 'Sbicolor':
        models = {}
        with open(RAW + '/sorghum/btx623_models.tsv') as f:
            hdr = f.readline().rstrip('\n').split('\t')
            for line in f:
                r = dict(zip(hdr, line.rstrip('\n').split('\t'))); models[r['gene']] = r['transcript']
    by_gene = collections.defaultdict(list)
    for mid, m in mrnas.items(): by_gene[m['gene']].append(mid)
    primary = {}
    for g, mids in by_gene.items():
        gid = gene_id(sp, g)
        pick = None
        if sp == 'Sbicolor' and gid in models:
            want = models[gid]
            for mid in mids:
                if tx_name(sp, mid) == want: pick = mid; prim_src[g] = 'btx623_models.tsv'
        if pick is None:
            for mid in mids:
                if mrnas[mid]['longest'] == '1' or mrnas[mid]['canonical'] == '1':
                    pick = mid; prim_src[g] = 'gff_longest' if mrnas[mid]['longest'] == '1' else 'gff_canonical'
        if pick is None:
            pick = max(mids, key=lambda m: sum(e - s + 1 for s, e, _ in cdss.get(m, [])))
            prim_src[g] = 'longest_cds_fallback'
        primary[g] = pick
    sys.stderr.write(f'[{sp}] {len(genes)} genes, {len(primary)} with mRNA; loading genome\n')
    genome = read_fasta(cfg['genome'])
    provided_tx = {}
    if cfg['tx']:
        provided_tx = read_fasta(cfg['tx'])
    provided_cds = read_fasta(cfg['cds']) if cfg['cds'] else {}
    provided_prot = read_fasta(cfg['prot']) if cfg['prot'] else {}

    out_cds = open(f'{STD}/{sp}.cds.fa', 'w'); out_pep = open(f'{STD}/{sp}.pep.fa', 'w')
    out_gtx = open(f'{STD}/{sp}.gtx.fa', 'w'); out_tx = open(f'{STD}/{sp}.tx.fa', 'w')
    out_bed = open(f'{STD}/{sp}.bed', 'w'); out_mod = open(f'{STD}/{sp}.models.tsv', 'w')
    out_qc = open(f'{STD}/{sp}.qc.tsv', 'w')
    out_mod.write('\t'.join(['gene', 'transcript', 'chr', 'gene_start', 'gene_end', 'strand', 'n_exons', 'exons',
                             'n_cds', 'cds_exons', 'cds_start_phase', 'cds_tx_offset', 'tx_len', 'primary_source']) + '\n')
    out_qc.write('\t'.join(['gene', 'transcript', 'cds_len', 'prot_len', 'start_ATG', 'term_stop', 'internal_stop',
                            'mod3', 'n_in_cds', 'cds_source', 'intact', 'provided_tx_found', 'cds_in_provided_tx',
                            'provided_tx_orf_len', 'orf_matches_cds', 'orf_intact_in_tx', 'provided_prot_match']) + '\n')
    rows = []
    for g, mid in primary.items():
        if mid not in cdss: continue  # non-coding
        m = mrnas[mid]; chrom = m['chr']; strand = m['strand']
        if chrom not in genome:
            sys.stderr.write(f'missing chr {chrom}\n'); continue
        cl = sorted(cdss[mid]); el = sorted(exons.get(mid, [])) or [(s, e, '.') for s, e, _ in cl]
        seq = genome[chrom]
        cds = ''.join(seq[s - 1:e] for s, e, _ in cl)
        gtx = ''.join(seq[s - 1:e] for s, e, _ in el)
        if strand == '-':
            cds = rc(cds); gtx = rc(gtx); first_phase = cl[-1][2]
        else:
            first_phase = cl[0][2]
        cds = cds.upper(); gtx = gtx.upper()
        # offset of CDS start in exon-spliced transcript
        cstart = cl[0][0] if strand == '+' else cl[-1][1]
        off = 0
        ordered = el if strand == '+' else el[::-1]
        for s, e, _ in ordered:
            if s <= cstart <= e:
                off += (cstart - s) if strand == '+' else (e - cstart); break
            off += e - s + 1
        gid = gene_id(sp, g); tid = tx_name(sp, mid)
        cds_source = 'genome_gff'
        # provided transcript checks
        ptx = provided_tx.get(tid) or provided_tx.get(mid)
        ptx_found = ptx is not None
        cds_in_ptx = orf_len = orf_match = orf_intact = ''
        if ptx is not None:
            ptx = ptx.upper()
            seg = ptx[off:off + len(cds)]
            cds_in_ptx = int(seg == cds)
            if not cds_in_ptx and 'N' not in cds:
                cds_in_ptx = 2 if cds in ptx else 0  # 2 = found but not at the GFF-implied offset
            # hardmasked genome (Ufusca): genome CDS contains N; take CDS from provided transcript at same offset
            if 'N' in cds and len(seg) == len(cds) and 'N' not in seg and len(ptx) == len(gtx):
                mism = sum(1 for a, b in zip(seg, cds) if a != b and b != 'N')
                if mism == 0:
                    cds = seg; cds_source = 'provided_tx_offset(genome_N)'
            o = longest_orf(ptx); orf_len = o[1] - o[0]
            orf_match = int(ptx[o[0]:o[1]] == cds)
            orf_seq = ptx[o[0]:o[1]]
            orf_intact = int(len(orf_seq) % 3 == 0 and translate(orf_seq).endswith('*'))
        elif sp == 'Osativa':
            pc = provided_cds.get(tid)
            ptx_found = pc is not None
            if pc is not None:
                cds_in_ptx = int(pc.upper() == cds)
        prot = translate(cds)
        start_atg = int(cds[:3] == 'ATG'); term = int(prot.endswith('*') and len(cds) % 3 == 0)
        inner = prot[:-1] if prot.endswith('*') else prot
        internal = inner.count('*'); mod3 = int(len(cds) % 3 == 0); nN = cds.count('N')
        intact = int(start_atg and term and internal == 0 and mod3 and nN == 0)
        pp = provided_prot.get(tid) or provided_prot.get(tid + '.p') or provided_prot.get(mid)
        if sp == 'Sbicolor': pp = provided_prot.get(gid) or pp
        ppm = ''
        if pp is not None:
            ppm = int(pp.rstrip('*').upper() == prot.rstrip('*'))
        out_cds.write(f'>{gid} {tid}\n{cds}\n')
        pep = prot.rstrip('*').replace('*', 'X')
        out_pep.write(f'>{gid}\n{pep}\n')
        out_gtx.write(f'>{gid} {tid}\n{gtx}\n')
        out_tx.write(f'>{gid} {tid} src={"provided" if ptx is not None else "genome_gff"}\n{ptx if ptx is not None else gtx}\n')
        gs, ge = genes[g]['start'], genes[g]['end']
        rows.append((chrom, gs - 1, ge, gid))
        out_mod.write('\t'.join(map(str, [gid, tid, chrom, gs, ge, strand, len(el), ','.join(f'{s}-{e}' for s, e, _ in el),
                                          len(cl), ','.join(f'{s}-{e}' for s, e, _ in cl), first_phase, off, len(gtx),
                                          prim_src[g]])) + '\n')
        out_qc.write('\t'.join(map(str, [gid, tid, len(cds), len(inner), start_atg, term, internal, mod3, nN, cds_source,
                                         intact, int(ptx_found), cds_in_ptx, orf_len, orf_match, orf_intact, ppm])) + '\n')
    for r in sorted(rows, key=lambda r: (r[0], r[1])):
        out_bed.write('\t'.join(map(str, r)) + '\n')
    for fh in (out_cds, out_pep, out_gtx, out_tx, out_bed, out_mod, out_qc): fh.close()
    sys.stderr.write(f'[{sp}] wrote {len(rows)} coding genes\n')


if __name__ == '__main__':
    sps = list(SPECIES) if sys.argv[1] == 'all' else sys.argv[1:]
    for s in sps: main(s)
