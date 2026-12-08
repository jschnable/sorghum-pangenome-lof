#!/usr/bin/env python3
"""Step 4: is each syntenic outgroup ortholog intact?

intact = ATG start, terminal stop, no internal stop, length % 3 == 0, no N, and CDS length within
[0.67, 1.5] x the median CDS length of the gene's other outgroup orthologs (annotated-intact ones).
If the annotated model is broken: (a) genomic rescue - miniprot of the other intact orthologs'
proteins (non-sorghum first; sorghum protein only as last resort) against the ortholog locus +/- 5 kb
in its own genome; accepted if full-length, no frameshift, no in-frame stop, ATG + stop;
(b) else transcript-ORF rescue - longest ATG..stop ORF of the provided primary transcript, if the
transcript matches the GFF3 exon structure. Corrections are recorded.

Input : work/step3/syn_calls.tsv (+ work/step3/projected_calls.tsv for category-2 rows is not used here)
Output: work/step4/orthologs.tsv and work/step4/orthologs.jsonl (CDS + structure per ortholog)
"""
import sys, os, json, tempfile, statistics, collections
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
import cv6lib as L

OUT = L.BASE + '/work/step4'
os.makedirs(OUT, exist_ok=True)
RATIO_LO, RATIO_HI = 0.67, 1.5
LOCUS_FLANK = 5000

QC = {}; MODELS = {}; CDS = {}; TX = {}; GTX = {}
for sp in L.SPECIES:
    QC[sp] = {r['gene']: r for r in L.read_tsv(f'{L.STD}/{sp}.qc.tsv')}
    MODELS[sp] = L.load_models(sp)
    CDS[sp] = L.read_fasta(f'{L.STD}/{sp}.cds.fa')
    if sp != 'Sbicolor':
        TX[sp] = L.read_fasta(f'{L.STD}/{sp}.tx.fa'); GTX[sp] = L.read_fasta(f'{L.STD}/{sp}.gtx.fa')
FA = {}


def fa(sp):
    if sp not in FA: FA[sp] = L.Faidx(f'{L.GEN}/{sp}.fa')
    return FA[sp]


def structure_from_model(sp, g, cds):
    m = MODELS[sp][g]
    lens = L.cds_exon_lengths(m)
    introns = L.genomic_introns(m)
    f = fa(sp)
    dins = []
    for lo, hi in introns:
        d, a = L.splice_dinucs(f, m['chr'], lo, hi, m['strand']); dins.append(f'{d}-{a}')
    return dict(exon_lengths=lens, introns_gcoords=introns, introns_dinuc=dins, chrom=m['chr'], strand=m['strand'],
                cds_list=m['cds_list'])


def intact_seq(cds):
    p = L.translate(cds)
    return (cds[:3] == 'ATG' and len(cds) % 3 == 0 and p.endswith('*') and '*' not in p[:-1] and 'N' not in cds)


def genomic_rescue(sp, g, queries):
    m = MODELS[sp][g]; f = fa(sp)
    lo = max(1, m['gene_start'] - LOCUS_FLANK); hi = min(f.length(m['chr']), m['gene_end'] + LOCUS_FLANK)
    seq = f.fetch(m['chr'], lo, hi)
    with tempfile.TemporaryDirectory(dir=OUT) as td:
        tfa = td + '/t.fa'; qfa = td + '/q.faa'
        open(tfa, 'w').write(f'>loc\n{seq}\n')
        with open(qfa, 'w') as fh:
            for n, p in queries: fh.write(f'>{n}\n{p}\n')
        try:
            alns = L.miniprot(tfa, qfa)
        except Exception as e:
            return None
    qlen = dict(queries)
    for n, p in queries:          # in priority order
        a = L.best_alignment(alns.get(n), m['gene_start'] - lo + 1, m['gene_end'] - lo + 1)
        if not a or a['frameshift'] or a['stopcodon'] or a['tstart'] != 1 or a['tend'] != len(p): continue
        if a['strand'] != m['strand']: continue
        cl = sorted((gs + lo - 1, ge + lo - 1) for gs, ge, ph, ts, te in a['cds'])
        if not a['stop']: continue
        st = (a['stop'][0] + lo - 1, a['stop'][1] + lo - 1)
        # extend CDS list with stop codon
        if m['strand'] == '+':
            if st[0] == cl[-1][1] + 1: cl[-1] = (cl[-1][0], st[1])
            elif not (cl[-1][0] <= st[0] <= cl[-1][1]): cl.append(st)
        else:
            if st[1] == cl[0][0] - 1: cl[0] = (st[0], cl[0][1])
            elif not (cl[0][0] <= st[1] <= cl[0][1]): cl.insert(0, st)
        cds = ''.join(f.fetch(m['chr'], s, e) for s, e in cl)
        if m['strand'] == '-': cds = L.rc(cds)
        if not intact_seq(cds): continue
        mm = dict(m, cds_list=cl)
        introns = L.genomic_introns(mm)
        dins = ['%s-%s' % L.splice_dinucs(f, m['chr'], x, y, m['strand']) for x, y in introns]
        return dict(cds=cds, exon_lengths=L.cds_exon_lengths(mm), introns_gcoords=introns, introns_dinuc=dins,
                    chrom=m['chr'], strand=m['strand'], cds_list=cl, rescue=f'genomic_rescue(miniprot:{n})')
    return None


def unannotated_rescue(sp, chrom, lo, hi, gene):
    """James Q6: full-length intact ORF of the BTx623 protein inside the projected syntenic interval of
    an outgroup that has no annotated ortholog there. Returns structure dict or None."""
    f = fa(sp)
    prot = L.translate(CDS['Sbicolor'][gene]).rstrip('*').replace('*', 'X')
    seq = f.fetch(chrom, lo, hi)
    with tempfile.TemporaryDirectory(dir=OUT) as td:
        open(td + '/t.fa', 'w').write(f'>iv\n{seq}\n')
        open(td + '/q.faa', 'w').write(f'>q\n{prot}\n')
        try:
            a = L.best_alignment(L.miniprot(td + '/t.fa', td + '/q.faa').get('q'))
        except Exception:
            return None
    if not a or a['frameshift'] or a['stopcodon'] or a['tstart'] != 1 or a['tend'] != len(prot) or not a['stop']:
        return None
    cl = sorted((gs + lo - 1, ge + lo - 1) for gs, ge, ph, ts, te in a['cds'])
    st = (a['stop'][0] + lo - 1, a['stop'][1] + lo - 1)
    if a['strand'] == '+':
        if st[0] == cl[-1][1] + 1: cl[-1] = (cl[-1][0], st[1])
        elif not (cl[-1][0] <= st[0] <= cl[-1][1]): cl.append(st)
    else:
        if st[1] == cl[0][0] - 1: cl[0] = (st[0], cl[0][1])
        elif not (cl[0][0] <= st[1] <= cl[0][1]): cl.insert(0, st)
    cds = ''.join(f.fetch(chrom, x, y) for x, y in cl)
    if a['strand'] == '-': cds = L.rc(cds)
    if not intact_seq(cds): return None
    mm = dict(cds_list=cl, strand=a['strand'])
    introns = L.genomic_introns(mm)
    dins = ['%s-%s' % L.splice_dinucs(f, chrom, x, y, a['strand']) for x, y in introns]
    return dict(cds=cds, exon_lengths=L.cds_exon_lengths(mm), introns_gcoords=introns, introns_dinuc=dins,
                chrom=chrom, strand=a['strand'], cds_list=cl, identity=a['identity'])


def process_unannot(row):
    loc = row['interval_used']; chrom, rng = loc.rsplit(':', 1); lo, hi = map(int, rng.split('-'))
    st = unannotated_rescue(row['species'], chrom, lo, hi, row['gene'])
    return row, st


def tx_orf_rescue(sp, g):
    t = TX[sp].get(g); gt = GTX[sp].get(g)
    if not t or not gt or len(t) != len(gt): return None
    t = t.upper()
    best = (0, 0)
    for fr in range(3):
        i = fr
        while i + 3 <= len(t):
            if t[i:i + 3] == 'ATG':
                j = i
                while j + 3 <= len(t) and t[j:j + 3] not in L.STOPS: j += 3
                if j + 3 <= len(t) and j + 3 - i > best[1] - best[0]: best = (i, j + 3)
                i = j + 3
            else: i += 3
    if best[1] - best[0] < 150: return None
    cds = t[best[0]:best[1]]
    if not intact_seq(cds): return None
    m = MODELS[sp][g]
    # map transcript offsets to genome through the exon list
    el = sorted(m['exon_list']); el = el if m['strand'] == '+' else el[::-1]
    pieces = []; pos = 0
    for s, e in el:
        Lx = e - s + 1
        a, b = max(best[0], pos), min(best[1], pos + Lx)
        if a < b:
            if m['strand'] == '+': pieces.append((s + a - pos, s + b - pos - 1))
            else: pieces.append((e - (b - pos) + 1, e - (a - pos)))
        pos += Lx
    cl = sorted(pieces)
    mm = dict(m, cds_list=cl)
    gen = ''.join(fa(sp).fetch(m['chr'], s, e) for s, e in cl)
    if m['strand'] == '-': gen = L.rc(gen)
    if gen != cds and sp != 'Ufusca': return None
    introns = L.genomic_introns(mm)
    dins = ['%s-%s' % L.splice_dinucs(fa(sp), m['chr'], x, y, m['strand']) for x, y in introns]
    return dict(cds=cds, exon_lengths=L.cds_exon_lengths(mm), introns_gcoords=introns, introns_dinuc=dins,
                chrom=m['chr'], strand=m['strand'], cds_list=cl, rescue='transcript_orf_rescue')


def process(item):
    gene, entries = item     # entries: list of (species, ortholog)
    recs = []
    ilen = {(sp, o): len(CDS[sp][o]) for sp, o in entries if QC[sp][o]['intact'] == '1'}
    intact_prots = [(f'{sp}|{o}', L.translate(CDS[sp][o])[:-1]) for sp, o in
                    sorted(entries, key=lambda x: L.PRIORITY.index(x[0])) if QC[sp][o]['intact'] == '1']
    for sp, o in entries:
        q = QC[sp][o]; cds = CDS[sp][o].upper()
        rec = dict(gene=gene, species=sp, ortholog=o, annotated_intact=int(q['intact'] == '1'),
                   annot_cds_len=len(cds), qc=f"ATG={q['start_ATG']};stop={q['term_stop']};int={q['internal_stop']};mod3={q['mod3']};N={q['n_in_cds']}",
                   cds_source=q['cds_source'], correction='', intact=0, length_ratio='', length_consistent='')
        st = None
        if q['intact'] == '1':
            st = structure_from_model(sp, o, cds); st['cds'] = cds
        else:
            qs = [x for x in intact_prots if not x[0].startswith(sp + '|')]
            qs.append(('Sbicolor|' + gene, L.translate(CDS['Sbicolor'][gene]).rstrip('*').replace('*', 'X')))
            st = genomic_rescue(sp, o, qs)
            if st is None: st = tx_orf_rescue(sp, o)
            if st is not None:
                rec['correction'] = st['rescue']
        if st is not None and intact_seq(st['cds']):
            others = [v for (s2, o2), v in ilen.items() if s2 != sp]
            if others:
                ref = statistics.median(others); rec['length_ref'] = f'median_other_species_n{len(others)}'
            else:
                ref = len(CDS['Sbicolor'][gene]); rec['length_ref'] = 'btx623_cds(no_other_intact_ortholog)'
            ratio = len(st['cds']) / ref if ref else 0
            rec['length_ratio'] = round(ratio, 3)
            rec['length_consistent'] = int(RATIO_LO <= ratio <= RATIO_HI)
            rec['intact'] = int(rec['length_consistent'] == 1)
            rec['final_cds_len'] = len(st['cds'])
            st_out = {k: v for k, v in st.items() if k != 'rescue'}
        else:
            st_out = None
        recs.append((rec, st_out))
    return recs


def main():
    calls = L.read_tsv(L.BASE + '/work/step3/syn_calls.tsv')
    by_gene = collections.defaultdict(list)
    for r in calls:
        if r['orthologs']:
            for o in r['orthologs'].split(','):
                by_gene[r['gene']].append((r['species'], o))
    items = sorted(by_gene.items())
    with Pool(int(os.environ.get('NPROC', 20))) as pool, open(f'{OUT}/orthologs.tsv', 'w') as ft, \
            open(f'{OUT}/orthologs.jsonl', 'w') as fj:
        cols = ['gene', 'species', 'ortholog', 'annotated_intact', 'annot_cds_len', 'qc', 'cds_source', 'correction',
                'final_cds_len', 'length_ref', 'length_ratio', 'length_consistent', 'intact']
        ft.write('\t'.join(cols) + '\n')
        for recs in pool.imap(process, items, chunksize=50):
            for rec, st in recs:
                ft.write('\t'.join(str(rec.get(c, '')) for c in cols) + '\n')
                if st is not None:
                    fj.write(json.dumps(dict(gene=rec['gene'], species=rec['species'], ortholog=rec['ortholog'],
                                             intact=rec['intact'], correction=rec['correction'], **st)) + '\n')
        # James Q6: category-2 hits with a full-length intact miniprot ORF -> unannotated_intact orthologs
        pcs = [r for r in L.read_tsv(L.BASE + '/work/step3/projected_calls.tsv')
               if r['category'].startswith('2_') and 'intactORF' in r['miniprot']]
        for row, st in pool.imap(process_unannot, pcs, chunksize=20):
            if st is None: continue
            oid = f"{row['species']}:unannotated:{st['chrom']}:{min(x[0] for x in st['cds_list'])}-{max(x[1] for x in st['cds_list'])}"
            rec = dict(gene=row['gene'], species=row['species'], ortholog=oid, annotated_intact=0, annot_cds_len='',
                       qc='unannotated', cds_source='miniprot_BTx623_protein', correction='unannotated_intact',
                       final_cds_len=len(st['cds']), length_ref='btx623_protein(template)', length_ratio=1.0,
                       length_consistent=1, intact=1)
            ft.write('\t'.join(str(rec.get(c, '')) for c in cols) + '\n')
            st.pop('identity', None)
            fj.write(json.dumps(dict(gene=rec['gene'], species=rec['species'], ortholog=oid, intact=1,
                                     correction='unannotated_intact', **st)) + '\n')


if __name__ == '__main__':
    main()
