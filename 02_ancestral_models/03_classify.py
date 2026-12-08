#!/usr/bin/env python3
"""Step 3 (part 1): parse GENESPACE output; for every BTx623 gene x outgroup species find
syntenic orthologs (anchors, else best in-block hit), array-to-array assignment, copy number,
block IDs/anchor counts, projected syntenic interval in the outgroup genome, and the best
non-syntenic hit.  Categories 2/3 (splice-alignment into the projected interval) are resolved in
03b_projected_align.py.

Output: work/step3/syn_calls.tsv (one row per gene x species), work/step3/blocks.tsv
Usage: 03_classify.py <genespace_wd>
"""
import sys, os, gzip, collections, csv
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import cv6lib as L

WD = sys.argv[1] if len(sys.argv) > 1 else L.BASE + '/work/genespace'
OUT = L.BASE + '/work/step3'
os.makedirs(OUT, exist_ok=True)
REF = 'Sbicolor'
FLANK_BP = 5000

bed = pd.read_csv(f'{WD}/results/combBed.txt', sep='\t', dtype={'chr': str}, keep_default_na=False)
for _c in ('start', 'end', 'ord'):
    bed[_c] = pd.to_numeric(bed[_c]).astype(int)   # R fwrite may write 1e+05
bed['isArrayRep'] = bed['isArrayRep'].astype(str).str.upper() == 'TRUE'
bed['noAnchor'] = bed['noAnchor'].astype(str).str.upper() == 'TRUE'
gene_info = bed.set_index('id').to_dict('index')
arr_members = bed.groupby('arrayID')['id'].apply(list).to_dict()
of2id = dict(zip(bed['ofID'], bed['id']))
# genome -> ord -> gene (ord is genome-wide order)
ord_index = {g: d.sort_values('ord')[['ord', 'id', 'chr', 'start', 'end']].values.tolist() for g, d in bed.groupby('genome')}
ord_lookup = {g: {int(r[0]): r for r in rows} for g, rows in ord_index.items()}


SPID = {}
for _l in open(f'{WD}/results/SpeciesIDs.txt'):
    _i, _n = _l.strip().split(': '); SPID[_n.replace('.fa', '')] = _i
IN_ARRAY = set(bed[bed.groupby('arrayID')['id'].transform('size') > 1]['id'])


def load_raw_blast(sp):
    """All-gene OrthoFinder DIAMOND bitscores between sorghum and sp, restricted to pairs where
    either gene is in a tandem array of size > 1; keyed (sorghum_gene, outgroup_gene) -> max bits."""
    out = {}
    a, b = SPID[REF], SPID[sp]
    for f, fwd in ((f'{WD}/results/Blast{a}_{b}.txt.gz', True), (f'{WD}/results/Blast{b}_{a}.txt.gz', False)):
        with gzip.open(f, 'rt') as fh:
            for line in fh:
                c = line.split('\t')
                x, y = of2id.get(c[0]), of2id.get(c[1])
                if x is None or y is None: continue
                if not fwd: x, y = y, x
                if x not in IN_ARRAY and y not in IN_ARRAY: continue
                bits = float(c[11])
                if bits > out.get((x, y), 0): out[(x, y)] = bits
    return out


def hits_file(a, b, kind):
    for x, y in ((a, b), (b, a)):
        p = f'{WD}/syntenicHits/{x}_vs_{y}.{kind}.txt.gz'
        if os.path.exists(p): return p, x == a
    return None, None


def load_hits(sp, kind):
    p, fwd = hits_file(REF, sp, kind)
    cols = None
    df = pd.read_csv(p, sep='\t', dtype=str, keep_default_na=False)
    if not fwd:  # orient so that side 1 is sorghum
        ren = {}
        for c in df.columns:
            if c.endswith('1'): ren[c] = c[:-1] + '2'
            elif c.endswith('2'): ren[c] = c[:-1] + '1'
        df = df.rename(columns=ren)
        ren2 = {'queryStart': 'subjectStart', 'queryEnd': 'subjectEnd', 'subjectStart': 'queryStart', 'subjectEnd': 'queryEnd'}
        df = df.rename(columns=ren2)
    df = df[(df['genome1'] == REF) & (df['genome2'] == sp)].copy()
    df['bitScore'] = df['bitScore'].astype(float)
    for c in ('isAnchor', 'isSyntenic', 'sameOG'):
        if c in df.columns: df[c] = df[c].str.upper() == 'TRUE'
    if 'isSyntenic' not in df.columns:   # synHits files: every row with a block ID is in-block
        df['isSyntenic'] = df['blkID'] != ''
    return df


sorghum = bed[bed['genome'] == REF]
sgenes = sorghum['id'].tolist()

# interpolated syntenic positions of sorghum genes in each outgroup
isp = pd.read_csv(f'{WD}/pangenes/{REF}_integratedSynPos.txt', sep='\t', dtype=str, keep_default_na=False)
isp = isp[(isp['genome1'] == REF) & (isp['ofID1'] != '')]
isp['ord2'] = pd.to_numeric(isp['ord2'], errors='coerce')
isp['gene'] = isp['ofID1'].map(of2id)
proj = collections.defaultdict(list)
for r in isp.itertuples():
    if pd.isna(r.ord2): continue
    proj[(r.gene, r.genome2)].append((r.blkID, r.chr2, float(r.ord2), r.ofID2))


def ord_to_interval(sp, chrom, o):
    """Flanking genes of fractional order o in genome sp -> (chr, lo, hi, left_gene, right_gene)."""
    lk = ord_lookup[sp]
    lo_o, hi_o = int(o // 1), int(-(-o // 1))
    left = lk.get(lo_o); right = lk.get(hi_o)
    # walk to genes on the same chromosome
    k = lo_o
    while left is not None and left[2] != chrom and k > lo_o - 50:
        k -= 1; left = lk.get(k)
    k = hi_o
    while right is not None and right[2] != chrom and k < hi_o + 50:
        k += 1; right = lk.get(k)
    if left is None and right is None: return None
    if left is None: left = right
    if right is None: right = left
    lo = min(int(left[3]), int(right[3])); hi = max(int(left[4]), int(right[4]))
    return chrom, max(1, lo - FLANK_BP), hi + FLANK_BP, left[1], right[1]


rows = []
block_rows = []
for sp in L.OUTGROUPS:
    sys.stderr.write(f'[{sp}] loading hits\n')
    syn = load_hits(sp, 'synHits')
    allb = load_hits(sp, 'allBlast')
    syn_s = syn[syn['isSyntenic']]
    anchors = syn_s[syn_s['isAnchor']]
    # blocks: anchors per blkID
    nanch = anchors.groupby('blkID').size().to_dict()
    for b, d in syn_s.groupby('blkID'):
        block_rows.append(dict(species=sp, blkID=b, chr_sb=d['chr1'].iloc[0], start_sb=d['start1'].astype(float).astype(int).min(),
                               end_sb=d['end1'].astype(float).astype(int).max(), chr_og=d['chr2'].iloc[0],
                               start_og=d['start2'].astype(float).astype(int).min(), end_og=d['end2'].astype(float).astype(int).max(),
                               n_anchors=nanch.get(b, 0), n_syn_hits=len(d)))
    anc_by = anchors.groupby('id1')
    syn_by = syn_s.groupby('id1')
    all_by = {g: d for g, d in allb.groupby('id1')}
    syn_by_d = {g: d for g, d in syn_by}
    anc_by_d = {g: d for g, d in anc_by}
    # reverse: best in-block hit of each outgroup gene among sorghum genes (for array RBH)
    best_rev = syn_s.sort_values('bitScore', ascending=False).drop_duplicates('id2').set_index('id2')['id1'].to_dict()
    best_fwd = syn_s.sort_values('bitScore', ascending=False).drop_duplicates('id1').set_index('id1')['id2'].to_dict()
    raw = load_raw_blast(sp)
    base = {}
    for g in sgenes:
        if g in anc_by_d:
            d = anc_by_d[g].sort_values('bitScore', ascending=False)
            base[g] = (list(dict.fromkeys(d['id2'])), 'anchor')
        elif g in syn_by_d:
            d = syn_by_d[g].sort_values('bitScore', ascending=False)
            # best in-block hit per block (allows the two WGD homeologs of maize/Miscanthus)
            top = d['bitScore'].iloc[0]
            per_blk = d.drop_duplicates('blkID')
            per_blk = per_blk[per_blk['bitScore'] >= 0.5 * top]
            base[g] = (list(dict.fromkeys(per_blk['id2'])), 'best_inblock_hit')
    for g in sgenes:
        gi = gene_info[g]
        sarr = arr_members.get(gi['arrayID'], [g])
        rep = g if gi['isArrayRep'] else next((m for m in sarr if gene_info[m]['isArrayRep']), g)
        flags = []
        orth, evidence = base.get(g, ([], ''))
        if not orth and len(sarr) > 1:
            # non-representative tandem-array member: GENESPACE keeps hits only for array reps,
            # so start from the syntenic orthologs of any member of the sorghum array
            for m_ in sarr:
                if m_ in base:
                    orth = base[m_][0]; evidence = 'array_member_via_' + ('rep' if m_ == rep else 'member'); break
        # array-to-array handling with raw (all-gene) DIAMOND bitscores
        if orth:
            oarrs = list(dict.fromkeys(gene_info[o]['arrayID'] for o in orth))
            oarr_sizes = [len(arr_members.get(a, [])) for a in oarrs]
            if len(sarr) > 1 or any(n > 1 for n in oarr_sizes):
                flags.append(f'array:sb{len(sarr)}:og{"/".join(map(str, oarr_sizes))}')
                assigned = []; amb = []; rbh = []
                for a in oarrs:
                    mem = arr_members.get(a, [])
                    sc = {x: raw.get((g, x), 0) for x in mem}
                    if not any(sc.values()):
                        amb.append(f'{a}:no_hit'); continue
                    bx = max(sc, key=sc.get)
                    rs = {s_: raw.get((s_, bx), 0) for s_ in sarr}
                    bs = max(rs, key=rs.get)
                    # ties within 1 bit are ambiguous
                    top2 = sorted(sc.values(), reverse=True)[:2]
                    if bs == g and (len(top2) < 2 or top2[0] - top2[1] > 1 or len(mem) == 1):
                        assigned.append(bx); rbh.append(bx)
                    else:
                        # no reciprocal best hit: fall back to the array-level ortholog (the member of
                        # the outgroup array with the best hit to any member of the sorghum array);
                        # flagged as ambiguous, never silently 1:1
                        sc2 = {x: max(raw.get((s_, x), 0) for s_ in sarr) for x in mem}
                        bx2 = max(sc2, key=sc2.get)
                        assigned.append(bx2)
                        amb.append(f'{a}:array_level={bx2}:rbh_of_{bx}_is_{bs}')
                if assigned and set(assigned) != set(orth): flags.append('array_reassigned')
                if rbh: flags.append('array_RBH=' + ','.join(rbh))
                if amb:
                    flags.append('array_ambiguous[' + ','.join(amb) + ']')
                    evidence = (evidence + '+' if evidence else '') + 'array_level_ortholog'
                orth = list(dict.fromkeys(assigned))
        # copy number by distinct block regions (homeologs) - count distinct chromosomes/arrays
        cn = len({gene_info[o]['arrayID'] for o in orth})
        exp = L.EXPECTED_CN[sp]
        cn_status = 'none' if cn == 0 else ('as_expected' if cn <= exp and (exp == 1 or cn >= 1) else 'excess')
        if exp == 2 and cn == 1: cn_status = 'one_of_two'
        if exp == 2 and cn == 2: cn_status = 'as_expected'
        if exp == 1 and cn == 1: cn_status = 'as_expected'
        # blocks + anchor counts
        blks = []
        oset = set(orth)
        for o in orth: oset.update(arr_members.get(gene_info[o]['arrayID'], []))
        for m_ in sarr:
            if m_ in syn_by_d:
                dd = syn_by_d[m_]
                for b in dd[dd['id2'].isin(oset)]['blkID'].unique():
                    t_ = f'{b.replace(": ", "#")}[anchors={nanch.get(b, 0)}]'
                    if t_ not in blks: blks.append(t_)
        # projected interval(s)
        pi = []
        for blk, chrom, o, ofid2 in proj.get((rep, sp), []):
            iv = ord_to_interval(sp, chrom, o)
            if iv: pi.append(f'{iv[0]}:{iv[1]}-{iv[2]}|{iv[3]}|{iv[4]}|{blk.replace(": ", "#")}|{o:.2f}')
        pi = list(dict.fromkeys(pi))
        # best non-syntenic hit
        ns = ''
        if g in all_by:
            d = all_by[g]
            d = d[~d['id2'].isin(orth)].sort_values('bitScore', ascending=False)
            if len(d):
                r0 = d.iloc[0]; ns = f"{r0['id2']}|{r0['bitScore']:.0f}|{r0['pid']}|{r0['chr2']}:{r0['start2']}"
        rows.append(dict(gene=g, species=sp, orthologs=','.join(orth), evidence=evidence, n_copies=cn,
                         expected_copies=exp, cn_status=cn_status, blocks=','.join(blks), flags=';'.join(flags),
                         projected_intervals=';'.join(pi), best_nonsyn_hit=ns,
                         sb_array=gi['arrayID'], sb_array_size=len(sarr), sb_isArrayRep=gi['isArrayRep'],
                         og=gi['og']))

pd.DataFrame(rows).to_csv(f'{OUT}/syn_calls.tsv', sep='\t', index=False)
pd.DataFrame(block_rows).to_csv(f'{OUT}/blocks.tsv', sep='\t', index=False)
sys.stderr.write('done\n')
