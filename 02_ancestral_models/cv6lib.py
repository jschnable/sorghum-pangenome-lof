"""Shared helpers for comparative_v6 workflow A."""
import gzip, os, subprocess, sys, tempfile, collections, re
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[1]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import data_path

BASE = str(data_path('comparative_v6'))
STD = BASE + '/data/std'
GEN = STD + '/genomes'
TOOLS = os.environ.get('SORGHUM_CV6_TOOLS_BIN', BASE + '/tools/env/bin')
SPECIES = ['Sbicolor', 'Zmays', 'Msinensis', 'Sviridis', 'Phallii', 'Ufusca', 'Pvaginatum', 'Claxum', 'Osativa']
OUTGROUPS = SPECIES[1:]
ANDRO = ['Zmays', 'Msinensis']                     # non-sorghum Andropogoneae
PANICOID_OTHER = ['Sviridis', 'Phallii', 'Ufusca', 'Pvaginatum', 'Claxum']
RICE = 'Osativa'
EXPECTED_CN = {s: 1 for s in SPECIES}
EXPECTED_CN.update({'Zmays': 2, 'Msinensis': 2})    # diploids with an ancient WGD after split from sorghum
# priority used only to break ties in consensus building: closest relatives first
PRIORITY = ['Msinensis', 'Zmays', 'Sviridis', 'Phallii', 'Ufusca', 'Pvaginatum', 'Claxum', 'Osativa']

CODON = {}
_b = 'TCAG'
_aa = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
_i = 0
for _x in _b:
    for _y in _b:
        for _z in _b:
            CODON[_x + _y + _z] = _aa[_i]; _i += 1
STOPS = {'TAA', 'TAG', 'TGA'}


def translate(s):
    s = s.upper()
    return ''.join(CODON.get(s[i:i + 3], 'X') for i in range(0, len(s) - 2, 3))


_COMP = str.maketrans('ACGTNacgtnRYKMSWBDHVrykmswbdhv', 'TGCANtgcanYRMKSWVHDByrmkswvhdb')


def rc(s):
    return s.translate(_COMP)[::-1]


def opn(p):
    return gzip.open(p, 'rt') if p.endswith('.gz') else open(p)


def read_fasta(p):
    d = {}; k = None; buf = []
    with opn(p) as f:
        for line in f:
            if line.startswith('>'):
                if k is not None: d[k] = ''.join(buf)
                k = line[1:].split()[0]; buf = []
            else:
                buf.append(line.strip())
    if k is not None: d[k] = ''.join(buf)
    return d


def read_tsv(p):
    with opn(p) as f:
        hdr = f.readline().rstrip('\n').split('\t')
        return [dict(zip(hdr, l.rstrip('\n').split('\t'))) for l in f]


class Faidx:
    """Random access to an indexed FASTA (samtools .fai)."""

    def __init__(self, path):
        self.path = path; self.idx = {}
        for l in open(path + '.fai'):
            c = l.split('\t'); self.idx[c[0]] = (int(c[1]), int(c[2]), int(c[3]), int(c[4]))
        self.fh = open(path, 'rb')

    def length(self, chrom):
        return self.idx[chrom][0]

    def fetch(self, chrom, start, end):
        """1-based inclusive coordinates, clipped to the sequence."""
        L, off, lb, lby = self.idx[chrom]
        start = max(1, start); end = min(L, end)
        if end < start: return ''
        s0 = start - 1
        b0 = off + (s0 // lb) * lby + s0 % lb
        e0 = end - 1
        b1 = off + (e0 // lb) * lby + e0 % lb
        self.fh.seek(b0)
        raw = self.fh.read(b1 - b0 + 1).decode()
        return raw.replace('\n', '').replace('\r', '').upper()


def load_models(sp):
    """gene -> model dict with parsed exon / CDS lists (genomic, ascending)."""
    out = {}
    for r in read_tsv(f'{STD}/{sp}.models.tsv'):
        r['exon_list'] = [tuple(map(int, x.split('-'))) for x in r['exons'].split(',')]
        r['cds_list'] = [tuple(map(int, x.split('-'))) for x in r['cds_exons'].split(',')]
        r['gene_start'] = int(r['gene_start']); r['gene_end'] = int(r['gene_end'])
        out[r['gene']] = r
    return out


def cds_exon_lengths(model):
    """CDS exon lengths in transcription order."""
    cl = model['cds_list']
    if model['strand'] == '-': cl = cl[::-1]
    return [e - s + 1 for s, e in cl]


def intron_positions(lengths):
    """CDS nt offsets (0-based, = number of CDS nt upstream) of each intron."""
    out = []; acc = 0
    for L in lengths[:-1]:
        acc += L; out.append(acc)
    return out


def genomic_introns(model):
    """Introns between CDS exons in transcription order: (donor_first_base, acceptor_last_base) genomic,
    plus genomic (lo, hi) ascending."""
    cl = sorted(model['cds_list']); res = []
    for (s1, e1), (s2, e2) in zip(cl[:-1], cl[1:]):
        res.append((e1 + 1, s2 - 1))
    if model['strand'] == '-': res = res[::-1]
    return res


def splice_dinucs(fa, chrom, lo, hi, strand):
    """Donor and acceptor dinucleotides of an intron spanning lo..hi (genomic, inclusive)."""
    if strand == '+':
        return fa.fetch(chrom, lo, lo + 1), fa.fetch(chrom, hi - 1, hi)
    return rc(fa.fetch(chrom, hi - 1, hi)), rc(fa.fetch(chrom, lo, lo + 1))


def run(cmd, **kw):
    return subprocess.run(cmd, shell=isinstance(cmd, str), check=True, capture_output=True, text=True, **kw)


def mafft_align(seqs, tmpdir):
    """seqs: list of (name, protein). Returns dict name -> aligned seq."""
    if len(seqs) == 1:
        return {seqs[0][0]: seqs[0][1]}
    fn = os.path.join(tmpdir, 'in.faa')
    with open(fn, 'w') as f:
        for n, s in seqs: f.write(f'>{n}\n{s}\n')
    try:
        r = run([TOOLS + '/mafft', '--quiet', '--amino', '--thread', '1', '--localpair', '--maxiterate', '100', fn])
    except subprocess.CalledProcessError:
        # L-INS-i can fail on very long / very many sequences; fall back to MAFFT's automatic strategy
        r = run([TOOLS + '/mafft', '--quiet', '--amino', '--thread', '1', '--auto', fn])
    out = {}; k = None
    for line in r.stdout.splitlines():
        if line.startswith('>'): k = line[1:].split()[0]; out[k] = []
        elif k: out[k].append(line.strip())
    return {k: ''.join(v).upper() for k, v in out.items()}


def parse_miniprot_gff(text):
    """Return dict query -> list of alignments (best first):
    {chrom,strand,start,end,identity,positive,frameshift,stopcodon,tstart,tend,cds:[(gs,ge,phase,ts,te)], stop:(s,e)|None}"""
    alns = {}; byid = {}
    for line in text.splitlines():
        if not line or line.startswith('#'): continue
        c = line.split('\t')
        if len(c) < 9: continue
        a = dict(kv.split('=', 1) for kv in c[8].split(';') if '=' in kv)
        if c[2] == 'mRNA':
            q, ts, te = a['Target'].split()
            rec = dict(id=a['ID'], query=q, chrom=c[0], strand=c[6], start=int(c[3]), end=int(c[4]),
                       score=float(c[5]), identity=float(a.get('Identity', 0)), positive=float(a.get('Positive', 0)),
                       frameshift=int(a.get('Frameshift', 0)), stopcodon=int(a.get('StopCodon', 0)),
                       tstart=int(ts), tend=int(te), cds=[], stop=None)
            byid[a['ID']] = rec
            alns.setdefault(q, []).append(rec)
        elif c[2] == 'CDS' and a.get('Parent') in byid:
            t = a['Target'].split()
            byid[a['Parent']]['cds'].append((int(c[3]), int(c[4]), c[7], int(t[1]), int(t[2])))
            fs_, sc_ = int(a.get('Frameshift', 0)), int(a.get('StopCodon', 0))
            if fs_ or sc_:
                byid[a['Parent']].setdefault('disrupt', []).append((int(t[1]), int(t[2]), fs_, sc_))
        elif c[2] == 'stop_codon' and a.get('Parent') in byid:
            byid[a['Parent']]['stop'] = (int(c[3]), int(c[4]))
    for recs in alns.values():
        for rec in recs: rec['cds'].sort(key=lambda x: x[3])
        recs.sort(key=lambda r: -r['score'])
    return alns


def best_alignment(recs, lo=None, hi=None):
    """Best-scoring alignment; if lo/hi given, prefer alignments overlapping lo..hi."""
    if not recs: return None
    if lo is not None:
        ov = [r for r in recs if r['start'] <= hi and r['end'] >= lo]
        if ov: return ov[0]
    return recs[0]


def miniprot(target_fa, query_faa, extra=()):
    r = run([TOOLS + '/miniprot', '--gff-only', '-t', '1', '--outs=0.3', '-N', '10', *extra, target_fa, query_faa])
    return parse_miniprot_gff(r.stdout)


def species_of(gene):
    if gene.startswith('Sobic'): return 'Sbicolor'
    if gene.startswith('Zm0'): return 'Zmays'
    if gene.startswith('Misin'): return 'Msinensis'
    if gene.startswith('Sevir'): return 'Sviridis'
    if gene.startswith('Pahal'): return 'Phallii'
    if gene.startswith('Urofu'): return 'Ufusca'
    if gene.startswith('Pavag'): return 'Pvaginatum'
    if gene.startswith('Chala'): return 'Claxum'
    return 'Osativa'


def cds_offset_to_genomic(model, off):
    """0-based CDS offset -> 1-based genomic coordinate (None if beyond CDS)."""
    cl = sorted(model['cds_list'])
    if model['strand'] == '-':
        for s, e in cl[::-1]:
            L = e - s + 1
            if off < L: return e - off
            off -= L
    else:
        for s, e in cl:
            L = e - s + 1
            if off < L: return s + off
            off -= L
    return None


# ---------------------------------------------------------------------------------------------
# Corrected miniprot PAF cg/cs break parser (V31-3) + PAF record attachment (V33-3b).

_CS = re.compile(r':\d+|\*[acgtn]+[A-Z*]|\+[A-Z]+|-[acgtn]+|~[acgtn]{2}\d+[acgtn]{2}')


def _paf_breaks(qs, strand, ts, te, cg, cs):
    """Exact frameshift (cg F/G ops) and in-frame stop (cs complete target codon taa/tag/tga) positions.
    Returns list of (kind, query_residue_0based, target_pos_1based_global)."""
    out = []
    qpos = qs; tpos = 0
    for n, op in re.findall(r'(\d+)([MIDFGNUV])', cg):
        n = int(n)
        if op == 'M': qpos += n; tpos += 3 * n
        elif op == 'I': qpos += n
        elif op == 'D': tpos += 3 * n
        elif op == 'F':
            out.append(('frameshift', qpos, tpos)); tpos += n
        elif op == 'G':
            out.append(('frameshift', qpos, tpos)); tpos += n; qpos += 1
        elif op == 'N': tpos += n
        elif op in 'UV': tpos += n; qpos += 1
    qpos = qs; tpos = 0
    for tok in _CS.findall(cs):
        c0 = tok[0]
        if c0 == ':':
            n = int(tok[1:]); qpos += n; tpos += 3 * n
        elif c0 == '*':
            nts = tok[1:-1]
            if len(nts) == 3 and nts in ('taa', 'tag', 'tga'): out.append(('stop', qpos, tpos))
            qpos += 1; tpos += len(nts)
        elif c0 == '+': qpos += len(tok) - 1
        elif c0 == '-': tpos += len(tok) - 1
        elif c0 == '~': tpos += int(re.findall(r'\d+', tok)[0])
    res = []
    for kind, qp, tp in out:
        g = (ts + tp + 1) if strand == '+' else (te - tp)
        res.append((kind, qp, g))
    return res


def miniprot_full(target_fa, query_faa, extra=()):
    """Like miniprot() but also attaches exact break positions ('breaks') and raw PAF tags ('_paf')
    parsed from the ##PAF cg/cs tags that precede each GFF mRNA."""
    r = run([TOOLS + '/miniprot', '--gff', '-t', '1', '--outs=0.3', '-N', '10', *extra, target_fa, query_faa])
    pafs = []; gff_lines = []
    for line in r.stdout.splitlines():
        if line.startswith('##PAF'):
            c = line.split('\t')[1:]
            tags = {}
            for x in c[12:]:
                p = x.split(':', 2)
                if len(p) == 3: tags[p[0]] = p[2]
            pafs.append(dict(q=c[0], qs=int(c[2]), strand=c[4], ts=int(c[7]), te=int(c[8]),
                             cg=tags.get('cg', ''), cs=tags.get('cs', '')))
        elif not line.startswith('#'):
            gff_lines.append(line)
    alns = parse_miniprot_gff('\n'.join(gff_lines))
    # mRNA records are emitted in the same order as ##PAF lines: attach by order of mRNA IDs
    recs = sorted((rec for v in alns.values() for rec in v), key=lambda x: int(x['id'][2:]))
    for rec, p in zip(recs, pafs):
        if p['q'] != rec['query']: continue
        rec['breaks'] = _paf_breaks(p['qs'], p['strand'], p['ts'], p['te'], p['cg'], p['cs'])
        rec['_paf'] = p
    for v in alns.values():
        for rec in v: rec.setdefault('breaks', [])
    return alns
