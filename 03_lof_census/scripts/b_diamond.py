"""Shared DIAMOND blastx scoring for the absence check (B-rev3-4/11) and the tandem reciprocal-best-hit step (B-rev3-14).

Parameters are fixed (B-rev3-11): --frameshift 15 --sensitive --max-hsps 1 -k 0 --evalue 1000 --dbsize C.B_DIAMOND_DBSIZE.
Two databases: the fixed BTx623 v5.1 primary proteome (run/absence/btx623_primary.dmnd) and a one-protein database of
the unit's template, so a unit's scores never depend on the rest of the run. Score = best single-HSP bitscore per subject.
B-perf-2: DIAMOND runs with C.B_DIAMOND_THREADS threads and results are cached per query region in
run/absence/cache/<assembly>.jsonl, keyed by sha256(region) + database identity (sha256 of the proteome FASTA or of the
template protein) + DIAMOND version + parameter string. stderr is kept in run/absence/logs/.
"""
import hashlib
import json
import os
import subprocess
import tempfile
import config as C

PARAMS = ['--frameshift', '15', '--sensitive', '--max-hsps', '1', '-k', '0', '--evalue', '1000', '--dbsize', str(C.B_DIAMOND_DBSIZE)]
OUTFMT = ['--outfmt', '6', 'qseqid', 'sseqid', 'bitscore', 'evalue']

def sha(x):
    return hashlib.sha256(x.encode() if isinstance(x, str) else x).hexdigest()

class Scorer:
    def __init__(self, run, asm, tmp):
        self.run, self.asm, self.tmp = run, asm, tmp
        self.version = (run / 'absence/diamond_version.txt').read_text().strip()
        self.btx_db = str(run / 'absence/btx623_primary.dmnd')
        self.btx_tag = 'btx623:' + sha((run / 'absence/btx623_primary.faa').read_bytes())
        self.ptag = sha(' '.join(PARAMS + OUTFMT) + '|' + self.version)
        self.logd = C.output(run / 'absence/logs'); self.logd.mkdir(parents=True, exist_ok=True)
        cd = C.output(run / 'absence/cache'); cd.mkdir(parents=True, exist_ok=True)
        self.cache_path = cd / f'{asm}.jsonl'
        self.cache = {}
        if self.cache_path.exists():
            for line in open(self.cache_path):
                k, v = json.loads(line); self.cache[k] = v
        self.calls = 0; self.hits = 0

    def _run(self, db, items, tag):
        """items: list of (key, seq). Runs DIAMOND only for keys not in the cache."""
        todo = [(k, s) for k, s in items if k not in self.cache]
        self.hits += len(items) - len(todo)
        if not todo:
            return
        self.calls += 1
        with tempfile.TemporaryDirectory(dir=self.tmp) as d:
            q = os.path.join(d, 'q.fa'); o = os.path.join(d, 'o.tsv')
            with open(q, 'w') as f:
                for i, (k, s) in enumerate(todo):
                    f.write(f'>{i}\n{s}\n')
            with open(self.logd / f'{self.asm}.{tag}.stderr', 'a') as err:
                subprocess.run(['diamond', 'blastx', '-d', db, '-q', q, '-o', o, '-p', str(C.B_DIAMOND_THREADS)] + PARAMS + OUTFMT,
                               check=True, stdout=subprocess.DEVNULL, stderr=err)
            res = {i: {} for i in range(len(todo))}
            for line in open(o):
                qid, sid, bs, ev = line.rstrip('\n').split('\t')
                r = res[int(qid)]; bs, ev = float(bs), float(ev)
                if sid not in r or bs > r[sid][0]:
                    r[sid] = [bs, ev]
        with open(self.cache_path, 'a') as f:
            for i, (k, s) in enumerate(todo):
                self.cache[k] = res[i]
                f.write(json.dumps([k, res[i]], sort_keys=True) + '\n')

    def score(self, regions, template_id, template_protein):
        """regions: list of genomic sequences. Returns one dict per region: subject -> (bitscore, evalue);
        the unit's template appears as 'TPL|<template_id>'."""
        bkeys = [sha(s) + '|' + self.btx_tag + '|' + self.ptag for s in regions]
        ttag = 'template:' + sha(template_protein)
        tkeys = [sha(s) + '|' + ttag + '|' + self.ptag for s in regions]
        self._run(self.btx_db, list(zip(bkeys, regions)), 'btx623')
        if any(k not in self.cache for k in tkeys):
            with tempfile.TemporaryDirectory(dir=self.tmp) as d:
                tf = os.path.join(d, 't.faa')
                with open(tf, 'w') as f:
                    f.write(f'>TPL|{template_id}\n{template_protein}\n')
                with open(self.logd / f'{self.asm}.makedb.stderr', 'a') as err:
                    subprocess.run(['diamond', 'makedb', '--in', tf, '-d', os.path.join(d, 't')], check=True, stdout=subprocess.DEVNULL, stderr=err)
                self._run(os.path.join(d, 't.dmnd'), list(zip(tkeys, regions)), 'template')
        out = []
        for bk, tk in zip(bkeys, tkeys):
            r = {sid: tuple(v) for sid, v in self.cache[bk].items()}
            for sid, v in self.cache[tk].items():
                r['TPL|' + template_id] = tuple(v)
            out.append(r)
        return out

def compare(scores, template_id, own_gene, cutoff=float('inf')):   # B-rev5-13: bitscore rule only; a cutoff is only recorded
    """(template bitscore, best other bitscore, best other id): other = any BTx623 protein except own_gene (B-rev3-15)."""
    st = scores.get('TPL|' + template_id, (0.0, 1e9))
    st = st[0] if st[1] <= cutoff else 0.0
    others = [(v[0], sid) for sid, v in scores.items() if not sid.startswith('TPL|') and sid != own_gene and v[1] <= cutoff]
    so, sid = max(others, default=(0.0, ''))
    return st, so, sid
