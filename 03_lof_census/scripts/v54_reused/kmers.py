#!/usr/bin/env python3
"""Design direct event-spanning 31-mers and scan whole assemblies for specificity."""
import argparse
import collections
from concurrent.futures import ProcessPoolExecutor
import gzip
import json
import os
from pathlib import Path
import subprocess
import numpy as np
import config as C
from common import read_json, jsonlines, write_tsv, write_json, complete, require_compute
import lofcore as L

def canonical(s): return min(s,L.rc(s))
def encode(s):
    value=0
    for c in s: value=(value<<2)|'ACGT'.index(c)
    return value

def design(run):
    require_compute();run=C.output(run);out=run/'kmer';out.mkdir(parents=True,exist_ok=True)
    from reference_tiers import merge
    merge(run)
    # Disk-backed deduplication and sorting bound RAM independently of genome size.
    import sqlite3
    from disk_store import Records
    dbpath=out/'design.sqlite'
    if dbpath.exists():raise FileExistsError(dbpath)
    db=sqlite3.connect(dbpath);db.execute('PRAGMA journal_mode=OFF');db.execute('PRAGMA cache_size=-32768');db.execute('PRAGMA temp_store=FILE')
    db.execute('CREATE TABLE raw(id TEXT,role TEXT,grp TEXT,kmer TEXT,PRIMARY KEY(id,role,grp,kmer)) WITHOUT ROWID')
    assays=Records(out/'design_assays.sqlite',(a for p in sorted((run/'events').glob('assays.*.jsonl.gz')) for a in jsonlines(p)),'assay_id')
    for path in sorted((run/'events').glob('windows.*.jsonl.gz')):
        for w in jsonlines(path):
            rows=[]
            for start in range(w['hi']-C.K+1,w['lo']+1):
                if w['lo']==w['hi'] and (start>=w['lo'] or start+C.K<=w['lo']):continue
                j=start-w['start'];seq=w['seq'][j:j+C.K]
                if j<0 or len(seq)!=C.K or set(seq)-set('ACGT'):continue
                rows.append((w['event_id'],w['role'],f"J{w['site']}:{w['lo']-start}",canonical(seq)))
            db.executemany('INSERT OR IGNORE INTO raw VALUES (?,?,?,?)',rows)
        db.commit()
    db.execute('CREATE TABLE keys(kmer TEXT PRIMARY KEY) WITHOUT ROWID')
    from disk_store import TSVWriter
    writer=TSVWriter(out/'design.tsv.gz',['event_id','role','group','kmer']);nrows=0
    for eid in assays:
        rows=list(db.execute('SELECT role,grp,kmer FROM raw WHERE id=? ORDER BY role,grp,kmer',(eid,)))
        alt={s for r,g,s in rows if r=='ALT'};ref={s for r,g,s in rows if r=='REF'};both=alt&ref
        allowed=assays[eid].get('allowed_alt_kmers');allowed=set(allowed) if allowed is not None else None
        for role,group,seq in rows:
            if seq in both or (role=='ALT' and allowed is not None and seq not in allowed):continue
            writer.append(dict(event_id=eid,role=role,group=group,kmer=seq));nrows+=1
            db.execute('INSERT OR IGNORE INTO keys VALUES (?)',(seq,))
    db.commit();writer.close();nk=db.execute('SELECT count(*) FROM keys').fetchone()[0]
    encoded=np.lib.format.open_memmap(out/'kmers.npy',mode='w+',dtype=np.uint64,shape=(nk,))
    with open(out/'kmers.txt','x') as f:
        for i,(seq,) in enumerate(db.execute('SELECT kmer FROM keys ORDER BY kmer')):f.write(seq+'\n');encoded[i]=encode(seq)
    encoded.flush();db.close()
    complete(run,'design',[out/'design.tsv.gz',out/'kmers.txt'])
    print(f'{nk} unique k-mers, {nrows} designs',flush=True)

def count_one(args):
    run,a=args;run=Path(run);out=C.output(run/'kmer'/'genome_counts'/f'{a}.bin');out.parent.mkdir(parents=True,exist_ok=True)
    if out.exists(): raise FileExistsError(out)
    f=L.keyfile().get(a)
    paths=[f] if f and Path(f).exists() else [f'{C.MCD}/chr{c}/{a}.fa' for c in C.CHROMS]
    subprocess.run([str(C.ROOT/'bin/count_kmers'),str(run/'kmer/kmers.txt'),str(out),*paths],check=True)
    print('Counted '+a,flush=True)

def counts(run,workers,index):
    require_compute();run=C.output(run);asm=read_json(run/'manifest.json')['assemblies']
    if index:
        count_one((str(run),asm[index-1]));complete(run,f'counts.{index:03d}',[run/'kmer/genome_counts'/f'{asm[index-1]}.bin']);return
    with ProcessPoolExecutor(max_workers=workers) as p:
        list(p.map(count_one,[(str(run),a) for a in asm]))
    complete(run,'counts',[run/'kmer/genome_counts'])

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['design','counts']);p.add_argument('run');p.add_argument('--workers',type=int,default=1);p.add_argument('--index',type=int)
    a=p.parse_args();design(a.run) if a.mode=='design' else counts(a.run,a.workers,a.index)
