#!/usr/bin/env python3
"""Read-only canonical MSB k-mer lookup with independent exact-key verification.

No reversed/LSB fallback: it can return a different biological k-mer. Calibration
is provisioned for every run and required before lookup. The existing table is
never indexed or modified in its directory.
"""
import argparse
import struct
import os
from pathlib import Path
import numpy as np
import config as C
from common import read_json, write_json, complete, require_compute, read_tsv
from kmers import encode, canonical

class ReadOnlyTable:
    """Bounded reads only; no virtual mapping of the 268-GiB source table."""
    def __init__(self,path,rows,record):
        self.handle=open(path,'rb',buffering=0);self.shape=(rows,record)
        if hasattr(os,'posix_fadvise'):os.posix_fadvise(self.handle.fileno(),0,0,os.POSIX_FADV_RANDOM)
    def __len__(self):return self.shape[0]
    def __getitem__(self,key):
        row,col=key
        if not isinstance(row,(int,np.integer)):raise TypeError('Full/strided table slices are prohibited; use bounded read_block')
        return read_block(self.handle,int(row),1,self.shape[1])[0,col]
    def close(self):self.handle.close()

def open_table(prefix):
    with open(str(prefix)+'.names') as source:names=[s.strip() for s in source if s.strip()]
    words=(len(names)+63)//64;record=words+1
    size=Path(str(prefix)+'.table').stat().st_size
    if size<16 or (size-16)%(8*record): raise ValueError('Unexpected table record size')
    t=ReadOnlyTable(str(prefix)+'.table',(size-16)//(8*record),record)
    return names,t

def exact_lookup(table,key):
    lo,hi=0,len(table)
    while lo<hi:
        mid=(lo+hi)//2
        if int(table[mid,0])<key: lo=mid+1
        else: hi=mid
    return np.array(table[lo,1:]) if lo<len(table) and int(table[lo,0])==key else None

def calibrate(run,prefix=C.KMER_FULL):
    require_compute();run=C.output(run);out=run/'kmer';out.mkdir(parents=True,exist_ok=True)
    names,t=open_table(prefix)
    if len(names)!=925: raise ValueError(f'Expected 925 panel lines, got {len(names)}')
    source=C.SOURCE/'../paper_figures/section3/tan1_tan2/data/kmer_presence.tsv'
    known=set()
    with open(source) as f:
        for line in f:
            cols=line.rstrip('\n').split('\t')
            if len(cols)>6 and cols[6]=='1' and len(cols[4])==31 and set(cols[4])<=set('ACGT'):
                known.add(canonical(cols[4]))
    tested=sorted(known)[:3000]
    found=sum(exact_lookup(t,encode(k)) is not None for k in tested)
    if len(tested)<100 or found!=len(tested): raise ValueError(f'Canonical calibration failed: {found}/{len(tested)}')
    write_json(out/'table_calibration.json',dict(rule='msb_min',known_tested=len(tested),found=found,
               table=str(prefix),table_size=Path(str(prefix)+'.table').stat().st_size,names=names,header_hex=Path(str(prefix)+'.table').open('rb').read(16).hex()))
    with open(out/'table_calibration.txt','x') as f: f.write(f'RULE msb_min\nknown_in_table {found}/{len(tested)}\n')
    complete(run,'calibrate',[out/'table_calibration.json'])
    print(f'Calibrated canonical keys: {found}/{len(tested)}',flush=True)

def read_block(handle,start,nrows,record_words):
    """Read one bounded block without retaining a mapping of the scanned table."""
    handle.seek(16+start*record_words*8)
    data=handle.read(nrows*record_words*8)
    if len(data)!=nrows*record_words*8:raise ValueError('Truncated read-only k-mer table block')
    return np.frombuffer(data,dtype='<u8').reshape(nrows,record_words)

def stride_index(table,block_size):
    index=np.empty((len(table)+block_size-1)//block_size,dtype=np.uint64)
    for b,start in enumerate(range(0,len(table),block_size)):
        index[b]=read_block(table.handle,start,1,table.shape[1])[0,0]
    return index

def lookup(run,prefix=C.KMER_FULL):
    require_compute();run=C.output(run);out=run/'kmer';cal=read_json(out/'table_calibration.json')
    if cal['rule']!='msb_min' or cal['table']!=str(prefix) or cal['table_size']!=Path(str(prefix)+'.table').stat().st_size:
        raise ValueError('Calibration/table mismatch')
    names,t=open_table(prefix);keys=np.load(out/'kmers.npy');n=len(keys);w=t.shape[1]-1
    found=np.zeros(n,dtype=bool);presence=np.zeros((n,w),dtype='<u8')
    from memory_accounting import MemoryMonitor
    monitor=MemoryMonitor(out/'lookup_cgroup_memory.json');monitor.start()
    block_size=8192;idx=stride_index(t,block_size);monitor.mark('stride_index_complete')
    blocks=np.maximum(0,np.searchsorted(idx,keys,side='right')-1)
    cuts=np.r_[0,np.flatnonzero(np.diff(blocks))+1,n]
    with open(str(prefix)+'.table','rb') as source:
        for start,end in zip(cuts[:-1],cuts[1:]):
            if start==end:continue
            b=blocks[start];qi=np.arange(start,end);lo=int(b)*block_size;hi=min(len(t),(int(b)+1)*block_size);blk=read_block(source,lo,hi-lo,t.shape[1])
            p=np.searchsorted(blk[:,0],keys[qi]);valid=p<len(blk);safe=np.minimum(p,len(blk)-1);valid &= blk[safe,0]==keys[qi]
            found[qi[valid]]=True;presence[qi[valid]]=blk[safe[valid],1:]
            if hasattr(os,'posix_fadvise'):
                os.posix_fadvise(source.fileno(),16+lo*t.shape[1]*8,(hi-lo)*t.shape[1]*8,os.POSIX_FADV_DONTNEED)
    monitor.mark('bounded_blocks_complete')
    sample=np.random.default_rng(20261024).choice(n,min(2000,n),replace=False)
    bad=[]
    for i in sample:
        expect=exact_lookup(t,int(keys[i]))
        if (expect is None)!= (not found[i]) or (expect is not None and not np.array_equal(expect,presence[i])): bad.append(int(i))
    if bad: raise ValueError(f'Exact-key crosscheck failed: {len(bad)}')
    t.close();monitor.finish()
    np.save(out/'presence_words.npy',presence);np.save(out/'found.npy',found)
    write_json(out/'table_lookup_check.json',dict(keys=n,found=int(found.sum()),tested=len(sample),mismatches=bad))
    complete(run,'lookup',[out/'presence_words.npy',out/'found.npy'])
    print(f'Lookup: {int(found.sum())}/{n}; exact-key check {len(sample)} passed',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['calibrate','lookup']);p.add_argument('run')
    a=p.parse_args();calibrate(a.run) if a.mode=='calibrate' else lookup(a.run)
