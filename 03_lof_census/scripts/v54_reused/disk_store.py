"""Bounded SQLite indexes and streaming writers; retained as run artifacts."""
import csv,gzip,json,sqlite3
from collections.abc import Mapping
from pathlib import Path
class Records(Mapping):
    def __init__(self,path,records,key):
        path=Path(path)
        if path.exists():raise FileExistsError(path)
        self.db=sqlite3.connect(path);self.db.execute('PRAGMA journal_mode=OFF');self.db.execute('PRAGMA temp_store=MEMORY')
        self.db.execute('CREATE TABLE records(id TEXT PRIMARY KEY,gene TEXT,data TEXT)')
        self.db.executemany('INSERT INTO records VALUES (?,?,?)',((r[key],r.get('gene',''),json.dumps(r,separators=(',',':'))) for r in records))
        self.db.execute('CREATE INDEX by_gene ON records(gene)');self.db.commit()
    def __getitem__(self,key):
        row=self.db.execute('SELECT data FROM records WHERE id=?',(key,)).fetchone()
        if row is None:raise KeyError(key)
        return json.loads(row[0])
    def __iter__(self):return (r[0] for r in self.db.execute('SELECT id FROM records ORDER BY id'))
    def __len__(self):return self.db.execute('SELECT count(*) FROM records').fetchone()[0]
    def values(self):return (json.loads(r[0]) for r in self.db.execute('SELECT data FROM records ORDER BY id'))
    def gene(self,g):return [json.loads(r[0]) for r in self.db.execute('SELECT data FROM records WHERE gene=? ORDER BY id',(g,))]
class GeneRecords:
    def __init__(self,records):self.records=records
    def __getitem__(self,g):return self.records.gene(g)
class TSVWriter:
    def __init__(self,path,fields):
        self.f=(gzip.open if str(path).endswith('.gz') else open)(path,'xt')
        self.w=csv.DictWriter(self.f,fieldnames=fields,delimiter='\t',extrasaction='ignore',lineterminator='\n');self.w.writeheader()
    def append(self,row):self.w.writerow({k:json.dumps(v,separators=(',',':')) if isinstance(v,(list,dict,tuple)) else v for k,v in row.items()})
    def close(self):self.f.close()
class JSONWriter:
    def __init__(self,path):self.f=open(path,'x');self.f.write('{');self.first=True
    def __setitem__(self,key,value):
        self.f.write(('' if self.first else ',')+json.dumps(key)+':'+json.dumps(value,separators=(',',':')));self.first=False
    def close(self):self.f.write('}\n');self.f.close()
