"""Small, deterministic I/O helpers. Existing run outputs are never overwritten."""
import csv
import gzip
import hashlib
import json
import os
import sys
from pathlib import Path
import config as C
sys.path.insert(0, str(C.ROOT / 'vendor'))

def read_json(path):
    with open(path) as f:
        return json.load(f)

def write_json(path, obj):
    path = C.output(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, 'x') as f:
        json.dump(obj, f, sort_keys=True, indent=2)
        f.write('\n')

def read_tsv(path):
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path, 'rt') as f:
        yield from csv.DictReader(f, delimiter='\t')

def write_tsv(path, rows, fields):
    path = C.output(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path, 'xt') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', extrasaction='ignore', lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k: (json.dumps(v, separators=(',', ':')) if isinstance(v, (dict, list, tuple)) else v) for k, v in r.items()})

def jsonlines(path):
    with gzip.open(path, 'rt') as f:
        for line in f:
            yield json.loads(line)

def stable_id(prefix, value):
    return prefix + hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()[:20]

def require_compute():
    if C.ROOT == C.REMOTE_ROOT and not os.environ.get('SLURM_JOB_ID'):
        raise RuntimeError('Compute stages require sbatch/srun --partition=schnablelab,batch,guest')

def complete(run, stage, outputs):
    write_json(Path(run) / ('done.' + stage + '.json'), {'stage': stage, 'outputs': [str(x) for x in outputs]})

def norm_name(s):
    return ''.join(c for c in s.upper() if c.isalnum())
