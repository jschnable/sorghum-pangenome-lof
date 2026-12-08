"""B-rev9-2: idempotent stages for Slurm requeue (guest preemption).

guard(marker, outputs): if the stage's completion marker exists the task already finished -> exit 0 (a requeued task
never fails on an 'exists' check). Otherwise any of this stage's own outputs left by an interrupted attempt are removed
(only the listed paths, which only this stage writes), and the stage runs from scratch.
finish(marker, text): the marker is written last, atomically (.part then rename).
"""
import os
import shutil
import sys
from pathlib import Path

def guard(marker, outputs=()):
    marker = Path(marker)
    if marker.exists() and str(marker).endswith('.gz') and not gz_ok(marker):
        marker.unlink()   # B-rev10: a truncated gzip marker is not a completed stage
    if marker.exists():
        print('stage already complete:', marker, flush=True)
        sys.exit(0)
    for p in outputs:
        p = Path(p)
        if p.is_dir():
            shutil.rmtree(p)
        elif p.exists():
            p.unlink()

def gz_ok(p):
    import gzip, zlib
    try:
        with gzip.open(p, 'rb') as f:
            while f.read(1 << 22):
                pass
        return True
    except (OSError, EOFError, zlib.error):
        return False

def finish(marker, text='done\n'):
    marker = Path(marker); tmp = marker.with_name(marker.name + '.part')
    tmp.write_text(text); os.replace(tmp, marker)

def atomic(path):
    """Context-free helper: the .part path to write before os.replace(part, path)."""
    path = Path(path)
    return path.with_name(path.name + '.part')
