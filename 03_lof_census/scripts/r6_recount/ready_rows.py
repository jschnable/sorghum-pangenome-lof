#!/usr/bin/env python3
"""Rolling recount (James 2026-10-27): manifest rows ready to submit now. A row is ready when its reads are available
(Ultima: always, from the HCC CRAM copy; Illumina: STAGE/<sample>/READY, written when its Globus transfer succeeded), it has
no .done for this whitelist, it is not already queued or running (squeue, job name r6_recount), and it has not been tried
before (no LOGDIR/recount_*_<row>.log; a failed row is handled by hand, not resubmitted). Prints a Slurm --array list
(e.g. 1-5,9,12) or nothing.
usage: ready_rows.py MANIFEST STAGE COUNTDIR KMERS_MD5 LOGDIR"""
import csv, os, re, subprocess, sys

man, stage, out, wl, logdir = sys.argv[1:6]
tried = {int(m.group(1)) for m in (re.fullmatch(r'recount_\d+_(\d+)\.log', f) for f in os.listdir(logdir)) if m}
queued = set()
for line in subprocess.run(['squeue', '-u', os.environ['USER'], '-h', '-n', 'r6_recount', '-o', '%K'],
                           capture_output=True, text=True, check=True).stdout.split():
    for part in re.sub(r'[\[\]]|%\d+', '', line).split(','):   # pending arrays print as "[3-7,9]%120"
        if '-' in part:
            a, b = part.split('-'); queued.update(range(int(a), int(b) + 1))
        elif part.isdigit():
            queued.add(int(part))
rows = []
for i, r in enumerate(csv.DictReader(open(man), delimiter='\t'), start=1):
    done = f"{out}/{r['sample']}.done"
    if os.path.exists(done) and wl in open(done).read():
        continue
    if r['kind'] == 'ena' and not os.path.exists(f"{stage}/{r['sample']}/READY"):
        continue
    if i not in queued and i not in tried:
        rows.append(i)
spans, s = [], None
for i, x in enumerate(rows):
    if s is None:
        s = x
    if i + 1 == len(rows) or rows[i + 1] != x + 1:
        spans.append(f'{s}-{x}' if x > s else str(s)); s = None
print(','.join(spans))
