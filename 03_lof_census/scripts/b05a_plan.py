#!/usr/bin/env python3
"""B-perf-3: deterministic cost-balanced shard plan for b05 (LPT: units sorted by predicted cost, descending, ties by
unit id; each assigned to the least-loaded shard, ties by shard index). Units predicted above total/shards get a shard
of their own automatically. Predicted cost: previous run's measured seconds (timing.*.tsv) when available, else
template length x (1 + previous n_events) (meta.*.jsonl.gz), else template length.
Usage: b05a_plan.py <run> <n_shards> <out_plan.json> [previous_calls_dir ...]
"""
import glob, gzip, json, sys
from pathlib import Path
import config as C

def main(run, n, out, prev):
    T = json.load(gzip.open(Path(run) / 'templates/templates.json.gz'))['units']
    secs, nev = {}, {}
    for d in prev:
        for p in sorted(glob.glob(f'{d}/timing.*.tsv')):
            for line in list(open(p))[1:]:
                u, s = line.split('\t')[:2]; secs[u] = float(s)
        for p in sorted(glob.glob(f'{d}/meta.*.jsonl.gz')):
            for line in gzip.open(p, 'rt'):
                m = json.loads(line); nev[m['unit']] = m.get('n_events', 0)
    cost = {u['unit_id']: (secs[u['unit_id']] if u['unit_id'] in secs else u['qlen'] * (1 + nev.get(u['unit_id'], 0)) * 1e-3) for u in T}
    shards = [[] for _ in range(n)]; load = [0.0] * n
    for uid in sorted(cost, key=lambda x: (-cost[x], x)):
        k = min(range(n), key=lambda i: (load[i], i))
        shards[k].append(uid); load[k] += cost[uid]
    import b_stage, os
    if Path(out).exists():
        print('plan exists', out); return   # B-rev9-2: requeue-safe
    with open(C.output(b_stage.atomic(out)), 'w') as f:
        json.dump(dict(n_shards=n, cost_basis='previous_seconds' if secs else 'qlen_x_events', shards=[sorted(s) for s in shards], predicted_load=load), f)
    os.replace(b_stage.atomic(out), out)
    print(n, 'shards; max/median predicted load', max(load), sorted(load)[n // 2])

if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4:])
