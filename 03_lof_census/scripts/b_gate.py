#!/usr/bin/env python3
"""B-rev9-5 / B-rev10 (James): per-stage gate with automatic retry.

submit (login node or a job): submit one stage (array or single job) and its gate job; prints "<stage job> <gate job>".
  The next stage depends on the GATE with afterok, so it starts only when every task of this stage has COMPLETED (in
  the original run or a retry). Re-submission reuses existing stage jobs: if the stage was already submitted (its spec
  exists and its gate has not failed) the existing ids are printed and nothing is submitted again.
    b_gate.py submit --run R --stage S [--array 1-N] [--dep DEP] [--corr-of STAGE] [--sbatch-opt K=V ...] -- script args...
  --corr-of STAGE: task i depends on task i of STAGE (aftercorr); STAGE's gate re-chains task i when it retries STAGE's task i.
  Every stage and retry is submitted with --kill-on-invalid-dep=yes and absolute script and log paths.
gate (a job after the stage, afterany): polls sacct (C.GATE_POLL_S) for the latest job of every task until all ended.
  Preemption and node failure are left to Slurm's --requeue (one mechanism, no double runs): REQUEUED / PENDING /
  RUNNING are waited for. TIMEOUT -> resubmit that task with 2x the time limit; OUT_OF_MEMORY -> 2x the memory; at most
  C.GATE_RETRIES retries per task (re-chains do not count). A retry carries only dependencies on jobs that are still
  active (a retried task of a --corr-of stage keeps afterok on the current job of its upstream task and on any
  still-active upstream gate). Every retry is recorded in <run>/gate/<S>.tasks.json BEFORE it is submitted (unique job
  name, recovered after a requeue of the gate) and appended to <run>/retries.tsv. sacct / sbatch / scancel calls are
  retried (C.GATE_CMD_TRIES); a persistent error, an exhausted or non-retryable task, or any exception writes
  <run>/TIMEOUTS_<S>.txt, cancels the dependents (stages whose dependency names this gate, and --corr-of stages), and
  exits 1. All COMPLETED -> <run>/stage_ok_<S>.txt, exit 0. Task files are written atomically under a lock.
"""
import argparse
import contextlib
import fcntl
import json
import os
import re
import subprocess
import sys
import time
import traceback
from pathlib import Path
import config as C

B = str(C.REMOTE_ROOT)
FINAL_OK = 'COMPLETED'
RETRY_STATES = ('TIMEOUT', 'OUT_OF_MEMORY')            # B-rev10: preemption / node failure handled by --requeue
ACTIVE = ('PENDING', 'RUNNING', 'REQUEUED', 'REQUEUE_HOLD', 'REQUEUE_FED', 'RESIZING', 'SUSPENDED', 'CONFIGURING', 'COMPLETING', 'STAGE_OUT', 'SIGNALING')

class GateError(Exception):
    pass

def sh(cmd, tries=None):
    tries = tries or C.GATE_CMD_TRIES; err = ''
    for k in range(tries):
        p = subprocess.run(cmd, capture_output=True, text=True)
        if p.returncode == 0:
            return p.stdout.strip()
        err = p.stderr.strip(); time.sleep(min(60, 10 * (k + 1)))
    raise GateError(f'command failed {tries}x: {" ".join(cmd)[:300]}: {err[:500]}')

def gate_dir(run):
    d = Path(run) / 'gate'; d.mkdir(parents=True, exist_ok=True); return d

@contextlib.contextmanager
def locked(run):
    with open(gate_dir(run) / '.lock', 'a') as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(f, fcntl.LOCK_UN)

def load(p):
    return json.loads(Path(p).read_text())

def save(p, obj):
    tmp = Path(str(p) + '.part'); tmp.write_text(json.dumps(obj, indent=1)); os.replace(tmp, p)

def spec_path(run, stage):
    return gate_dir(run) / f'{stage}.spec.json'

def tasks_path(run, stage):
    return gate_dir(run) / f'{stage}.tasks.json'

def opts_list(spec, time_=None, mem=None):
    o = dict(spec['opts'])
    if time_:
        o['time'] = time_
    if mem:
        o['mem'] = mem
    return [f'--{k}={v}' for k, v in sorted(o.items())] + ['--kill-on-invalid-dep=yes']

def parse_time(t):
    d = 0
    if '-' in t:
        d, t = t.split('-', 1); d = int(d)
        parts = [int(x) for x in t.split(':')] + [0, 0]
        h, m, s_ = parts[0], parts[1], parts[2]
    else:
        parts = [int(x) for x in t.split(':')]
        while len(parts) < 3:
            parts.insert(0, 0)
        h, m, s_ = parts[-3], parts[-2], parts[-1]
    return d * 86400 + h * 3600 + m * 60 + s_

def double_time(t):
    sec = 2 * parse_time(t)
    return f'{sec // 3600}:{sec % 3600 // 60:02d}:{sec % 60:02d}'

def double_mem(m):
    v, u = re.match(r'([\d.]+)\s*([KMGT]?)', m.upper()).groups()
    mb = float(v) * {'K': 1 / 1024, 'M': 1, 'G': 1024, 'T': 1024 * 1024, '': 1}[u]
    return f'{int(round(2 * mb))}M'

def expand(jid):
    """sacct JobID -> list of task ids it covers: '123', '123_4', '123_[5]', '123_[1-3,7]'."""
    m = re.match(r'^(\d+)_\[([^\]]+)\]$', jid)
    if not m:
        return [jid]
    base, spec = m.groups(); out = []
    for part in spec.split('%')[0].split(','):
        if '-' in part:
            a, b = part.split('-'); out += [f'{base}_{i}' for i in range(int(a), int(b) + 1)]
        else:
            out.append(f'{base}_{part}')
    return out

def states(job_ids):
    base = sorted({j.split('_')[0] for j in job_ids if j})
    out = {}
    if base:
        for line in sh(['sacct', '-n', '-P', '-X', '-o', 'JobID,State', '-j', ','.join(base)]).splitlines():
            jid, st = line.split('|')[:2]
            for j in expand(jid):
                out[j] = st.split()[0]
    return {j: out.get(j, 'PENDING') for j in job_ids}

def clean_dep(dep, corr_job=None):
    """Keep only dependency clauses on jobs that are still active; aftercorr becomes afterok on corr_job when active."""
    if not dep:
        return None
    keep = []
    for clause in dep.split(','):
        kind, *ids = clause.split(':')
        if kind == 'aftercorr':
            # the per-task upstream job (e.g. a miniprot retry just submitted): keep afterok on it unless it already completed
            if corr_job and states([corr_job])[corr_job] != FINAL_OK:
                keep.append('afterok:' + corr_job)
            continue
        ids = [i for i in ids if i]
        if not ids:
            continue
        st = states(ids)
        bad = [i for i in ids if st[i] not in ACTIVE and st[i] != FINAL_OK]
        if bad and kind == 'afterok':
            raise GateError(f'dependency {kind}:{bad} ended {[st[i] for i in bad]}; the task cannot run')
        live = [i for i in ids if st[i] in ACTIVE]
        if live:
            keep.append(kind + ':' + ':'.join(live))
    return ','.join(keep) or None

def submit_task(spec, task, time_, mem, dep, name):
    o = opts_list(spec, time_, mem) + [f'--job-name={name}']
    if spec.get('array'):
        o.append(f'--array={task}')
    if dep:
        o.append(f'--dependency={dep}')
    jid = sh(['sbatch', '--parsable'] + o + [spec['script']] + list(spec['args'])).split(';')[0]
    return f'{jid}_{task}' if spec.get('array') else jid

def find_by_name(name, task, array):
    out = sh(['sacct', '-n', '-P', '-X', '-o', 'JobID', f'--name={name}', '-S', 'now-7days'])
    for line in out.splitlines():
        j = line.strip()
        if j:
            jb = j.split('_')[0]
            return f'{jb}_{task}' if array else jb
    return None

def cmd_submit(a):
    run = Path(a.run).resolve(); sp = spec_path(run, a.stage)
    if sp.exists():
        old = load(sp)
        if (run / f'TIMEOUTS_{a.stage}.txt').exists():
            sys.exit(f'stage {a.stage} has TIMEOUTS_{a.stage}.txt: not resubmitting (fix and clear it first)')
        print(f"{old['stage_job']} {old['gate_job']}"); return   # B-rev10: re-submission reuses the existing stage jobs
    opts = dict(x.split('=', 1) for x in a.sbatch_opt)
    opts['output'] = os.path.join(B, opts.get('output', f'logs/{a.stage}_%A_%a.out' if a.array else f'logs/{a.stage}_%j.out'))
    opts.setdefault('job-name', f'b6_{a.stage}')
    script = a.cmd[0] if os.path.isabs(a.cmd[0]) else os.path.join(B, a.cmd[0])   # B-rev10: absolute script path
    spec = dict(stage=a.stage, script=script, args=a.cmd[1:], opts=opts, array=a.array, corr_of=a.corr_of, dep=a.dep)
    o = opts_list(spec)
    if a.array:
        o.append(f'--array={a.array}')
    if a.dep:
        o.append(f'--dependency={a.dep}')
    jid = sh(['sbatch', '--parsable'] + o + [script] + list(spec['args'])).split(';')[0]
    if a.array:
        lo, hi = [int(x) for x in a.array.split('-')]
        tasks = {str(i): [dict(job=f'{jid}_{i}', time=opts.get('time'), mem=opts.get('mem'), kind='original')] for i in range(lo, hi + 1)}
    else:
        tasks = {'0': [dict(job=jid, time=opts.get('time'), mem=opts.get('mem'), kind='original')]}
    with locked(run):
        save(tasks_path(run, a.stage), tasks)
    gate = sh(['sbatch', '--parsable', f'--partition={C.GATE_PARTITIONS}', '--requeue', f'--mem={C.GATE_MEM}', f'--time={C.GATE_TIME}',
               '--cpus-per-task=1', f'--dependency=afterany:{jid}', f'--job-name=gate_{a.stage}', f'--output={run}/gate/gate_{a.stage}_%j.out',
               '--wrap', f'cd {B}/scripts && module load python/3.12 && python3 b_gate.py gate --run {run} --stage {a.stage}']).split(';')[0]
    spec.update(stage_job=jid, gate_job=gate)
    save(sp, spec)
    print(f'{jid} {gate}')

def log_retry(run, stage, task, old, st, new, t, m):
    p = Path(run) / 'retries.tsv'
    with locked(run):
        new_file = not p.exists()
        with open(p, 'a') as f:
            if new_file:
                f.write('time\tstage\ttask\tfailed_job\tstate\tnew_job\ttime_limit\tmem\n')
            f.write(f'{time.strftime("%Y-%m-%d %H:%M:%S")}\t{stage}\t{task}\t{old}\t{st}\t{new}\t{t}\t{m}\n')

def all_specs(run):
    return [load(p) for p in sorted(gate_dir(run).glob('*.spec.json'))]

def dependents(run, spec):
    g = spec.get('gate_job', '')
    return [s for s in all_specs(run) if s['stage'] != spec['stage'] and (s.get('corr_of') == spec['stage'] or (g and g in (s.get('dep') or '')))]

def cancel_dependents(run, spec):
    for d in dependents(run, spec):
        try:
            dt = load(tasks_path(run, d['stage']))
            ids = [h[-1]['job'] for h in dt.values() if h[-1].get('job')]
            if ids:
                sh(['scancel'] + ids, tries=2)
        except Exception:
            pass

def fail(run, spec, lines):
    with open(Path(run) / f'TIMEOUTS_{spec["stage"]}.txt', 'w') as f:
        f.write('stage\ttask\thistory(job:state:time:mem) or error\n')
        for x in lines:
            f.write(x + '\n')
    cancel_dependents(run, spec)
    print(f'STAGE {spec["stage"]} FAILED; see TIMEOUTS_{spec["stage"]}.txt', file=sys.stderr)
    sys.exit(1)

def cmd_gate(a):
    run = Path(a.run); spec = load(spec_path(run, a.stage))
    while True:
        with locked(run):
            tasks = load(tasks_path(run, a.stage))
        # recover a retry that was recorded but whose submission was interrupted (gate requeued)
        for t, h in tasks.items():
            if h[-1].get('job') is None:
                j = find_by_name(h[-1]['name'], t, spec.get('array'))
                with locked(run):
                    cur = load(tasks_path(run, a.stage))
                    cur[t][-1]['job'] = j or submit_task(spec, t, cur[t][-1]['time'], cur[t][-1]['mem'], cur[t][-1].get('dep'), cur[t][-1]['name'])
                    save(tasks_path(run, a.stage), cur)
                tasks = cur
        latest = {t: h[-1]['job'] for t, h in tasks.items()}
        st = states(list(latest.values()))
        if any(st[j] in ACTIVE for j in latest.values()):
            time.sleep(C.GATE_POLL_S); continue
        changed = False
        for t in sorted(tasks, key=int):
            h = tasks[t]; s = st[h[-1]['job']]; h[-1]['state'] = s
            nret = sum(1 for x in h if x.get('kind') == 'retry')
            if s == FINAL_OK or s not in RETRY_STATES or nret >= C.GATE_RETRIES:
                continue
            tl, mem = h[-1]['time'], h[-1]['mem']
            if s == 'TIMEOUT' and tl:
                tl = double_time(tl)
            if s == 'OUT_OF_MEMORY' and mem:
                mem = double_mem(mem)
            corr_job = None
            if spec.get('corr_of'):
                ct = load(tasks_path(run, spec['corr_of']))
                corr_job = ct[t][-1]['job']
            dep = clean_dep(spec.get('dep'), corr_job)
            name = f'r{a.stage}_{t}_{nret + 1}_{os.getpid()}'
            entry = dict(job=None, name=name, time=tl, mem=mem, dep=dep, kind='retry')
            with locked(run):   # recorded BEFORE submission (a requeued gate recovers it by name)
                cur = load(tasks_path(run, a.stage)); cur[t][-1]['state'] = s; cur[t].append(entry); save(tasks_path(run, a.stage), cur)
            new = submit_task(spec, t, tl, mem, dep, name)
            with locked(run):
                cur = load(tasks_path(run, a.stage)); cur[t][-1]['job'] = new; save(tasks_path(run, a.stage), cur)
            tasks = cur; changed = True
            log_retry(run, a.stage, t, h[-1]['job'], s, new, tl, mem)
            for d in [x for x in all_specs(run) if x.get('corr_of') == a.stage]:   # re-chain task t of the per-task dependent
                with locked(run):
                    dt = load(tasks_path(run, d['stage'])); old = dt[t][-1]['job']
                    ddep = clean_dep(d.get('dep'), new)   # B-rev10: replace only the aftercorr clause; keep the still-active afterok (db gate)
                    dn = f'c{d["stage"]}_{t}_{len(dt[t])}_{os.getpid()}'
                    dt[t].append(dict(job=None, name=dn, time=dt[t][-1]['time'], mem=dt[t][-1]['mem'], dep=ddep, kind='rechain', rechained_after=new))
                    save(tasks_path(run, d['stage']), dt)
                repl = submit_task(d, t, dt[t][-1]['time'], dt[t][-1]['mem'], ddep, dn)
                with locked(run):
                    dt = load(tasks_path(run, d['stage'])); dt[t][-1]['job'] = repl; save(tasks_path(run, d['stage']), dt)
                sh(['scancel', old], tries=2)
                log_retry(run, d['stage'], t, old, f'rechained_after_{a.stage}_retry', repl, dt[t][-1]['time'], dt[t][-1]['mem'])
        with locked(run):
            cur = load(tasks_path(run, a.stage))
            for t in cur:
                if cur[t][-1].get('job') == tasks[t][-1].get('job'):
                    cur[t][-1]['state'] = tasks[t][-1].get('state', cur[t][-1].get('state'))
            save(tasks_path(run, a.stage), cur)
        if changed:
            continue
        bad = {t: h for t, h in tasks.items() if h[-1].get('state') != FINAL_OK}
        if bad:
            fail(run, spec, [f'{a.stage}\t{t}\t' + ' '.join(f"{x['job']}:{x.get('state', '?')}:{x['time']}:{x['mem']}" for x in h)
                             for t, h in sorted(bad.items(), key=lambda kv: int(kv[0]))])
        n = len(tasks); r = sum(1 for h in tasks.values() for x in h if x.get('kind') == 'retry')
        (run / f'stage_ok_{a.stage}.txt').write_text(f'stage\t{a.stage}\ttasks_completed\t{n}\tretries\t{r}\n')
        print(f'stage {a.stage}: {n} tasks COMPLETED ({r} retries)')
        return

if __name__ == '__main__':
    p = argparse.ArgumentParser(); sub = p.add_subparsers(dest='mode', required=True)
    s = sub.add_parser('submit'); s.add_argument('--run', required=True); s.add_argument('--stage', required=True); s.add_argument('--array')
    s.add_argument('--dep'); s.add_argument('--corr-of'); s.add_argument('--sbatch-opt', action='append', default=[]); s.add_argument('cmd', nargs=argparse.REMAINDER)
    g = sub.add_parser('gate'); g.add_argument('--run', required=True); g.add_argument('--stage', required=True)
    a = p.parse_args()
    if a.mode == 'submit':
        if a.cmd and a.cmd[0] == '--':
            a.cmd = a.cmd[1:]
        cmd_submit(a)
    else:
        try:
            cmd_gate(a)
        except SystemExit:
            raise
        except Exception as e:   # B-rev10: never a silent hang
            spec = load(spec_path(Path(a.run), a.stage))
            fail(a.run, spec, [f'{a.stage}\tERROR\t{type(e).__name__}: {e}'.replace('\n', ' ')] + [l.replace('\t', ' ') for l in traceback.format_exc().splitlines()[-6:]])
