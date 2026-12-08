#!/usr/bin/env python3
"""B-rev3-11: fixed DIAMOND database of the BTx623 v5.1 primary proteome only (ref/btx623_primary.faa); template proteins
are searched per unit (b04 absence_check). Logs the exact DIAMOND version."""
import subprocess, sys
import config as C
import lofcore as L
import b_stage
run = C.output(sys.argv[1]); out = run / 'absence'; out.mkdir(exist_ok=True)
fa = out / 'btx623_primary.faa'
b_stage.guard(out / 'diamond_version.txt', [fa, out / 'btx623_primary.dmnd', out / 'makedb.stderr'])   # B-rev9-2
with open(fa, 'x') as f:
    for k, v in L.readfa(str(C.ROOT / 'ref/btx623_primary.faa')).items():
        f.write(f'>{k}\n{v.rstrip("*")}\n')
with open(out / 'makedb.stderr', 'w') as err:
    subprocess.run(['diamond', 'makedb', '--in', str(fa), '-d', str(out / 'btx623_primary')], check=True, stderr=err)
v = subprocess.run(['diamond', 'version'], check=True, capture_output=True, text=True).stdout.strip()
b_stage.finish(out / 'diamond_version.txt', v + '\n')
print(v)
