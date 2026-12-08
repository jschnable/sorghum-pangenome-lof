#!/usr/bin/env python3
"""Step 6c v3.9: runs 06c_transcript_fallback_v3_7 with classify_v3_9 and blocks transcript override
on V39-4 disruption_threshold_only_with_rice genes (matching rice_only_model / conflicting_outgroup_alignment).

Usage: V39_STEP6_OUT=<dir> 06c_transcript_fallback_v3_9.py
"""
import importlib
import os
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cv6lib as L
import classify_v3_9 as C9

out = os.environ.get('V39_STEP6_OUT')
if not out:
    raise SystemExit('V39_STEP6_OUT must be set explicitly')
out_p = Path(out).resolve()
if any(out_p.name.startswith(p) for p in ('outputs_v3_7', 'outputs_v3_8', 'step6_v3_7', 'step6_v3_8')):
    raise SystemExit(f'Refusing to write into frozen/earlier directory: {out_p}')
if not out_p.is_dir():
    raise SystemExit(f'Step-6 dir does not exist: {out_p}')

os.environ['V37_OUT'] = str(out_p)
os.environ.setdefault('V38_STEP6_REFERENCE', L.BASE + '/work/step6_v3_7')

C6 = importlib.import_module('06c_transcript_fallback_v3_7')
C6.C = C9
assert C6.W == str(out_p), f'step-6c work path mismatch: {C6.W} vs {out_p}'

_orig_wrap = C6.lambda_wrap


def _wrap_v39(x):
    g, row = x
    res = _orig_wrap(x)
    if res[1] == 'overridden' and row['status_reason'].startswith('disruption_threshold_only_with_rice'):
        return g, 'no_evidence', 'override_blocked:disruption_threshold_only_with_rice(' + res[2] + ')', res[3], res[4], None
    return res


C6.lambda_wrap = _wrap_v39

if __name__ == '__main__':
    C6.main()
    _n = sum(1 for r in C6.L.read_tsv(f'{C6.W}/transcript_fallback{C6.T}.tsv') if r['outcome'] == 'error')
    sys.stderr.write(f'6c error outcomes: {_n}\n')
    if _n and '8' not in C6.OFF35:
        sys.exit(3)
