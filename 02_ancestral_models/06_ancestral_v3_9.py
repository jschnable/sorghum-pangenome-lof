#!/usr/bin/env python3
"""Step 6 v3.9: runs 06_ancestral_v3_7 with classify_v3_9 (V39-1, V39-2, V39-4 Rice Option 1).

Usage: V39_STEP6_OUT=<dir> 06_ancestral_v3_9.py [gene_list_file]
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
out_p.mkdir(parents=True, exist_ok=True)

os.environ.setdefault('CV6_STEP5_OUT', L.BASE + '/work/step5_v3_8')
os.environ['V37_OUT'] = str(out_p)

S6 = importlib.import_module('06_ancestral_v3_7')
S6.C = C9
assert S6.OUT == str(out_p), f'step-6 output path mismatch: {S6.OUT} vs {out_p}'

if __name__ == '__main__':
    S6.main()
