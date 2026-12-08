#!/usr/bin/env python3
"""B-rev6-6 calibration only (James-approved single HCC job set): control k-mers for the per-line effective coverage.

prep <run>: sample the C.B_ABS_N_CONTROL random BTx623 31-mers (same seed and code as b06_panel.design) and write the
kmer/ key files with ONLY these controls (no assays). Then the chain runs: b06 counts x108 (single-copy filter),
b06 calibrate, b_lookup lookup, b06 coverage -> kmer/line_coverage.tsv and kmer/absence_c0.json.
"""
import sys
import json
import numpy as np
import config as C
from common import require_compute, write_json
import b_absence as BAB

def prep(run):
    require_compute()
    import b_stage
    out = C.output(C.output(run) / 'kmer'); out.mkdir(parents=True, exist_ok=True)
    b_stage.guard(out / 'design_summary.json', [out / 'kmers.txt', out / 'kmers.npy', out / 'control_index.npy'])   # B-rev9-2
    ctrl = BAB.control_candidates()
    with open(out / 'kmers.txt', 'xb') as f:
        f.write(BAB.decode(ctrl))
    np.save(out / 'kmers.npy', ctrl); np.save(out / 'control_index.npy', np.arange(len(ctrl), dtype=np.int64))
    b_stage.finish(out / 'design_summary.json', json.dumps(dict(purpose='coverage calibration only (B-rev6-6)', control_kmers=int(len(ctrl)), n_assay_keys=0, kmers=int(len(ctrl)))) + '\n')
    print('controls', len(ctrl), flush=True)

if __name__ == '__main__':
    prep(sys.argv[2]) if sys.argv[1] == 'prep' else sys.exit('usage: b13_coverage_cal.py prep <run>')
