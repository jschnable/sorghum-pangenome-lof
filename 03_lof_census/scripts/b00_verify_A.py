#!/usr/bin/env python3
"""Verify every file listed in a Workflow A release's MANIFEST_sha256.txt.

Report a difference from the legacy v3.7 manifest hash as a provenance note.
Usage: b00_verify_A.py [--full] [--root DIR]
"""
import argparse
import hashlib
import re
import sys
from pathlib import Path
import config as C

def sha(path, block=1 << 20):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(block), b''):
            h.update(chunk)
    return h.hexdigest()

def verify(root=C.A_LOCAL, full=False):
    root = Path(root).resolve()
    manifest = root / 'MANIFEST_sha256.txt'
    got = sha(manifest)
    if got != C.A_MANIFEST_SHA256:
        print(f'NOTE: Workflow A manifest {got} differs from legacy v3.7 ({C.A_MANIFEST_SHA256})', file=sys.stderr)
    entries = {}
    with manifest.open() as f:
        for lineno, line in enumerate(f, 1):
            if not line.strip():
                continue
            match = re.fullmatch(r'([0-9a-fA-F]{64})[ \t]+\*?(.+)', line.rstrip('\n'))
            if match is None:
                raise SystemExit(f'Malformed Workflow A manifest entry at {manifest}:{lineno}')
            checksum, name = match.groups()
            rel = Path(name)
            path = (root / rel).resolve()
            if rel.is_absolute() or not path.is_relative_to(root) or rel in entries:
                raise SystemExit(f'Invalid or duplicate Workflow A manifest path at {manifest}:{lineno}: {name!r}')
            entries[rel] = (path, checksum.lower())
    if not entries:
        raise SystemExit(f'Empty Workflow A manifest: {manifest}')
    bad = 0
    for rel, (path, checksum) in entries.items():
        if not path.is_file() or sha(path) != checksum:
            bad += 1
            print('MISMATCH', rel, file=sys.stderr)
    if bad:
        raise SystemExit(f'{bad}/{len(entries)} Workflow A files do not match the manifest')
    return dict(manifest_sha256=got, files_checked=len(entries), mismatches=bad)

if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('--full', action='store_true', help='compatibility flag (verification is always full)'); p.add_argument('--root', default=str(C.A_LOCAL))
    a = p.parse_args()
    print(verify(a.root, a.full))
