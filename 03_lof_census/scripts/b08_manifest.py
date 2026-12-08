#!/usr/bin/env python3
"""Write pilot/MANIFEST_sha256.txt: sha256 of every file in pilot/ and scripts/ (and logs/decisions.log, ref/)."""
import hashlib
import config as C

def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()

def main():
    root = C.ROOT
    files = []
    for sub in ('pilot', 'scripts', 'ref', 'genome', 'logs/decisions.log', 'SPEC_B_pangenomics.md', 'README.md'):
        p = root / sub
        if p.is_file():
            files.append(p)
        else:
            files += [x for x in sorted(p.rglob('*')) if x.is_file() and '__pycache__' not in x.parts and x.name != 'MANIFEST_sha256.txt' and 'kmer_index' not in x.parts]
    out = C.output(root / 'pilot/MANIFEST_sha256.txt')
    with open(out, 'w') as f:
        for p in files:
            f.write(f'{sha(p)}  ./{p.relative_to(root)}\n')
    print(len(files), 'files')

if __name__ == '__main__':
    main()
