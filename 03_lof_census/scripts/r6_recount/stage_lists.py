#!/usr/bin/env python3
"""B-results-105: staging lists for the Illumina lines (Globus). From build_manifest.py's ena_files.tsv, writes for every
sample STAGE/<sample>/md5.tsv (file name, md5, ENA url) - the list recount_line.sh reads instead of calling the ENA API -
and STAGE/globus_batch.txt (one 'ENA path -> STAGE/<sample>/<file>' line per file; the ENA path is the url without the
ftp.sra.ebi.ac.uk host, prefix it with the ENA Globus endpoint's root when submitting). Read-only on the manifest.
usage: stage_lists.py MANIFEST_DIR STAGE"""
import collections, csv, os, sys
mdir, stage = sys.argv[1], sys.argv[2]
by = collections.defaultdict(list)
for r in csv.DictReader(open(f'{mdir}/ena_files.tsv'), delimiter='\t'):
    by[r['sample']].append(r)
os.makedirs(stage, exist_ok=True)
with open(f'{stage}/globus_batch.txt', 'w') as g:
    for s, fs in sorted(by.items()):
        os.makedirs(f'{stage}/{s}', exist_ok=True)
        with open(f'{stage}/{s}/md5.tsv', 'w') as f:
            for r in fs:
                name = os.path.basename(r['url'])
                f.write(f"{name}\t{r['md5']}\t{r['url']}\n")
                g.write(f"{r['url'].split('/', 1)[1]} {stage}/{s}/{name}\n")
print(len(by), 'samples,', sum(len(v) for v in by.values()), 'files')
