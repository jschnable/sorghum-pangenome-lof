#!/usr/bin/env python3
"""r6 recount manifest: one row per v4 k-mer table column (916), with the read source to recount from.

Ultima: the CRAM(s) named in column_sources.tsv (original_read_source / files_counted), resolved to the md5-checked HCC copy
in SORGHUM_ULTIMA_DIR. Illumina: the ENA/SRA run accessions named in original_read_source.
Writes manifest.tsv (+ v4_reads_counted, report only), unresolved.tsv (columns needing a manual source) and, B-results-105,
ena_files.tsv (sample, run, url, md5 of every ENA FASTQ, queried once here on the login node; a run that lists no FASTQ makes
the sample unresolved). Read-only on every input.
usage: build_manifest.py OUTDIR
"""
import csv, os, re, sys, urllib.request
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[3]
if (_REPO_ROOT / 'paths.py').exists() and str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
try:
    from paths import hpc_path
except ImportError:
    _HPC = Path(os.environ.get('SORGHUM_HPC_DIR', 'hpc')).expanduser()
    hpc_path = lambda *parts: _HPC.joinpath(*parts)

COLSRC = os.environ.get('SORGHUM_KMER_COLSRC', str(hpc_path('v4_patch', 'kmers_table_v4', 'column_sources.tsv')))
ULTIMA = os.environ.get('SORGHUM_ULTIMA_DIR', str(hpc_path('sorghum_ultima')))

out = sys.argv[1]
man = list(csv.DictReader(open(f'{ULTIMA}/cram_manifest.tsv'), delimiter='\t'))
rows, bad, files = [], [], []
for r in csv.DictReader(open(COLSRC), delimiter='\t'):
    text = f"{r['original_read_source']} {r['files_counted']}"
    if r['platform'] == 'Ultima':
        rel = sorted(set(re.findall(r'(\d{6}-\d{8}_\d{4}/[^\s;,()]*\.cram)', text)))
        if not rel:   # source text names the delivery and sample but not the CRAM file
            rel = sorted({m['cram'] for m in man if m['delivery'] in text and r['sample'] in (m['accession'], m['v3_vcf_sample'], m['library_label'])})
        if not rel:   # 2025 pool label, e.g. 'Ultima 2025 AB_Pool_65 (delivery 427451)'
            rel = sorted({m['cram'] for m in man for p in re.findall(r'\b([A-Z]{2}_Pool_\d+)\b', text) if m['sequencing_id'].split('-')[1] == p and m['delivery'][:6] in text})
        if not rel:   # 2026 plate-well id, e.g. '444379-P1D04-Z0069-CATCACTGCAACGAT_fastp.fq.gz'
            rel = sorted({m['cram'] for m in man for p in re.findall(r'(444379-P\d[A-H]\d\d-Z\d+-[ACGT]+)', text) if m['cram'].endswith(p + '.cram')})
        paths = [f'{ULTIMA}/{x}' for x in rel]
        if not paths or not all(os.path.exists(p) for p in paths):
            bad.append((r['col'], r['sample'], r['platform'], 'cram_not_found', text[:300])); continue
        rows.append((r['col'], r['sample'], 'Ultima', 'cram', ';'.join(paths), r.get('reads_counted', '')))
    else:
        runs = sorted(set(re.findall(r'\b([ESD]RR\d+)\b', r['original_read_source'])))
        if not runs and re.search(r'PRJEB\d+', text):   # project named without runs (PI576385): every run of that sample alias
            prj = re.search(r'PRJEB\d+', text).group(0)
            rep = urllib.request.urlopen(f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={prj}&result=read_run'
                                         f'&fields=run_accession,sample_alias&format=tsv').read().decode().splitlines()[1:]
            runs = sorted(x.split('\t')[0] for x in rep if x.split('\t')[1] == r['sample'])
        if not runs:
            bad.append((r['col'], r['sample'], r['platform'], 'no_run_accessions', text[:300])); continue
        fl, empty = [], []
        for run in runs:   # B-results-105: every run must list its FASTQ files (an empty fastq_ftp would undercount the line)
            rep = urllib.request.urlopen(f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={run}&result=read_run'
                                         f'&fields=fastq_ftp,fastq_md5&format=tsv').read().decode().splitlines()[1:]
            got = []
            for x in rep:
                c = x.split('\t')
                if len(c) >= 3 and c[1]:
                    got += [(run, u, m) for u, m in zip(c[1].split(';'), c[2].split(';'))]
            empty += [] if got else [run]; fl += got
        if empty:
            bad.append((r['col'], r['sample'], r['platform'], 'run_without_fastq:' + ','.join(empty), text[:300])); continue
        files += [(r['sample'], *x) for x in fl]
        rows.append((r['col'], r['sample'], 'Illumina', 'ena', ';'.join(runs), r.get('reads_counted', '')))
os.makedirs(out, exist_ok=True)
with open(f'{out}/manifest.tsv', 'w') as f:
    f.write('col\tsample\tplatform\tkind\tsources\tv4_reads_counted\n')
    for x in rows:
        f.write('\t'.join(x) + '\n')
with open(f'{out}/ena_files.tsv', 'w') as f:
    f.write('sample\trun\turl\tmd5\n')
    for x in files:
        f.write('\t'.join(x) + '\n')
with open(f'{out}/unresolved.tsv', 'w') as f:
    f.write('col\tsample\tplatform\treason\tsource_text\n')
    for x in bad:
        f.write('\t'.join(x) + '\n')
print(len(rows), 'resolved;', len(bad), 'unresolved')
