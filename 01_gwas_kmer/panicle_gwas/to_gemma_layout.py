"""Export PANICLE results with the 12 GEMMA columns, in order.

chr rs ps n_miss allele1 allele0 af beta se logl_H1 l_mle p_lrt
allele1 is ALT and allele0 is REF. af is the v4 VCF INFO/AF for that ALT,
from the full 916-line panel's called genotypes. Trait subsets and PANICLE's
major-allele imputation can change frequency and can flip the minor allele
near 0.5. beta is PANICLE's effect per ALT copy. p_lrt is PANICLE MLM_P
(exact LRT on refined hits, Wald elsewhere). n_miss, se, logl_H1 and l_mle
are placeholders.
"""
import argparse
import gzip
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from paths import VCF_916, data_path

KEY = ['CHROM', 'POS', 'REF', 'ALT']


def vcf_frequencies(vcf):
    # Split the Number=A array alongside ALT, preserving the GWAS allele key.
    with tempfile.TemporaryFile(mode='w+t') as query:
        subprocess.run(
            ['bcftools', 'query', '-f', r'%CHROM\t%POS\t%REF\t%ALT\t%INFO/AF\n', str(vcf)],
            stdout=query, check=True,
        )
        query.seek(0)
        parts = []
        for chunk in pd.read_csv(query, sep='\t', names=KEY + ['af'], dtype={'CHROM': str, 'af': str},
                                 keep_default_na=False, chunksize=300_000):
            split = chunk.ALT.str.contains(',', regex=False)
            biallelic = chunk.loc[~split].copy()
            multi = chunk.loc[split].copy()
            multi['ALT'] = multi.ALT.str.split(',')
            multi['af'] = multi.af.str.split(',')
            multi = multi.explode(['ALT', 'af'])
            part = pd.concat([biallelic, multi])
            part['af'] = pd.to_numeric(part.af.replace('.', float('nan')))
            parts.append(part)
    return pd.concat(parts, ignore_index=True).set_index(KEY, verify_integrity=True).af


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--vcf', type=Path, default=VCF_916)
    parser.add_argument('--gwas-dir', type=Path, default=data_path('gwas_panicle_lab_v24_20261114'))
    args = parser.parse_args()
    frequencies = vcf_frequencies(args.vcf)
    output = args.gwas_dir / 'gemma_layout'
    output.mkdir(parents=True, exist_ok=True)
    for source in sorted((args.gwas_dir / 'results').glob('GWAS_*_all_results.csv')):
        trait = source.name.removeprefix('GWAS_').removesuffix('_all_results.csv')
        target = output / f'{trait}.assoc.txt.gz'
        count = 0
        with tempfile.NamedTemporaryFile(dir=output, suffix='.txt.gz', delete=False) as tmp:
            staged = Path(tmp.name)
        try:
            # Read probabilities as strings to preserve their original precision.
            with gzip.open(staged, 'wt', compresslevel=3) as stream:
                for d in pd.read_csv(source, usecols=KEY + ['SNP', 'MLM_P', 'MLM_Effect'],
                                     dtype={'CHROM': str, 'MLM_P': str, 'MLM_Effect': str},
                                     keep_default_na=False, chunksize=250_000):
                    af = frequencies.reindex(pd.MultiIndex.from_frame(d[KEY])).to_numpy()
                    if not np.isfinite(af).all() or not ((af >= 0) & (af <= 1)).all():
                        raise ValueError(f'Missing or invalid VCF AF for {d.loc[~np.isfinite(af), "SNP"].head().tolist()}')
                    frame = pd.DataFrame({
                        'chr': d.CHROM, 'rs': d.SNP, 'ps': d.POS, 'n_miss': 'NA',
                        'allele1': d.ALT, 'allele0': d.REF, 'af': af, 'beta': d.MLM_Effect,
                        'se': 'NA', 'logl_H1': 'NA', 'l_mle': 'NA', 'p_lrt': d.MLM_P,
                    })
                    frame.to_csv(stream, sep='\t', index=False, header=count == 0, float_format='%.8g')
                    count += len(frame)
            staged.chmod(0o664)
            staged.replace(target)
        finally:
            staged.unlink(missing_ok=True)
        print(trait, count, flush=True)


if __name__ == '__main__':
    main()
