#!/usr/bin/env python3
# v5 (2026-11-14): this is ONLY the phenotype section of v4 item5_prep.py, unchanged except for inputs (Supp Data 2 v5;
# blues root = WaqarProject/ with the v2.4 NE2025 sources in traits_config.tsv). The census marker products (markers.tsv,
# genotypes.npy, lesions.npy, genes.tsv, alleles.tsv, lines.txt, scanA_genes.tsv, supported_assays.tsv) are frozen and copied
# byte-identical from v4_downstream/.../results_final/prep (md5 in results_final/frozen_v4_prep_check). Also writes one
# PANICLE phenotype file per non-L*a*b* trait (pheno_panicle/<trait>.tsv: genotype + trait, 916-panel lines) for lmm_panicle.
"""Item 5 (LoF association), v5 phenotype prep. Usage: item5_prep_pheno_v5.py --supp2 CSV --blues DIR --trait-config TSV --out DIR"""
import argparse, json, os
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument('--supp2', required=True); ap.add_argument('--blues', required=True)
ap.add_argument('--trait-config', required=True); ap.add_argument('--out', required=True)
a = ap.parse_args()
def rtsv(p, **kw): return pd.read_csv(p, sep='\t', low_memory=False, **kw)
names = [l.strip() for l in open(os.path.join(a.out, 'lines.txt')) if l.strip()]
assert len(names) == len(set(names)) == 916
QC = {}

# ---------------------------------------------------------------- phenotypes (as v4 item5_prep.py)
cfg = rtsv(a.trait_config, comment='#')
s2 = pd.read_csv(a.supp2, low_memory=False)
s2 = s2[s2['in_v4_916'].astype(str).isin(['1', '1.0', 'True', 'TRUE'])].set_index('vcf_sample_id')
assert set(s2.index) == set(names)
P = pd.DataFrame(index=names)
for _, r in cfg.iterrows():
    if r.source == 'supp2':
        v = pd.to_numeric(s2[r.column], errors='coerce')
    else:
        b = rtsv(os.path.join(a.blues, r.source)).set_index('genotype'); assert b.index.is_unique
        v = pd.to_numeric(b[r.column], errors='coerce')
    P[r.trait] = v.reindex(names)
    QC.setdefault('trait_n', {})[r.trait] = int(P[r.trait].notna().sum())
    if isinstance(r.get('check_column'), str) and r.check_column:
        c = pd.to_numeric(s2[r.check_column], errors='coerce').reindex(names); ok = P[r.trait].notna() & c.notna()
        QC.setdefault('trait_vs_gwas_model_input_r', {})[r.trait] = [float(np.corrcoef(P[r.trait][ok], c[ok])[0, 1]), int(ok.sum()), int(c.notna().sum())]
P.index.name = 'line'
P.to_csv(os.path.join(a.out, 'phenotypes.tsv'), sep='\t', na_rep='NA')
cfg.to_csv(os.path.join(a.out, 'traits.tsv'), sep='\t', index=False)
# PANICLE phenotype files for traits outside the L*a*b* GWAS file (PCs then = those of a PANICLE GWAS on that trait alone)
pd_ = os.path.join(a.out, 'pheno_panicle'); os.makedirs(pd_, exist_ok=True)
LAB6 = {f'seed_{x}_NE{y}' for x in 'Lab' for y in (2021, 2025)}
for t in P.columns:
    if t not in LAB6:
        P[[t]].dropna().rename_axis('genotype').to_csv(os.path.join(pd_, f'{t}.tsv'), sep='\t')
json.dump(QC, open(os.path.join(a.out, 'qc_prep.json'), 'w'), indent=1, default=str)
print(json.dumps(QC, indent=1, default=str))
