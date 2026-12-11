#!/usr/bin/env python3
"""PCA on top 15k genes, z-scored, for each experiment and all combined."""

import os as _os
_ENV_ROOTS = {
    "SORGHUM_HPC_DIR": _os.environ.get("SORGHUM_HPC_DIR", "data/hpc"),
    "SORGHUM_PANGENOME_DIR": _os.environ.get("SORGHUM_PANGENOME_DIR", "data/Common_Data/SorghumPanGenome"),
    "SORGHUM_RNASEQ_QC_DIR": _os.environ.get("SORGHUM_RNASEQ_QC_DIR", "data/hpc/Sorghum_RNAseq_QC"),
    "SORGHUM_VCF_FILTER_DIR": _os.environ.get("SORGHUM_VCF_FILTER_DIR", "data/hpc/sorghum_vcf_filter"),
    "SORGHUM_ULTIMA_DIR": _os.environ.get("SORGHUM_ULTIMA_DIR", "data/hpc/sorghum_ultima"),
    "SORGHUM_EXPRESSION_DIR": _os.environ.get("SORGHUM_EXPRESSION_DIR", "data/Common_Data/Expression/Sorghum"),
    "SORGHUM_HPC_ROOT": _os.environ.get("SORGHUM_HPC_ROOT", "data/hpc"),
    "SORGHUM_ARCHIVE_ROOT": _os.environ.get("SORGHUM_ARCHIVE_ROOT", "data/archive"),
    "SORGHUM_KGWAS_DIR": _os.environ.get("SORGHUM_KGWAS_DIR", "data/hpc/kgwas_sorghum_merged"),
    "SORGHUM_KMER_COUNT_DIR": _os.environ.get("SORGHUM_KMER_COUNT_DIR", "data/hpc/kmer_counting"),
    "SORGHUM_CONDA_ENV": _os.environ.get("SORGHUM_CONDA_ENV", "conda_env"),
    "SORGHUM_SNP_CALLING_DIR": _os.environ.get("SORGHUM_SNP_CALLING_DIR", "data/hpc/snp_calling"),
    "SORGHUM_KGWAS_PAPER_DIR": _os.environ.get("SORGHUM_KGWAS_PAPER_DIR", "data/hpc/kgwas_paper"),
    "SORGHUM_COLLAB_HPC_ROOT": _os.environ.get("SORGHUM_COLLAB_HPC_ROOT", "data/hpc"),
    "SORGHUM_JOINTCALL_DIR": _os.environ.get("SORGHUM_JOINTCALL_DIR", "data/hpc/jointcall"),
    "CONDA_ROOT": _os.environ.get("CONDA_ROOT", "/opt/conda"),
    "SORGHUM_DATA_DIR": _os.environ.get("SORGHUM_DATA_DIR", "data"),
    "SORGHUM_COMMON_DATA_DIR": _os.environ.get("SORGHUM_COMMON_DATA_DIR", "data/Common_Data"),
    "SORGHUM_KMERQC_DIR": _os.environ.get("SORGHUM_KMERQC_DIR", "data/hpc/kmerqc"),
    "HOME": _os.environ.get("HOME", "."),
}
def _p(s: str) -> str:
    return s.format(**_ENV_ROOTS)


import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

WORKDIR = _p('/lustre{SORGHUM_RNASEQ_QC_DIR}/kallisto')

# Load data
print("Loading TPM matrix...")
tpm = pd.read_csv(f'{WORKDIR}/gene_tpm.csv.gz', index_col=0)
meta = pd.read_csv(f'{WORKDIR}/sample_metadata.tsv', sep='\t', index_col=0)

# Add tissue column for SG2023
meta['tissue'] = 'leaf'
meta.loc[meta['sample_key'].str.startswith('root_'), 'tissue'] = 'root'

# Create a group column: SG2021, SG2023_leaf, SG2023_root
meta['group'] = meta['experiment']
meta.loc[(meta['experiment'] == 'SG2023') & (meta['tissue'] == 'leaf'), 'group'] = 'SG2023_leaf'
meta.loc[(meta['experiment'] == 'SG2023') & (meta['tissue'] == 'root'), 'group'] = 'SG2023_root'

# Top 15k genes by mean expression
print("Selecting top 15,000 genes...")
top_genes = tpm.mean(axis=1).nlargest(15000).index
tpm_top = tpm.loc[top_genes]

# Z-score (gene-wise: each gene mean=0, std=1 across samples)
print("Z-scoring...")
scaler = StandardScaler()
z = pd.DataFrame(
    scaler.fit_transform(tpm_top.T),
    index=tpm_top.columns,
    columns=tpm_top.index
)

groups = ['SG2021', 'SG2023_leaf', 'SG2023_root']
colors = {'SG2021': '#2196F3', 'SG2023_leaf': '#4CAF50', 'SG2023_root': '#FF9800'}
labels = {'SG2021': 'NE2021', 'SG2023_leaf': 'NE2023GH leaf', 'SG2023_root': 'NE2023GH root'}


def run_pca_plot(data, sample_meta, title, filename, group_list=None):
    pca = PCA(n_components=2)
    pc = pca.fit_transform(data)
    ev = pca.explained_variance_ratio_ * 100

    fig, ax = plt.subplots(figsize=(8, 7))
    if group_list and len(group_list) > 1:
        for grp in group_list:
            mask = sample_meta.loc[data.index, 'group'] == grp
            ax.scatter(pc[mask, 0], pc[mask, 1], s=8, alpha=0.5,
                       color=colors[grp], label=f'{labels[grp]} (n={mask.sum()})')
        ax.legend(markerscale=3)
    else:
        grp = group_list[0] if group_list else 'SG2021'
        ax.scatter(pc[:, 0], pc[:, 1], s=8, alpha=0.5, color=colors.get(grp, '#333'))

    ax.set_xlabel(f'PC1 ({ev[0]:.1f}%)')
    ax.set_ylabel(f'PC2 ({ev[1]:.1f}%)')
    ax.set_title(title)
    plt.tight_layout()
    plt.savefig(filename, dpi=200)
    plt.close()
    print(f"  {filename}: PC1={ev[0]:.1f}%, PC2={ev[1]:.1f}%")


# All samples
print("PCA: all samples...")
run_pca_plot(z, meta, 'PCA — All Samples (top 15k genes, z-scored)',
             f'{WORKDIR}/pca_all.png', group_list=groups)

# Per group
for grp in groups:
    print(f"PCA: {grp}...")
    samples = meta[meta['group'] == grp].index
    samples = [s for s in samples if s in z.index]
    if len(samples) < 3:
        print(f"  Skipping {grp}: only {len(samples)} samples")
        continue
    run_pca_plot(z.loc[samples], meta,
                 f'PCA — {labels[grp]} (top 15k genes, z-scored)',
                 f'{WORKDIR}/pca_{grp.lower()}.png', group_list=[grp])

print("Done.")
