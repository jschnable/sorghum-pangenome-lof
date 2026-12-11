# Module 00 — Upstream Provenance Scripts (HPC)

This folder preserves the upstream HPC preprocessing, QC, k-mer table construction, focal LoF genotyping, and leaf RNA-seq quantification scripts that produced the primary inputs consumed by Modules `01_gwas_kmer` through `04_downstream_and_figures`.

All cluster paths have been parameterized via environment variables (`SORGHUM_HPC_ROOT`, `SORGHUM_HPC_DIR`, `SORGHUM_PANGENOME_DIR`, `SORGHUM_RNASEQ_QC_DIR`, `SORGHUM_VCF_FILTER_DIR`, `SORGHUM_ULTIMA_DIR`, `SORGHUM_KGWAS_DIR`, `SORGHUM_JOINTCALL_DIR`, `CONDA_ROOT`) so the scripts contain zero hardcoded host/user paths.

| Subdirectory | Contents |
|---|---|
| `vcf_and_sample_qc/` | SNP/indel filtering (`filter_vcf.py`, `filter_indels.py`, `merge_snps_indels.slurm`), RNA-seq vs. WGS sample identity triangulation (`compare_genotypes.py`, `triangulate.py`, `categorize_problems.py`), and 916-accession v4 VCF construction & heterozygous-block editing (`build_v4_vcf.slurm`, `v4_edit.py`, `qc_v4.py`, `make_v4_tables.py`). |
| `kmer_table_and_pangenome/` | Pangenome k-mer placement pipeline (`run_kmer_pipeline.sh`, `map_rescued_to_assemblies.py`), v4 k-mer table patching/merging (`count_p1b07.sbatch`, `patch_p1b07.sbatch`, `merge_v4.sbatch`, `finalize_v4.sbatch`), pangenome filtering & placement breakdown (`pgfilter_v4.sbatch`, `place_chunk_v4.sh`, `placement_breakdown_v4.py`), and k-mer PCA (`pca_v4.sbatch`). |
| `focal_lof_calls/` | Curated junction-k-mer and assembly-alignment genotyping for *Y1*, *SbLAC14*, *Tan1*, and *Tan2* (`y1/`, `lac14/`, `tan1_tan2/`, `combined/build_indicators.py`, and `validation/`). |
| `kallisto_rnaseq/` | 2021 field leaf RNA-seq transcript quantification (`kallisto_quant.slurm`, `tximport_gene_tpm.slurm`, `pca_analysis.py`) on BTx623 v5.1. |
