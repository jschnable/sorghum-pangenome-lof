# Data Directory Layout (`SORGHUM_DATA_DIR`)

All Python and R scripts resolve project inputs through [`paths.py`](paths.py) and [`paths.R`](paths.R). Two directory layouts under `SORGHUM_DATA_DIR` are supported seamlessly via `SORGHUM_DATA_LAYOUT`:

- **`auto` (default):** Selects `canonical` if `<SORGHUM_DATA_DIR>/04_downstream` exists (and `v5_downstream` does not); otherwise `workspace`.
- **`workspace`:** Original dated UNL project workspace layout.
- **`canonical`:** Clean, undated layout intended for Zenodo/external reproduction bundles.

Any individual dataset directory can also be overridden with its dedicated environment variable.

## Logical Dataset Mapping

| Logical key | `canonical` (Zenodo bundle) | `workspace` (original) | Env override | Used by |
|---|---|---|---|---|
| `blues` | `01_blues/` | `blues_v24/` | `SORGHUM_BLUES_DIR` | Modules 01, 04, 05 |
| `blues_v23` | `01_blues_prev/` | `blues_v23/` | `SORGHUM_BLUES_PREV_DIR` | Module 01 (`blues_v24.R`) |
| `gwas_lab` | `01_gwas_lab/` | `gwas_panicle_lab_v24_20261114/` | `SORGHUM_GWAS_LAB_DIR` | Modules 01, 04 |
| `gwas_37` | `01_gwas_37traits/` | `gwas_panicle_v24_20261114/` | `SORGHUM_GWAS_37_DIR` | Modules 01, 04, 05 |
| `kmer_v5` | `01_kmer_gwas/` | `kmer_gwas_v5_20261116/` | `SORGHUM_KMER_V5_DIR` | Modules 01, 04 |
| `kmer_v4` | `01_kmer_gwas_prev/` | `kmer_v4_build/` | `SORGHUM_KMER_V4_DIR` | Module 01 (`kmer_loci_v5.py`) |
| `ancestral` | `02_ancestral_models/` | `comparative_v6/` | `SORGHUM_ANCESTRAL_DIR` | Modules 02, 03, 04 |
| `lof_census` | `03_lof_census/` | `lof_census_v6B/` | `SORGHUM_LOF_CENSUS_DIR` | Modules 03, 04 |
| `lof_calls` | `04_curated_lof_calls/` | `v4_lof_calls/` | `SORGHUM_LOF_CALLS_DIR` | Modules 04, 05 |
| `downstream` | `04_downstream/` | `v5_downstream/` | `SORGHUM_DOWNSTREAM_DIR` | Modules 01, 04, 05 |
| `paper_figs` | `04_figure_inputs/` | `paper_figures/` | `SORGHUM_PAPER_FIGS_DIR` | Module 04 (figure drivers) |
| `skato` | `05_skato_btxscan/` | `rv_clean_20261207/` | `SORGHUM_SKATO_DIR` | Modules 04, 05 |
| `skato_prev` | `05_skato_prev/` | `rv_rebuild_20261103/` | `SORGHUM_SKATO_PREV_DIR` | Module 05 (`benchmark_modeA_parity.R`) |
| `skato_rerun` | `05_skato_rerun/` | `rv_rerun_v24_20261114/` | `SORGHUM_SKATO_RERUN_DIR` | Module 05 (`prepare_inputs.py`) |
| `ma1` | `05_ma1_alleles/` | `ma1_checks_20261103/` | `SORGHUM_MA1_DIR` | Module 05 (`conditional_major_loci.R`) |

## Shared Reference Inputs (`SORGHUM_COMMON_DATA_DIR`)

Expected under `SORGHUM_COMMON_DATA_DIR` (or overridden individually in `config.env`):
- `Markers/Sorghum/sorghum_916genotypes_filtered_v4.vcf.gz` (`SORGHUM_VCF`)
- `Phenotypes/Sorghum/sorghum_trait_data_v2.4/per_location_traits/` (`SORGHUM_PHENO_V24_DIR`)
- `Expression/Sorghum/` (`SORGHUM_EXPRESSION_DIR`)
- `Reference/Sbicolor/v5.1/sorghum_v5.1.fa` (`SORGHUM_REF_FASTA`) & `Sbicolor_730_v5.1.gene_exons.gff3` (`SORGHUM_REF_GFF3`)
- `GeneFunctions/Sorghum/SorghumGeneFunctionsDatabase_v1/gene_summaries.tsv.gz` (`SORGHUM_GENE_FUNCTIONS`)
- `Ontology/go.obo` (`SORGHUM_GO_OBO`)
- `SorghumPanGenome/` (`SORGHUM_PANGENOME_DIR`)

Run `make preflight` (or `python3 preflight.py --mode tables --strict`) to verify that all tools and paths for a given workflow stage are present before running.
