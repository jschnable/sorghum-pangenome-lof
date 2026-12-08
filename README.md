# Multiple independent loss-of-function alleles shape seed color variation and GWAS discovery in sorghum

Analysis code accompanying the manuscript *"Multiple independent loss-of-function alleles shape seed color variation and GWAS discovery in sorghum"* (Ali et al., Schnable Lab, University of Nebraska-Lincoln).

This repository contains the canonical, parameterized analysis and figure-generation pipeline (**148 pipeline files across 5 self-contained modules**, plus centralized config/stats utilities, preflight checks, `Makefile`, and synthetic-data CI tests) behind all main and supplementary results reported in the paper. Large genomic data products (the 108-assembly sorghum pangenome graph GFA/GBZ, filtered pangenome VCF, and assembly inventory) are archived on Zenodo ([doi:10.5281/zenodo.23480264](https://doi.org/10.5281/zenodo.23480264)).

---

## Configuration & Quickstart

All Python, R, and shell/SLURM scripts resolve input, reference, HPC, and output directories through centralized configuration helpers ([`paths.py`](paths.py), [`paths.R`](paths.R), and [`config.env.example`](config.env.example)) using `SORGHUM_*` environment variables—no hardcoded workstation or cluster paths remain. Both the original dated workspace layout (`SORGHUM_DATA_LAYOUT=workspace`) and a clean undated Zenodo bundle layout (`SORGHUM_DATA_LAYOUT=canonical`) are supported automatically (see [`DATA_LAYOUT.md`](DATA_LAYOUT.md)).

```bash
cp config.env.example config.env
# Edit config.env to point to your local project data, reference files, and output directories
source config.env

make test               # Run fast synthetic unit, R SKAT-O parity, and repo hygiene tests (~5s)
make preflight          # Verify required Python/R packages, CLI tools, and input paths
make tables             # Regenerate all manuscript LaTeX tables (Tables 1, S1, S2, S7)
make figures            # Regenerate all main and supplementary manuscript figure PDFs
```

Key environment variables (see [`config.env.example`](config.env.example) and [`DATA_LAYOUT.md`](DATA_LAYOUT.md) for the complete list):

| Variable | Default | Description |
|---|---|---|
| `SORGHUM_DATA_DIR` | `<repo>/data` | Root directory containing project data and intermediate results |
| `SORGHUM_DATA_LAYOUT` | `auto` | Subdirectory naming layout: `auto`, `workspace`, or `canonical` |
| `SORGHUM_COMMON_DATA_DIR` | `${SORGHUM_DATA_DIR}/Common_Data` | Shared genomics inputs (916-line VCF, phenotypes, expression, annotations, GO OBO) |
| `SORGHUM_OUT_DIR` | `${SORGHUM_DATA_DIR}/outputs` | Root output directory for newly generated artifacts |
| `SORGHUM_FIGURES_DIR` | `${SORGHUM_OUT_DIR}/figures` | Output directory for manuscript figure PDFs |
| `SORGHUM_TABLES_DIR` | `${SORGHUM_OUT_DIR}/tables` | Output directory for manuscript LaTeX tables |
| `SORGHUM_HPC_DIR` | `${SORGHUM_DATA_DIR}/hpc` | Cluster working root for SLURM k-mer GWAS and LoF census runs |
| `SORGHUM_PANGENOME_DIR` | `${SORGHUM_COMMON_DATA_DIR}/SorghumPanGenome` | 108-assembly sorghum pangenome FASTAs and keyfiles |
| `SORGHUM_VCF` | `${SORGHUM_COMMON_DATA_DIR}/Markers/Sorghum/sorghum_916genotypes_filtered_v4.vcf.gz` | Filtered 916-accession sorghum VCF |
| `SORGHUM_REF_FASTA` / `SORGHUM_REF_GFF3` | `.../Reference/Sbicolor/v5.1/...` | *S. bicolor* BTx623 v5.1 reference assembly and gene annotation |

---

## Repository Structure

| Module | Files | Purpose | Key Manuscript Sections & Figures |
|---|---:|---|---|
| Root utilities | 6 | Path/layout resolvers (`paths.py`, `paths.R`, `config.env.example`), shared REML/FDR/streaming library (`sorghum_stats.py`), environment validator (`preflight.py`), and `Makefile` | All modules |
| [`01_gwas_kmer/`](01_gwas_kmer/) | 14 | SpATS BLUEs (2021 & 2025 single-instrument), consolidated Lab/PC prep (`prep_lab_and_pcs.py`), PANICLE v0.6.0 LOCO MLM GWAS (`prep_pheno.py`, `run_panicle_gwas.sh`), pangenome-filtered k-mer GWAS (`max_hp < 9` homopolymer filter, chr5 misplacement check), and 108-assembly dissection of high-missingness (`>20%`) GWAS leads | Methods; Results §§1, 2, 7; Fig. 1; Table 1; Tables S1, S5; Figs. S16–S21 |
| [`02_ancestral_models/`](02_ancestral_models/) | 18 | Outgroup-anchored ancestral gene reference (GENESPACE + miniprot across 7 PACMAD grasses + *Oryza sativa* alignment outgroup; unified `cv6lib.py`; 23,685 intact templates + 3,006 unannotated outgroup-anchored pan-genes) | Methods; Results §6 |
| [`03_lof_census/`](03_lof_census/) | 63 | Donor-anchored 108-assembly LoF census across 23,987 scorable genes (including `v54_reused/` helpers, SLURM `.sbatch` launchers, `r6_recount/` 916-line 64.8M-k-mer whitelist recount, and curated truth-allele benchmark `benchmark/truth_alleles.tsv`) | Methods; Results §6; Fig. 6; Table S6 |
| [`04_downstream_and_figures/`](04_downstream_and_figures/) | 42 | Consolidated downstream analyses and CLI-selectable manuscript figure/table builders: shared PANICLE LMM library (`lib/lmm_panicle.py`), curated allelic series (*Y1*, *SbLAC14*, *Tan1*, *Tan2*), multi-locus & 21-scale/Box–Cox epistasis, biological follow-ups (*R*, chr6, chr8, GRIN, Rhodes 2017, leaf *trans*-eQTLs, literature overlap), evolutionary constraint, 20-trait LoF GWAS, and 659-line RNA-seq/NMD/eQTL validation | Results §§3–6; Figs. 1–7; Tables 1, S1–S7; Supplementary Notes 1–2; Figs. S8, S16–S43 |
| [`05_skato_btxscan/`](05_skato_btxscan/) | 11 | Chromosome-wide `bcftools norm -m -any -f` + SnpEff v5.1 rare coding variant set (342,646 unique variants / 27,830 genes), kinship-whitened continuous-trait SKAT-O across 37 rank-INT traits with major-locus conditioning, and BTx406 Sorghum Conversion introgression scan (709 lines × 88,461 blocks, 1,000 Freedman–Lane permutations) | Methods; Results §7; Fig. 7c; Tables S2, S7b |
| [`tests/`](tests/) | 5 | Zero-external-data synthetic unit tests (`pytest` + R SKAT-O Mode A parity + repo-wide syntax & hardcoded-path CI checks in [`.github/workflows/ci.yml`](.github/workflows/ci.yml)) | CI / verification |

---

## Manuscript-to-Code Provenance Map

All figure and table drivers live in [`04_downstream_and_figures/manuscript_figures_tables/`](04_downstream_and_figures/manuscript_figures_tables/) and accept subcommand/figure selectors (defaulting to all panels when run with no arguments):

- **Fig. 1, Figs. S16–S21, Fig. S27 (F3′H cluster), Fig. S28 (Rhodes 2017), & PCA structure:**
  `make fig-gwas` or `python3 04_downstream_and_figures/manuscript_figures_tables/plot_gwas_and_structure.py [manhattan|pca_marker|rhodes2017|f3h_cluster|all]`
- **Figs. 2–3 (*Y1*, *SbLAC14*, *Tan1*, *Tan2* allelic series, pooled vs. single-marker rescue, GRIN):**
  `make fig-allelic` or `python3 04_downstream_and_figures/manuscript_figures_tables/plot_allelic_series.py [A1|A2|B1_B2|B3_Tan1|B4_Tan2|T1|T2|T3|grin|all]`
- **Figs. 4–5 (Multi-locus variance, cross-year prediction, *Y1* × *SbLAC14* epistasis across 21 scales & Box–Cox):**
  `make fig-epistasis` or `python3 04_downstream_and_figures/manuscript_figures_tables/plot_multilocus_epistasis.py [C1|C2|C3|W1|W2|W3|E1|E2|E3|all]`
- **Fig. 6 (Outgroup conservation, 62-pair reseq confirmation, 20-trait LoF GWAS):**
  `make fig-census` or `python3 04_downstream_and_figures/manuscript_figures_tables/build_fig6_census_overview.py`
- **Fig. 7 (659-line leaf RNA-seq/NMD/eQTL validation & SKAT-O collapse):**
  `make fig-expr` or `python3 04_downstream_and_figures/manuscript_figures_tables/build_fig7_expr_and_skato.py`
- **Tables 1, S1, S2, & S7 (Main & supplementary LaTeX tables):**
  `make tables` or `python3 04_downstream_and_figures/manuscript_figures_tables/build_manuscript_tables.py [main_loci|supp_traits|supp_hits|all]`

---

## Software Environment

Tested, version-bounded dependencies are specified in [`environment.yml`](environment.yml):
- **Python 3.12–3.14:** `panicle==0.6.0`, `numpy`, `scipy`, `pandas`, `matplotlib`, `biopython`, `statsmodels`, `pytest`
- **R 4.3–4.5:** `data.table`, `SKAT`, `SpATS`, `GENESPACE`
- **CLI bioinformatics tools:** `bwa-mem2`, `samtools`, `bcftools`, `GATK4`, `fastp`, `KMC 3`, `kmersGWAS`, `GEMMA`, `Minigraph-Cactus v3.0.1`, `vg v1.70.0`, `bowtie2`, `minimap2`, `miniprot`, `snpEff v5.1`, `BLAST+`

---

## License

Released under the [MIT License](LICENSE).
