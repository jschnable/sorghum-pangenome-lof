# Multiple independent loss-of-function alleles shape seed color variation and GWAS discovery in sorghum

Analysis code accompanying the manuscript *"Multiple independent loss-of-function alleles shape seed color variation and GWAS discovery in sorghum"* (Ali et al., Schnable Lab, University of Nebraska-Lincoln).

This repository contains the canonical, parameterized analysis and figure-generation pipeline (**148 pipeline files across 5 self-contained modules**, plus centralized config/stats utilities, preflight checks, `Makefile`, and synthetic-data CI tests) behind all main and supplementary results reported in the paper. Large genomic data products (the 108-assembly sorghum pangenome graph GFA/GBZ, filtered pangenome VCF, and assembly inventory) are archived on Zenodo ([doi:10.5281/zenodo.23480264](https://doi.org/10.5281/zenodo.23480264)).

---

## Collaboration & Offline Quickstart

> **Collaborators & AI Agents:** Read [`AGENTS.md`](AGENTS.md) first for the two-repo boundary (`sorghum-pangenome-lof` vs. sibling Overleaf repo `../overleaf_draft`), file-size caps (< 10 MB per file), strict *Science*/*Nature* figure specification (`pub_style.py`), HCC Swan heavy-data paths, and git branch/PR rules.

Lightweight canonical phenotypes, kinship (`panicle_K_full.tsv.gz`), PCs, curated LoF calls, and figure-driving summary tables (~22 MB total, max file 4.7 MB) are tracked directly in `data/` so collaborators can clone this repo onto a laptop or compute node and immediately regenerate all five Main Figures and run downstream mixed-model analyses **completely offline**:

```bash
pytest -v                        # Unit, path, hygiene, and < 10 MB file-size tests (~5 s)
./figures/make_main_figures.sh   # Regenerate Main Figs 1–5 + Supp Figs S16/S27 offline -> figures/scratch/
./figures/sync_to_overleaf.sh    # Copy milestone vector PDFs from figures/rendered/ -> ../overleaf_draft/figures/v5/
```

For full-pipeline runs requiring heavy genomic datasets (raw CRAMs, 916-line VCF, 108-assembly pangenome graph, k-mer GWAS dumps), configure `SORGHUM_DATA_DIR` and `SORGHUM_COMMON_DATA_DIR` via [`config.env.example`](config.env.example) (see [`DATA_LAYOUT.md`](DATA_LAYOUT.md) and [`AGENTS.md`](AGENTS.md) for shared HCC Swan paths).

```bash
cp config.env.example config.env
# Edit config.env to point to your local/HCC project data, reference files, and output directories
source config.env

make preflight          # Verify required Python/R packages, CLI tools, and input paths
make tables             # Regenerate manuscript LaTeX tables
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
| [`00_upstream_provenance/`](00_upstream_provenance/) | 52 | Upstream HPC preprocessing, 916-line v4 VCF build & RNA-seq sample identity triangulation, pangenome k-mer pipeline (`run_kmer_pipeline.sh`) & table merge, focal LoF allele calling (`y1`, `lac14`, `tan1_tan2`), and 2021 leaf kallisto quantification | Methods; Supplementary Note 2 |
| [`01_gwas_kmer/`](01_gwas_kmer/) | 19 | 2021 sRGB→CIELAB conversion (`lab_conv.py`, `prep21_lab.py`, `blues21_lab.R`), 2025 SpATS BLUEs (`blues_v24.R`), line-mean $H^2$ & marker $h^2$ (`h2_lab.py`), PANICLE v0.6.0 LOCO MLM GWAS, Li et al. (2012) GEC $M_{\mathrm{eff}}$ (`compute_meff_gec.py`), pangenome-filtered k-mer GWAS, and 108-assembly high-missingness SV dissection | Methods; Results §§1–2; Fig. 1; Table 1; Tables S1, S5; Figs. S16–S17 |
| [`02_ancestral_models/`](02_ancestral_models/) | 18 | Outgroup-anchored ancestral gene reference (GENESPACE + miniprot across 7 PACMAD grasses + *Oryza sativa* alignment outgroup; unified `cv6lib.py`; 23,685 intact templates + 3,006 unannotated outgroup-anchored pan-genes) | Methods; Results §4 |
| [`03_lof_census/`](03_lof_census/) | 63 | Donor-anchored 108-assembly LoF census across 23,987 scorable genes (including `v54_reused/` helpers, SLURM `.sbatch` launchers, `r6_recount/` 916-line 64.8M-k-mer whitelist recount, and curated truth-allele benchmark `benchmark/truth_alleles.tsv`) | Methods; Results §4; Fig. 5; Table S6 |
| [`04_downstream_and_figures/`](04_downstream_and_figures/) | 76 | Consolidated downstream analyses and figure/table builders: shared PANICLE LMM library (`lib/lmm_panicle.py`), 16 v4 Section 1 QC figure scripts (`section1_qc/`), curated allelic series & origins/maps/haplotypes (`allelic_series/`), multi-locus & 21-scale/Box–Cox epistasis, biological follow-ups (*R*, chr6, chr8, GRIN, Rhodes 2017, leaf *trans*-eQTLs, literature overlap), evolutionary constraint, 20-trait LoF GWAS, 659-line RNA-seq/NMD/eQTL validation, and `Supplementary_Data_2` builders (`make_suppdata2_v4/v5.py`) | Results §§2–4; Figs. 1–5; Tables 1, S1–S7; Supplementary Notes 1–2; Figs. S1–S31 |
| [`05_skato_btxscan/`](05_skato_btxscan/) | 11 | Chromosome-wide `bcftools norm -m -any -f` + SnpEff v5.1 rare coding variant set (342,646 unique variants / 27,830 genes), kinship-whitened continuous-trait SKAT-O across 37 rank-INT traits with major-locus conditioning, and BTx406 Sorghum Conversion introgression scan (709 lines × 88,461 blocks, 1,000 Freedman–Lane permutations) | Methods; Results §7; Fig. 7c; Tables S2, S7b |
| [`tests/`](tests/) | 5 | Zero-external-data synthetic unit tests (`pytest` + R SKAT-O Mode A parity + repo-wide syntax & hardcoded-path CI checks in [`.github/workflows/ci.yml`](.github/workflows/ci.yml)) | CI / verification |

---

## Manuscript-to-Code Provenance Map

All figure and table drivers live in [`04_downstream_and_figures/manuscript_figures_tables/`](04_downstream_and_figures/manuscript_figures_tables/) (sharing [`pub_style.py`](04_downstream_and_figures/manuscript_figures_tables/pub_style.py)) and accept subcommand/figure selectors:

- **Main Fig. 1 & Supp. Figs. S16–S17 (Marker & k-mer GWAS), S23 (F3′H cluster), S24 (Rhodes 2017), & S8 (PCA):**
  `python3 04_downstream_and_figures/manuscript_figures_tables/plot_gwas_and_structure.py [manhattan|pca_marker|rhodes2017|f3h_cluster|all]`
- **Main Figs. 2–3 & Supp. Figs. S18–S22, S31 (*Y1*, *SbLAC14*, *Tan1*, *Tan2* allelic series, pooled vs. single-marker rescue, GRIN):**
  `python3 04_downstream_and_figures/manuscript_figures_tables/plot_allelic_series.py [fig2|fig3|A1|B3_Tan1|B4_Tan2|T2|T3|grin|all]`
- **Main Fig. 4 (659-line leaf RNA-seq/NMD/eQTL validation & 62-pair resequencing confirmation):**
  `python3 04_downstream_and_figures/manuscript_figures_tables/build_fig7_expr_and_skato.py`
- **Main Fig. 5 (PACMAD outgroup evolutionary constraint & 20-trait pangenome LoF burden GWAS):**
  `python3 04_downstream_and_figures/manuscript_figures_tables/build_fig6_census_overview.py`
- **Supp. Figs. S27–S30 (*Y1* × *SbLAC14* epistasis across 21 scales & Box–Cox, plus on-ice multi-locus decomposition):**
  `python3 04_downstream_and_figures/manuscript_figures_tables/plot_multilocus_epistasis.py [C3|W1|W3|E1|E2|E3|all]`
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
