# AGENTS.md — Collaboration & Repository Rules for `sorghum-pangenome-lof`

This file defines how collaborators (Waqar & James) and their AI coding agents organize, edit, and version-control the **two-repository workspace**:
1. **This repo (`sorghum-pangenome-lof`)** — pipelines, curated lightweight canonical data tables (`data/`), downstream statistical analyses, publication figure scripts, milestone rendered figures, and automated tests.
2. **Overleaf manuscript repo (`overleaf_draft`, separate sibling repo)** — LaTeX manuscript prose (`main_color.tex`), bibliography (`References.bib`), LaTeX tables, and synced publication PDFs:
   ```bash
   git clone https://git@git.overleaf.com/697cf82137b99ad96be5ab76 ../overleaf_draft
   ```

Read this file before making edits, creating files, or committing to either repository.

---

## 1. Two-Repo Boundary & Directory Map

Clone the Overleaf repo as a **sibling directory** (`../overleaf_draft`), **never nested inside `sorghum-pangenome-lof/`** (no nested git repos or submodules).

```text
../sorghum-pangenome-lof/          # THIS REPO (code, lightweight data/, figures, tests)
├── 00_upstream_provenance/        # Upstream HPC VCF build/audits, k-mer table/pangenome, focal LoF calls, kallisto
├── 01_gwas_kmer/                  # 2021/2025 BLUEs & H2/h2, PANICLE LOCO GWAS, M_eff GEC, k-mer GWAS, missingness/SV
├── 02_ancestral_models/           # 8-grass outgroup synteny & ancestral gene models
├── 03_lof_census/                 # 108-assembly genome-wide LoF census & 916-line k-mer recount
├── 04_downstream_and_figures/     # Downstream statistical analyses, tables, and figure scripts
│   ├── lib/                       # Shared PANICLE LOCO LMM & trans-expression libraries
│   ├── section1_qc/               # All 16 v4 (916-line) Section 1 QC supplementary figure scripts
│   ├── allelic_series/            # Y1, SbLAC14, Tan1, Tan2 models + origins/ (allele maps, haplotypes, composition)
│   ├── multilocus_epistasis/      # Multi-locus, tannin, and Y1 x SbLAC14 scale-invariance models
│   ├── candidate_followups/       # R, chr6, chr8, GRIN, Rhodes 2017 follow-ups
│   ├── expression_validation/     # 659-line leaf RNA-seq, NMD, and local-eQTL validation
│   └── manuscript_figures_tables/ # pub_style.py + plot_* / build_fig* / build_manuscript_tables.py / make_suppdata2_*
├── data/                          # Curated lightweight (< 25 MB total) tables for offline figure/stats runs
├── figures/                       # One-command offline figure regeneration + Overleaf sync
│   ├── rendered/                  # Milestone vector PDFs & 300-dpi PNGs (Main Figs 1–5 + key Supp Figs)
│   ├── make_main_figures.sh       # Regenerates Main Figs 1–5 + Supp Figs S16/S27 offline
│   └── sync_to_overleaf.sh        # Copies ONLY milestone vector PDFs -> ../overleaf_draft/figures/v5/
├── paths.py / paths.R             # Centralized portable path resolution (zero hardcoded host paths)
├── sorghum_stats.py               # Shared exact ML/REML LMM and statistics utilities
├── tests/                         # Hygiene, path, stats, and file-size cap test suite (pytest)
├── AGENTS.md                      # This file
├── DATA_LAYOUT.md                 # Full logical dataset & environment variable map
└── README.md

../overleaf_draft/                 # OVERLEAF REPO (LaTeX prose, .bib, tables, synced PDFs ONLY)
├── main_color.tex                 # Active manuscript (edited on Overleaf or via Overleaf git)
├── References.bib                 # Bibliography
├── tables/                        # LaTeX tables
└── figures/v5/                    # Synced milestone vector PDFs from sorghum-pangenome-lof/figures/rendered/
```

**Strict separation rules:**
- **Never duplicate manuscript prose** (`.tex`, `.docx`, or draft `.md` chapters) inside `sorghum-pangenome-lof`. All manuscript writing lives in Overleaf (`main_color.tex`).
- **Never commit code, CSVs/TSVs, exploratory plots, or large PNGs** into the Overleaf repo (Overleaf has project size and compile-timeout limits).
- **Keep `sorghum-pangenome-lof` focused on the manuscript.** Do not commit exploratory side-quests, rejected hypotheses, or raw heavy genomics files to `main`.

---

## 2. Hard File-Size & Heavy Data Rules (Git vs. HCC Swan)

This repository is intentionally kept **< 50 MB total** so Waqar, James, and their agents can clone it onto any laptop or compute node and immediately re-run figures and downstream statistical analyses without Git LFS.

- **Hard cap (enforced by `tests/test_repo_hygiene.py`):** Never commit any single file **> 10 MB** (aim for < 5 MB). Check `git status` and `pytest` before every commit.
- **What IS tracked in `data/` (~22 MB total, max file 4.7 MB):**
  - Canonical panel metadata, phenotypes, and covariates: `Supplementary_Data_1_pangenome_assemblies_v3.csv`, `Supplementary_Data_2_accessions_phenotypes_PCs_v5.csv`, `gwas_panicle_lab_v24_20261114/pheno_lab6_v24.tsv`, `NE2025/NE2021_seed_Lab_BLUEs.tsv`, `panicle_K_full.tsv.gz` (916×916 VanRaden kinship), `panicle_pcs.tsv`.
  - Curated genotype calls: `allele_indicators_916.tsv`, `tan_calls_916.tsv`, `lead_markers_GT.tsv`, `line_descriptors_genotypes.tsv`, `passport_916.tsv`.
  - Lightweight figure-driving summary tables: marker Manhattan $p < 10^{-3}$ tables (`marker_seed_*.tsv`), allelic-series / multi-locus / epistasis tables, leaf RNA-seq / NMD / 62-pair confirmation tables, PACMAD constraint table, and the 5-column 20-trait LoF GWAS summary (`gene_level_fig5.tsv.gz`).
- **What NEVER goes into git (lives on UNL HCC Swan, readable by `schnablelab` group):**
  - Raw Ultima CRAMs (~5 TB): `/work/schnablelab/jschnable/sorghum_ultima/`
  - 108-assembly pangenome graph, GFA/GBZ, assemblies, and k-mer tables: `/work/schnablelab/jschnable/SorghumPanGenome/`
  - Full workstation downstream mirror (`v5_downstream`, `v4_downstream`, `v4_lof_calls`, `blues_v24`, `blues_seed_traits`, `gwas_panicle_lab_v24_20261114`, `gwas_panicle_v24_20261114`, `kmer_gwas_v5_20261116`, `candidate_followup`, `paper_figures`, `literature`, `comparative_v6`, `rv_clean_20261207`): `/work/schnablelab/jschnable/WaqarKmerGWAS/workstation_mirror/` (point `SORGHUM_DATA_DIR` here on Swan!)
  - Full GWAS outputs, LoF census intermediates (`lof_census_v6B`), and shared filtered VCFs: `/work/schnablelab/jschnable/WaqarKmerGWAS/` and `/work/schnablelab/jschnable/shared_vcfs/`
  - SRA staging & conversion scripts: `/work/schnablelab/jschnable/sra_upload_20261208/`
  - *(Note: `/work/schnablelab/jschnable` is `drwx--s--x` so `schnablelab` members can traverse directly into the project subdirectories above by full path and copy/read freely without listing unrelated directories.)*

To run scripts against a full HCC or workstation data root instead of the built-in lightweight `data/`, set `SORGHUM_DATA_DIR=/path/to/full/workspace` (see `DATA_LAYOUT.md` and `config.env.example`).

---

## 3. Publication Figure Style & PDF Sync Policy

All main and newly styled supplementary figures share [`04_downstream_and_figures/manuscript_figures_tables/pub_style.py`](04_downstream_and_figures/manuscript_figures_tables/pub_style.py) and must follow the manuscript's *Science*/*Nature* specification:

1. **Exact physical dimensions:** **6.50 in** (full width, matching `\textwidth` in `main_color.tex`) or **3.25 in** (single column) at **300 dpi**. Save via `save_pub()` — **never** use `bbox_inches="tight"`, which alters physical width and font scaling.
2. **Typography:** Single TrueType sans-serif font (`Liberation Sans`, metrically equivalent to Helvetica/Arial, `pdf.fonttype = 42`), single uniform font size (**7.0 pt**), and pure black (`#000000`) for all axis labels and tick labels.
3. **Panel letters (the sole typography exception):** **9.0 pt bold** lowercase (`a`, `b`, `c`, …), pure black, placed with `place_panel_label()` / `place_panel_labels_column()` so the visual top of the letter aligns with the top of the y-axis line and sits aligned with the y-axis label (if vertical room exists without overlap) or to its left.
4. **No clutter inside figures:** Limit text strictly to x/y axis labels and tick mark labels. **No** figure titles, **no** panel titles, **no** in-figure legends, **no** callout boxes or data-source footnotes. All legend keys, sample sizes, and statistics belong in the LaTeX caption.
5. **Lightweight PDFs & milestone commits:**
   - Always commit figure-generating code freely on every meaningful edit.
   - Keep `rasterized=True` on dense point clouds (> 2,000 points) so vector PDFs stay **< 500 KB** (hard warning at 1 MB).
   - Iterate locally in `figures/scratch/` (gitignored). Commit updated `figures/rendered/*.{pdf,png}` **only at review milestones** (once per PR, not on every minor tweak).
   - Sync ONLY milestone vector PDFs to Overleaf:
     ```bash
     ./figures/sync_to_overleaf.sh                  # defaults to ../overleaf_draft
     # or: OVERLEAF_DIR=/path/to/overleaf ./figures/sync_to_overleaf.sh
     ```

---

## 4. Git Workflow (This Repo vs. Overleaf)

### In this repo (`sorghum-pangenome-lof`)
1. **Work on a short-lived feature branch** named `<who>/<short-topic>` (e.g., `waqar/fig2-tweak`, `waqar/extra-lmm-check`, `james/fig5-polish`). Never force-push shared branches.
2. **Pull before branching:** `git checkout main && git pull --ff-only && git checkout -b waqar/<topic>`
3. **Never hardcode local paths** (`/home/james/...`, `/home/waqar/...`, `/work/schnablelab/...`) in any `.py`, `.R`, `.sh`, or `.sbatch` file — resolve everything through `paths.py` / `paths.R` and environment variables (`tests/test_repo_hygiene.py` enforces this automatically).
4. **Never create manual backup folders or versioned script copies** (`backup_v1/`, `plot_v2_final.py`). Edit files in place; git history is the backup.
5. **Verify before pushing / opening a PR:**
   ```bash
   pytest -v
   ./figures/make_main_figures.sh
   git status && git diff --stat
   ```

### In the Overleaf repo (`../overleaf_draft`)
1. Overleaf's git bridge is **single-branch (`master`)** and web edits create commits continuously. **Always run `git pull --rebase` immediately before editing or syncing figures**, and push promptly.
2. **Never commit Overleaf git tokens** into either repository.
3. Reference the exact `sorghum-pangenome-lof` commit SHA when syncing figures (e.g., `Sync Main Fig 2 PDF from sorghum-pangenome-lof@<short-sha>`).

---

## 5. Quick Offline Start (Laptop or HCC)

```bash
git clone https://github.com/jschnable/sorghum-pangenome-lof.git
cd sorghum-pangenome-lof

# 1. Run hygiene, path, stats, and file-size tests
pytest -v

# 2. Regenerate all 5 Main Figures + Supp Figs S16 & S27 completely offline -> figures/scratch/
./figures/make_main_figures.sh

# 3. When ready to update milestone figures & sync vector PDFs to Overleaf
./figures/make_main_figures.sh --rendered
./figures/sync_to_overleaf.sh
```
