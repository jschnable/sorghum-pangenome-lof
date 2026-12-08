.PHONY: help preflight preflight-tables preflight-figures test tables figures fig-gwas fig-allelic fig-epistasis fig-census fig-expr clean

PYTHON ?= python3
FIG_DIR := 04_downstream_and_figures/manuscript_figures_tables

help:
	@echo "sorghum-pangenome-lof targets (source config.env first):"
	@echo "  make test               Run synthetic unit, R SKAT-O parity, and repo hygiene tests"
	@echo "  make preflight          Check tools and input paths under SORGHUM_DATA_DIR"
	@echo "  make tables             Generate all manuscript LaTeX tables (Tables 1, S1, S2, S7)"
	@echo "  make figures            Generate all main and supplementary manuscript figure PDFs"
	@echo "  make fig-gwas           Generate Manhattan, PCA, Rhodes 2017, and F3'H cluster PDFs"
	@echo "  make fig-allelic        Generate Y1, SbLAC14, Tan1, Tan2, and GRIN PDFs"
	@echo "  make fig-epistasis      Generate multi-locus and 21-scale/Box-Cox epistasis PDFs"
	@echo "  make fig-census         Generate Fig. 6 (LoF census overview) PDF"
	@echo "  make fig-expr           Generate Fig. 7 (RNA-seq/NMD/eQTL & SKAT-O) PDF"
	@echo "  make clean              Remove Python bytecode and pytest caches"

preflight:
	$(PYTHON) preflight.py --mode all

preflight-tables:
	$(PYTHON) preflight.py --mode tables --strict

preflight-figures:
	$(PYTHON) preflight.py --mode figures --strict

test:
	pytest -v

tables:
	$(PYTHON) $(FIG_DIR)/build_manuscript_tables.py all

fig-gwas:
	$(PYTHON) $(FIG_DIR)/plot_gwas_and_structure.py all

fig-allelic:
	$(PYTHON) $(FIG_DIR)/plot_allelic_series.py all

fig-epistasis:
	$(PYTHON) $(FIG_DIR)/plot_multilocus_epistasis.py all

fig-census:
	$(PYTHON) $(FIG_DIR)/build_fig6_census_overview.py

fig-expr:
	$(PYTHON) $(FIG_DIR)/build_fig7_expr_and_skato.py

figures: fig-gwas fig-allelic fig-epistasis fig-census fig-expr

clean:
	find . -name '__pycache__' -type d -exec rm -rf {} +
	rm -rf .pytest_cache
