#!/usr/bin/env Rscript
# Step 2: GENESPACE v1.3.1 (commit 7561036), sorghum-anchored. Defaults except where noted.
suppressPackageStartupMessages(library(GENESPACE))
.script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
.script_dir <- if (length(.script_arg)) dirname(normalizePath(sub("^--file=", "", .script_arg[1]))) else getwd()
source(file.path(.script_dir, "..", "paths.R"))

B  <- sorghum_data_path("comparative_v6")
E  <- Sys.getenv("SORGHUM_CV6_TOOLS_BIN", unset = file.path(B, "tools/env/bin"))
wd <- file.path(B, "work/genespace")
genomes <- c("Sbicolor","Zmays","Msinensis","Sviridis","Phallii","Ufusca","Pvaginatum","Claxum","Osativa")
ploidy  <- c(Sbicolor=1, Zmays=2, Msinensis=2, Sviridis=1, Phallii=1, Ufusca=1, Pvaginatum=1, Claxum=1, Osativa=1)
gpar <- init_genespace(
  wd = wd, genomeIDs = genomes, ploidy = as.integer(ploidy[genomes]),
  path2orthofinder = file.path(E, "orthofinder"),
  path2diamond     = file.path(E, "diamond"),
  path2mcscanx     = E,          # folder containing MCScanX / MCScanX_h
  nCores = as.integer(Sys.getenv("GENESPACE_CORES", "20")))
saveRDS(gpar, file.path(wd, "gpar_init.rds"))
# Patch for empty within-genome BLAST tables in in-block OrthoFinder
env <- asNamespace("GENESPACE")
source(sorghum_repo_path("02_ancestral_models", "genespace_patched_ofInBlk_engine.R"), local = TRUE)
environment(ofInBlk_engine) <- env
assignInNamespace("ofInBlk_engine", ofInBlk_engine, "GENESPACE")
gpar <- run_genespace(gsParam = gpar)
saveRDS(gpar, file.path(wd, "gpar_final.rds"))
# sorghum-anchored pan-gene set (syntenic position projections)
pg <- query_pangenes(gsParam = gpar, refGenome = "Sbicolor", transform = FALSE, showArrayMem = TRUE, showNSOrtho = TRUE, maxMem2Show = Inf)
data.table::fwrite(pg, file.path(wd, "results/Sbicolor_pangenes_long.tsv"), sep = "\t")
sessionInfo()
