#!/usr/bin/env Rscript
# Local 200-gene parity & speed benchmark:
#   Exact Rotated-REML Mode A (`skato_exact_modeA.R`) vs reference `SKAT_NULL_emmaX` + `SKAT(method='SKATO')`.
# Verifies max |Delta log10(p)| < 1e-3 on real sorghum genes using PANICLE K_full + 5 PCs.

Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({
  library(data.table)
  library(SKAT)
})
setDTthreads(1L)

.script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
.script_dir <- if (length(.script_arg)) dirname(normalizePath(sub("^--file=", "", .script_arg[1]))) else getwd()
source(file.path(.script_dir, "..", "..", "paths.R"))

# Source core Mode A functions cleanly (without triggering main)
source(sorghum_repo_path("05_skato_btxscan", "skat", "skato_exact_modeA.R"))

varset_dir <- sorghum_data_path("rv_rebuild_20261103", "skat", "varset")
pan_dir <- sorghum_data_path("rv_clean_20261207", "inputs")
gene_cov_path <- sorghum_data_path("rv_rebuild_20261103", "hmm", "hmm_btx406_gene100kb.tsv.gz")
trait <- "days_to_flower_NE2025"
missing_cutoff <- 0.20

samp <- readLines(file.path(varset_dir, "samples.txt"))
site <- fread(file.path(varset_dir, "sites.tsv"))
site[, id := paste(chrom, pos, ref, alt, sep = ":")]
site_hm <- site[class %in% c("H", "M") & !grepl("&", gene, fixed = TRUE)]

# Select 200 real genes: include key loci + 194 evenly spaced genes across chr1-10
key_genes <- c("Sobic.001G398100", "Sobic.004G236000", "Sobic.006G057866",
               "Sobic.006G067700", "Sobic.007G163800", "Sobic.009G229801")
all_ug <- unique(site_hm$gene)
key_genes <- intersect(key_genes, all_ug)
rest <- setdiff(all_ug, key_genes)
set.seed(20261207)
pick_genes <- c(key_genes, sample(rest, 200L - length(key_genes)))

site_sub <- site_hm[gene %in% pick_genes]
uniq_ids <- unique(site_sub$id)
site_sub[, var_col := match(id, uniq_ids)]
G_raw <- load_hm_dosage_raw(file.path(varset_dir, "dosage.tsv.gz"), uniq_ids, length(samp))
rownames(G_raw) <- samp
sp_all <- split(site_sub$var_col, site_sub$gene)

Dm <- fread(gene_cov_path)
Dm <- Dm[gene %in% pick_genes]
Dmat <- as.matrix(Dm[, ..samp])
storage.mode(Dmat) <- "double"
rownames(Dmat) <- Dm$gene

pan_ids <- readLines(file.path(pan_dir, "panicle_ids.txt"))
K_dt <- fread(file.path(pan_dir, "panicle_K_full.tsv.gz"))
K <- as.matrix(K_dt[, -1L, with = FALSE]); storage.mode(K) <- "double"
rownames(K) <- K_dt[[1L]]; colnames(K) <- colnames(K_dt)[-1L]
pc_dt <- fread(file.path(pan_dir, "panicle_pcs.tsv"))
PC <- as.matrix(pc_dt[, -1L, with = FALSE]); storage.mode(PC) <- "double"
rownames(PC) <- pc_dt$genotype

ph <- fread(file.path(pan_dir, "pheno_37traits_int.tsv"))
ok <- setdiff(ph$genotype[!is.na(ph[[trait]])], c("PI656060", "PI656061"))
ok <- intersect(ok, intersect(samp, pan_ids))
ok_idx <- match(ok, samp)
y <- ph[[trait]][match(ok, ph$genotype)]

# Keep genes with >= 3 phenotyped carriers
ncar <- vapply(sp_all, function(ix) {
  sub_r <- G_raw[ok_idx, ix, drop = FALSE]
  if (length(ix) == 1L) sum(sub_r == as.raw(1L) | sub_r == as.raw(2L))
  else sum(rowSums(sub_r == as.raw(1L) | sub_r == as.raw(2L)) > 0L)
}, integer(1))
sp <- sp_all[ncar >= 3L]
gnames <- names(sp)
n_genes <- length(sp)
cat(sprintf("Benchmarking %d real genes on %s (n=%d)...\n", n_genes, trait, length(ok)))

# ---- 1. Mode A (Exact Rotated-REML + pure optimal.adj Davies) ----
t_a0 <- proc.time()[["elapsed"]]
K_sub <- 0.5 * (K[ok, ok] + t(K[ok, ok]))
eigK <- eigen(K_sub, symmetric = TRUE)
s <- pmax(eigK$values, 0.0)
U <- eigK$vectors
yr <- as.vector(crossprod(U, y))
X0 <- cbind(1.0, PC[ok, , drop = FALSE])
X0r <- crossprod(U, X0)
tg <- precompute_trait_grid(X0r, yr, s)
has_cov <- gnames %in% rownames(Dmat)
Dr <- if (any(has_cov)) crossprod(U, t(Dmat[gnames[has_cov], ok, drop = FALSE])) else NULL
has_map <- integer(n_genes); has_map[has_cov] <- seq_len(sum(has_cov))
t_a_setup <- proc.time()[["elapsed"]] - t_a0

p_modeA <- rep(NA_real_, n_genes)
va_modeA <- rep(NA_real_, n_genes)
ve_modeA <- rep(NA_real_, n_genes)
cov_modeA <- logical(n_genes)
t_null_A <- 0.0
t_test_A <- 0.0

for (j in seq_len(n_genes)) {
  tn0 <- proc.time()[["elapsed"]]
  if (has_map[j] > 0L) {
    nf_res <- fit_reml_with_cov(Dr[, has_map[j]], tg)
    nf <- nf_res$fit
    cov_modeA[j] <- nf_res$cov_used
  } else {
    nf <- tg$base_fit
    cov_modeA[j] <- FALSE
  }
  t_null_A <- t_null_A + (proc.time()[["elapsed"]] - tn0)
  va_modeA[j] <- nf$va; ve_modeA[j] <- nf$ve

  tt0 <- proc.time()[["elapsed"]]
  Z_raw <- G_raw[ok_idx, sp[[j]], drop = FALSE]
  res_j <- test_gene_modeA(Z_raw, U, nf, missing_cutoff = missing_cutoff)
  t_test_A <- t_test_A + (proc.time()[["elapsed"]] - tt0)
  p_modeA[j] <- res_j$p
}
t_a_total <- proc.time()[["elapsed"]] - t_a0

# ---- 2. Reference SKAT_NULL_emmaX + SKAT(method = 'SKATO') ----
t_b0 <- proc.time()[["elapsed"]]
base_ref <- SKAT_NULL_emmaX(y ~ PC[ok, ], K = K_sub)
p_ref <- rep(NA_real_, n_genes)
va_ref <- rep(NA_real_, n_genes)
ve_ref <- rep(NA_real_, n_genes)
t_null_B <- 0.0
t_test_B <- 0.0

for (j in seq_len(n_genes)) {
  g <- gnames[j]
  tn0 <- proc.time()[["elapsed"]]
  if (g %in% rownames(Dmat)) {
    d <- Dmat[g, ok]
    obj <- if (var(d) > 0 && cov_modeA[j]) SKAT_NULL_emmaX(y ~ PC[ok, ] + d, K = K_sub) else base_ref
  } else {
    obj <- base_ref
  }
  t_null_B <- t_null_B + (proc.time()[["elapsed"]] - tn0)
  va_ref[j] <- obj$va; ve_ref[j] <- obj$ve

  tt0 <- proc.time()[["elapsed"]]
  Z_raw <- G_raw[ok_idx, sp[[j]], drop = FALSE]
  Z <- matrix(as.numeric(Z_raw), nrow = nrow(Z_raw), ncol = ncol(Z_raw))
  Z[Z_raw == as.raw(255L)] <- NA_real_
  # Mirror the same sd=NA guard only if needed; SKAT handles missing_cutoff=0.20 cleanly
  p_ref[j] <- tryCatch(
    suppressWarnings(SKAT(Z, obj, method = "SKATO", missing_cutoff = missing_cutoff)$p.value),
    error = function(e) NA_real_
  )
  t_test_B <- t_test_B + (proc.time()[["elapsed"]] - tt0)
}
t_b_total <- proc.time()[["elapsed"]] - t_b0

# ---- 3. Parity & Speed Summary ----
both_ok <- is.finite(p_modeA) & is.finite(p_ref) & p_modeA > 0 & p_ref > 0
dlogp <- abs(-log10(p_modeA[both_ok]) - (-log10(p_ref[both_ok])))
rel_va <- abs(va_modeA[both_ok] - va_ref[both_ok]) / pmax(va_ref[both_ok], 1e-12)
rel_ve <- abs(ve_modeA[both_ok] - ve_ref[both_ok]) / pmax(ve_ref[both_ok], 1e-12)

cat(sprintf("\n=== PARITY RESULTS (%d / %d genes both finite) ===\n", sum(both_ok), n_genes))
cat(sprintf("max |Delta log10 p|    = %.3e (threshold < 1e-3)\n", max(dlogp)))
cat(sprintf("median |Delta log10 p| = %.3e\n", median(dlogp)))
cat(sprintf("max rel |Delta va|     = %.3e\n", max(rel_va)))
cat(sprintf("max rel |Delta ve|     = %.3e\n", max(rel_ve)))

cat(sprintf("\n=== SPEED RESULTS (%d genes, 1 core, OPENBLAS_NUM_THREADS=1) ===\n", n_genes))
cat(sprintf("Reference SKAT_NULL_emmaX: null=%.2fs (%.2f ms/gene), test=%.2fs (%.2f ms/gene), total=%.2fs\n",
            t_null_B, 1000 * t_null_B / n_genes, t_test_B, 1000 * t_test_B / n_genes, t_b_total))
cat(sprintf("Mode A Rotated-REML:       setup=%.2fs, null=%.2fs (%.2f ms/gene), test=%.2fs (%.2f ms/gene), total=%.2fs\n",
            t_a_setup, t_null_A, 1000 * t_null_A / n_genes, t_test_A, 1000 * t_test_A / n_genes, t_a_total))
cat(sprintf("Null-fit speedup:          %.1fx\n", t_null_B / max(t_null_A, 1e-6)))
cat(sprintf("End-to-end speedup:        %.2fx\n", t_b_total / max(t_a_total, 1e-6)))
proj_min_20c <- (t_a_total / n_genes) * 28800 * 37 / 20 / 60
cat(sprintf("Projected 37 traits x 28,800 genes on 20 cores: %.1f min\n", proj_min_20c))

# Check worst 5 genes
ord <- order(dlogp, decreasing = TRUE)
top_dt <- data.table(
  gene = gnames[both_ok][ord[seq_len(min(5L, length(ord)))]],
  p_modeA = p_modeA[both_ok][ord[seq_len(min(5L, length(ord)))]],
  p_ref = p_ref[both_ok][ord[seq_len(min(5L, length(ord)))]],
  dlog10p = dlogp[ord[seq_len(min(5L, length(ord)))]]
)
print(top_dt)

stopifnot(sum(both_ok) >= 180L)
stopifnot(max(dlogp) < 1e-3)
cat("\nPARITY BENCHMARK PASSED!\n")
