#!/usr/bin/env Rscript
# Fast synthetic parity test for 05_skato_btxscan/skat/skato_exact_modeA.R
# Verifies exact rotated-REML Mode A matches reference SKAT::SKAT_NULL_emmaX + SKAT(method="SKATO")
# with zero external genomic files needed.

Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
if (!requireNamespace("SKAT", quietly = TRUE) || !requireNamespace("data.table", quietly = TRUE)) {
  cat("SKIP: SKAT or data.table not installed\n")
  quit(status = 0L)
}
suppressPackageStartupMessages({
  library(data.table)
  library(SKAT)
})

.script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
.script_dir <- if (length(.script_arg)) dirname(normalizePath(sub("^--file=", "", .script_arg[1]))) else getwd()
source(file.path(.script_dir, "..", "paths.R"))
source(sorghum_repo_path("05_skato_btxscan", "skat", "skato_exact_modeA.R"))

set.seed(20261208)
n <- 80L
M_bg <- matrix(rnorm(n * 40L), nrow = n, ncol = 40L)
K <- tcrossprod(M_bg) / 40.0
K <- 0.5 * (K + t(K))
eigK <- eigen(K, symmetric = TRUE)
s <- pmax(eigK$values, 0.0)
U <- eigK$vectors

PC <- matrix(rnorm(n * 3L), nrow = n, ncol = 3L)
X0 <- cbind(1.0, PC)
X0r <- crossprod(U, X0)
u <- as.vector(U %*% (sqrt(s) * rnorm(n, sd = 1.0)))
y <- 0.5 * PC[, 1] - 0.3 * PC[, 2] + u + rnorm(n, sd = 0.8)
yr <- as.vector(crossprod(U, y))
tg <- precompute_trait_grid(X0r, yr, s)

base_ref <- SKAT_NULL_emmaX(y ~ PC, K = K)

n_genes <- 8L
dlogp <- numeric(n_genes)
rel_va <- numeric(n_genes)
rel_ve <- numeric(n_genes)

for (g in seq_len(n_genes)) {
  # Synthetic gene with 4 rare variants + 5% missingness
  m_var <- 4L
  Z_num <- matrix(rbinom(n * m_var, 2L, prob = 0.06), nrow = n, ncol = m_var)
  miss <- matrix(runif(n * m_var) < 0.05, nrow = n, ncol = m_var)
  Z_num[miss] <- NA_integer_
  Z_raw <- matrix(as.raw(ifelse(is.na(Z_num), 255L, Z_num)), nrow = n, ncol = m_var)

  # Half with a local continuous covariate d, half without
  if (g %% 2L == 1L) {
    d <- rnorm(n)
    dr <- as.vector(crossprod(U, d))
    nf <- fit_reml_with_cov(dr, tg)$fit
    obj_ref <- SKAT_NULL_emmaX(y ~ PC + d, K = K)
  } else {
    nf <- tg$base_fit
    obj_ref <- base_ref
  }

  resA <- test_gene_modeA(Z_raw, U, nf, missing_cutoff = 0.20)
  Z_mat <- matrix(as.numeric(Z_num), nrow = n, ncol = m_var)
  p_ref <- suppressWarnings(SKAT(Z_mat, obj_ref, method = "SKATO", missing_cutoff = 0.20)$p.value)

  stopifnot(is.finite(resA$p), is.finite(p_ref), resA$p > 0, p_ref > 0)
  dlogp[g] <- abs(-log10(resA$p) - (-log10(p_ref)))
  rel_va[g] <- abs(nf$va - obj_ref$va) / max(obj_ref$va, 1e-12)
  rel_ve[g] <- abs(nf$ve - obj_ref$ve) / max(obj_ref$ve, 1e-12)
}

cat(sprintf("Synthetic Mode A parity (%d genes): max|dlog10p|=%.3e, max_rel_va=%.3e, max_rel_ve=%.3e\n",
            n_genes, max(dlogp), max(rel_va), max(rel_ve)))
stopifnot(max(dlogp) < 1e-3, max(rel_va) < 1e-4, max(rel_ve) < 1e-4)
cat("PASS: skato_exact_modeA.R synthetic parity verified!\n")
