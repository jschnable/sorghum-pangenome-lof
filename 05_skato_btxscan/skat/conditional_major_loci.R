#!/usr/bin/env Rscript
# Post-hoc conditional SKAT-O follow-up on validated major loci:
#   - Ma1 (chr6): ma1_class_v2.tsv allele-class dummies + T41602 (6:41602282 T)
#   - Dw2 (chr6): Sobic.006G067700 local BTx406 HMM dosage
#   - Dw3 (chr7): Sobic.007G163800 local BTx406 HMM dosage
#   - Dw1 (chr9): Sobic.009G229801 local BTx406 HMM dosage
#   - Y1  (chr1): v4_lof_calls/combined/results/allele_indicators_916.tsv (y1_anyLoF + y1ww_like)
#   - SbLAC14 (chr4): v4_lof_calls/combined/results/allele_indicators_916.tsv (lac14_anyLoF)
#
# Uses the exact Rotated-REML Mode A engine from `skato_exact_modeA.R` on PANICLE K_full + 5 PCs.

Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({
  library(data.table)
  library(SKAT)
})
setDTthreads(1L)

.script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
.script_dir <- if (length(.script_arg)) dirname(normalizePath(sub("^--file=", "", .script_arg[1]))) else getwd()
source(file.path(.script_dir, "..", "..", "paths.R"))

source(sorghum_repo_path("05_skato_btxscan", "skat", "skato_exact_modeA.R"))

parse_cond_args <- function(args) {
  cfg <- list(
    varset_dir = NULL,
    panicle_dir = sorghum_data_path("rv_clean_20261207", "inputs"),
    pheno = sorghum_data_path("rv_clean_20261207", "inputs", "pheno_37traits_int.tsv"),
    gene_cov = NULL,
    hits_tsv = NULL,
    out = NULL,
    ma1_class = sorghum_data_path("ma1_checks_20261103", "ma1_class_v2.tsv"),
    lof_ind = sorghum_data_path("v4_lof_calls", "combined", "results", "allele_indicators_916.tsv"),
    missing_cutoff = 0.20,
    exclude_samples = c("PI656060", "PI656061"),
    exclude_pi576348_color = FALSE
  )
  i <- 1L
  while (i <= length(args)) {
    a <- args[i]
    if (a == "--exclude-pi576348-color") { cfg$exclude_pi576348_color <- TRUE; i <- i + 1L }
    else if (grepl("^--exclude-pi576348-color=", a)) { cfg$exclude_pi576348_color <- as.logical(sub("^--exclude-pi576348-color=", "", a)); i <- i + 1L }
    else if (a == "--varset-dir") { cfg$varset_dir <- args[i + 1L]; i <- i + 2L }
    else if (a == "--panicle-dir") { cfg$panicle_dir <- args[i + 1L]; i <- i + 2L }
    else if (a == "--pheno") { cfg$pheno <- args[i + 1L]; i <- i + 2L }
    else if (a == "--gene-cov") { cfg$gene_cov <- args[i + 1L]; i <- i + 2L }
    else if (a == "--hits-tsv") { cfg$hits_tsv <- args[i + 1L]; i <- i + 2L }
    else if (a == "--out") { cfg$out <- args[i + 1L]; i <- i + 2L }
    else if (a == "--ma1-class") { cfg$ma1_class <- args[i + 1L]; i <- i + 2L }
    else if (a == "--lof-ind") { cfg$lof_ind <- args[i + 1L]; i <- i + 2L }
    else if (a == "--missing-cutoff") { cfg$missing_cutoff <- as.numeric(args[i + 1L]); i <- i + 2L }
    else stop("Unknown argument: ", a)
  }
  cfg
}

build_full_rank_matrix <- function(X) {
  # Drop constant/zero-variance non-intercept columns and orthogonalize/prune collinear columns
  keep <- rep(TRUE, ncol(X))
  if (ncol(X) > 1L) {
    for (j in 2L:ncol(X)) {
      v <- var(X[, j], na.rm = TRUE)
      if (!is.finite(v) || v <= 1e-12) keep[j] <- FALSE
    }
  }
  X <- X[, keep, drop = FALSE]
  qrX <- qr(X, tol = 1e-7)
  if (qrX$rank < ncol(X)) {
    X <- X[, qrX$pivot[seq_len(qrX$rank)], drop = FALSE]
  }
  X
}

run_conditional <- function(cfg) {
  pairs <- fread(cfg$hits_tsv)
  stopifnot(all(c("trait", "gene", "chrom") %in% names(pairs)))
  pairs <- unique(pairs[, .(trait, gene, chrom)])

  samp <- readLines(file.path(cfg$varset_dir, "samples.txt"))
  site <- fread(file.path(cfg$varset_dir, "sites.tsv"))
  site[, id := paste(chrom, pos, ref, alt, sep = ":")]
  site_hm <- site[class %in% c("H", "M") & gene %in% unique(pairs$gene)]
  uniq_ids <- unique(site_hm$id)
  site_hm[, var_col := match(id, uniq_ids)]
  G_raw <- load_hm_dosage_raw(file.path(cfg$varset_dir, "dosage.tsv.gz"), uniq_ids, length(samp))
  rownames(G_raw) <- samp
  sp_all <- split(site_hm$var_col, site_hm$gene)

  # Load local gene100 covariates (including Dw1/Dw2/Dw3 genes)
  need_cov_genes <- unique(c(pairs$gene, "Sobic.009G229801", "Sobic.006G067700", "Sobic.007G163800"))
  Dm <- fread(cfg$gene_cov)
  Dm <- Dm[gene %in% need_cov_genes]
  Dmat <- as.matrix(Dm[, ..samp]); storage.mode(Dmat) <- "double"; rownames(Dmat) <- Dm$gene

  # Load PANICLE K_full + 5 PCs
  pan_ids <- readLines(file.path(cfg$panicle_dir, "panicle_ids.txt"))
  K_dt <- fread(file.path(cfg$panicle_dir, "panicle_K_full.tsv.gz"))
  K <- as.matrix(K_dt[, -1L, with = FALSE]); storage.mode(K) <- "double"
  rownames(K) <- K_dt[[1L]]; colnames(K) <- colnames(K_dt)[-1L]
  pc_dt <- fread(file.path(cfg$panicle_dir, "panicle_pcs.tsv"))
  PC <- as.matrix(pc_dt[, -1L, with = FALSE]); storage.mode(PC) <- "double"; rownames(PC) <- pc_dt$genotype

  # Load Ma1 allele class + T41602
  ma1 <- fread(cfg$ma1_class)
  ma1[ma1 %in% c("K162N, Q270 uncalled"), ma1 := "K162N (prr37-2 type)"]
  if ("1-bp del (prr37-1)" %in% ma1$ma1) {
    ma1[, ma1 := relevel(factor(ma1), "1-bp del (prr37-1)")]
  } else {
    ma1[, ma1 := factor(ma1)]
  }
  X_ma1 <- model.matrix(~ ma1, data = ma1)[, -1L, drop = FALSE]
  rownames(X_ma1) <- ma1$line
  T41602 <- as.numeric(as.logical(ma1$T41602)); names(T41602) <- ma1$line

  # Load Y1 & SbLAC14 LoF indicators
  lof <- fread(cfg$lof_ind)
  Y1_mat <- as.matrix(lof[, .(y1_anyLoF = as.numeric(y1_anyLoF), y1ww_like = as.numeric(y1ww_like))])
  rownames(Y1_mat) <- lof$line
  LAC14_vec <- as.numeric(lof$lac14_anyLoF); names(LAC14_vec) <- lof$line

  ph <- fread(cfg$pheno)
  colour_traits <- grep("^seed_[Lab]_|intensity", setdiff(names(ph), "genotype"), value = TRUE)
  logdelta <- (0:100) / 100 * 20 - 10
  delta <- exp(logdelta)

  # Cache eigendecomposition per trait
  trait_eig <- list()
  get_trait_setup <- function(tr) {
    if (!is.null(trait_eig[[tr]])) return(trait_eig[[tr]])
    excl <- cfg$exclude_samples
    if (isTRUE(cfg$exclude_pi576348_color) && (tr %in% colour_traits)) excl <- union(excl, "PI576348")
    ok <- intersect(setdiff(ph$genotype[!is.na(ph[[tr]])], excl), intersect(samp, pan_ids))
    K_sub <- 0.5 * (K[ok, ok] + t(K[ok, ok]))
    eigK <- eigen(K_sub, symmetric = TRUE)
    obj <- list(
      ok = ok,
      ok_idx = match(ok, samp),
      y = ph[[tr]][match(ok, ph$genotype)],
      U = eigK$vectors,
      s = pmax(eigK$values, 0.0),
      yr = as.vector(crossprod(eigK$vectors, ph[[tr]][match(ok, ph$genotype)])),
      X0 = cbind(1.0, PC[ok, , drop = FALSE])
    )
    trait_eig[[tr]] <<- obj
    obj
  }

  out_rows <- vector("list", nrow(pairs))
  for (i in seq_len(nrow(pairs))) {
    tr <- pairs$trait[i]
    g <- pairs$gene[i]
    ch <- as.integer(pairs$chrom[i])
    if (!(g %in% names(sp_all))) next
    ts <- get_trait_setup(tr)
    ok <- ts$ok

    # Base design: 1 + 5 PCs + gene100 (if present)
    X_base <- ts$X0
    if (g %in% rownames(Dmat)) X_base <- cbind(X_base, gene100 = Dmat[g, ok])
    X_base <- build_full_rank_matrix(X_base)

    # Major-locus conditional covariates by chromosome
    cond_label <- "none"
    X_extra <- NULL
    if (ch == 6L) {
      cond_label <- "Ma1_class+T41602+Dw2_hmm"
      X_extra <- cbind(X_ma1[ok, , drop = FALSE], T41602 = T41602[ok])
      if ("Sobic.006G067700" %in% rownames(Dmat)) X_extra <- cbind(X_extra, Dw2_hmm = Dmat["Sobic.006G067700", ok])
    } else if (ch == 1L) {
      cond_label <- "Y1_LoF"
      X_extra <- Y1_mat[ok, , drop = FALSE]
    } else if (ch == 4L) {
      cond_label <- "SbLAC14_LoF"
      X_extra <- cbind(lac14_anyLoF = LAC14_vec[ok])
    } else if (ch == 7L && "Sobic.007G163800" %in% rownames(Dmat)) {
      cond_label <- "Dw3_hmm"
      X_extra <- cbind(Dw3_hmm = Dmat["Sobic.007G163800", ok])
    } else if (ch == 9L && "Sobic.009G229801" %in% rownames(Dmat)) {
      cond_label <- "Dw1_hmm"
      X_extra <- cbind(Dw1_hmm = Dmat["Sobic.009G229801", ok])
    }

    Z_raw <- G_raw[ts$ok_idx, sp_all[[g]], drop = FALSE]
    nf_base <- fit_reml_qr_full(crossprod(ts$U, X_base), ts$yr, ts$s, logdelta, delta)
    res_base <- if (nf_base$ok) test_gene_modeA(Z_raw, ts$U, nf_base, missing_cutoff = cfg$missing_cutoff) else list(p = NA_real_, n_var_postqc = 0L, n_carriers_postqc = 0L)

    if (!is.null(X_extra)) {
      # Impute any rare NA in external locus indicator to column mean so sample count stays matched
      for (cc in seq_len(ncol(X_extra))) {
        na_i <- is.na(X_extra[, cc])
        if (any(na_i)) X_extra[na_i, cc] <- mean(X_extra[, cc], na.rm = TRUE)
      }
      X_cond <- build_full_rank_matrix(cbind(X_base, X_extra))
      nf_cond <- fit_reml_qr_full(crossprod(ts$U, X_cond), ts$yr, ts$s, logdelta, delta)
      res_cond <- if (nf_cond$ok) test_gene_modeA(Z_raw, ts$U, nf_cond, missing_cutoff = cfg$missing_cutoff) else list(p = NA_real_)
      p_cond <- res_cond$p
    } else {
      p_cond <- res_base$p
    }

    out_rows[[i]] <- data.table(
      trait = tr, gene = g, chrom = ch, n_samples = length(ok),
      n_var_postqc = res_base$n_var_postqc, n_carriers_postqc = res_base$n_carriers_postqc,
      cond_locus = cond_label, p_base = res_base$p, p_cond = p_cond,
      mlog10p_base = ifelse(is.finite(res_base$p) & res_base$p > 0, -log10(res_base$p), NA_real_),
      mlog10p_cond = ifelse(is.finite(p_cond) & p_cond > 0, -log10(p_cond), NA_real_)
    )
  }
  out_dt <- rbindlist(out_rows)
  dir.create(dirname(cfg$out), recursive = TRUE, showWarnings = FALSE)
  fwrite(out_dt, cfg$out, sep = "\t")
  cat(sprintf("[Cond] Wrote %d conditional follow-up rows to %s\n", nrow(out_dt), cfg$out))
}

if (sys.nframe() == 0L) {
  cfg <- parse_cond_args(commandArgs(trailingOnly = TRUE))
  for (rf in c("varset_dir", "gene_cov", "hits_tsv", "out")) {
    if (is.null(cfg[[rf]])) stop("Missing required flag: --", gsub("_", "-", rf))
  }
  run_conditional(cfg)
}
