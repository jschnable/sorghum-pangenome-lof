#!/usr/bin/env Rscript
# Exact Rotated-REML + pure `optimal.adj` Davies SKAT-O solver (Mode A).
#
# Key design properties:
# - Uses PANICLE VanRaden K_full + 5 PCs (self-contained inputs).
# - Single-threaded BLAS per worker (`OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`).
# - Stores HM dosage matrix as compact column-major `raw` (uint8: 0,1,2,255=NA) ~300 MiB
#   shared across forked mclapply workers via Linux copy-on-write (<0.5 GiB RSS/worker).
# - Eigendecomposes K[ok, ok] = U diag(s) U' ONCE per trait, batch-rotates all gene100
#   covariates Dr = U' D', precomputes base X0 Schur terms on the 101-point logdelta grid,
#   solves exact per-gene REML (with weighted-QR fallback for any near-collinear covariate
#   and NO `ve/va < 0.01` truncation), and computes exact rotated (Score, Phi) passed to
#   `SKAT:::Met_SKAT_Get_Pvalue(..., method = "optimal.adj")` on all genes (Mode A).
# - Performs SKAT_MAIN_Check_Z-equivalent variant QC with `!is.na(sd)` guard, emitting
#   post-QC counts (`n_var_postqc`, `n_carriers_postqc`), `cov_used`, `va`, `ve`, and
#   `fit_status` (retaining failed genes with NA p-values in output so Bonferroni
#   denominators never silently shrink).
# - Explicit CLI flag `--exclude-pi576348-color` (default FALSE = keep PI576348 consistently
#   across all 37 traits, matching SDSU Nov 3 v2.4 rescan and PANICLE GWAS).

Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({
  library(data.table)
  library(SKAT)
  library(parallel)
})
if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
  RhpcBLASctl::blas_set_num_threads(1L)
  RhpcBLASctl::omp_set_num_threads(1L)
}
setDTthreads(1L)

if (!exists("sorghum_repo_path", mode = "function")) {
  .script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  .script_dir <- if (length(.script_arg)) dirname(normalizePath(sub("^--file=", "", .script_arg[1]))) else getwd()
  source(file.path(.script_dir, "..", "..", "paths.R"))
}

parse_args <- function(args) {
  cfg <- list(
    varset_dir = NULL,
    panicle_dir = NULL,
    pheno = NULL,
    gene_cov = NULL,
    out = NULL,
    traits = NULL,
    genes_file = NULL,
    max_genes = Inf,
    cores = 20L,
    missing_cutoff = 0.20,
    min_carriers = 3L,
    exclude_samples = c("PI656060", "PI656061"),
    exclude_pi576348_color = FALSE
  )
  i <- 1L
  while (i <= length(args)) {
    a <- args[i]
    if (a == "--exclude-pi576348-color") {
      cfg$exclude_pi576348_color <- TRUE
      i <- i + 1L
    } else if (grepl("^--exclude-pi576348-color=", a)) {
      raw_val <- tolower(sub("^--exclude-pi576348-color=", "", a))
      if (raw_val %in% c("true", "t", "1", "yes")) {
        cfg$exclude_pi576348_color <- TRUE
      } else if (raw_val %in% c("false", "f", "0", "no")) {
        cfg$exclude_pi576348_color <- FALSE
      } else {
        stop("Invalid boolean value for --exclude-pi576348-color: ", raw_val)
      }
      i <- i + 1L
    } else if (a == "--varset-dir") {
      cfg$varset_dir <- args[i + 1L]; i <- i + 2L
    } else if (a == "--panicle-dir") {
      cfg$panicle_dir <- args[i + 1L]; i <- i + 2L
    } else if (a == "--pheno") {
      cfg$pheno <- args[i + 1L]; i <- i + 2L
    } else if (a == "--gene-cov") {
      cfg$gene_cov <- args[i + 1L]; i <- i + 2L
    } else if (a == "--out") {
      cfg$out <- args[i + 1L]; i <- i + 2L
    } else if (a == "--traits") {
      cfg$traits <- strsplit(args[i + 1L], ",", fixed = TRUE)[[1]]; i <- i + 2L
    } else if (a == "--genes-file") {
      cfg$genes_file <- args[i + 1L]; i <- i + 2L
    } else if (a == "--max-genes") {
      cfg$max_genes <- as.integer(args[i + 1L]); i <- i + 2L
    } else if (a == "--cores") {
      cfg$cores <- as.integer(args[i + 1L]); i <- i + 2L
    } else if (a == "--missing-cutoff") {
      cfg$missing_cutoff <- as.numeric(args[i + 1L]); i <- i + 2L
    } else if (a == "--min-carriers") {
      cfg$min_carriers <- as.integer(args[i + 1L]); i <- i + 2L
    } else if (a == "--exclude-samples") {
      val <- args[i + 1L]
      cfg$exclude_samples <- if (nzchar(val)) strsplit(val, ",", fixed = TRUE)[[1]] else character(0)
      i <- i + 2L
    } else {
      stop("Unknown argument: ", a)
    }
  }
  cfg
}

# ---- Exact weighted-QR REML log-likelihood and derivative in rotated U-space ----
# Works for arbitrary full-rank Xr (n x q), returns list(ll, dll, yPy, yP2y, trP, qrX)
reml_eval_qr <- function(logd, Xr, yr, s, logdetXtX) {
  n <- length(yr)
  q <- ncol(Xr)
  d <- exp(logd)
  sd_val <- s + d
  w <- 1.0 / sd_val
  sw <- sqrt(w)
  Xw <- Xr * sw
  qrX <- qr(Xw)
  if (qrX$rank < q) {
    return(list(ok = FALSE, ll = -Inf, dll = NA_real_))
  }
  Q <- qr.Q(qrX)
  R <- qr.R(qrX)
  yw <- sw * yr
  rw <- yw - as.vector(Q %*% crossprod(Q, yw))
  yPy <- sum(rw * rw)
  if (!is.finite(yPy) || yPy <= 0) {
    return(list(ok = FALSE, ll = -Inf, dll = NA_real_))
  }
  ur <- sw * rw
  yP2y <- sum(ur * ur)
  trP <- sum(w) - sum((Q * sw)^2)
  logdetH <- sum(log(sd_val))
  logdetXWX <- 2.0 * sum(log(abs(diag(R))))
  ll <- 0.5 * ((n - q) * (log((n - q) / (2.0 * pi)) - 1.0 - log(yPy)) - (logdetH + logdetXWX - logdetXtX))
  dll <- 0.5 * d * ((n - q) * (yP2y / yPy) - trP)
  list(ok = TRUE, ll = ll, dll = dll, yPy = yPy, yP2y = yP2y, trP = trP)
}

# Solve exact REML null model for rotated Xr (n x q) given precomputed grid or directly via QR
fit_reml_qr_full <- function(Xr, yr, s, logdelta, delta, esp = 1e-10) {
  n <- length(yr)
  q <- ncol(Xr)
  m <- length(logdelta)
  logdetXtX <- as.numeric(determinant(crossprod(Xr), logarithm = TRUE)$modulus)
  LL <- numeric(m)
  dLL <- numeric(m)
  for (k in seq_len(m)) {
    ev <- reml_eval_qr(logdelta[k], Xr, yr, s, logdetXtX)
    if (!ev$ok) return(list(ok = FALSE))
    LL[k] <- ev$ll
    dLL[k] <- ev$dll
  }
  solve_from_grid(LL, dLL, Xr, yr, s, logdelta, logdetXtX, esp)
}

solve_from_grid <- function(LL, dLL, Xr, yr, s, logdelta, logdetXtX, esp = 1e-10) {
  m <- length(logdelta)
  n <- length(yr)
  q <- ncol(Xr)
  opt_ld <- numeric(0)
  opt_ll <- numeric(0)
  if (is.finite(dLL[1L]) && dLL[1L] < esp) {
    opt_ld <- c(opt_ld, logdelta[1L])
    opt_ll <- c(opt_ll, LL[1L])
  }
  if ((is.finite(dLL[m]) && dLL[m] > -esp) || (is.finite(dLL[m - 1L]) && dLL[m - 1L] > -esp)) {
    opt_ld <- c(opt_ld, logdelta[m])
    opt_ll <- c(opt_ll, LL[m])
  }
  f_dll <- function(ld) reml_eval_qr(ld, Xr, yr, s, logdetXtX)$dll
  for (i in seq_len(m - 1L)) {
    if (is.finite(dLL[i]) && is.finite(dLL[i + 1L]) &&
        (dLL[i] >= 0) && (dLL[i + 1L] <= 0) && (dLL[i] > 0 || dLL[i + 1L] < 0)) {
      rt <- tryCatch(
        uniroot(f_dll, lower = logdelta[i], upper = logdelta[i + 1L], tol = 1e-8)$root,
        error = function(e) NA_real_
      )
      if (is.finite(rt)) {
        ev <- reml_eval_qr(rt, Xr, yr, s, logdetXtX)
        if (ev$ok && is.finite(ev$ll)) {
          opt_ld <- c(opt_ld, rt)
          opt_ll <- c(opt_ll, ev$ll)
        }
      }
    }
  }
  # Always include the best finite grid point so an interior peak can never be missed
  fin_ll <- which(is.finite(LL))
  if (length(fin_ll) > 0L) {
    best_i <- fin_ll[which.max(LL[fin_ll])]
    opt_ld <- c(opt_ld, logdelta[best_i])
    opt_ll <- c(opt_ll, LL[best_i])
  }
  if (length(opt_ld) == 0L) return(list(ok = FALSE))
  best_ld <- opt_ld[which.max(opt_ll)]
  maxdelta <- exp(best_ld)
  ev_best <- reml_eval_qr(best_ld, Xr, yr, s, logdetXtX)
  if (!ev_best$ok) return(list(ok = FALSE))
  va <- ev_best$yPy / (n - q)
  ve <- va * maxdelta
  if (!is.finite(va) || !is.finite(ve) || (va <= 0 && ve <= 0)) return(list(ok = FALSE))

  # Final exact QR factorization with V^{-1} = U diag(w_tilde) U'
  w_tilde <- 1.0 / (va * s + ve)
  sw_tilde <- sqrt(w_tilde)
  qr_fin <- qr(Xr * sw_tilde)
  if (qr_fin$rank < q) return(list(ok = FALSE))
  Q_tilde <- qr.Q(qr_fin)
  yw_tilde <- sw_tilde * yr
  rw_tilde <- yw_tilde - as.vector(Q_tilde %*% crossprod(Q_tilde, yw_tilde))
  res_r <- sw_tilde * rw_tilde
  list(ok = TRUE, va = va, ve = ve, sw_tilde = sw_tilde, Q_tilde = Q_tilde, res_r = res_r)
}

# Precompute trait-level base X0 Schur structures on the 101-point logdelta grid
precompute_trait_grid <- function(X0r, yr, s, ngrids = 100L, llim = -10, ulim = 10, esp = 1e-10) {
  n <- length(yr)
  qr0_init <- qr(X0r, tol = 1e-7)
  if (qr0_init$rank < ncol(X0r)) {
    X0r <- X0r[, qr0_init$pivot[seq_len(qr0_init$rank)], drop = FALSE]
  }
  q0 <- ncol(X0r)
  if (n <= q0 + 1L) stop("Insufficient degrees of freedom: n=", n, ", q0=", q0)
  logdelta <- (0:ngrids) / ngrids * (ulim - llim) + llim
  delta <- exp(logdelta)
  m <- length(logdelta)

  W_mat <- matrix(0.0, n, m)
  W2_mat <- matrix(0.0, n, m)
  U0_mat <- matrix(0.0, n, m)
  WU0_mat <- matrix(0.0, n, m)
  A_inv <- array(0.0, dim = c(q0, q0, m))
  A2_arr <- array(0.0, dim = c(q0, q0, m))
  c_u0 <- matrix(0.0, q0, m)
  yPy0 <- numeric(m)
  yP2y0 <- numeric(m)
  trP0 <- numeric(m)
  logdetH <- numeric(m)
  logdetA <- numeric(m)

  for (k in seq_len(m)) {
    sd_val <- s + delta[k]
    w <- 1.0 / sd_val
    w2 <- w * w
    W_mat[, k] <- w
    W2_mat[, k] <- w2
    logdetH[k] <- sum(log(sd_val))

    Ak <- crossprod(X0r, X0r * w)
    cholA <- chol(Ak)
    Ainv_k <- chol2inv(cholA)
    A_inv[, , k] <- Ainv_k
    logdetA[k] <- 2.0 * sum(log(diag(cholA)))

    A2k <- crossprod(X0r, X0r * w2)
    A2_arr[, , k] <- A2k
    beta0 <- as.vector(Ainv_k %*% crossprod(X0r, yr * w))
    r0 <- yr - as.vector(X0r %*% beta0)
    u0 <- w * r0
    U0_mat[, k] <- u0
    WU0_mat[, k] <- w * u0
    c_u0[, k] <- as.vector(crossprod(X0r, w * u0))
    yPy0[k] <- sum(r0 * u0)
    yP2y0[k] <- sum(u0 * u0)
    trP0[k] <- sum(w) - sum(Ainv_k * A2k)
  }

  # Orthonormal basis of X0r for unweighted collinearity check
  Q0_unw <- qr.Q(qr(X0r))
  logdetX0tX0 <- as.numeric(determinant(crossprod(X0r), logarithm = TRUE)$modulus)
  base_fit <- fit_reml_qr_full(X0r, yr, s, logdelta, delta, esp = esp)

  list(
    n = n, q0 = q0, m = m, logdelta = logdelta, delta = delta, esp = esp,
    W_mat = W_mat, W2_mat = W2_mat, U0_mat = U0_mat, WU0_mat = WU0_mat,
    A_inv = A_inv, A2_arr = A2_arr, c_u0 = c_u0,
    yPy0 = yPy0, yP2y0 = yP2y0, trP0 = trP0,
    logdetH = logdetH, logdetA = logdetA,
    Q0_unw = Q0_unw, logdetX0tX0 = logdetX0tX0,
    X0r = X0r, yr = yr, s = s, base_fit = base_fit
  )
}

# Fast exact Schur-complement REML fit for Xr = cbind(X0r, dr)
fit_reml_with_cov <- function(dr, tg) {
  n <- tg$n
  q <- tg$q0 + 1L
  m <- tg$m

  # Check unweighted relative collinearity with X0r
  dr_norm2 <- sum(dr * dr)
  if (!is.finite(dr_norm2) || dr_norm2 <= 0) {
    return(list(fit = tg$base_fit, cov_used = FALSE))
  }
  dr_perp <- dr - as.vector(tg$Q0_unw %*% crossprod(tg$Q0_unw, dr))
  perp_norm2 <- sum(dr_perp * dr_perp)
  if (!is.finite(perp_norm2) || perp_norm2 <= 1e-10 * dr_norm2) {
    return(list(fit = tg$base_fit, cov_used = FALSE))
  }

  Xr <- cbind(tg$X0r, dr)
  logdetXtX <- tg$logdetX0tX0 + log(perp_norm2)

  dr2 <- dr * dr
  X0_dr <- tg$X0r * dr
  # Combine (dr2, dr) into 2-column matrix and compute grid projections via tiny BLAS calls
  c_vec <- as.vector(crossprod(dr2, tg$W_mat))
  c2_vec <- as.vector(crossprod(dr2, tg$W2_mat))
  ty_vec <- as.vector(crossprod(dr, tg$U0_mat))
  ty2_vec <- as.vector(crossprod(dr, tg$WU0_mat))
  B <- crossprod(X0_dr, tg$W_mat)
  B2 <- crossprod(X0_dr, tg$W2_mat)

  LL <- numeric(m)
  dLL <- numeric(m)
  A_inv <- tg$A_inv
  A2_arr <- tg$A2_arr
  c_u0 <- tg$c_u0

  for (k in seq_len(m)) {
    bk <- B[, k]
    vk <- as.vector(A_inv[, , k] %*% bk)
    gam <- c_vec[k] - sum(bk * vk)
    if (!is.finite(gam) || gam <= 1e-10 * c_vec[k]) {
      # Near-collinear under weight w_k: exact weighted QR fallback for this grid point
      ev <- reml_eval_qr(tg$logdelta[k], Xr, tg$yr, tg$s, logdetXtX)
      if (!ev$ok) return(list(fit = tg$base_fit, cov_used = FALSE))
      LL[k] <- ev$ll
      dLL[k] <- ev$dll
    } else {
      ty <- ty_vec[k]
      yPy <- tg$yPy0[k] - (ty * ty) / gam
      if (!is.finite(yPy) || yPy <= 0) {
        ev <- reml_eval_qr(tg$logdelta[k], Xr, tg$yr, tg$s, logdetXtX)
        if (!ev$ok) return(list(fit = tg$base_fit, cov_used = FALSE))
        LL[k] <- ev$ll
        dLL[k] <- ev$dll
      } else {
        alpha <- ty / gam
        vd_norm2 <- c2_vec[k] - 2.0 * sum(B2[, k] * vk) + sum(vk * as.vector(A2_arr[, , k] %*% vk))
        u0_vd <- ty2_vec[k] - sum(c_u0[, k] * vk)
        yP2y <- tg$yP2y0[k] - 2.0 * alpha * u0_vd + (alpha * alpha) * vd_norm2
        trP <- tg$trP0[k] - vd_norm2 / gam
        logdet_all <- tg$logdetH[k] + tg$logdetA[k] + log(gam) - logdetXtX
        LL[k] <- 0.5 * ((n - q) * (log((n - q) / (2.0 * pi)) - 1.0 - log(yPy)) - logdet_all)
        dLL[k] <- 0.5 * tg$delta[k] * ((n - q) * (yP2y / yPy) - trP)
      }
    }
  }

  fit <- solve_from_grid(LL, dLL, Xr, tg$yr, tg$s, tg$logdelta, logdetXtX, esp = tg$esp)
  if (!fit$ok) {
    return(list(fit = tg$base_fit, cov_used = FALSE))
  }
  list(fit = fit, cov_used = TRUE)
}

# ---- Variant QC + SKAT_MAIN_Check_Z parity + exact Mode A optimal.adj Davies ----
SKATO_RCORR <- c(0, 0.1^2, 0.2^2, 0.3^2, 0.5^2, 0.5, 1)

test_gene_modeA <- function(Z_raw, U, null_fit, missing_cutoff = 0.20, weights_beta = c(1, 25)) {
  n <- nrow(Z_raw)
  m_pre <- ncol(Z_raw)
  # Decode raw bytes: 0,1,2 -> numeric; 255 -> NA
  Z <- matrix(as.numeric(Z_raw), nrow = n, ncol = m_pre)
  Z[Z_raw == as.raw(255L)] <- NA_real_

  # Post-QC variant filter (SKAT_MAIN_Check_Z parity + !is.na(sd) guard)
  keep <- logical(m_pre)
  maf_raw <- numeric(m_pre)
  for (j in seq_len(m_pre)) {
    col <- Z[, j]
    n_miss <- sum(is.na(col))
    miss_rate <- n_miss / n
    if (miss_rate < missing_cutoff && (n - n_miss) >= 2L) {
      sd1 <- sd(col, na.rm = TRUE)
      if (!is.na(sd1) && sd1 > 0) {
        mf <- mean(col, na.rm = TRUE) / 2.0
        if (is.finite(mf) && mf < 1.0) {
          keep[j] <- TRUE
          maf_raw[j] <- mf
        }
      }
    }
  }

  n_var_postqc <- sum(keep)
  if (n_var_postqc == 0L) {
    return(list(p = NA_real_, n_var_postqc = 0L, n_carriers_postqc = 0L, status = "no_polymorphic_postqc"))
  }

  Zq <- Z[, keep, drop = FALSE]
  # Pre-imputation carrier count on post-QC variants
  n_carriers_postqc <- sum(rowSums(Zq > 0, na.rm = TRUE) > 0)

  # Impute missing entries to 2*MAF (= col mean) and flip if MAF > 0.5 (exact SKAT parity)
  for (j in seq_len(n_var_postqc)) {
    col <- Zq[, j]
    na_idx <- which(is.na(col))
    if (length(na_idx) > 0L) {
      col[na_idx] <- mean(col, na.rm = TRUE)
    }
    mf <- mean(col) / 2.0
    if (mf > 0.5) {
      col <- 2.0 - col
    }
    Zq[, j] <- col
  }

  maf_post <- colMeans(Zq) / 2.0
  poly <- which(maf_post > 0 & maf_post <= 0.5)
  if (length(poly) == 0L) {
    return(list(p = NA_real_, n_var_postqc = 0L, n_carriers_postqc = 0L, status = "no_polymorphic_postimpute"))
  }
  if (length(poly) < n_var_postqc) {
    Zq <- Zq[, poly, drop = FALSE]
    maf_post <- maf_post[poly]
    n_var_postqc <- length(poly)
  }

  w_beta <- dbeta(maf_post, weights_beta[1L], weights_beta[2L])
  Zw <- Zq * rep(w_beta, each = n)

  # Exact Score and guaranteed-PSD Phi in rotated U-space via projected Z_proj = (I - Q Q') Zwr
  Zr <- crossprod(U, Zw)
  Score <- as.vector(crossprod(Zr, null_fit$res_r))
  Zwr <- Zr * null_fit$sw_tilde
  QtZ <- crossprod(null_fit$Q_tilde, Zwr)
  Z_proj <- Zwr - null_fit$Q_tilde %*% QtZ
  Phi <- crossprod(Z_proj)
  Phi <- 0.5 * (Phi + t(Phi))

  res <- tryCatch(
    suppressWarnings(
      SKAT:::Met_SKAT_Get_Pvalue(
        Score = Score,
        Phi = Phi,
        r.corr = SKATO_RCORR,
        method = "optimal.adj"
      )
    ),
    error = function(e) list(p.value = NA_real_, err = conditionMessage(e))
  )
  raw_p <- if (is.null(res$p.value)) NA_real_ else as.numeric(res$p.value)
  pval <- if (!is.finite(raw_p) || raw_p < 0 || raw_p > 1) NA_real_ else raw_p
  status <- if (is.na(pval)) paste0("skat_error:", if (!is.null(res$err)) res$err else "invalid_p") else "ok"
  list(p = pval, n_var_postqc = as.integer(n_var_postqc), n_carriers_postqc = as.integer(n_carriers_postqc), status = status)
}

# ---- Compact raw dosage loader via Python byte packer (zero R CHARSXP string-pool bloat) ----
load_hm_dosage_raw <- function(dosage_path, keep_ids, n_samples) {
  n_keep <- length(keep_ids)
  packer <- sorghum_repo_path("05_skato_btxscan", "skat", "pack_dosage_raw.py")
  tmp_ids <- tempfile(pattern = "hm_ids_", fileext = ".txt")
  tmp_bin <- tempfile(pattern = "hm_dos_", fileext = ".bin")
  on.exit(unlink(c(tmp_ids, tmp_bin)), add = TRUE)

  writeLines(keep_ids, tmp_ids)
  status <- system2(
    "python3",
    c(packer, "--dosage", dosage_path, "--ids-file", tmp_ids,
      "--n-samples", as.character(n_samples), "--out-bin", tmp_bin),
    stdout = FALSE
  )
  if (status != 0L) stop("pack_dosage_raw.py failed with exit code ", status)
  n_bytes <- as.numeric(n_samples) * as.numeric(n_keep)
  raw_vec <- readBin(tmp_bin, what = "raw", n = n_bytes)
  if (length(raw_vec) != n_bytes) stop("Short read from packed dosage binary")
  dim(raw_vec) <- c(n_samples, n_keep)
  raw_vec
}

# ---- Main runner ----
run_skato_modeA <- function(cfg) {
  t0 <- proc.time()[["elapsed"]]
  cat(sprintf("[ModeA] Loading varset from %s\n", cfg$varset_dir))
  samp <- readLines(file.path(cfg$varset_dir, "samples.txt"))
  site <- fread(file.path(cfg$varset_dir, "sites.tsv"))
  site[, id := paste(chrom, pos, ref, alt, sep = ":")]
  site_hm <- site[class %in% c("H", "M")]
  if (!is.null(cfg$genes_file)) {
    keep_g <- readLines(cfg$genes_file)
    site_hm <- site_hm[gene %in% keep_g]
  }
  if (is.finite(cfg$max_genes)) {
    ug <- unique(site_hm$gene)
    if (length(ug) > cfg$max_genes) {
      site_hm <- site_hm[gene %in% ug[seq_len(cfg$max_genes)]]
    }
  }

  uniq_ids <- unique(site_hm$id)
  site_hm[, var_col := match(id, uniq_ids)]
  stopifnot(!anyNA(site_hm$var_col))

  cat(sprintf("[ModeA] Loading compact raw dosage (%d samples x %d unique HM variants)...\n", length(samp), length(uniq_ids)))
  G_raw <- load_hm_dosage_raw(file.path(cfg$varset_dir, "dosage.tsv.gz"), uniq_ids, length(samp))
  rownames(G_raw) <- samp

  sp_all <- split(site_hm$var_col, site_hm$gene)
  gpos <- site_hm[, .(chrom = chrom[1L], pos = min(pos)), by = gene]
  setkey(gpos, gene)

  # Load local BTx406 gene100 covariate (filter to tested genes BEFORE converting to matrix)
  Dm <- fread(cfg$gene_cov)
  Dm <- Dm[gene %in% names(sp_all)]
  D_genes <- Dm$gene
  Dmat <- as.matrix(Dm[, ..samp])
  storage.mode(Dmat) <- "double"
  rownames(Dmat) <- D_genes
  rm(Dm, site, site_hm)
  invisible(gc(verbose = FALSE))

  # Load self-contained PANICLE K_full + 5 PCs
  pan_ids <- readLines(file.path(cfg$panicle_dir, "panicle_ids.txt"))
  K_dt <- fread(file.path(cfg$panicle_dir, "panicle_K_full.tsv.gz"))
  K_rn <- K_dt[[1L]]
  K <- as.matrix(K_dt[, -1L, with = FALSE])
  storage.mode(K) <- "double"
  rownames(K) <- K_rn
  colnames(K) <- colnames(K_dt)[-1L]
  rm(K_dt)
  stopifnot(identical(rownames(K), pan_ids), identical(colnames(K), pan_ids))

  pc_dt <- fread(file.path(cfg$panicle_dir, "panicle_pcs.tsv"))
  PC <- as.matrix(pc_dt[, -1L, with = FALSE])
  storage.mode(PC) <- "double"
  rownames(PC) <- pc_dt$genotype
  rm(pc_dt)

  # Load phenotypes
  ph <- fread(cfg$pheno)
  all_traits <- setdiff(names(ph), "genotype")
  traits <- if (!is.null(cfg$traits)) intersect(cfg$traits, all_traits) else all_traits
  if (length(traits) == 0L) stop("No matching traits found in ", cfg$pheno)
  colour_traits <- grep("^seed_[Lab]_|intensity", all_traits, value = TRUE)

  cat(sprintf("[ModeA] Ready in %.1fs: %d genes, %d traits, cores=%d, exclude_pi576348_color=%s, missing_cutoff=%.2f\n",
              proc.time()[["elapsed"]] - t0, length(sp_all), length(traits), cfg$cores,
              as.character(cfg$exclude_pi576348_color), cfg$missing_cutoff))
  invisible(gc(verbose = FALSE))

  run_one_trait <- function(tr) {
    tt0 <- proc.time()[["elapsed"]]
    excl <- cfg$exclude_samples
    if (isTRUE(cfg$exclude_pi576348_color) && (tr %in% colour_traits)) {
      excl <- union(excl, "PI576348")
    }
    ok <- setdiff(ph$genotype[!is.na(ph[[tr]])], excl)
    ok <- intersect(ok, intersect(samp, pan_ids))
    ok_g_idx <- match(ok, samp)
    y <- ph[[tr]][match(ok, ph$genotype)]

    # Pre-QC carrier count per gene (fast raw check: byte == 1 or 2)
    n_genes_all <- length(sp_all)
    gnames_all <- names(sp_all)
    ncar_pre <- integer(n_genes_all)
    for (gi in seq_len(n_genes_all)) {
      ix <- sp_all[[gi]]
      sub_r <- G_raw[ok_g_idx, ix, drop = FALSE]
      if (length(ix) == 1L) {
        ncar_pre[gi] <- sum(sub_r == as.raw(1L) | sub_r == as.raw(2L))
      } else {
        ncar_pre[gi] <- sum(rowSums(sub_r == as.raw(1L) | sub_r == as.raw(2L)) > 0L)
      }
    }
    keep_g <- which(ncar_pre >= cfg$min_carriers)
    sp <- sp_all[keep_g]
    gnames <- names(sp)
    ncar_pre <- ncar_pre[keep_g]
    n_tested <- length(sp)
    if (n_tested == 0L) {
      return(data.table(
        trait = character(), gene = character(), chrom = integer(), pos = integer(),
        n_samples = integer(), n_var_preqc = integer(), n_carriers_preqc = integer(),
        n_var_postqc = integer(), n_carriers_postqc = integer(),
        cov_used = logical(), va = numeric(), ve = numeric(), p = numeric(), fit_status = character()
      ))
    }

    # Eigendecompose K[ok, ok] ONCE for this trait
    K_sub <- K[ok, ok, drop = FALSE]
    K_sub <- 0.5 * (K_sub + t(K_sub))
    eigK <- eigen(K_sub, symmetric = TRUE)
    s <- pmax(eigK$values, 0.0)
    U <- eigK$vectors
    yr <- as.vector(crossprod(U, y))
    X0 <- cbind(1.0, PC[ok, , drop = FALSE])
    X0r <- crossprod(U, X0)
    tg <- precompute_trait_grid(X0r, yr, s)
    if (!tg$base_fit$ok) {
      stop("Base REML null model failed for trait ", tr)
    }

    # Rotate gene100 covariates in bounded 2000-gene blocks (~14 MiB/block instead of ~200 MiB)
    has_cov <- gnames %in% rownames(Dmat)
    p_out <- rep(NA_real_, n_tested)
    nvar_post <- integer(n_tested)
    ncar_post <- integer(n_tested)
    cov_used <- logical(n_tested)
    va_out <- rep(NA_real_, n_tested)
    ve_out <- rep(NA_real_, n_tested)
    status_out <- character(n_tested)

    blk_sz <- 2000L
    for (b0 in seq(1L, n_tested, by = blk_sz)) {
      b1 <- min(b0 + blk_sz - 1L, n_tested)
      b_idx <- b0:b1
      b_has <- which(has_cov[b_idx])
      Dr_blk <- NULL
      if (length(b_has) > 0L) {
        D_sub <- Dmat[gnames[b_idx[b_has]], ok, drop = FALSE]
        Dr_blk <- crossprod(U, t(D_sub))
        rm(D_sub)
      }
      has_local <- integer(length(b_idx))
      if (length(b_has) > 0L) has_local[b_has] <- seq_len(length(b_has))

      for (k_loc in seq_along(b_idx)) {
        j <- b_idx[k_loc]
        if (has_local[k_loc] > 0L) {
          nf_res <- fit_reml_with_cov(Dr_blk[, has_local[k_loc]], tg)
          nf <- nf_res$fit
          cov_used[j] <- nf_res$cov_used
        } else {
          nf <- tg$base_fit
          cov_used[j] <- FALSE
        }
        va_out[j] <- nf$va
        ve_out[j] <- nf$ve

        Z_raw <- G_raw[ok_g_idx, sp[[j]], drop = FALSE]
        res_j <- test_gene_modeA(Z_raw, U, nf, missing_cutoff = cfg$missing_cutoff)
        p_out[j] <- res_j$p
        nvar_post[j] <- res_j$n_var_postqc
        ncar_post[j] <- res_j$n_carriers_postqc
        status_out[j] <- res_j$status
      }
      rm(Dr_blk)
    }

    # Log worker private + total RSS for transparent memory verification
    st_lines <- tryCatch(readLines("/proc/self/status"), error = function(e) character(0))
    rss_kb <- suppressWarnings(as.numeric(sub(".*:[[:space:]]*([0-9]+).*", "\\1", grep("^VmRSS:", st_lines, value = TRUE)[1L])))
    rss_anon_kb <- suppressWarnings(as.numeric(sub(".*:[[:space:]]*([0-9]+).*", "\\1", grep("^RssAnon:", st_lines, value = TRUE)[1L])))
    cat(sprintf("[ModeA] worker_rss=%.3f GiB (anon=%.3f GiB)\n", rss_kb / 1048576, rss_anon_kb / 1048576))

    dt_out <- data.table(
      trait = tr,
      gene = gnames,
      chrom = gpos[gnames, chrom],
      pos = gpos[gnames, pos],
      n_samples = length(ok),
      n_var_preqc = lengths(sp),
      n_carriers_preqc = ncar_pre,
      n_var_postqc = nvar_post,
      n_carriers_postqc = ncar_post,
      cov_used = cov_used,
      va = va_out,
      ve = ve_out,
      p = p_out,
      fit_status = status_out
    )
    dt_elapsed <- proc.time()[["elapsed"]] - tt0
    n_ok <- sum(status_out == "ok")
    lam <- if (n_ok > 0L) median(qchisq(pmax(p_out[status_out == "ok"], 1e-300), df = 1, lower.tail = FALSE)) / qchisq(0.5, 1) else NA_real_
    cat(sprintf("[ModeA] %-42s n=%3d genes=%5d ok=%5d lam=%.3f elapsed=%.1fs\n",
                tr, length(ok), n_tested, n_ok, lam, dt_elapsed))
    dt_out
  }

  nc <- min(as.integer(cfg$cores), length(traits))
  res_list <- if (nc <= 1L) {
    lapply(traits, run_one_trait)
  } else {
    mclapply(traits, run_one_trait, mc.cores = nc, mc.preschedule = FALSE)
  }
  bad <- vapply(res_list, function(x) inherits(x, "try-error") || is.null(x), logical(1))
  if (any(bad)) {
    stop("Worker error on traits: ", paste(traits[bad], collapse = ", "))
  }
  res <- rbindlist(res_list)
  dir.create(dirname(cfg$out), recursive = TRUE, showWarnings = FALSE)
  fwrite(res, cfg$out, sep = "\t")
  cat(sprintf("[ModeA] Wrote %d rows to %s (total %.1fs)\n", nrow(res), cfg$out, proc.time()[["elapsed"]] - t0))
}

if (sys.nframe() == 0L) {
  cfg <- parse_args(commandArgs(trailingOnly = TRUE))
  req_fields <- c("varset_dir", "panicle_dir", "pheno", "gene_cov", "out")
  for (rf in req_fields) {
    if (is.null(cfg[[rf]])) stop("Missing required flag: --", gsub("_", "-", rf))
  }
  run_skato_modeA(cfg)
}
