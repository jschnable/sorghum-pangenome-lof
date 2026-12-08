# Centralized path and dataset-layout helper for R scripts in sorghum-pangenome-lof.
# Source this file from any R script in the repository, e.g.:
#   source(file.path(repo_root, "paths.R"))
# All locations can be overridden via SORGHUM_* environment variables
# (see config.env.example).

find_repo_root <- function(start = getwd()) {
  cur <- normalizePath(start, winslash = "/", mustWork = FALSE)
  for (i in seq_len(10)) {
    if (file.exists(file.path(cur, "paths.R")) && file.exists(file.path(cur, "paths.py"))) {
      return(cur)
    }
    parent <- dirname(cur)
    if (identical(parent, cur)) break
    cur <- parent
  }
  stop("Could not locate sorghum-pangenome-lof repository root from: ", start)
}

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = FALSE)))
  }
  return(getwd())
}

SORGHUM_REPO_ROOT <- tryCatch(
  find_repo_root(get_script_dir()),
  error = function(e) find_repo_root(getwd())
)

.sorghum_env <- function(var, default) {
  val <- Sys.getenv(var, unset = "")
  if (nzchar(val)) path.expand(val) else default
}

SORGHUM_DATA_DIR <- .sorghum_env("SORGHUM_DATA_DIR", file.path(SORGHUM_REPO_ROOT, "data"))
SORGHUM_COMMON_DATA_DIR <- .sorghum_env("SORGHUM_COMMON_DATA_DIR", file.path(SORGHUM_DATA_DIR, "Common_Data"))
SORGHUM_OUT_DIR <- .sorghum_env("SORGHUM_OUT_DIR", file.path(SORGHUM_DATA_DIR, "outputs"))
SORGHUM_PHENO_V24_DIR <- .sorghum_env(
  "SORGHUM_PHENO_V24_DIR",
  file.path(SORGHUM_COMMON_DATA_DIR, "Phenotypes", "Sorghum", "sorghum_trait_data_v2.4", "per_location_traits")
)

.sorghum_detect_layout <- function() {
  raw <- tolower(trimws(Sys.getenv("SORGHUM_DATA_LAYOUT", unset = "auto")))
  if (raw %in% c("workspace", "canonical")) return(raw)
  if (!(raw %in% c("", "auto"))) {
    stop("Invalid SORGHUM_DATA_LAYOUT='", raw, "'; expected 'auto', 'workspace', or 'canonical'")
  }
  if (dir.exists(file.path(SORGHUM_DATA_DIR, "04_downstream")) &&
      !dir.exists(file.path(SORGHUM_DATA_DIR, "v5_downstream"))) {
    return("canonical")
  }
  return("workspace")
}

SORGHUM_DATA_LAYOUT <- .sorghum_detect_layout()

SORGHUM_DATASET_LAYOUTS <- list(
  blues       = list(workspace = "blues_v24",                     canonical = "01_blues",             env = "SORGHUM_BLUES_DIR"),
  blues_v23   = list(workspace = "blues_v23",                     canonical = "01_blues_prev",        env = "SORGHUM_BLUES_PREV_DIR"),
  gwas_lab    = list(workspace = "gwas_panicle_lab_v24_20261114", canonical = "01_gwas_lab",          env = "SORGHUM_GWAS_LAB_DIR"),
  gwas_37     = list(workspace = "gwas_panicle_v24_20261114",     canonical = "01_gwas_37traits",     env = "SORGHUM_GWAS_37_DIR"),
  kmer_v5     = list(workspace = "kmer_gwas_v5_20261116",         canonical = "01_kmer_gwas",         env = "SORGHUM_KMER_V5_DIR"),
  kmer_v4     = list(workspace = "kmer_v4_build",                 canonical = "01_kmer_gwas_prev",    env = "SORGHUM_KMER_V4_DIR"),
  ancestral   = list(workspace = "comparative_v6",                canonical = "02_ancestral_models",  env = "SORGHUM_ANCESTRAL_DIR"),
  lof_census  = list(workspace = "lof_census_v6B",                canonical = "03_lof_census",        env = "SORGHUM_LOF_CENSUS_DIR"),
  lof_calls   = list(workspace = "v4_lof_calls",                  canonical = "04_curated_lof_calls", env = "SORGHUM_LOF_CALLS_DIR"),
  downstream  = list(workspace = "v5_downstream",                 canonical = "04_downstream",        env = "SORGHUM_DOWNSTREAM_DIR"),
  paper_figs  = list(workspace = "paper_figures",                 canonical = "04_figure_inputs",     env = "SORGHUM_PAPER_FIGS_DIR"),
  skato       = list(workspace = "rv_clean_20261207",             canonical = "05_skato_btxscan",     env = "SORGHUM_SKATO_DIR"),
  skato_prev  = list(workspace = "rv_rebuild_20261103",           canonical = "05_skato_prev",        env = "SORGHUM_SKATO_PREV_DIR"),
  skato_rerun = list(workspace = "rv_rerun_v24_20261114",         canonical = "05_skato_rerun",       env = "SORGHUM_SKATO_RERUN_DIR"),
  ma1         = list(workspace = "ma1_checks_20261103",           canonical = "05_ma1_alleles",       env = "SORGHUM_MA1_DIR")
)

.sorghum_alias_map <- new.env(parent = emptyenv())
for (.k in names(SORGHUM_DATASET_LAYOUTS)) {
  .sp <- SORGHUM_DATASET_LAYOUTS[[.k]]
  .sorghum_alias_map[[.k]] <- .k
  .sorghum_alias_map[[.sp$workspace]] <- .k
  .sorghum_alias_map[[.sp$canonical]] <- .k
}

sorghum_dataset_dir <- function(key) {
  spec <- SORGHUM_DATASET_LAYOUTS[[key]]
  if (is.null(spec)) stop("Unknown logical dataset key: ", key)
  override <- Sys.getenv(spec$env, unset = "")
  if (nzchar(override)) return(path.expand(override))
  file.path(SORGHUM_DATA_DIR, spec[[SORGHUM_DATA_LAYOUT]])
}

sorghum_data_path <- function(...) {
  parts <- unlist(lapply(list(...), function(x) strsplit(as.character(x), "/", fixed = TRUE)[[1]]))
  parts <- parts[nzchar(parts)]
  if (length(parts) == 0L) return(SORGHUM_DATA_DIR)
  key <- .sorghum_alias_map[[parts[1L]]]
  if (!is.null(key)) {
    base <- sorghum_dataset_dir(key)
    if (length(parts) == 1L) return(base)
    return(do.call(file.path, c(list(base), as.list(parts[-1L]))))
  }
  do.call(file.path, c(list(SORGHUM_DATA_DIR), as.list(parts)))
}

sorghum_common_path <- function(...) file.path(SORGHUM_COMMON_DATA_DIR, ...)
sorghum_out_path <- function(...) file.path(SORGHUM_OUT_DIR, ...)
sorghum_repo_path <- function(...) file.path(SORGHUM_REPO_ROOT, ...)
