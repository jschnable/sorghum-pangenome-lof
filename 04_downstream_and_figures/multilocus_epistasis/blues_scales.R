# BLUEs for every scale column of NE{2021,2025}_plots_scales.tsv, matching the Lab SpATS models.
# Usage: Rscript blues_scales.R <year> [data_dir]
suppressPackageStartupMessages({
  library(data.table)
  library(SpATS)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript blues_scales.R <2021|2025> [data_dir]")

# Support both (year, [data_dir]) and legacy (data_dir, year) argument orders
if (args[1] %in% c("2021", "2025")) {
  yr <- args[1]
  if (length(args) >= 2) {
    dd <- args[2]
  } else {
    file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
    sdir <- if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
    source(file.path(dirname(dirname(sdir)), "paths.R"))
    dd <- sorghum_data_path("v5_downstream", "paper_figures", "section5_multilocus", "epistasis", "data")
  }
} else {
  dd <- args[1]
  yr <- args[2]
}

d <- fread(file.path(dd, paste0("NE", yr, "_plots_scales.tsv")))
traits <- setdiff(names(d), c("env_id", "plot_id", "rep", "row", "col", "genotype"))
fit <- function(tr) {
  z <- d[is.finite(get(tr)) & is.finite(row) & is.finite(col)]
  z[, genotype_f := factor(genotype)]
  if (yr == "2021") {
    z <- z[!is.na(rep)]
    z[, rep_f := factor(rep)]
    nc <- max(4, min(20, floor(uniqueN(z$col) / 2) + 1))
    nr <- max(4, min(20, floor(uniqueN(z$row) / 2) + 1))
    m <- SpATS(
      response = tr, genotype = "genotype_f", genotype.as.random = FALSE,
      spatial = ~PSANOVA(col, row, nseg = c(nc, nr), degree = 3, pord = 2), fixed = ~rep_f,
      data = as.data.frame(z), control = controlSpATS(tolerance = 1e-5, monitoring = 0)
    )
  } else {
    nc <- floor(uniqueN(z$col) / 2) + 1
    nr <- floor(uniqueN(z$row) / 2) + 1
    m <- SpATS(
      response = tr, genotype = "genotype_f", genotype.as.random = FALSE,
      spatial = ~SAP(col, row, nseg = c(nc, nr)), data = as.data.frame(z), control = list(monitoring = 0)
    )
  }
  p <- as.data.table(predict(m, which = "genotype_f"))[, .(genotype = as.character(genotype_f), BLUE = predicted.values)]
  setnames(p, "BLUE", tr)
  cat(yr, tr, nrow(z), "plots,", uniqueN(z$genotype), "genotypes\n")
  p
}
parts <- parallel::mclapply(traits, fit, mc.cores = as.integer(Sys.getenv("BLUES_CORES", "1")))
stopifnot(all(vapply(parts, is.data.table, TRUE)))
w <- Reduce(function(a, b) merge(a, b, by = "genotype", all = TRUE), parts)
fwrite(w, file.path(dd, paste0("NE", yr, "_BLUEs_scales.tsv")), sep = "\t")
