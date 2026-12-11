# NE2021 sufficient-N CIELAB BLUEs using SpATS PSANOVA(col, row):
# genotype fixed, rep fixed, nseg = clamp(floor(levels/2)+1, 4, 20), cubic, pord = 2.
suppressPackageStartupMessages({
  library(data.table)
  library(SpATS)
})

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
repo_root <- normalizePath(file.path(script_dir, "..", ".."))
source(file.path(repo_root, "paths.R"))

work_dir <- sorghum_data_path("blues_seed_traits", "NE2021_Lab")
dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
d <- fread(file.path(work_dir, "NE2021_plots_Lab.tsv"))[treatment == "Sufficient"]

W <- NULL
info <- list()
for (tr in c("seed_L", "seed_a", "seed_b")) {
  z <- d[is.finite(get(tr)) & is.finite(row) & is.finite(col) & !is.na(rep)]
  z[, genotype_f := factor(genotype)]
  z[, rep_f := factor(rep)]
  nc <- max(4, min(20, floor(uniqueN(z$col) / 2) + 1))
  nr <- max(4, min(20, floor(uniqueN(z$row) / 2) + 1))
  m <- SpATS(
    response = tr,
    genotype = "genotype_f",
    genotype.as.random = FALSE,
    spatial = ~PSANOVA(col, row, nseg = c(nc, nr), degree = 3, pord = 2),
    fixed = ~rep_f,
    data = as.data.frame(z),
    control = controlSpATS(tolerance = 1e-5, monitoring = 0)
  )
  p <- as.data.table(predict(m, which = "genotype_f"))[, .(genotype = as.character(genotype_f), BLUE = predicted.values)]
  fwrite(p, file.path(work_dir, paste0(tr, "_NE2021_BLUEs.tsv")), sep = "\t")
  setnames(p, "BLUE", paste0(tr, "_NE2021"))
  W <- if (is.null(W)) p else merge(W, p, by = "genotype", all = TRUE)
  info[[tr]] <- data.table(
    trait = tr, env = "NE2021_Sufficient", plots = nrow(z), genotypes = uniqueN(z$genotype),
    spatial = "PSANOVA", nseg_col = nc, nseg_row = nr, rep_fixed = TRUE
  )
}
fwrite(W, file.path(work_dir, "NE2021_seed_Lab_BLUEs.tsv"), sep = "\t")
fwrite(rbindlist(info), file.path(work_dir, "models_NE2021_seed_Lab.tsv"), sep = "\t")
