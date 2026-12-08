# SpATS BLUEs for every Common_Data v2.4 trait-environment with > 700 of the 916 lines that we have not already fitted
# Common_Data v2.4, with NE2025 size, RGB, and TKW fits restricted to the SDSU scan mapping used for Lab.
# (plus the NE2025 seed scans, refitted because v2.3 adds the October 2026 SDSU scans). Models follow blues_seed_traits/blues.R:
# NE2021 (sufficient-N only): genotype fixed, rep fixed, PSANOVA(col,row), nseg = clamp(floor(levels/2)+1, 4, 20), cubic, pord 2.
# NE2025: genotype fixed, no rep, SAP(col,row), nseg = floor(levels/2)+1; days_to_flower <= 80 as in blues.R.
# MI2021: no paper model exists; uses the NE2021 model (rep fixed, PSANOVA, clamped nseg).
suppressPackageStartupMessages({library(data.table); library(SpATS)})
.script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
.script_dir <- if (length(.script_arg)) dirname(normalizePath(sub("^--file=", "", .script_arg[1]))) else getwd()
source(file.path(.script_dir, "..", "..", "paths.R"))

P <- SORGHUM_PHENO_V24_DIR
BLUES_DIR <- Sys.getenv("SORGHUM_BLUES_V24_DIR", unset = sorghum_data_path("blues_v24"))
dir.create(BLUES_DIR, recursive = TRUE, showWarnings = FALSE)
scan_map <- fread(file.path(BLUES_DIR, "lab", "ne2025_vibe_scan_mapping_qc_v2.4.tsv"), select = "_mapped_plot_id")
sdsu_plots <- unique(na.omit(scan_map[["_mapped_plot_id"]]))
seed_scan_traits <- c("seed_area_mm2", "seed_length_mm", "seed_width_mm",
                      "seed_red_intensity", "seed_green_intensity", "seed_blue_intensity",
                      "thousand_kernel_weight_g")
fitPS <- function(env, trait, sub = NULL) {
  d <- fread(file.path(P, paste0(env, ".tsv")))
  if (!is.null(sub)) d <- d[eval(sub)]
  z <- d[is.finite(get(trait)) & is.finite(row) & is.finite(col) & !is.na(rep)]
  z[, genotype_f := factor(genotype)]; z[, rep_f := factor(rep)]
  nc <- max(4, min(20, floor(uniqueN(z$col)/2)+1)); nr <- max(4, min(20, floor(uniqueN(z$row)/2)+1))
  m <- SpATS(response = trait, genotype = "genotype_f", genotype.as.random = FALSE,
             spatial = ~PSANOVA(col, row, nseg = c(nc, nr), degree = 3, pord = 2), fixed = ~rep_f,
             data = as.data.frame(z), control = controlSpATS(tolerance = 1e-5, monitoring = 0))
  p <- as.data.table(predict(m, which = "genotype_f"))
  list(b = p[, .(genotype = as.character(genotype_f), BLUE = predicted.values)],
       info = data.table(trait, env, plots = nrow(z), genotypes = uniqueN(z$genotype), spatial = "PSANOVA", nseg_col = nc, nseg_row = nr, rep_fixed = TRUE))
}
fit25 <- function(trait, max_val = Inf) {
  z <- fread(file.path(P, "NE2025.tsv"))
  if (trait %in% seed_scan_traits) z <- z[plot_id %in% sdsu_plots]
  z <- z[is.finite(get(trait)) & is.finite(row) & is.finite(col) & get(trait) <= max_val]
  z[, genotype_f := factor(genotype)]
  nc <- floor(uniqueN(z$col)/2)+1; nr <- floor(uniqueN(z$row)/2)+1
  m <- SpATS(response = trait, genotype = "genotype_f", genotype.as.random = FALSE,
             spatial = ~SAP(col, row, nseg = c(nc, nr)), data = as.data.frame(z), control = list(monitoring = 0))
  p <- as.data.table(predict(m, which = "genotype_f"))
  list(b = p[, .(genotype = as.character(genotype_f), BLUE = predicted.values)],
       info = data.table(trait, env = "NE2025", plots = nrow(z), genotypes = uniqueN(z$genotype), spatial = "SAP", nseg_col = nc, nseg_row = nr, rep_fixed = FALSE))
}
suf <- quote(treatment == "Sufficient")
jobs <- c(
  setNames(lapply(c("plant_height_cm","flag_leaf_height_cm","panicle_length_cm","leaf_number","leaf_thickness_mm",
                    "chlorophyll_concentration_umol_per_m2","anthracnose_aug13","anthracnose_aug28",
                    "seed_area_mm2","seed_length_mm","seed_width_mm","seed_red_intensity","seed_green_intensity",
                    "seed_blue_intensity","thousand_kernel_weight_g"), function(t) function() fit25(t)),
           paste0(c("plant_height_cm","flag_leaf_height_cm","panicle_length_cm","leaf_number","leaf_thickness_mm",
                    "chlorophyll_concentration_umol_per_m2","anthracnose_aug13","anthracnose_aug28",
                    "seed_area_mm2","seed_length_mm","seed_width_mm","seed_red_intensity","seed_green_intensity",
                    "seed_blue_intensity","thousand_kernel_weight_g"), "_NE2025")),
  list(days_to_flower_NE2025 = function() fit25("days_to_flower", max_val = 80)),
  setNames(lapply(c("flag_leaf_height_cm","days_to_flower","protein_pct","starch_pct","ash_pct","panicles_per_plant",
                    "seed_mass_g","seed_red_intensity","seed_green_intensity","seed_blue_intensity"),
                  function(t) function() fitPS("NE2021", t, suf)),
           paste0(c("flag_leaf_height_cm","days_to_flower","protein_pct","starch_pct","ash_pct","panicles_per_plant",
                    "seed_mass_g","seed_red_intensity","seed_green_intensity","seed_blue_intensity"), "_NE2021")),
  list(days_to_flower_MI2021 = function() fitPS("MI2021", "days_to_flower")))
res <- parallel::mclapply(jobs, function(f) tryCatch(f(), error = function(e) conditionMessage(e)),
                         mc.cores = as.integer(Sys.getenv("BLUES_CORES", "13")))
names(res) <- names(jobs)
bad <- names(res)[!vapply(res, is.list, TRUE)]
if (length(bad)) {
  print(res[bad])
  stop("BLUEs were not written because a model failed")
}
ok <- setdiff(names(res), bad)
W <- Reduce(function(a, b) merge(a, b, by = "genotype", all = TRUE), lapply(ok, function(k) setnames(copy(res[[k]]$b), "BLUE", k)))
# Keep the published v23 representation for the columns with unchanged inputs.
# SpATS/BLAS versions can alter the trailing digits of a repeat fit.
changed <- paste0(seed_scan_traits, "_NE2025")
reference <- fread(sorghum_data_path("blues_v23", "BLUEs_v23.tsv"), colClasses = "character", na.strings = "NA")
reference <- reference[match(W$genotype, genotype)]
stopifnot(identical(reference$genotype, W$genotype))
for (trait in setdiff(ok, changed)) {
  published <- as.numeric(reference[[trait]])
  refit <- W[[trait]]
  stopifnot(identical(is.na(published), is.na(refit)),
            all(abs(published - refit) < 1e-8, na.rm = TRUE))
  W[[trait]] <- reference[[trait]]
}
fwrite(W, file.path(BLUES_DIR, "BLUEs_v24.tsv"), sep = "\t", na = "NA")
fwrite(rbindlist(lapply(ok, function(k) cbind(output = k, res[[k]]$info))), file.path(BLUES_DIR, "models_v24.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(BLUES_DIR, "R_session_info.txt"))
# (The v2.3 leaf_number fix of 2026-10-31 is already in the v2.4 input, so this run fits every column directly.)
