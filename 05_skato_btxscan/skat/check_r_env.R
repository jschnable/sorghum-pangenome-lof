#!/usr/bin/env Rscript
# Verify R 4.5+ environment and required SKAT-O packages without touching legacy 4.4 libs.
cat("R version:", R.version.string, "\n")
cat("Library paths:\n")
for (p in .libPaths()) cat("  -", p, "\n")

req <- c("SKAT", "SPAtest", "Matrix", "RSpectra", "data.table", "parallel")
ok <- TRUE
for (pkg in req) {
  avail <- requireNamespace(pkg, quietly = TRUE)
  if (avail) {
    cat(sprintf("  [OK]   %-12s %s (%s)\n", pkg, as.character(packageVersion(pkg)), find.package(pkg)))
  } else {
    cat(sprintf("  [MISS] %-12s NOT INSTALLED in current .libPaths()\n", pkg))
    ok <- FALSE
  }
}

if (!ok) {
  cat("\nTo install missing CRAN packages into your R 4.5 user library:\n")
  cat("  Rscript -e \"install.packages(c('SPAtest','SKAT','data.table'), lib=Sys.getenv('R_LIBS_USER'), repos='https://cloud.r-project.org')\"\n")
  quit(status = 1)
}
cat("\nEnvironment check PASSED.\n")
