#!/bin/bash
#SBATCH --job-name=pg2pca
#SBATCH --partition=schnablelab,batch
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=200G
#SBATCH --time=12:00:00
#SBATCH --output=${SORGHUM_HPC_DIR}/v4_patch/logs/pca_v4_%j.out
#SBATCH --error=${SORGHUM_HPC_DIR}/v4_patch/logs/pca_v4_%j.err

# Portable HPC environment defaults (override via config.env or environment)
: "${SORGHUM_HPC_ROOT:=data/hpc}"
: "${SORGHUM_HPC_DIR:=${SORGHUM_HPC_ROOT}/WaqarKmerGWAS}"
: "${SORGHUM_PANGENOME_DIR:=${SORGHUM_HPC_ROOT}/SorghumPanGenome}"
: "${SORGHUM_RNASEQ_QC_DIR:=${SORGHUM_HPC_ROOT}/Sorghum_RNAseq_QC}"
: "${SORGHUM_VCF_FILTER_DIR:=${SORGHUM_HPC_ROOT}/sorghum_vcf_filter}"
: "${SORGHUM_ULTIMA_DIR:=${SORGHUM_HPC_ROOT}/sorghum_ultima}"
: "${SORGHUM_EXPRESSION_DIR:=${SORGHUM_HPC_ROOT}/gene_expression}"
: "${SORGHUM_ARCHIVE_ROOT:=${SORGHUM_HPC_ROOT}/archive}"
: "${SORGHUM_COLLAB_HPC_ROOT:=${SORGHUM_HPC_ROOT}}"
: "${SORGHUM_KGWAS_DIR:=${SORGHUM_COLLAB_HPC_ROOT}/kgwas_sorghum_merged}"
: "${SORGHUM_KMER_COUNT_DIR:=${SORGHUM_COLLAB_HPC_ROOT}/kmer_counting_2026_reseq}"
: "${SORGHUM_CONDA_ENV:=${SORGHUM_COLLAB_HPC_ROOT}/shared_kgwas_conda}"
: "${SORGHUM_SNP_CALLING_DIR:=${SORGHUM_COLLAB_HPC_ROOT}/Sorghum_SNP_calling}"
: "${SORGHUM_KGWAS_PAPER_DIR:=${SORGHUM_COLLAB_HPC_ROOT}/sorghum_kgwas_paper}"
: "${SORGHUM_JOINTCALL_DIR:=${SORGHUM_HPC_ROOT}/jointcall}"
: "${CONDA_ROOT:=/opt/conda}"
: "${SORGHUM_DATA_DIR:=data}"
: "${SORGHUM_COMMON_DATA_DIR:=${SORGHUM_DATA_DIR}/Common_Data}"
: "${SORGHUM_KMERQC_DIR:=${SORGHUM_HPC_ROOT}/kmerqc}"

# v4 copy of v3_patch/scripts/pca_pg2.sh (paths only). Five k-mer PCs for the 916-sample table, as Waqar's pca_888 (scripts/pca_888_extract.sh + pca_888_run.sh):
# 1M random k-mers with MAF >= 0.05 (plink --thin-count 1000000 --seed 2026), Eigenstrat-scaled
# covariance, eigen-decomposition in R. pca_sample_bed.py replaces the full kmers_table_to_bed dump.
set -euo pipefail
P=${SORGHUM_HPC_DIR}/v4_patch
OUTDIR=$P/pca_v4; mkdir -p $OUTDIR; cd $OUTDIR
rm -f sampled.bed sampled.bim sampled.fam
python3 $P/scripts/pca_sample_bed.py $P/kmers_table_v4_pgfilt2/kmers_table sampled 0.005 2026
# renumber bp (row indices can exceed plink's 2^31 limit); idempotent
awk 'BEGIN{OFS="\t"} {$4=NR; print}' sampled.bim > sampled.bim.tmp && mv sampled.bim.tmp sampled.bim
module load plink/1.90
plink --bfile sampled --thin-count 1000000 --seed 2026 --make-bed --out reservoir_1M --allow-no-sex --silent
echo "K-mers selected: $(wc -l < reservoir_1M.bim)  Samples: $(wc -l < reservoir_1M.fam)"
[[ $(wc -l < reservoir_1M.bim) -eq 1000000 && $(wc -l < reservoir_1M.fam) -eq 916 ]] || { echo "PCA input is not 1,000,000 k-mers x 916 samples" >&2; exit 1; }
rm -f sampled.bed sampled.bim sampled.fam
module load R/4.5
OPENBLAS_NUM_THREADS=1 Rscript -e '
BED    <- "${SORGHUM_HPC_DIR}/v4_patch/pca_v4/reservoir_1M"
OUTDIR <- "${SORGHUM_HPC_DIR}/v4_patch/pca_v4"

fam <- read.table(paste0(BED, ".fam"), header=FALSE, stringsAsFactors=FALSE)
bim <- read.table(paste0(BED, ".bim"), header=FALSE, stringsAsFactors=FALSE)
n_samples     <- nrow(fam)
n_kmers       <- nrow(bim)
bytes_per_snp <- ceiling(n_samples / 4)
cat("Samples:", n_samples, "| K-mers:", n_kmers, "\n")

cat("Reading BED file...\n")
con     <- file(paste0(BED, ".bed"), "rb")
magic   <- readBin(con, "raw", 3)
all_raw <- readBin(con, "raw", n_kmers * bytes_per_snp)
close(con)

cat("Decoding genotypes...\n")
lookup      <- c(0L, NA_integer_, 1L, 2L)
geno_matrix <- matrix(NA_real_, nrow=n_samples, ncol=n_kmers)
for (j in 1:n_kmers) {
    offset    <- (j - 1) * bytes_per_snp
    snp_bytes <- as.integer(all_raw[(offset+1):(offset+bytes_per_snp)])
    bit0 <- bitwAnd(snp_bytes, 3L)
    bit1 <- bitwAnd(bitwShiftR(snp_bytes, 2L), 3L)
    bit2 <- bitwAnd(bitwShiftR(snp_bytes, 4L), 3L)
    bit3 <- bitwAnd(bitwShiftR(snp_bytes, 6L), 3L)
    geno_matrix[, j] <- lookup[as.vector(rbind(bit0,bit1,bit2,bit3))[1:n_samples] + 1L]
}
rm(all_raw); gc()

geno_matrix[geno_matrix == 2] <- 1
col_means <- colMeans(geno_matrix, na.rm=TRUE)
for (j in 1:ncol(geno_matrix)) {
    nas <- is.na(geno_matrix[, j])
    if (any(nas)) geno_matrix[nas, j] <- col_means[j]
}

col_vars <- colMeans(geno_matrix^2) - col_means^2
mono <- col_vars == 0
if (any(mono)) {
    cat("Removing", sum(mono), "monomorphic k-mers\n")
    geno_matrix <- geno_matrix[, !mono]
    col_means   <- col_means[!mono]
    col_vars    <- col_vars[!mono]
}
cat("Final matrix:", nrow(geno_matrix), "x", ncol(geno_matrix), "\n")

cat("Eigenstrat normalization...\n")
p     <- 1 - sqrt(pmax(1 - col_means, 0))
denom <- sqrt(p * (1 - p))
denom[denom == 0] <- 1
geno_matrix <- sweep(geno_matrix, 2, col_means, "-")
geno_matrix <- sweep(geno_matrix, 2, denom, "/")
rm(col_means, col_vars, p, denom); gc()

cat("Covariance PCA...\n")
G   <- tcrossprod(geno_matrix)
rm(geno_matrix); gc()
eig <- eigen(G, symmetric=TRUE)

total_var <- sum(eig$values[eig$values > 0])
var_exp   <- (eig$values[1:10] / total_var) * 100
cat("Variance explained:\n")
for (i in 1:10) cat(sprintf("  PC%d: %.2f%%\n", i, var_exp[i]))

pca_df <- data.frame(IID = fam$V2)
for (i in 1:10) pca_df[[paste0("PC", i)]] <- eig$vectors[, i]
rm(eig); gc()

write.table(pca_df, file.path(OUTDIR, "kmer_pca_916_10PCs.txt"),
            row.names=FALSE, sep="\t", quote=FALSE)
pca_5pc <- pca_df[, c("IID", "PC1","PC2","PC3","PC4","PC5")]
write.table(pca_5pc, file.path(OUTDIR, "kmer_pca_5PCs_916.txt"),
            row.names=FALSE, sep="\t", quote=FALSE)
writeLines(sprintf("PC%d\t%.4f", 1:10, var_exp), file.path(OUTDIR, "kmer_pca_916_varexp.txt"))

cat("\nDone:", format(Sys.time()), "\n")
'
echo "Finished: $(date)"
