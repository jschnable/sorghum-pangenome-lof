#!/bin/bash
#SBATCH --job-name=kgwas_v5
#SBATCH --partition=schnablelab,batch,guest
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=26
#SBATCH --mem=100G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/kgwas_v5_%A_%a.out
#SBATCH --error=logs/kgwas_v5_%A_%a.err
# v5 (2026-11-16): NE2025 L*a*b* k-mer GWAS rerun on the Common_Data v2.4 phenotypes
# (pheno_lab6_v24.tsv; 879 lines in the 916 panel).
# Standard k-mer GWAS launcher for v4 (916 samples; matches sorghum_916genotypes_filtered_v4.vcf.gz).
# Usage: sbatch --array=1-N kgwas_v5.sh <trait_list.txt>   (one trait per line)
# Requires SORGHUM_HPC_DIR (see config.env.example). Optional env vars:
#   SORGHUM_KGWAS_CONDA_ENV, SORGHUM_KGWAS_MERGE_ENV, SORGHUM_R_BIN_DIR,
#   SORGHUM_R_LIB_DIR, SORGHUM_KMERS_GWAS_PY
set -eo pipefail
if [[ -n "${SORGHUM_KGWAS_CONDA_ENV:-}" ]]; then
    export PATH="${SORGHUM_KGWAS_CONDA_ENV}/bin:$PATH"
fi
if [[ -n "${SORGHUM_KGWAS_MERGE_ENV:-}" ]]; then
    export LD_LIBRARY_PATH="${SORGHUM_KGWAS_MERGE_ENV}/lib:${LD_LIBRARY_PATH:-}"
fi
if [[ -n "${SORGHUM_R_BIN_DIR:-}" ]]; then
    RSHIM=$(mktemp -d) && ln -s "${SORGHUM_R_BIN_DIR}/Rscript" "$RSHIM/Rscript"
    export PATH="$RSHIM:$PATH"
fi
if [[ -n "${SORGHUM_R_LIB_DIR:-}" ]]; then
    export R_LIBS="${SORGHUM_R_LIB_DIR}"
fi
echo "Rscript: $(which Rscript)"

HPC_ROOT="${SORGHUM_HPC_DIR:?Set SORGHUM_HPC_DIR (see config.env.example)}"
P="${HPC_ROOT}/v4_patch"
P5="${HPC_ROOT}/v5_patch/kmer_lab25"
SCRIPT="${SORGHUM_KMERS_GWAS_PY:-kmers_gwas.py}"
KMERS_TABLE="${P}/kmers_table_v4_pgfilt2/kmers_table"
COVARIATES="${P}/pca_v4/kmer_pca_5PCs_916.txt"
TRAITS=${1:?usage: sbatch --array=1-N kgwas_v5.sh <trait_list.txt>}
TRAIT=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$TRAITS")
PHENO_IN="${P5}/phenotypes/${TRAIT}.pheno"
OUTDIR="${P5}/gwas_v5/${TRAIT}"
[[ -n $TRAIT && -s $PHENO_IN && -s $KMERS_TABLE.kinship && -s $COVARIATES ]] || { echo "missing input" >&2; exit 1; }
[[ -e $OUTDIR ]] && { echo "$OUTDIR exists; refusing to overwrite" >&2; exit 1; }
mkdir -p "${P5}/phenotypes_v4set" "${P5}/gwas_v5"
PHENO="${P5}/phenotypes_v4set/${TRAIT}.pheno"
awk -F'\t' 'NR==FNR {keep[$1]=1; next} FNR==1 || ($1 in keep)' "$KMERS_TABLE.names" "$PHENO_IN" > "$PHENO.tmp"
awk -F'\t' 'NR==FNR {keep[$1]=1; next} FNR>1 && !($1 in keep) {print $1}' "$KMERS_TABLE.names" "$PHENO_IN" > "${P5}/phenotypes_v4set/${TRAIT}.left_out.txt"
mv "$PHENO.tmp" "$PHENO"
echo "kGWAS v5 ${TRAIT}: $(($(wc -l < "$PHENO")-1)) of $(($(wc -l < "$PHENO_IN")-1)) phenotyped samples in v4" \
     "(left out: $(tr '\n' ' ' < "${P5}/phenotypes_v4set/${TRAIT}.left_out.txt")); start $(date)"
python2 "${SCRIPT}" \
    --min_data_points 30 \
    --pheno "${PHENO}" \
    --kmers_table "${KMERS_TABLE}" \
    --kmers_number 10001 \
    --kmers_for_no_perm_phenotype 1000001 \
    --permutations 1 \
    --maf 0.05 --mac 5 \
    --covariates "${COVARIATES}" \
    -l 31 -p "${SLURM_CPUS_PER_TASK}" \
    --outdir "${OUTDIR}"
echo "Done: ${TRAIT} - $(date)"
