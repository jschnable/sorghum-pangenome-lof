#!/bin/bash
# Step 2 of the v4 build: the v4 VCF from the 1031-sample VCF, as v3 was built, plus the
# agreed sample changes (../ultima_qc_panel_decisions.tsv, turned into tables by
# make_v4_tables.py):
#   - 9 samples dropped, 3 swapped to another 1031 column, 2 taken from 2025 gVCFs
#     (genotype_gvcfs.slurm must have finished);
#   - het calls of 7 samples recoded to the majority allele, of 6 set missing (v4_edit.py);
#   - FORMAT reduced to GT and columns renamed as in v3; samples in v3's order;
#   - INFO AC/AN/AF recomputed for the 916 samples (v3's AC/AN were recomputed by
#     `bcftools view -S`, but its AF kept the 1031-sample value).
# The site set is v3's (= the 1031 VCF's): no site is added, removed or re-filtered.
# The VCF is built in ${WORKDIR}/build/ and copied to ${OUTDIR} only if qc_v4.py passes; on a
# failure it stays in build/ for inspection.
# Submit: ./submit.sh build
#SBATCH --job-name=sorghum_v4
#SBATCH --partition=schnablelab,jclarke,batch,guest
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/build_v4_%j.out
#SBATCH --error=logs/build_v4_%j.err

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


set -euo pipefail

WORKDIR=${SORGHUM_RNASEQ_QC_DIR}/v4
INPUT_VCF=${SORGHUM_SNP_CALLING_DIR}/8.merged_1031/release_for_james/combined_1031_panel_aligned.vcf.gz
V3_VCF=${SORGHUM_ARCHIVE_ROOT}/filtered_vcfs/sorghum_925genotypes_filtered_v3.vcf.gz
OUTDIR=${SORGHUM_ARCHIVE_ROOT}/filtered_vcfs
OUTNAME=sorghum_916genotypes_filtered_v4
SCRATCH=/scratch/${USER}/${SLURM_JOB_ID}
BUILD=${WORKDIR}/build

module load bcftools/1.21

mkdir -p ${SCRATCH}
cleanup() { rm -rf ${SCRATCH}; }   # only the scratch copy of the input; build/ is kept
trap cleanup EXIT
cd ${WORKDIR}

# ---- Inputs present and consistent ----
for f in v4_samples.tsv v4_include_1031.txt v4_rename_map.txt v4_gvcf_samples.tsv v4_edits.tsv \
         v4_edit.py qc_v4.py v3_sites.tsv contig_order.txt; do
    [ -s $f ] || { echo "missing $f" >&2; exit 1; }
done
for n in $(tail -n +2 v4_gvcf_samples.tsv | cut -f1); do
    [ -s gvcf_genotypes/${n}.v3sites.vcf.gz ] || { echo "missing gvcf_genotypes/${n}.v3sites.vcf.gz: run genotype_gvcfs.slurm" >&2; exit 1; }
done
if [ -e ${OUTDIR}/${OUTNAME}.vcf.gz ]; then echo "${OUTDIR}/${OUTNAME}.vcf.gz exists; not overwriting" >&2; exit 1; fi
if [ -e ${BUILD}/${OUTNAME}.vcf.gz ]; then echo "${BUILD}/${OUTNAME}.vcf.gz exists from an earlier run; move it away first" >&2; exit 1; fi
mkdir -p ${BUILD}
tail -n +2 v4_samples.tsv | cut -f1 > ${BUILD}/v4_order.txt   # v3's order, minus the drops
# v4_samples.tsv follows v3_samples_include.txt; check that the v3 VCF itself is in that order
bcftools query -l ${V3_VCF} | grep -vxF -f <(comm -23 <(bcftools query -l ${V3_VCF} | sort) <(sort ${BUILD}/v4_order.txt)) > ${BUILD}/v3_order_kept.txt
cmp -s ${BUILD}/v3_order_kept.txt ${BUILD}/v4_order.txt || { echo "v3 VCF sample order (minus drops) differs from v4_samples.tsv" >&2; exit 1; }
N_EXPECT=$(wc -l < ${BUILD}/v4_order.txt)
echo "=== Building ${OUTNAME}: ${N_EXPECT} samples"
md5sum v4_samples.tsv v4_include_1031.txt v4_rename_map.txt v4_edits.tsv v4_gvcf_samples.tsv v4_edit.py qc_v4.py | tee ${BUILD}/inputs.md5

cp ${INPUT_VCF} ${SCRATCH}/input.vcf.gz
cp ${INPUT_VCF}.tbi ${SCRATCH}/input.vcf.gz.tbi

# ---- Select, edit, strip, rename, reorder, refill INFO ----
bcftools view -S v4_include_1031.txt --threads 4 ${SCRATCH}/input.vcf.gz -Ov |
    python3 v4_edit.py --samples v4_samples.tsv --edits v4_edits.tsv \
        --gvcf-samples v4_gvcf_samples.tsv --gvcf-dir gvcf_genotypes \
        --contig-order contig_order.txt --stats ${BUILD}/edit_stats.tsv |
    bcftools annotate -x ^FORMAT/GT -Ou |
    bcftools reheader -s v4_rename_map.txt |
    bcftools view -S ${BUILD}/v4_order.txt -Ou |
    bcftools +fill-tags -Ou -- -t AC,AN,AF |
    bcftools view --threads 4 -Oz -o ${BUILD}/${OUTNAME}.vcf.gz
bcftools index ${BUILD}/${OUTNAME}.vcf.gz
rm -f ${SCRATCH}/input.vcf.gz ${SCRATCH}/input.vcf.gz.tbi

# ---- Checks ----
bcftools query -l ${BUILD}/${OUTNAME}.vcf.gz > ${BUILD}/got_order.txt
cmp -s ${BUILD}/got_order.txt ${BUILD}/v4_order.txt || { echo "sample names/order differ from v4_samples.tsv" >&2; diff ${BUILD}/v4_order.txt ${BUILD}/got_order.txt | head >&2; exit 1; }
N_V4=$(bcftools index -n ${BUILD}/${OUTNAME}.vcf.gz)
N_V3=$(bcftools index -n ${V3_VCF})
echo "records: v4 ${N_V4}, v3 ${N_V3}"
[ "${N_V4}" = "${N_V3}" ] || { echo "record count differs from v3" >&2; exit 1; }
echo "--- edit counts"; cat ${BUILD}/edit_stats.tsv
python3 qc_v4.py --v3 ${V3_VCF} --v4 ${BUILD}/${OUTNAME}.vcf.gz --samples v4_samples.tsv \
    --edit-stats ${BUILD}/edit_stats.tsv --gvcf-samples v4_gvcf_samples.tsv --vcf1031 ${INPUT_VCF} \
    --out ${BUILD}/qc.tsv

# ---- Publish (QC passed) ----
cp ${BUILD}/${OUTNAME}.vcf.gz ${BUILD}/${OUTNAME}.vcf.gz.csi ${OUTDIR}/
cp ${BUILD}/edit_stats.tsv ${OUTDIR}/${OUTNAME}.edit_stats.tsv
cp ${BUILD}/qc.tsv ${OUTDIR}/${OUTNAME}.qc.tsv
cp v4_samples.tsv ${OUTDIR}/${OUTNAME}.samples.tsv
echo "Output: ${OUTDIR}/${OUTNAME}.vcf.gz"
echo "Done."
