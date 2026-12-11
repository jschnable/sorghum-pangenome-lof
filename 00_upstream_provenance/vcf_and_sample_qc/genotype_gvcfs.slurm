#!/bin/bash
# Step 1 of the v4 build: genotype three samples from their 2025 gVCFs at the v3 sites.
#   PI534087 (EF_Pool_192), SC0249 (CD_Pool_29): their genotypes in v4 (the 1031 VCF only has
#     their 2026 libraries).
#   PI576378 (CD_Pool_54): read counts only, for majority recoding; its 1031 column has no AD.
# One array task per data row of v4_gvcf_samples.tsv. Per contig, GenotypeGVCFs genotypes the
# sample's variant sites only (-stand-call-conf 0 keeps low-QUAL calls, which a joint call would
# have emitted because other samples carry the variant); gvcf_to_v3sites.py adds the reference
# calls at the other v3 positions from the gVCF's own reference blocks (0/0 where covered, ./.
# without reads or inside the sample's own deletion). Genotyping every base instead
# (--include-non-variant-sites) would take hours per sample. A contig fails if more than MAX_SHORT (and more than 2) of its v3 positions get no record (expected
# none, as the gVCF tiles the genome; v4_edit.py writes ./. at any that are missing and qc_v4.py
# gates the total). GATK logs are kept in gvcf_logs/.
# Provenance: the gVCF must predate the 2026 batch (sequenced 2026-04-07), so it cannot hold the
# 2026 library; identity is checked again in qc_v4.py.
# Before submitting: v3_sites.tsv and contig_order.txt (README step 1).
# Submit: ./submit.sh genotype   (creates logs/ first; SLURM cannot)
#SBATCH --job-name=v4_gvcf
#SBATCH --partition=schnablelab,jclarke,batch,guest
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=80G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/v4_gvcf_%A_%a.out
#SBATCH --error=logs/v4_gvcf_%A_%a.err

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
REF=${SORGHUM_JOINTCALL_DIR}/variant_calling/2.refrence/Phytozome/PhytozomeV13/Sbicolor/v5.1/assembly/sorghum_v5.1.fa
SCRATCH=/scratch/${USER}/${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}
PARALLEL=8   # contigs genotyped at once; 6 GB heap each, 48 GB of 80
MAX_SHORT=0.001
BATCH_2026=2026-04-07

module load gatk4/4.6
module load bcftools/1.21

mkdir -p ${SCRATCH}
cleanup() { rm -rf ${SCRATCH}; }
trap cleanup EXIT
cd ${WORKDIR}

for f in v3_sites.tsv contig_order.txt v4_gvcf_samples.tsv gvcf_to_v3sites.py; do
    [ -s $f ] || { echo "missing $f (README step 1)" >&2; exit 1; }
done

ROW=$(awk -v i=${SLURM_ARRAY_TASK_ID} 'NR == i + 1' v4_gvcf_samples.tsv)
NAME=$(echo "${ROW}" | cut -f1)
GVCF=$(echo "${ROW}" | cut -f2)
[ -n "${NAME}" ] && [ -s "${GVCF}" ] || { echo "bad row ${SLURM_ARRAY_TASK_ID}: ${ROW}" >&2; exit 1; }
echo "=== ${NAME}: ${GVCF}"
echo "sample inside the gVCF: $(bcftools query -l "${GVCF}")"
echo "HaplotypeCaller input: $(bcftools view -h "${GVCF}" | grep -m1 -o -- '--input [^ ]*' || echo 'not recorded')"
if [ "$(stat -L -c %Y "${GVCF}")" -ge "$(date -d ${BATCH_2026} +%s)" ]; then
    echo "${GVCF} is dated $(date -r "${GVCF}" +%F), on or after the 2026 batch: it may not be the 2025 library." >&2
    echo "If it was copied without its timestamp, confirm its provenance (and check_gvcf_vs_kmers.py) before overriding BATCH_2026." >&2
    exit 1
fi
echo "gVCF dated $(date -r "${GVCF}" +%F) (before the 2026 batch)"
# the per-contig queries need an index and these header fields
[ -e "${GVCF}.tbi" ] || [ -e "${GVCF}.csi" ] || { echo "${GVCF} has no .tbi/.csi index" >&2; exit 1; }
for tag in INFO/END FORMAT/GT FORMAT/DP FORMAT/MIN_DP FORMAT/GQ; do
    bcftools view -h "${GVCF}" | grep -q "^##${tag%%/*}=<ID=${tag#*/}," || { echo "${GVCF} header lacks ${tag}" >&2; exit 1; }
done
mkdir -p gvcf_logs/${NAME}

genotype_contig() {
    set -euo pipefail
    local c=$1
    awk -v c="$c" -v OFS='\t' '$1 == c { print $2, $3 }' v3_sites.tsv > ${SCRATCH}/sites_${c}.tsv
    # variant sites only: GATK genotypes the sample's own candidate variants, not every base
    gatk --java-options "-Xmx6g -Djava.io.tmpdir=${SCRATCH}" GenotypeGVCFs \
        -R ${REF} -V "${GVCF}" -L "$c" -stand-call-conf 0 \
        -O ${SCRATCH}/var_${c}.vcf.gz > ${SCRATCH}/gatk_${c}.log 2>&1
    bcftools query -f '%POS\t%REF\t%ALT[\t%GT\t%AD\t%DP]\n' ${SCRATCH}/var_${c}.vcf.gz > ${SCRATCH}/var_${c}.tsv
    # reference calls from the gVCF's own blocks, merged with the variants at the v3 positions
    bcftools query -r "$c" -f '%POS\t%INFO/END\t%REF\t%ALT[\t%GT\t%DP\t%MIN_DP\t%GQ]\n' "${GVCF}" |
        python3 gvcf_to_v3sites.py --contig "$c" --sample "${NAME}" --contigs contig_order.txt \
            --sites ${SCRATCH}/sites_${c}.tsv --variants ${SCRATCH}/var_${c}.tsv --gvcf /dev/stdin |
        bgzip > ${SCRATCH}/v3sites_${c}.vcf.gz
    bcftools index ${SCRATCH}/v3sites_${c}.vcf.gz
    # v3 positions with a record (several v3 records can share a position)
    local want got
    want=$(wc -l < ${SCRATCH}/sites_${c}.tsv)
    got=$(bcftools query -f '%POS\n' ${SCRATCH}/v3sites_${c}.vcf.gz | uniq | wc -l)
    cp ${SCRATCH}/gatk_${c}.log gvcf_logs/${NAME}/
    # tolerance: MAX_SHORT of the contig's positions, but at least 2 (small scaffolds)
    if ! awk -v w="$want" -v g="$got" -v m="$MAX_SHORT" 'BEGIN { t = m * w; if (t < 2) t = 2; exit !((w - g) <= t) }'; then
        echo "contig $c: ${got} of ${want} v3 positions genotyped" >&2
        return 1
    fi
    [ "$want" = "$got" ] || echo "  contig $c: ${got} of ${want} v3 positions genotyped (within tolerance)"
    rm -f ${SCRATCH}/var_${c}.vcf.gz ${SCRATCH}/var_${c}.vcf.gz.tbi ${SCRATCH}/var_${c}.tsv
    touch ${SCRATCH}/done_${c}
    echo "  contig $c: ${got} positions"
}
export -f genotype_contig
export SCRATCH REF GVCF NAME MAX_SHORT
# failures are reported by the done-marker loop below, with the GATK log
xargs -a contig_order.txt -P ${PARALLEL} -I{} bash -c 'genotype_contig "$1"' _ {} || true

for c in $(cat contig_order.txt); do
    if [ ! -e ${SCRATCH}/done_${c} ]; then
        echo "contig $c did not finish; GATK log (also in gvcf_logs/${NAME}/):" >&2
        cp ${SCRATCH}/gatk_${c}.log gvcf_logs/${NAME}/ 2>/dev/null || true
        tail -20 ${SCRATCH}/gatk_${c}.log >&2 || true
        exit 1
    fi
    echo ${SCRATCH}/v3sites_${c}.vcf.gz
done > ${SCRATCH}/parts.txt
bcftools concat -f ${SCRATCH}/parts.txt -Oz -o ${SCRATCH}/${NAME}.v3sites.vcf.gz
bcftools index ${SCRATCH}/${NAME}.v3sites.vcf.gz
mkdir -p gvcf_genotypes
cp ${SCRATCH}/${NAME}.v3sites.vcf.gz ${SCRATCH}/${NAME}.v3sites.vcf.gz.csi gvcf_genotypes/

echo "records: $(bcftools index -n gvcf_genotypes/${NAME}.v3sites.vcf.gz); v3 positions: $(cut -f1,2 v3_sites.tsv | sort -u | wc -l)"
bcftools query -f '[%GT]\n' gvcf_genotypes/${NAME}.v3sites.vcf.gz | sort | uniq -c | sort -nr | head
echo "done"
