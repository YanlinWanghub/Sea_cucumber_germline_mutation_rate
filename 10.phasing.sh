#!/bin/bash
BED_DIR="/path/to/recall.fine.bed"
VCF_CALLABLE_DIR="/path/to/callable_vcf"
BAM_DIR="/path/to/mapping_markdup_out"
GENOME_LEN="/path/to/genome.len"
OUT_DIR="./phasing_result"

mkdir -p "${OUT_DIR}"

run_phasing(){
    local fam_dir="$1"
    local pat="$2"
    local mat="$3"
    local prefix="$4"

    echo "### POOHA phasing for family ${fam_dir}, ${pat}/${mat}, ${prefix}-* ###"

    for i in {1..20}; do
        offspring="${prefix}-${i}"
        bed_in="${BED_DIR}/${offspring}/${offspring}.recall.fine.bed"
        vcf_callable="${VCF_CALLABLE_DIR}/${offspring}_region.vcf.gz"
        bam_child="${BAM_DIR}/${fam_dir}/${offspring}.sorted.markdup.bam"

        echo "---- ${offspring} ----"
        cd "${OUT_DIR}"

        bedtools slop -b 10000 -i "${bed_in}" -g "${GENOME_LEN}" > "${offspring}.dnm_extend10k.bed"

        bcftools view -s "${pat},${mat},${offspring}" \
            -T "${offspring}.dnm_extend10k.bed" \
            --targets-overlap 1 \
            -Oz -o "Trio_${offspring}.gatk.dnm10k.vcf.gz" \
            "${vcf_callable}"

        bcftools view "Trio_${offspring}.gatk.dnm10k.vcf.gz" \
        | sed 's/\([0-9.]\)|\([0-9.]\)/\1\/\2/g' \
        | bcftools view -Oz -o "${offspring}.dnm10k.gatk.vcf.gz"

        POOHA "${offspring}.dnm10k.gatk.vcf.gz" \
            "${pat}" "${mat}" "${offspring}" "${bam_child}" \
            --min-parents-GQ 60 \
            --min-child-GQ 60 \
            --max-marker-distance 10000 \
            --output_variants germline \
            --conflicting_pairs "${offspring}.gatk.conflict.txt" \
            > "${offspring}.gatk.POOHA.final.result.txt"

        cd - > /dev/null
    done
}

run_phasing "Family1" "M1" "F1" "1"
run_phasing "Family2" "M2" "F2" "2"

echo "==== POOHA phasing finished, output: ${OUT_DIR} ===="

