#!/bin/bash
# Batch trio GATK pipeline: one offspring at a time
GATK="/path/to/gatk-4.6.2.0/gatk"
REF="/path/to/reference_genome.fasta"
BAM_DIR="/path/to/mapping_markdup_out"
OUT_DIR="./gatk_trio_batch_out"

mkdir -p "${OUT_DIR}"

samples=(F1 M1 1-1 1-2 1-3 1-4 1-5 1-6 1-7 1-8 1-9 1-10 1-11 1-12 1-13 1-14 1-15 1-16 1-17 1-18 1-19 1-20
        F2 M2 2-1 2-2 2-3 2-4 2-5 2-6 2-7 2-8 2-9 2-10 2-11 2-12 2-13 2-14 2-15 2-16 2-17 2-18 2-19 2-20)

MAX_JOBS=22

run_haplotypecaller(){
    s="$1"
    echo "==================== Start HaplotypeCaller sample: $s ===================="
    "${GATK}" --java-options "-Xmx15G" HaplotypeCaller \
        -R "${REF}" \
        -I "${BAM_DIR}/${s}.sorted.markdup.bam" \
        -O "${OUT_DIR}/${s}.g.vcf.gz" \
        -ERC BP_RESOLUTION \
        --sample-ploidy 2 \
        1>"${OUT_DIR}/${s}_hap.log" 2>&1
    echo "==================== Finish sample: $s ===================="
}

echo "==== Step 1: Generate gVCF for all samples ===="
for s in "${samples[@]}"; do
    run_haplotypecaller "$s" &
    while [ "$(jobs -r | wc -l)" -ge "${MAX_JOBS}" ]; do
        sleep 2
    done
done
wait
echo "All gVCF finished."

run_one_trio(){
    offspring="$1"
    female_parent="$2"
    male_parent="$3"
    prefix="${OUT_DIR}/${offspring}"
    list="${OUT_DIR}/${offspring}.input.list"

    rm -f "${list}"
    echo "${OUT_DIR}/${female_parent}.g.vcf.gz"  >> "${list}"
    echo "${OUT_DIR}/${male_parent}.g.vcf.gz"  >> "${list}"
    echo "${OUT_DIR}/${offspring}.g.vcf.gz"  >> "${list}"

    echo "==== Process trio ${female_parent},${male_parent},${offspring} ===="

    "${GATK}" --java-options "-Xmx100G" CombineGVCFs \
        -R "${REF}" \
        --variant "${list}" \
        -O "${prefix}.combined.g.vcf.gz"

    "${GATK}" --java-options "-Xmx15G" GenotypeGVCFs \
        -R "${REF}" \
        -V "${prefix}.combined.g.vcf.gz" \
        -O "${prefix}.raw_variants.vcf.gz" \
        --include-non-variant-sites

    "${GATK}" --java-options "-Xmx15G" VariantFiltration \
        -R "${REF}" \
        -V "${prefix}.raw_variants.vcf.gz" \
        --filter-expression "QD < 2.0 || MQ < 40.0 || FS > 20.0 || SOR > 3.0 || MQRankSum < -2.0 || MQRankSum > 4.0 || ReadPosRankSum < -3.0 || ReadPosRankSum > 3.0" \
        --filter-name 'SNP_filter' \
        -O "${prefix}.raw_variants.filter.vcf.gz" \
        > "${prefix}_gatk_filter.log" 2>&1

    "${GATK}" --java-options "-Xmx15G" SelectVariants \
        -R "${REF}" \
        -V "${prefix}.raw_variants.filter.vcf.gz" \
        --select-type-to-include SNP \
        -O "${prefix}.raw.snp.vcf.gz"

    "${GATK}" --java-options "-Xmx15G" SelectVariants \
        -R "${REF}" \
        -V "${prefix}.raw.snp.vcf.gz" \
        --exclude-filtered \
        -O "${prefix}.filtered.snp.vcf.gz"
}

echo "==== Step 2: Batch run each trio ===="
#Family1
for i in {1..20}; do
    offspring="1-${i}"
    run_one_trio "${offspring}" "F1" "M1"
done

#Family2
for i in {1..20}; do
    offspring="2-${i}"
    run_one_trio "${offspring}" "F2" "M2"
done

echo "All trio processing completed!"

