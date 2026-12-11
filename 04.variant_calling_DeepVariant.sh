#!/bin/bash
SING_IMG="/path/to/deepvariant.sif"
REF="/path/to/reference_genome.fasta"
BAM_DIR="/path/to/mapping_markdup_out"
OUT_DIR="./dv_trio_out"

mkdir -p "${OUT_DIR}"

samples=(F1 M1 1-1 1-2 1-3 1-4 1-5 1-6 1-7 1-8 1-9 1-10 1-11 1-12 1-13 1-14 1-15 1-16 1-17 1-18 1-19 1-20
        F2 M2 2-1 2-2 2-3 2-4 2-5 2-6 2-7 2-8 2-9 2-10 2-11 2-12 2-13 2-14 2-15 2-16 2-17 2-18 2-19 2-20)

MAX_JOBS=11

run_deepvariant(){
    s="$1"
    echo "==================== Start DeepVariant sample: $s ===================="
    singularity run -B /tmp:/tmp "${SING_IMG}" \
        /opt/deepvariant/bin/run_deepvariant --model_type=WGS \
        --ref="${REF}" \
        --reads="${BAM_DIR}/${s}.sorted.markdup.bam" \
        --output_vcf="${OUT_DIR}/${s}.deepvariant.vcf.gz" \
        --output_gvcf="${OUT_DIR}/${s}.deepvariant.g.vcf.gz" \
        --num_shards=8 \
        1>"${OUT_DIR}/${s}_dv.log" 2>&1
    echo "==================== Finish sample: $s ===================="
}

echo "==== Step 1: Run DeepVariant for all samples ===="
for s in "${samples[@]}"; do
    run_deepvariant "$s" &
    while [ "$(jobs -r | wc -l)" -ge "${MAX_JOBS}" ]; do
        sleep 2
    done
done
wait
echo "All DeepVariant jobs finished."

run_one_trio(){
    offspring="$1"
    female_parent="$2"
    male_parent="$3"
    prefix="${OUT_DIR}/${offspring}"
    list="${OUT_DIR}/${offspring}.input.list"
    db_dir="${OUT_DIR}/GLnexus_DB_${offspring}"

    rm -f "${list}"
    rm -rf "${db_dir}"

    echo "${OUT_DIR}/${female_parent}.deepvariant.g.vcf.gz" >> "${list}"
    echo "${OUT_DIR}/${male_parent}.deepvariant.g.vcf.gz" >> "${list}"
    echo "${OUT_DIR}/${offspring}.deepvariant.g.vcf.gz" >> "${list}"

    echo "==== Process trio ${female_parent},${male_parent},${offspring} ===="
    glnexus_cli -m 200 -t 50 --config DeepVariantWGS --dir "${db_dir}" --list "${list}" \
        | bcftools view - -Oz -o "${prefix}.combined.vcf.gz"

    bcftools view -i 'TYPE="snp"' "${prefix}.combined.vcf.gz" -Oz -o "${prefix}.snp.vcf.gz"
    bcftools filter -i 'QUAL >= 15 && FMT/GQ >= 15 && FMT/DP >=10' "${prefix}.snp.vcf.gz" -Oz -o "${prefix}.filtered.snp.vcf.gz"
}

echo "==== Step 2: Batch run each trio ===="
# Family 1
female_parent="F1"
male_parent="M1"
for i in {1..20}; do
    offspring="1-${i}"
    run_one_trio "${offspring}" "${female_parent}" "${male_parent}"
done

# Family 2
female_parent="F2"
male_parent="M2"
for i in {1..20}; do
    offspring="2-${i}"
    run_one_trio "${offspring}" "${female_parent}" "${male_parent}"
done

echo "All trio processing completed!"

