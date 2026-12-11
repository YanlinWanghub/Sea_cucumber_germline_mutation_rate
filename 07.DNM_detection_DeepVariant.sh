#!/bin/bash
REF="/path/to/reference_genome.fasta"
CALLABLE_DIR="/path/to/callable_pipeline_out"
BAM_DIR="/path/to/mapping_markdup_out"
DV_RAW_DIR="/path/to/deepvariant_trio_out"
DEPTH_TABLE="/path/to/depth_table.tsv"
OUT_DIR="./dnm_detection_DeepVariant_out"
MAX_JOBS=8

mkdir -p "${OUT_DIR}"
cd "${OUT_DIR}" || exit 1

get_dp_bounds(){
    local sample="$1"
    local row
    row=$(awk -v s="${sample}" '$1 == s {print $2,$3}' "${DEPTH_TABLE}")
    echo "${row}"
}

run_one_family(){
    local fem="$1"
    local mal="$2"
    local prefix="$3"

    echo "### Start DNM detection (DeepVariant) for family ${fem},${mal}, ${prefix}-* ###"
    read low_f high_f <<< $(get_dp_bounds "${fem}")
    read low_m high_m <<< $(get_dp_bounds "${mal}")

    echo "${fem}: depth ${low_f} ~ ${high_f}"
    echo "${mal}: depth ${low_m} ~ ${high_m}"

    echo "==== Step1: Extract raw DNM candidates from DeepVariant trio VCF ===="
    for i in {1..20}; do
        offspring="${prefix}-${i}"
        vcf_in="${DV_RAW_DIR}/Family${prefix}/${offspring}/${offspring}.filtered.snp.vcf.gz"
        callable_bed="${CALLABLE_DIR}/Family${prefix}/${offspring}.callable.bed"
        out_raw="${offspring}.deepvariant.raw.vcf.gz"

        (
            bcftools view -v snps -s "${fem},${mal},${offspring}" -i 'F_MISSING=0.0' "${vcf_in}" \
            | bcftools view -i 'GT[0]="ref" && GT[1]="ref" && GT[2]="het"' \
            | bcftools view -T "${callable_bed}" --targets-overlap 1 \
            | bgzip -c > "${out_raw}"
        ) &
        if (( $(jobs -p | wc -l) >= MAX_JOBS )); then
            wait -n
        fi
    done
    wait

    echo "==== Step2: First fine filter by filter_dnm_DeepVariant.py ===="
    for i in {1..20}; do
        offspring="${prefix}-${i}"
        vcf_raw="${offspring}.deepvariant.raw.vcf.gz"
        out_fine="${offspring}.deepvariant.fine.bed"
        read low_off high_off <<< $(get_dp_bounds "${offspring}")

        python filter_dnm_DeepVariant.py \
            -i "${vcf_raw}" \
            -o "${out_fine}" \
            --female-parent "${fem}" \
            --male-parent "${mal}" \
            --low-female "${low_f}" \
            --high-female "${high_f}" \
            --low-male "${low_m}" \
            --high-male "${high_m}" \
            --low-off "${low_off}" \
            --high-off "${high_off}" \
            --offspring-sample "${offspring}"
    done

    echo "==== Step3: Local recall on candidate regions ===="
    for i in {1..20}; do
        offspring="${prefix}-${i}"
        bed_candidate="${offspring}.deepvariant.fine.bed"
        bam_f="${BAM_DIR}/Family${prefix}/${fem}.sorted.markdup.bam"
        bam_m="${BAM_DIR}/Family${prefix}/${mal}.sorted.markdup.bam"
        bam_off="${BAM_DIR}/Family${prefix}/${offspring}.sorted.markdup.bam"
        out_call="${offspring}.call.vcf.gz"

        (
            bcftools mpileup -R "${bed_candidate}" \
                -B "${bam_f}" "${bam_m}" "${bam_off}" \
                --annotate FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/DP,FORMAT/SP,INFO/AD,INFO/ADF,INFO/ADR \
                --ns UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY \
                --min-MQ 20 --min-BQ 20 --max-depth 500 \
                -f "${REF}" -Ou \
            | bcftools call -mv --ploidy 2 -a FORMAT/GQ -Ou \
            | bcftools view -Oz -o "${out_call}"
        ) &
        if (( $(jobs -p | wc -l) >= MAX_JOBS )); then
            wait -n
        fi
    done
    wait

    echo "==== Step4: Second fine filter (recall) by dnm_filter_DeepVariant.py ===="
    for i in {1..20}; do
        offspring="${prefix}-${i}"
        vcf_recall="${offspring}.call.vcf.gz"
        out_final="${offspring}.recall.fine.bed"
        read low_off high_off <<< $(get_dp_bounds "${offspring}")

        python dnm_filter_DeepVariant.py \
            -i "${vcf_recall}" \
            -o "${out_final}" \
            --female-parent "${fem}" \
            --male-parent "${mal}" \
            --low-female "${low_f}" \
            --high-female "${high_f}" \
            --low-male "${low_m}" \
            --high-male "${high_m}" \
            --low-off "${low_off}" \
            --high-off "${high_off}" \
            --offspring-sample "${offspring}"
    done

    echo "==== Finished family ${fem},${mal} ===="
}

run_one_family "F1" "M1" "1"
run_one_family "F2" "M2" "2"

echo "==== DNM filtering pipeline finished ===="

