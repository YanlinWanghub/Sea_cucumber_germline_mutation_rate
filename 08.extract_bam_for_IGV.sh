#!/bin/bash
BAM_DIR="/path/to/mapping_markdup_out"
BED_DIR="/path/to/bed"
IGV_OUT_DIR="./igv_extract"

mkdir -p "${IGV_OUT_DIR}"

extract_bed_for_igv(){
    local fem="$1"
    local mal="$2"
    local prefix="$3"

    echo "### Extract BAM for IGV, family ${fem},${mal}, ${prefix}-* ###"

    for i in {1..20}; do
        offspring="${prefix}-${i}"
        bed_file="${BED_DIR}/${offspring}.recall.fine.bed"
        if [[ ! -f "${bed_file}" ]]; then
            echo "WARNING: ${bed_file} not found, skip ${offspring}"
            continue
        fi
        echo "---- ${offspring} ----"
        while read -r chrom start end rest; do
            reg_start=$(( start - 1000 ))
            reg_end=$(( start + 1000 ))
            if [[ ${reg_start} -lt 0 ]]; then
                reg_start=0
            fi
            region="${chrom}:$((reg_start + 1))-${reg_end}"
            echo "region: ${region}"
            for sample in "${fem}" "${mal}" "${offspring}"; do
                in_bam="${BAM_DIR}/${sample}.sorted.markdup.bam"
                out_bam="${IGV_OUT_DIR}/${offspring}_${sample}_${chrom}_${reg_start}_${reg_end}.bam"
                samtools view -b -h "${in_bam}" "${region}" -o "${out_bam}"
                samtools index "${out_bam}"
            done
        done < "${bed_file}"
    done
}

extract_bed_for_igv "F1" "M1" "1"
extract_bed_for_igv "F2" "M2" "2"

echo "==== IGV bam extraction finished, output: ${IGV_OUT_DIR} ===="

