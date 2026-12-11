#!/bin/bash
REF="/path/to/reference_genome.fasta"
VCF_DIR="/path/to/filtered_vcf"
BAM_DIR="/path/to/mapping_markdup_out"
OUT_DIR="./callable_pipeline_out"

mkdir -p "${OUT_DIR}"
cd "${OUT_DIR}" || exit 1

samples=(F1 M1 1-1 1-2 1-3 1-4 1-5 1-6 1-7 1-8 1-9 1-10 1-11 1-12 1-13 1-14 1-15 1-16 1-17 1-18 1-19 1-20
        F2 M2 2-1 2-2 2-3 2-4 2-5 2-6 2-7 2-8 2-9 2-10 2-11 2-12 2-13 2-14 2-15 2-16 2-17 2-18 2-19 2-20)
offspring_prefix=("1" "2")
MAX_JOBS_EXTRACT=20
MAX_JOBS_MOSDEPTH=6

run_mosdepth(){
    local s="$1"
    local bam="${BAM_DIR}/${s}.sorted.markdup.bam"
    echo "==================== Start mosdepth sample: $s ===================="
    mosdepth -t 10 "${s}.depth" "${bam}" \
        1>"${s}_mosdepth.log" 2>&1
    echo "==================== Finish sample: $s ===================="
}

get_dp_range(){
    local sample="$1"
    local summary="${sample}.depth.mosdepth.summary.txt"
    avg=$(awk '$1 == "total" {print $4}' "${summary}")
    low=$(echo "${avg} * 0.5" | bc | awk '{printf "%d", $0}')
    high=$(echo "${avg} * 2.0" | bc | awk '{printf "%d", $0}')
    echo "${low}" "${high}"
}

process_trio_batch(){
    local fem="$1"
    local mal="$2"
    local prefix="$3"
    echo "=== Processing trios: ${fem}, ${mal}, ${prefix}-* ==="
    read f_low f_high <<< $(get_dp_range "${fem}")
    read m_low m_high <<< $(get_dp_range "${mal}")
    echo "${fem}: depth range ${f_low} ~ ${f_high}"
    echo "${mal}: depth range ${m_low} ~ ${m_high}"

    for i in {1..20}; do
        offspring="${prefix}-${i}"
        vcf_in="./${offspring}_region.vcf.gz"
        pos_out="${offspring}_callable_pos.txt"

        read o_low o_high <<< $(get_dp_range "${offspring}")
        echo "Processing ${offspring}, DP range ${o_low} ~ ${o_high}"

        bcftools view -s "${fem},${mal},${offspring}" "${vcf_in}" -Ou \
        | bcftools filter -i \
            "GT[0]=\"0/0\" && GT[1]=\"0/0\" && \
             FORMAT/DP[0] >= ${f_low} && FORMAT/DP[0] <= ${f_high} && \
             FORMAT/DP[1] >= ${m_low} && FORMAT/DP[1] <= ${m_high} && \
             FORMAT/DP[2] >= ${o_low} && FORMAT/DP[2] <= ${o_high} && \
             FILTER=\"PASS\"" -Ou \
        | bcftools query -f'%CHROM\t%POS\n' > "${pos_out}" &
    done
    wait

    for i in {1..20}; do
        offspring="${prefix}-${i}"
        pos_txt="${offspring}_callable_pos.txt"
        awk '{print $1"\t"$2-1"\t"$2}' "${pos_txt}" \
            | bedtools merge -i stdin > "${offspring}.callable.bed"
        wc -l "${pos_txt}" > "${offspring}_callable.txt"
    done
}

echo "==== Step 1: Compute mappability and accessible_raw.bed ===="
genmap index -F "${REF}" -I genmap_index
genmap map -K 150 -E 2 -I genmap_index -O mappability_out --bedgraph

awk '$4 < 1.0 {print $1"\t"$2"\t"$3}' mappability_out/mappability_out.bedgraph \
    | sort -k1,1 -k2,2n \
    | bedtools merge -i stdin > low_map_mask.bed

cut -f1,2 "${REF}.fai" > genome.len
bedtools complement -i low_map_mask.bed -g genome.len > accessible_raw.bed

echo "==== Step 2: Extract *_region.vcf.gz by accessible_raw.bed ===="
for p in "${offspring_prefix[@]}"; do
    for i in {1..20}; do
        offspring="${p}-${i}"
        out="${offspring}_region.vcf.gz"
        raw_vcf="${VCF_DIR}/${offspring}.filtered.snp.vcf.gz"
        if [ -f "${out}" ]; then
            echo "${out} exists, skip"
            continue
        fi
        (
            echo "Start extract ${offspring}"
            bcftools view -T accessible_raw.bed --targets-overlap 0 \
                "${raw_vcf}" -Oz -o "${out}"
        ) &
        if (( $(jobs -r | wc -l) >= MAX_JOBS_EXTRACT )); then
            wait -n
        fi
    done
done
wait

echo "==== Step 3: Run mosdepth for all samples ===="
for s in "${samples[@]}"; do
    run_mosdepth "${s}" &
    while (( $(jobs -r | wc -l) >= MAX_JOBS_MOSDEPTH )); do
        sleep 2
    done
done
wait
echo "All mosdepth finished."

echo "====Step 4: process each family ===="
process_trio_batch "F1" "M1" "1"
process_trio_batch "F2" "M2" "2"

echo "==== Step 5: Generate summary table ===="
printf "sample\traw_pos_count\tcallable_bp\n" > callable_summary.tsv
for s in 1-{1..20} 2-{1..20}; do
    cnt=$(wc -l < "${s}_callable_pos.txt")
    bp=$(awk '{sum += $3 - $2} END {print sum+0}' "${s}.callable.bed")
    printf "%s\t%s\t%s\n" "${s}" "${cnt}" "${bp}" >> callable_summary.tsv
done

echo "All callable pipeline finished."

