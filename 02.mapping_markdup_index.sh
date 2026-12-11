#!/bin/bash
REF="/path/to/reference_genome.fasta"
CLEAN_FQ_DIR="/path/to/clean_data"
PICARD_JAR="/path/to/picard.jar"
OUT_DIR="./mapping_markdup_out"

mkdir -p "${OUT_DIR}"

samples=(F1 M1 1-1 1-2 1-3 1-4 1-5 1-6 1-7 1-8 1-9 1-10 1-11 1-12 1-13 1-14 1-15 1-16 1-17 1-18 1-19 1-20
	F2 M2 2-1 2-2 2-3 2-4 2-5 2-6 2-7 2-8 2-9 2-10 2-11 2-12 2-13 2-14 2-15 2-16 2-17 2-18 2-19 2-20)

MAX_JOBS=11

run_pipeline(){
    s="$1"
    echo "===== Step1: Mapping $s ====="
    bwa-mem2.avx2 mem -M -t 10 \
        -R "@RG\tID:${s}\tPL:DNBSEQ\tSM:${s}\tLB:lib_${s}" \
        "${REF}" \
        "${CLEAN_FQ_DIR}/${s}_clean_1.fq.gz" \
        "${CLEAN_FQ_DIR}/${s}_clean_2.fq.gz" \
    | samtools sort -@ 5 -o "${OUT_DIR}/${s}.sorted.bam" -

    echo "===== Step2: MarkDuplicates $s ====="
    java -Xmx16G -jar "${PICARD_JAR}" MarkDuplicates \
        --INPUT "${OUT_DIR}/${s}.sorted.bam" \
        --OUTPUT "${OUT_DIR}/${s}.sorted.markdup.bam" \
        --METRICS_FILE "${OUT_DIR}/${s}.markdup.metrics.txt" \
        --REMOVE_DUPLICATES false \
        --READ_NAME_REGEX null

    echo "===== Step3: Index bam $s ====="
    samtools index -@ 10 "${OUT_DIR}/${s}.sorted.markdup.bam"
    echo "===== Finished sample $s ====="
}

for s in "${samples[@]}"; do
    run_pipeline "$s" &
    while [ "$(jobs -r | wc -l)" -ge "${MAX_JOBS}" ]; do
        sleep 2
    done
done
wait
echo "All mapping, markdup and indexing completed!"

