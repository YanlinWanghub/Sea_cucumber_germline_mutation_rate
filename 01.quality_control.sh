#!/bin/bash
IN_DIR="/path/to/raw_data"
OUT_DIR="./fastp_clean"

mkdir -p "${OUT_DIR}"

samples=(F1 M1 1-1 1-2 1-3 1-4 1-5 1-6 1-7 1-8 1-9 1-10 1-11 1-12 1-13 1-14 1-15 1-16 1-17 1-18 1-19 1-20
        F2 M2 2-1 2-2 2-3 2-4 2-5 2-6 2-7 2-8 2-9 2-10 2-11 2-12 2-13 2-14 2-15 2-16 2-17 2-18 2-19 2-20)

for s in "${samples[@]}"; do
    echo "==================== Start processing sample: $s ===================="
    fastp \
        -i "${IN_DIR}/${s}_1.fq.gz" \
        -I "${IN_DIR}/${s}_2.fq.gz" \
        -o "${OUT_DIR}/${s}_clean_1.fq.gz" \
        -O "${OUT_DIR}/${s}_clean_2.fq.gz" \
        --detect_adapter_for_pe \
        --cut_right --cut_right_window_size 4 --cut_right_mean_quality 20 \
        -q 20 \
        -u 20 \
        -l 50 \
        -n 5 \
        -w 16 \
        -h "${OUT_DIR}/${s}_fastp.html" \
        -j "${OUT_DIR}/${s}_fastp.json"
    echo "==================== Finish sample: $s ===================="
done


