#!/bin/bash
REF="/path/to/reference_genome.fasta"
DATA_DIR="/path/to/resequencing_data"
CALLABLE_BED_DIR="/path/to/callable_bed"
PICARD_JAR="/path/to/picard.jar"
BOOT_PY="/path/to/msmc-tools/multihetsep_bootstrap.py"
GEN_MULTIHETSEP="/path/to/msmc-tools/generate_multihetsep.py"
BAM_CALLER_PY="/path/to/msmc-tools/bamCaller.py"
GTF="/path/to/gtf"

OUT_ROOT="./msmc2_demography_out"
MAX_JOBS=10

CHRS=(NC_092561.1 NC_092562.1 NC_092563.1 NC_092564.1 NC_092565.1 NC_092566.1 NC_092567.1 NC_092568.1 NC_092569.1 NC_092570.1 NC_092571.1 NC_092572.1 NC_092573.1 NC_092574.1 NC_092575.1 NC_092576.1 NC_092577.1 NC_092578.1 NC_092579.1 NC_092580.1 NC_092581.1 NC_092582.1 NC_092583.1)

declare -A pop_samples
pop_samples["BCD_population"]="BCD2M BCD17F BCD21M BCD-29M"
pop_samples["DZD_population"]="DZD8F DZD10F DZD19M DZD20F"
pop_samples["RZ_population"]="RZ8M RZ9F RZ10F RZ12F"
pop_samples["NHC_population"]="NHC-3F NHC-5F NHC-8M NHC-11F"
pop_samples["LS2_population"]="LS5M LS9F LS15F LS16M"
pop_samples["LZ_population"]="LZ2F LZ3F LZ4F LZ12F"
pop_samples["LSD_population"]="LSD3F LSD5M LSD8F LSD9F"
pop_samples["LGD_population"]="LGD10F LGD13M LGD14M LGD15M"

mkdir -p "${OUT_ROOT}"
cd "${OUT_ROOT}" || exit 1


run_one_population(){
    local pop="$1"
    local -a samples=(${pop_samples[$pop]})
    local pop_dir="${pop}"
    local mapping_dir="${pop_dir}/01.mapping"
    local bamcaller_dir="${pop_dir}/03.bamCaller"
    local msmc_main_dir="${pop_dir}/msmc_main"
    local msmc_boot_dir="${pop_dir}/bootstrap"

    echo "=================================================="
    echo "### Start pipeline for population: ${pop} ###"
    echo "Samples: ${samples[*]}"
    echo "=================================================="

    mkdir -p "${mapping_dir}"
    cd "${mapping_dir}" || exit 1

    echo "==== Step1: BWA-MEM2 mapping + sort ===="
    for s in "${samples[@]}"; do
        fq1="${DATA_DIR}/${pop}/${s}_clean_1.fq.gz"
        fq2="${DATA_DIR}/${pop}/${s}_clean_2.fq.gz"
        out_bam="${s}.sorted.bam"

        (
            bwa-mem2.avx2 mem -M -t 6 \
                -R "@RG\tID:${s}\tPL:DNBSEQ\tSM:${s}\tLB:lib_${s}" \
                "${REF}" \
                "${fq1}" "${fq2}" \
            | samtools sort -@ 5 -o "${out_bam}" -
        ) &
        if (( $(jobs -p | wc -l) >= MAX_JOBS )); then
            wait -n
        fi
    done
    wait

    echo "==== Step2: MarkDuplicates ===="
    for s in "${samples[@]}"; do
        in_bam="${s}.sorted.bam"
        out_bam="${s}.sorted.markdup.bam"
        metrics="${s}.markdup.metrics.txt"

        (
            java -Xmx30G -jar "${PICARD_JAR}" MarkDuplicates \
                --INPUT "${in_bam}" \
                --OUTPUT "${out_bam}" \
                --METRICS_FILE "${metrics}" \
                --REMOVE_DUPLICATES false \
                --READ_NAME_REGEX null
        ) &
        if (( $(jobs -p | wc -l) >= MAX_JOBS )); then
            wait -n
        fi
    done
    wait

    echo "==== Step3: Index markdup bam ===="
    for s in "${samples[@]}"; do
        bam="${s}.sorted.markdup.bam"
        samtools index -@ 10 "${bam}"
    done

    cd "${OUT_ROOT}" || exit 1
    mkdir -p "${bamcaller_dir}"
    cd "${bamcaller_dir}" || exit 1

    echo "==== Step4: bamCaller.py per sample per chromosome ===="
    for s in "${samples[@]}"; do
        bam="${OUT_ROOT}/${mapping_dir}/${s}.sorted.markdup.bam"
        for chr in "${CHRS[@]}"; do
            log="${s}_${chr}.log"
            tmp_vcf="${s}_${chr}.tmp.vcf"
            out_vcf_gz="${s}_${chr}.vcf.gz"
            out_mask="${s}_${chr}_mask.bed.gz"

            mean_depth=$(samtools depth -r "${chr}" "${bam}" | awk '{sum += $3} END {if(NR>0) print sum/NR; else print 0}')
            if (( $(echo "$mean_depth <= 0" |bc -l) )); then
                echo "Warning: ${s} ${chr} no coverage, skip" >> "${log}"
                continue
            fi

            bcftools mpileup -q 20 -Q 20 -C 50 -r "${chr}" -f "${REF}" "${bam}" 2>>"${log}" \
            | bcftools call -c -V indels 2>>"${log}" > "${tmp_vcf}"

            python "${BAM_CALLER_PY}" "${mean_depth}" "${out_mask}" < "${tmp_vcf}" 2>>"${log}" \
            | gzip -c > "${out_vcf_gz}"
            rm -f "${tmp_vcf}"
        done
    done

    echo "==== Step5: generate_multihetsep.py ===="
    for chr in "${CHRS[@]}"; do
        log="${chr}.multihetsep.log"
        mask_args=()
        vcf_args=()
        for s in "${samples[@]}"; do
            mask_args+=(--mask "${s}_${chr}_mask.bed.gz")
            vcf_args+=("${s}_${chr}.vcf.gz")
        done
        python "${GEN_MULTIHETSEP}" \
            "${mask_args[@]}" \
            --mask "../../02.shared_mask/base_mask_${chr}.bed.gz" \
            --negative_mask "../../02.shared_mask/cds_${chr}.bed.gz" \
            "${vcf_args[@]}" \
            > "${chr}.multihetsep.txt" 2> "${log}"
    done

    cd "${OUT_ROOT}" || exit 1
    mkdir -p "${msmc_main_dir}"
    cd "${msmc_main_dir}" || exit 1

    echo "==== Step6: MSMC2 main inference ===="
    msmc_2.0.0_linux64bit -t 6 \
        -p 1*2+25*1+1*3 \
        -I 0,1,2,3,4,5,6,7 \
        "${OUT_ROOT}/${bamcaller_dir}"/*.multihetsep.txt \
        -o "${pop}_main" \
        2> "${pop}.log"

    cd "${OUT_ROOT}" || exit 1
    mkdir -p "${msmc_boot_dir}"
    cd "${msmc_boot_dir}" || exit 1

    echo "==== Step7: Bootstrap ===="
    python "${BOOT_PY}" -n 20 --chunk_size 1000000 --nr_chromosomes 23 boot \
        "${OUT_ROOT}/${bamcaller_dir}"/*.multihetsep.txt

    for i in {1..20}; do
        echo "---- bootstrap run ${i} ----"
        msmc_2.0.0_linux64bit -t 6 \
            -p 1*2+25*1+1*3 \
            -I 0,1,2,3,4,5,6,7 \
            -o "boot_${i}_result" \
            "boot_${i}/bootstrap_multihetsep.chr"*.txt \
            2> "boot_${i}.log"
    done

    echo "==== Finished population ${pop} ===="
    cd "${OUT_ROOT}" || exit 1
}


echo "==== Prepare shared mask directory ===="
shared_mask_dir="02.shared_mask"
mkdir -p "${shared_mask_dir}"
cd "${shared_mask_dir}" || exit 1

awk '$3=="CDS"{print $1,$4,$5}' ${GTF}/genomic.gtf | gzip > cds.bed.gz
for chr in "${CHRS[@]}"; do
    zcat cds.bed.gz | awk -v cc="${chr}" '$1==cc' | gzip > "cds_${chr}.bed.gz"
done

awk '$1 ~ /^NC_/' ${CALLABLE_BED_DIR}/accessible_raw.bed > base_mask_chr.bed
for chr in "${CHRS[@]}"; do
    awk -v c="$chr" '$1==c' base_mask_chr.bed | gzip > "base_mask_${chr}.bed.gz"
done

cd "${OUT_ROOT}" || exit 1


run_one_population "BCD_population"
run_one_population "DZD_population"
run_one_population "RZ_population"
run_one_population "NHC_population"
run_one_population "LS2_population"
run_one_population "LZ_population"
run_one_population "LSD_population"
run_one_population "LGD_population"

echo "==== MSMC2 demographic pipeline finished ===="

