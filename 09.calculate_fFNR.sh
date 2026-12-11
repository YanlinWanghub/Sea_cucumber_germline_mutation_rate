#!/bin/bash
set -euo pipefail

VCF_DIR="/path/to/callable_region_vcf"
OUT_DIR="./fFNR_stat"

mkdir -p "${OUT_DIR}"

calc_fFNR(){
    local fem="$1"
    local mal="$2"
    local prefix="$3"

    echo "### Calculating fFNR for trio ${fem},${mal}, ${prefix}-* ###"

    for i in {1..20}; do
        offspring="${prefix}-${i}"
        vcf_in="${VCF_DIR}/${offspring}_region.vcf.gz"
        out_txt="${OUT_DIR}/${offspring}.obligate_heterozygous.txt"
        out_stat="${OUT_DIR}/${offspring}.fFNR.stat.txt"

        if [[ ! -f "${vcf_in}" ]]; then
            echo "WARNING: ${vcf_in} not found, skip ${offspring}"
            continue
        fi

        echo "---- ${offspring} ----"

        bcftools view "${vcf_in}" \
            -i '((GT[1]="0/0" && GT[2]="1/1") || (GT[1]="1/1" && GT[2]="0/0")) && GT[0]="0/1"' -Ou \
        | bcftools query -f'%CHROM\t%POS\t[%AD\t]\n' > "${out_txt}"

        awk -F'\t' '{
            split($3,ad,",");
            ref=ad[1]+0;
            alt=ad[2]+0;
            t=ref+alt;
            th++;
            if(t==0){
                fl++
            }else{
                ab=alt/t;
                if(ab<0.3 || ab>0.7) fl++
            }
        }
        END{
            f=(th>0)?fl/th:0;
            printf("total_het=%d;filtered_het=%d;fFNR_AB=%.8f\n", th, fl, f)
        }' "${out_txt}" > "${out_stat}"

        fFNR=$(awk -F'fFNR_AB=' '{print $2}' "${out_stat}")
        echo "${offspring} fFNR_AB = ${fFNR}"
    done
}

calc_fFNR "F1" "M1" "1"
calc_fFNR "F2" "M2" "2"

echo "==== fFNR calculation finished, output: ${OUT_DIR} ===="

