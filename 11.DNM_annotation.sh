#!/bin/bash
INPUT_CSV="/path/to/dnm.csv"
SNPEFF_DIR="/path/to/snpEff"
DB_NAME="Aja"
OUT_VCF="dnm_all.vcf"
OUT_ANN="DNM.annotation"

mkdir -p "${SNPEFF_DIR}/data/${DB_NAME}"
mkdir -p "${SNPEFF_DIR}/data/genomes"

awk '
BEGIN {
    print "##fileformat=VCFv4.2"
    print "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
}
NR>1 {
    sample=$1; chrom=$2; pos=$3; ref=$4; alt=$5
    id = sample "_DNM" ++cnt
    printf "%s\t%s\t%s\t%s\t%s\t.\tPASS\t.\n", chrom, pos, id, ref, alt
}
' "${INPUT_CSV}" > "${OUT_VCF}"

java -Xmx40G -jar "${SNPEFF_DIR}/snpEff.jar" build -gff3 -v "${DB_NAME}"

java -Xmx40G -jar "${SNPEFF_DIR}/snpEff.jar" ann "${DB_NAME}" "${OUT_VCF}" > "${OUT_ANN}"

echo "==== DNM annotation finished ===="

