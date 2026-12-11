#!/bin/bash

REF="/path/to/reference_genome.fasta"

GATK --java-options "-Xmx100G" CombineGVCFs \
  -R "${REF}" \
  --variant input.list \
  -O Family1_2.combined.g.vcf.gz

GATK --java-options "-Xmx15G" GenotypeGVCFs \
  -R "${REF}" \
  -V Family1_2.combined.g.vcf.gz \
  -O Family1_2.raw_variants.vcf.gz

GATK --java-options "-Xmx15G" VariantFiltration \
  -R "${REF}" \
  -V Family1_2.raw_variants.vcf.gz \
  --filter-expression "QD < 2.0 || MQ < 40.0 || FS > 20.0 || SOR > 3.0 || MQRankSum < -2.0 || MQRankSum > 4.0 || ReadPosRankSum < -3.0 || ReadPosRankSum > 3.0" \
  --filter-name 'SNP_filter' \
  -O Family1_2.raw_variants.filter.vcf.gz > gatk_filter.log 2>&1

GATK --java-options "-Xmx15G" SelectVariants \
  -R "${REF}" \
  -V Family1_2.raw_variants.filter.vcf.gz \
  --select-type-to-include SNP \
  -O Family1_2.raw.snp.vcf.gz

GATK --java-options "-Xmx15G" SelectVariants \
  -R "${REF}" \
  -V Family1_2.raw.snp.vcf.gz \
  --exclude-filtered \
  -O Family1_2.filtered.snp.vcf.gz

bcftools query -l Family1_2.filtered.snp.vcf.gz > Family1_2.sample.list

plink2 --vcf Family1_2.filtered.snp.vcf.gz --make-pgen --out kin_raw

plink2 --pfile kin_raw --fam Family1_2.ped --geno 0.05 --make-pgen --out kin_final

plink2 --pfile kin_final --make-king square --allow-extra-chr --out Family1_2_king

echo "==== kinship calculation finished ===="

