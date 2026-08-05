#!/bin/bash -l

#$ -cwd
#$ -j y
#$ -o job_outputs/
#$ -pe smp 4
#$ -R y
#$ -binding linear:4
#$ -l h_vmem=8G
#$ -l h_rt=24:59:00

reuse -q Anaconda3
reuse -q Bcftools
reuse -q BEDTools
reuse -q Tabix
reuse -q PLINK

SV_VCF_prefix=decomposedOver3
SNV_VCF_prefix=decomposedUnder4
loci_overlapping_SVs=HERVKs_overlapping_Pangenome_SVs
source "$(dirname "$0")/config.sh"

mkdir ${OUT_DIR}/intermediate_files

# Extract Deletions from Pangenome reference
# bcftools view \
# 	-i 'INFO/TYPE="del"' \
# 	${VCF_DIR}/${SV_VCF_prefix}.vcf.gz \
# 	 -Oz -o ${OUT_DIR}/intermediate_files/${SV_VCF_prefix}.DEL.vcf.gz

# Intersect Pangenome SNVs with dbSNP Common SNP dataset
bedtools intersect -a ${VCF_DIR}/${SNV_VCF_prefix}.vcf.gz -b ${DBSNP_COMMONVARS_BED} \
	-u -header -wa > ${OUT_DIR}/intermediate_files/${SNV_VCF_prefix}.overlapping_dbSNP_CommonVars.vcf

# bedtools window -a ${VCF_DIR}/${SNV_VCF_prefix}.vcf.gz -b ${DBSNP_COMMONVARS_BED} \
# 	-w 1 -u -header > ${OUT_DIR}/intermediate_files/${SNV_VCF_prefix}.overlapping_dbSNP_CommonVars.vcf

bgzip ${OUT_DIR}/intermediate_files/${SNV_VCF_prefix}.overlapping_dbSNP_CommonVars.vcf

# Intersect Pangenome SVs/large Deletions with loci of interest
bedtools intersect -a ${LOCUS_COORD} -b ${VCF_DIR}/${SV_VCF_prefix}.vcf.gz \
	-u -f 0.5 > ${OUT_DIR}/intermediate_files/${loci_overlapping_SVs}.bed

bedtools intersect -a ${LOCUS_COORD} -b ${VCF_DIR}/${SV_VCF_prefix}.vcf.gz \
        -f 0.5 -wa -wb > ${OUT_DIR}/intermediate_files/SVs_overlapping_loci.bed

# Extract SV names
awk '{ print $9 }' ${OUT_DIR}/intermediate_files/SVs_overlapping_loci.bed > ${OUT_DIR}/intermediate_files/SVs_overlapping_loci.IDs.txt

rm ${OUT_DIR}/intermediate_files/SVs_overlapping_loci.bed

# Generate VCF subsetted for SVs overlapping loci of interest
bedtools intersect -a ${VCF_DIR}/${SV_VCF_prefix}.vcf.gz -b ${LOCUS_COORD} \
	-u -f 0.5 -header -wa > ${OUT_DIR}/intermediate_files/${SV_VCF_prefix}.${loci_overlapping_SVs}.vcf

bgzip ${OUT_DIR}/intermediate_files/${SV_VCF_prefix}.${loci_overlapping_SVs}.vcf

bcftools sort --max-mem=6G ${OUT_DIR}/intermediate_files/${SV_VCF_prefix}.${loci_overlapping_SVs}.vcf.gz -Oz -o ${OUT_DIR}/intermediate_files/${SV_VCF_prefix}.${loci_overlapping_SVs}.sorted.vcf.gz
bcftools sort --max-mem=6G ${OUT_DIR}/intermediate_files/${SNV_VCF_prefix}.overlapping_dbSNP_CommonVars.vcf.gz -Oz -o ${OUT_DIR}/intermediate_files/${SNV_VCF_prefix}.vcf.gz

# Index files
tabix -p vcf ${OUT_DIR}/intermediate_files/${SV_VCF_prefix}.${loci_overlapping_SVs}.sorted.vcf.gz
tabix -p vcf ${OUT_DIR}/intermediate_files/${SNV_VCF_prefix}.vcf.gz

# Concatenate SNV and SV VCFs
bcftools concat -a ${OUT_DIR}/intermediate_files/${SV_VCF_prefix}.${loci_overlapping_SVs}.sorted.vcf.gz ${OUT_DIR}/intermediate_files/${SNV_VCF_prefix}.vcf.gz \
	-Oz -o ${OUT_DIR}/decomposed_merged-all_SNVs-and_SVs.vcf.gz

# Index
tabix -p vcf ${OUT_DIR}/decomposed_merged-all_SNVs-and_SVs.vcf.gz

# Generate PLINK format bim/bam/fam files
plink --vcf ${OUT_DIR}/decomposed_merged-all_SNVs-and_SVs.vcf.gz --make-bed --vcf-half-call m --out ${OUT_DIR}/intermediate_files/decomposed_merged-all_SNVs-and_SVs_overlapping_loci

# Run PLINK LD calculation across loci w/Pangenome SVs and surrounding SNVs w/in 10kb
plink --bfile ${OUT_DIR}/intermediate_files/decomposed_merged-all_SNVs-and_SVs_overlapping_loci --r2 dprime --ld-snp-list ${OUT_DIR}/intermediate_files/SVs_overlapping_loci.IDs.txt --ld-window-kb 10 --ld-window 999999 --ld-window-r2 0.5 --out ${OUT_DIR}/all_SNV_in_strong_LD_w_polymorphic_loci

awk 'BEGIN{OFS="\t"} NR==1 { print; next } $6 !~ /_/ { print }' ${OUT_DIR}/all_SNV_in_strong_LD_w_polymorphic_loci.ld > ${OUT_DIR}/all_SNV_in_strong_LD_w_polymorphic_loci.filtered.ld
