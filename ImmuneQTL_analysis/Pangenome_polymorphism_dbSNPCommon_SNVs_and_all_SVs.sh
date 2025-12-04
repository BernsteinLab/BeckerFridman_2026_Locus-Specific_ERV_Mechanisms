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

VCF_dir=/seq/epiprod02/dfridman/Bernstein_lab/genome_reference/pangenome/variant_calls
SV_VCF_prefix=decomposedOver3
SNV_VCF_prefix=decomposedUnder4
dbSNP_CommonVars_bed=/seq/epiprod02/dfridman/Bernstein_lab/genome_reference/pangenome/variant_calls/dbSnp155Common.bed
locus_coord=/seq/epiprod02/dfridman/Bernstein_lab/RepeatMasker/hg38/HERVK_Proviruses.AllTypes.StitchedTogetherWithAdjacentLTRs.RepeatMasker.hg38.NoAltContigs.SimplifiedNames.sorted.bed
loci_overlapping_SVs=HERVKs_overlapping_Pangenome_SVs
out_dir=/seq/epiprod02/dfridman/Bernstein_lab/genome_reference/pangenome/variant_calls/ERV_Polymorphism_pipeline_out/HERVK_dbSNPCommon_SNV_and_all_SV_v2

mkdir ${out_dir}/intermediate_files

# Extract Deletions from Pangenome reference
# bcftools view \
# 	-i 'INFO/TYPE="del"' \
# 	${VCF_dir}/${SV_VCF_prefix}.vcf.gz \
# 	 -Oz -o ${out_dir}/intermediate_files/${SV_VCF_prefix}.DEL.vcf.gz

# Intersect Pangenome SNVs with dbSNP Common SNP dataset
bedtools intersect -a ${VCF_dir}/${SNV_VCF_prefix}.vcf.gz -b ${dbSNP_CommonVars_bed} \
	-u -header -wa > ${out_dir}/intermediate_files/${SNV_VCF_prefix}.overlapping_dbSNP_CommonVars.vcf

# bedtools window -a ${VCF_dir}/${SNV_VCF_prefix}.vcf.gz -b ${dbSNP_CommonVars_bed} \
# 	-w 1 -u -header > ${out_dir}/intermediate_files/${SNV_VCF_prefix}.overlapping_dbSNP_CommonVars.vcf

bgzip ${out_dir}/intermediate_files/${SNV_VCF_prefix}.overlapping_dbSNP_CommonVars.vcf

# Intersect Pangenome SVs/large Deletions with loci of interest
bedtools intersect -a ${locus_coord} -b ${VCF_dir}/${SV_VCF_prefix}.vcf.gz \
	-u -f 0.5 > ${out_dir}/intermediate_files/${loci_overlapping_SVs}.bed

bedtools intersect -a ${locus_coord} -b ${VCF_dir}/${SV_VCF_prefix}.vcf.gz \
        -f 0.5 -wa -wb > ${out_dir}/intermediate_files/SVs_overlapping_loci.bed

# Extract SV names
awk '{ print $9 }' ${out_dir}/intermediate_files/SVs_overlapping_loci.bed > ${out_dir}/intermediate_files/SVs_overlapping_loci.IDs.txt

rm ${out_dir}/intermediate_files/SVs_overlapping_loci.bed

# Generate VCF subsetted for SVs overlapping loci of interest
bedtools intersect -a ${VCF_dir}/${SV_VCF_prefix}.vcf.gz -b ${locus_coord} \
	-u -f 0.5 -header -wa > ${out_dir}/intermediate_files/${SV_VCF_prefix}.${loci_overlapping_SVs}.vcf

bgzip ${out_dir}/intermediate_files/${SV_VCF_prefix}.${loci_overlapping_SVs}.vcf

bcftools sort --max-mem=6G ${out_dir}/intermediate_files/${SV_VCF_prefix}.${loci_overlapping_SVs}.vcf.gz -Oz -o ${out_dir}/intermediate_files/${SV_VCF_prefix}.${loci_overlapping_SVs}.sorted.vcf.gz
bcftools sort --max-mem=6G ${out_dir}/intermediate_files/${SNV_VCF_prefix}.overlapping_dbSNP_CommonVars.vcf.gz -Oz -o ${out_dir}/intermediate_files/${SNV_VCF_prefix}.vcf.gz

# Index files
tabix -p vcf ${out_dir}/intermediate_files/${SV_VCF_prefix}.${loci_overlapping_SVs}.sorted.vcf.gz
tabix -p vcf ${out_dir}/intermediate_files/${SNV_VCF_prefix}.vcf.gz

# Concatenate SNV and SV VCFs
bcftools concat -a ${out_dir}/intermediate_files/${SV_VCF_prefix}.${loci_overlapping_SVs}.sorted.vcf.gz ${out_dir}/intermediate_files/${SNV_VCF_prefix}.vcf.gz \
	-Oz -o ${out_dir}/decomposed_merged-all_SNVs-and_SVs.vcf.gz

# Index
tabix -p vcf ${out_dir}/decomposed_merged-all_SNVs-and_SVs.vcf.gz

# Generate PLINK format bim/bam/fam files
plink --vcf ${out_dir}/decomposed_merged-all_SNVs-and_SVs.vcf.gz --make-bed --vcf-half-call m --out ${out_dir}/intermediate_files/decomposed_merged-all_SNVs-and_SVs_overlapping_loci

# Run PLINK LD calculation across loci w/Pangenome SVs and surrounding SNVs w/in 10kb
plink --bfile ${out_dir}/intermediate_files/decomposed_merged-all_SNVs-and_SVs_overlapping_loci --r2 dprime --ld-snp-list ${out_dir}/intermediate_files/SVs_overlapping_loci.IDs.txt --ld-window-kb 10 --ld-window 999999 --ld-window-r2 0.5 --out ${out_dir}/all_SNV_in_strong_LD_w_polymorphic_loci

awk 'BEGIN{OFS="\t"} NR==1 { print; next } $6 !~ /_/ { print }' ${out_dir}/all_SNV_in_strong_LD_w_polymorphic_loci.ld > ${out_dir}/all_SNV_in_strong_LD_w_polymorphic_loci.filtered.ld
