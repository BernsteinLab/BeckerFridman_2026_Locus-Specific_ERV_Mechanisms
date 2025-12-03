#!/bin/bash -l
# original Author: dfridman
# Created Time: Wed July 2 3:26:32 2025
# 
###############################################################################
# input arguments: $1 <- input_bam; $2 <- output directory

#$ -cwd
#$ -j y
#$ -o job_outputs/
#$ -pe smp 4
#$ -R y
#$ -binding linear:4
#$ -l h_vmem=20G
#$ -l h_rt=24:59:00

reuse -q GCC-5.2
reuse -q Anaconda3
reuse -q BEDTools

EXPECTED_ARGS=2
if [ $# -ne $EXPECTED_ARGS ];
then
echo "Usage: '$0' genome file p_or_s (use 4 core)"
exit
fi

input_bam=$1
outdir=$2
chrsz=/seq/epiprod02/dfridman/Bernstein_lab/public_datasets/GRCh38_EBV.chrom.sizes.tsv
software_dir=/seq/epiprod02/dfridman/Bernstein_lab/software/UCSC_commands/

cd ${outdir}
mkdir intermediate_files

bedtools bamtobed -i ${input_bam} \
  | awk 'BEGIN{OFS="\t"}{$4="N"; $5="1000"; print $0}' \
    | gzip -c > ${outdir}/intermediate_files/sample.PE2SE.tagAlign.gz

zcat ${outdir}/intermediate_files/sample.PE2SE.tagAlign.gz \
  | awk -F'\t' 'BEGIN{OFS=FS}
  	{ if($6=="+"){$2+=4}
	  else if($6=="-"){$3-=5}
	  print $0}' \
  | gzip -c > ${outdir}/intermediate_files/sample.tn5.tagAlign.gz

macs2 callpeak \
  -t ${outdir}/intermediate_files/sample.tn5.tagAlign.gz -f BED -n ATAC_unique_read_filt \
  -g 2.7e9 \
  -p 0.01 \
  --nomodel --shift -37 --extsize 73 \
  -B --SPMR --keep-dup all --call-summits --outdir ${outdir} 2> ${outdir}/intermediate_files/macs2.log

macs2 bdgcmp \
  -t ${outdir}/ATAC_unique_read_filt_treat_pileup.bdg \
  -c ${outdir}/ATAC_unique_read_filt_control_lambda.bdg \
  -m ppois \
  --o-prefix ${outdir}/ATAC_unique_read_filt_pvalue

bedtools slop -i ${outdir}/ATAC_unique_read_filt_pvalue_ppois.bdg -g ${chrsz} -b 0 | ${software_dir}/bedClip stdin ${chrsz} ${outdir}/ATAC_unique_read_filt_pvalue.signal.bedgraph
rm ${outdir}/ATAC_unique_read_filt_pvalue_ppois.bdg
sort -k1,1 -k2,2n ${outdir}/ATAC_unique_read_filt_pvalue.signal.bedgraph > ${outdir}/ATAC_unique_read_filt_pvalue.signal.sorted.bedgraph
rm ${outdir}/ATAC_unique_read_filt_pvalue.signal.bedgraph

macs2 bdgcmp \
  -t ${outdir}/ATAC_unique_read_filt_treat_pileup.bdg \
  -c ${outdir}/ATAC_unique_read_filt_control_lambda.bdg \
  -m FE \
  --o-prefix ${outdir}/ATAC_unique_read_filt_FoldChange

bedtools slop -i ${outdir}/ATAC_unique_read_filt_FoldChange_FE.bdg -g ${chrsz} -b 0 | ${software_dir}/bedClip stdin ${chrsz} ${outdir}/ATAC_unique_read_filt_FoldChange.fc.signal.bedgraph
rm ${outdir}/ATAC_unique_read_filt_FoldChange.FE.bdg
sort -k1,1 -k2,2n ${outdir}/ATAC_unique_read_filt_FoldChange.fc.signal.bedgraph > ${outdir}/ATAC_unique_read_filt_FoldChange.fc.signal.sorted.bedgraph
rm ${outdir}/ATAC_unique_read_filt_FoldChange.fc.signal.bedgraph

