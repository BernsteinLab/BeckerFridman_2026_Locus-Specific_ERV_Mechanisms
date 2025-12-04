#!/bin/bash -l
# original Author: dfridman
# Created Time: Wed July 26 22:58:46 2023
#
###############################################################################
# INPUTS: $1 -> fastq file (or R1 file for paired-end); $2 -> Genome Directory; $3 -> 's' or 'p' (for single or paired-end); $4 -> 'None' or 'Within' (for including unmapped reads in SAM output)

#$ -cwd
#$ -j y
#$ -o job_outputs/
#$ -pe smp 4
#$ -R y
#$ -binding linear:4
#$ -l h_vmem=60G
#$ -l h_rt=48:59:00

reuse -q UGER
reuse -q Python-3.9
reuse -q GCC-5.2
reuse -q STAR
reuse -q Samtools

reuse -q Anaconda3
source activate /broad/hptmp/dfridman/myenv

trim=/seq/epiprod02/Justin/software/TrimGalore-0.6.7/trim_galore
# path=/seq/epiprod02/dfridman/Bernstein_lab/public_datasets/non_consortium_GEO_data/HCT116/Ribo-seq/SRR10846534/

EXPECTED_ARGS=4
if [ $# -ne $EXPECTED_ARGS ];
then
echo "Usage: '$0' genome file p_or_s (use 4 core)"
exit
fi

if [ $3 == "s" ]
then
file=${1%.f*q*}
file=${file##*/}
file="${PWD}/$file"
$trim --dont_gzip --path_to_cutadapt ~/.local/bin/cutadapt $1
echo "$file\_mapping_info" >> $file\_mapping_log.txt

STAR --genomeDir $2 \
--runThreadN 4 \
--readFilesIn $file\_trimmed.fq \
--outFileNamePrefix $file\_STAR_single \
--outSAMtype BAM SortedByCoordinate \
--limitBAMsortRAM 55000000000 \
--outSAMunmapped $4 \
--outSAMattributes Standard \
--alignIntronMin 20 \
--alignIntronMax 500000 \
--outFilterType BySJout \
--outFilterMismatchNoverLmax 0.04 \
--outFilterScoreMinOverLread 0.3 \
--outFilterMatchNminOverLread 0.3 \
--outFilterMultimapNmax 100 \
--winAnchorMultimapNmax 100 \
--twopassMode Basic

# rm -f $file\_trimmed.fq
fi

if [ $3 == "p" ]
then
file1=${1%_R1*.f*q*}
file2=${file1##*/}
file2="${PWD}/$file2"
$trim --dont_gzip --path_to_cutadapt ~/.local/bin/cutadapt --paired $1 $file1\_R2.fastq
echo "$file2\_mapping_info" >> $file2\_mapping_log.txt

STAR --genomeDir $2 \
--runThreadN 4 \
--readFilesIn $file2\_R1_val_1.fq $file2\_R2_val_2.fq \
--outFileNamePrefix $file2\_STAR_ \
--outSAMtype BAM SortedByCoordinate \
--limitBAMsortRAM 55000000000 \
--outSAMunmapped $4 \
--outSAMattributes Standard \
--alignIntronMin 20 \
--alignIntronMax 500000 \
--outFilterType BySJout \
--outFilterMismatchNoverLmax 0.04 \
--outFilterScoreMinOverLread 0.3 \
--outFilterMatchNminOverLread 0.3 \
--outFilterMultimapNmax 100 \
--winAnchorMultimapNmax 100 \
--alignEndsType EndToEnd \
--twopassMode Basic

rm -f $file2\_R1_val_1.fq $file2\_R2_val_2.fq $file2\_R1.fastq_trimming_report.txt $file2\_R2.fastq_trimming_report.txt
fi

sortedBam=$file2\_STAR_Aligned.out.bam
finalBam="${sortedBam//.out.bam/.sorted.PrimaryAlignmentsOnly.bam}"
samtools view -h -F 260 -o $finalBam $sortedBam
rm $sortedBam

exit 0
