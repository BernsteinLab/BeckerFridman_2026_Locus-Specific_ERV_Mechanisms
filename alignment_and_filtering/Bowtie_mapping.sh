#!/bin/bash -l
# original Author: jingyi
# Created Time: Sun Oct  2 22:58:46 2016
# 
###############################################################################
# Modified by Justin Becker on 2022-03-24 for use from own directory
# Also modified for use as a qsub job on Broad Server
# Modified by Daniel Fridman on 2022-12-26 for use from own directory
# input arguments: $1 <- hg38; $2 <- path_to_jingyi's_ATAC_fastq_file; $3 <- p (for paired-end) 

#$ -cwd
#$ -j y
#$ -o job_outputs/
#$ -pe smp 4
#$ -R y
#$ -binding linear:4
#$ -l h_vmem=20G
#$ -l h_rt=72:59:00

reuse -q Python-3.6
reuse -q Anaconda3
reuse -q Bowtie2

EXPECTED_ARGS=3
if [ $# -ne $EXPECTED_ARGS ];
then
echo "Usage: '$0' genome file p_or_s (use 4 core)"
exit
fi

ref=/seq/epiprod02/jingyi/sharedata/genome/$1/bowtie_index/$1
trim=/seq/epiprod02/Justin/software/TrimGalore-0.6.7/trim_galore

if [ $3 == "s" ]
then
file=${2%.f*q*}
file=${file##*/}
file="${PWD}/$file"
$trim --dont_gzip --path_to_cutadapt ~/.local/bin/cutadapt $2
echo "$file\_mapping_info" >> $file\_mapping_log.txt
bowtie2 -t -q -p 4 -N 1 -L 25 -x $ref -U $file\_trimmed.fq > $file\_single.sam 2>> $file\_mapping_log.txt
rm -f $file\_trimmed.fq
fi

if [ $3 == "p" ]
then
file1=${2%_R1*.f*q*}
file2=${file1##*/}
file2="${PWD}/$file2"
$trim --dont_gzip --path_to_cutadapt ~/.local/bin/cutadapt --paired $2 $file1\_R2_001.fastq.gz 
echo "$file2\_mapping_info" >> $file2\_mapping_log.txt
bowtie2 -t -q -p 4 -N 1 -L 25 -X 2000 --no-mixed --no-discordant -x $ref -1 $file2\_R1_001_val_1.fq -2 $file2\_R2_001_val_2.fq > $file2\_pair.sam 2>> $file2\_mapping_log.txt
rm -f $file2\_val_*.fq
fi


