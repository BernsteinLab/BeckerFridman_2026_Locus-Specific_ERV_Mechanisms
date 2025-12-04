#!/bin/bash -l

###############################################################################
# Modified by Daniel Fridman to include paired-end read processing for STAR mapping

# Justin S. Becker
# 03-25-2022
# Description: Post-alignment processing of STAR alignment files (single-end alignment)
# Input files: SAM files produced by STAR
# Files Produced:
#		- Sorted BAM file of uniquely aligned reads (reads with multiple alignments removed)
#		- Sorted BAM files of all aligned reads and of uniquely aligned reads
#		- Sorted BAM files of all aligned reads and of uniquely aligned reads, with PCR duplicates marked
#		- BED files of all aligned reads and of uniquely aligned reads, with PCR duplicates marked
# Designed for use on the Broad Institute server
#      - NOTE: assumes samtools usage as per version samtools-1.8
###############################################################################

#$ -cwd
#$ -j y
#$ -o job_outputs/
#$ -pe smp 4
#$ -R y
#$ -binding linear:4
#$ -l h_vmem=20G
#$ -l h_rt=48:59:00

EXPECTED_ARGS=1
if [ $# -ne $EXPECTED_ARGS ];
then
echo "Usage: $0 [BAM file produced by STAR]"
exit
fi

# Required dotkits and software paths
reuse -q Python-3.6
reuse -q Samtools
reuse -q BEDTools
reuse -q Picard-Tools
picard=/seq/software/picard-public/current/picard.jar

if [[ $1 =~ "single.bam" ]]
then
echo "processing single-end BAM file" 
# parse input BAM filename
bamfile="$1"
file=${bamfile%single.bam}

# create sorted BAM file with unique alignments (assumed marked with "NH:i:1" by STAR _OR_ MAPQ score 255 (-q 255)), and random chromosome reads removed 
uniqueFile=$file\_UniquelyAligned
samtools view -h -F 256 -q 255 $bamfile | samtools sort -@ 4 | samtools view -bS - > $uniqueFile\_single.sorted.bam
wait

# mark PCR duplicates using Picard
java -Xmx4g -jar $picard MarkDuplicates INPUT=$uniqueFile\_single.sorted.bam OUTPUT=$uniqueFile\_single_DupsRemoved.sorted.bam METRICS_FILE=$uniqueFile\_single_DuplicationMetrics.txt REMOVE_DUPLICATES=true ASSUME_SORTED=true TMP_DIR=$uniqueFile\_tmp_dir
wait

# delete temporary directories
rm -rf $file\_tmp_dir $uniqueFile\_tmp_dir

# convert duplicate-marked BAM files to BED files
bedtools bamtobed -i $uniqueFile\_single_DupsRemoved.sorted.bam > $uniqueFile\_single_DupsRemoved.bed
fi


if [[ $1 =~ "pair.bam" ]]
then
echo "processing paired-end BAM file"
# parse input SAM filename
bamfile="$1"
file=${bamfile%pair.bam}

uniqueFile=$file\_UniquelyAligned

# Sort BAM files
samtools sort -@ 4 -m 4G $bamfile -o $uniqueFile\_pair.sorted.bam
wait

# Remove PCR duplicates using Picard
java -Xmx4g -jar $picard MarkDuplicates INPUT=$uniqueFile\_pair.sorted.bam OUTPUT=$uniqueFile\_pair_DupsRemoved.sorted.bam METRICS_FILE=$uniqueFile\_pair_metrics.txt REMOVE_DUPLICATES=true ASSUME_SORTED=true TMP_DIR=$uniqueFile\_tmp_dir
wait

# delete temporary directories
rm -rf $uniqueFile\_tmp_dir

# Remove reads with multiple alignments and random chr reads
samtools view -h -F 256 -q 255 $uniqueFile\_pair_DupsRemoved.sorted.bam | samtools sort -@ 4 | samtools view -bS - > $uniqueFile\_pair_DupsRemoved.sorted.final.bam
wait

# convert duplicate-marked BAM files to BED files
# bedtools bamtobed -i $file\_UniquelyAligned_pair_DupsRemoved.sorted.bam > $file\_UniquelyAligned_pair_DupsRemoved.bed
fi

exit 0
