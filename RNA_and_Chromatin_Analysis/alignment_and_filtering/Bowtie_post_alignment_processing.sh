#!/bin/bash -l

###############################################################################
# Modified by Daniel Fridman to include paired-end read processing

# Justin S. Becker
# 03-25-2022
# Description: Post-alignment processing of bowtie2 alignment files (single-end alignment)
# Input files: SAM files produced by bowtie2
# Files Produced:
#		- SAM file of uniquely aligned reads (reads with multiple alignments removed)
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
echo "Usage: $0 [SAM file produced by bowtie2]"
exit
fi

source "$(dirname "$0")/config.sh"

# Required dotkits and software paths
reuse -q Python-3.6
reuse -q Samtools
reuse -q BEDTools
reuse -q Picard-Tools

if [[ $1 =~ "single.sam" ]]
then
# parse input SAM filename
samfile="$1"
file=${samfile%_single.sam}

# create SAM file with unique alignments (assumed marked with "XS:i:" by bowtie2), and random chromosome reads removed
uniqueFile=$file\_UniquelyAligned
grep -v "XS:i:" $samfile | grep -v random > $uniqueFile\_single.sam
wait

# convert SAM files to sorted BAM files
samtools view -b $samfile -o $file\_single.bam
samtools view -b $uniqueFile\_single.sam -o $uniqueFile\_single.bam
wait
samtools sort -@ 4 $file\_single.bam -o $file\_single.sorted.bam
samtools sort -@ 4 $uniqueFile\_single.bam -o $uniqueFile\_single.sorted.bam
wait
rm $file\_single.bam $uniqueFile\_single.bam

# mark PCR duplicates using Picard
java -Xmx4g -jar ${PICARD_JAR} MarkDuplicates INPUT=$file\_single.sorted.bam OUTPUT=$file\_single_DupsRemoved.sorted.bam METRICS_FILE=$file\_single_DuplicationMetrics.txt REMOVE_DUPLICATES=true ASSUME_SORTED=true TMP_DIR=$file\_tmp_dir
java -Xmx4g -jar ${PICARD_JAR} MarkDuplicates INPUT=$uniqueFile\_single.sorted.bam OUTPUT=$uniqueFile\_single_DupsRemoved.sorted.bam METRICS_FILE=$uniqueFile\_single_DuplicationMetrics.txt REMOVE_DUPLICATES=true ASSUME_SORTED=true TMP_DIR=$uniqueFile\_tmp_dir
wait

# delete temporary directories
rm -rf $file\_tmp_dir $uniqueFile\_tmp_dir

# convert duplicate-marked BAM files to BED files
bedtools bamtobed -i $file\_single_DupsRemoved.sorted.bam > $file\_single_DupsRemoved.bed
bedtools bamtobed -i $uniqueFile\_single_DupsRemoved.sorted.bam > $uniqueFile\_single_DupsRemoved.bed
fi


if [[ $1 =~ "pair.sam" ]]
then
echo "processing paired-end SAM file"
# parse input SAM filename
samfile="$1"
file=${samfile%_pair.sam}

# Convert SAM files to sorted BAM files
samtools view -b $samfile | samtools sort -@ 4 -m 4G - -o $file\_pair.sorted.bam
wait
rm $file\_pair.bam

# Remove PCR duplicates using Picard
java -Xmx4g -jar ${PICARD_JAR} MarkDuplicates INPUT=$file\_pair.sorted.bam OUTPUT=$file\_pair_DupsRemoved.sorted.bam METRICS_FILE=$file\_pair_metrics.txt REMOVE_DUPLICATES=true ASSUME_SORTED=true TMP_DIR=$file\_tmp_dir
wait

# delete temporary directories
rm -rf $file\_tmp_dir

# Remove reads with multiple alignments and random chr reads
samtools view -h $file\_pair_DupsRemoved.sorted.bam | grep -v 'XS:i:' | samtools sort | samtools view -bS - > $file\_UniquelyAligned_pair_DupsRemoved.sorted.bam
wait

# convert duplicate-marked BAM files to BED files
bedtools bamtobed -i $file\_UniquelyAligned_pair_DupsRemoved.sorted.bam > $file\_UniquelyAligned_pair_DupsRemoved.bed
fi

exit 0
