#!/bin/bash -l
# by Justin Becker
# Extracts 5' ends of primary alignments and counts number overlapping ERV-internal regions and targeted ERVs
###############################################################################
# USAGE: count_reads_starting_in_ERVs.sh [BAM file(s) of aligned reads]

## qsub arguments
#$ -l h_vmem=20G
#$ -l h_rt=06:00:00
#$ -l os=RedHat7
#$ -cwd
#$ -r y
#$ -j y
#$ -o count_reads_starting_in_ERVs.log
#$ -e count_reads_starting_in_ERVs.error

# Dotkits
reuse -q UGER
reuse -q Python-3.6
reuse -q Samtools
reuse -q BEDTools

# Software and annotation file paths 
THIS_SCRIPT_DIR=$(readlink -f $(dirname "$0"))
get5PrimeEnds=$THIS_SCRIPT_DIR/get5PrimeEnds.py
annotation_directory=$THIS_SCRIPT_DIR/annotations
erv_internal_elements=$annotation_directory/ERV-int.elements.hg38_RepeatMasker_2021-08-13.NoAltContigs.NumberedRepeats.SimplifiedNames.bed
targeted_ervs=$annotation_directory/ERV_Proviruses.15TargetedFamilies.StitchedTogetherWithAdjacentLTRs.RepeatMasker.hg38.OnlyMainChromosomes.SimplifiedNames.V2annotations.sorted.bed

# Check for valid inputs
EXPECTED_ARGS=1
if [ $# -lt $EXPECTED_ARGS ]; then
	echo "USAGE: `basename $0` [BAM(s)]"
	exit 1
fi
for file in "$@"; do
	if [ ! "${file:(-4)}" = ".bam" ]; then
		echo "ERROR: input file(s) must be BAM files ending in '.bam'"
		exit 1
	elif [ ! -f $file ]; then
		echo "ERROR: Unable to open BAM file $file"
		exit 1
	fi
done

# Filtering for Primary Alignments
filenames=`basename -a $@`
echo "*** COUNTING READS STARTING IN ERVs ***"
echo -e "\nFiltering for Primary Alignments Only (removing alignments with FLAG 2048)..."
for bam in "$@"; do
	primary_bam=`basename ${bam%.bam}.PrimaryOnly.bam`
	samtools view -h -F 2048 -o $primary_bam $bam
done

# Converting Primary Alignment BAMs to BED files
echo -e "\nConverting Primary Alignment BAMs to BED files..."
for bam in "$filenames"; do
	primary_bam=${bam%.bam}.PrimaryOnly.bam
	primary_bed=${bam%.bam}.PrimaryOnly.bed
	bedtools bamtobed -i $primary_bam > $primary_bed
done

# Extracting 5' ends of Primary Alignments (putative cut sites)
echo -e "\nExtracting 5' ends of Primary Alignments (aka, putative cut sites)..."
for bam in "$filenames"; do
	primary_bed=${bam%.bam}.PrimaryOnly.bed
	python $get5PrimeEnds $primary_bed
done

# Intersecting 5' ends with ERV-internal elements
echo -e "\nIntersecting 5' ends with ERV-internal elements..."
for bam in "$filenames"; do
	cut_sites=${bam%.bam}.PrimaryOnly.CutSites.bed
	bedtools intersect -u -a $cut_sites -b $erv_internal_elements > ${cut_sites%.bed}_Overlapping_ERV-int.bed
done

# Intersecting 5' ends with ERVs in 15 Targeted Families
echo -e "\nIntersecting 5' ends with ERVs in 15 Targeted Families..."
for bam in "$filenames"; do
	cut_sites=${bam%.bam}.PrimaryOnly.CutSites.bed
	bedtools intersect -u -a $cut_sites -b $targeted_ervs > ${cut_sites%.bed}_Overlapping_TargetedERVs.bed
done

# Reporting numbers of 5' ends in each file
echo -e "\n\nTOTAL NUMBER OF 5' ENDS:"
wc -l *.PrimaryOnly.CutSites.bed
echo -e "\nNUMBER OF 5' ENDS IN ERV-INTERNAL ELEMENTS:"
wc -l *_Overlapping_ERV-int.bed
echo -e "\nNUMBER OF 5' ENDS IN TARGETED ERV FAMILIES:"
wc -l *_Overlapping_TargetedERVs.bed

exit 0
