#!/bin/bash -l
# by Justin Becker
# Initial post-basecalling analysis of R10.4.1 Nanopore (NanoMAP) sequencing data
# Filters for high-confidence reads and finalizes methylation calls
###############################################################################
# USAGE: 1_read_filtering_and_methylation_calling.sh [Dorado output BAM file(s)]

# Requirements for input BAM file(s):
#	- Dorado output with alignment to hg38 genome and cytosine methylation calling
#	- assumes both 5mC and 5hmC modifications were called (given "ignore h" step for conversion of 5hmC calls)

## qsub arguments
#$ -l h_vmem=20G
#$ -pe smp 4
#$ -binding linear:4
#$ -l h_rt=24:00:00
#$ -l os=RedHat7
#$ -cwd
#$ -r y
#$ -j y
#$ -o read_filtering_and_methylation_calling.log
#$ -e read_filtering_and_methylation_calling.error

# Number of parallel threads
NUM_THREADS="$(nproc)"
if [ "$NUM_THREADS" -lt 4 ]; then
	echo "ERROR: Script assumes at least 4 parallel threads"
	exit 1
fi

# Dotkits
reuse -q UGER
reuse -q Samtools
reuse -q BEDTools

# Software and file paths
modkit="/seq/epiprod02/Justin/software/modkit_v0.3.1/dist/modkit"
chrom_sizes="/seq/epiprod02/Justin/genomes/chrom_sizes/hg38.chrom.sizes"
bedGraphToBigWig="/seq/epiprod02/Justin/software/make_tracks_Broad_server_hg38/bedGraphToBigWig"

# Check for valid inputs
for file in "$@"; do
	if [ ! -f $file ]; then
		echo "ERROR: Unable to open BAM file $file"
		exit 1
	fi
done
filenames=`basename -a $@`
D=`date "+%Y%m%d"`

echo "*** Analysis Started ***"
echo "* Date: ${D} *"
echo -e "\nAnalyzed files:"
for file in "$@"; do
	echo "$file"
done

# Sort BAMs
echo -e "\nSorting BAMs..."
for file in "$@"; do
	samtools sort -@ 4 -T tmp_"$file" -o `basename ${file%.bam}.sorted.bam` $file
done

# Filtering secondary alignments
mkdir -p secondaryAlignments
echo -e "\n\nNumber of secondary alignments (filtered to 'secondaryAlignments' directory):"
for file in $filenames; do
	secondary_file=secondaryAlignments/${file%.bam}.SecondaryAlignmentsOnly.bam
	samtools view -h -f 256 -o $secondary_file ${file%.bam}.sorted.bam
	samtools view -h -F 256 -o ${file%.bam}.NoSecondaryAlignments.bam ${file%.bam}.sorted.bam
	echo $(samtools view -c $secondary_file) `basename $secondary_file`
done

# Statistics of remaining reads
echo -e "\nNumber of primary alignments + unaligned reads (including both passed and failed reads):"
for file in $filenames; do
	primary_file=${file%.bam}.NoSecondaryAlignments.bam
	echo $(samtools view -c $primary_file) $primary_file
done
echo -e "\nNumber of primary alignments (including both passed and failed reads):"
for file in $filenames; do
	primary_file=${file%.bam}.NoSecondaryAlignments.bam
	echo $(samtools view -c -F 4 $primary_file) $primary_file
done

# Filtering reads that failed basecalling (quality score <10)
mkdir -p failed_basecalling
echo -e "\n\nNumber of reads that failed super-accuracy basecalling (filtered to 'failed_basecalling' directory):"
for file in $filenames; do
	primary_file=${file%.bam}.NoSecondaryAlignments.bam
	failed_file=failed_basecalling/${primary_file%.bam}.failed.bam
	samtools view -h -e '[qs] < 10' -o $failed_file $primary_file
	samtools view -h -e '[qs] >= 10' -o ${file%.bam}.unfiltered.passed.bam $primary_file
	echo $(samtools view -c $failed_file) `basename $failed_file`
	rm ${file%.bam}.NoSecondaryAlignments.bam #delete intermediate file with both passed and failed reads
	samtools index ${file%.bam}.unfiltered.passed.bam
done

# Count of reads that passed basecalling
echo -e "\nNumber of primary alignments + unaligned reads that passed basecalling:"
for file in $filenames; do
	echo $(samtools view -c ${file%.bam}.unfiltered.passed.bam) ${file%.bam}.unfiltered.passed.bam
done
echo -e "\nNumber of primary alignments that passed basecalling (excluding unaligned):"
for file in $filenames; do
	echo $(samtools view -c -F 4 ${file%.bam}.unfiltered.passed.bam) ${file%.bam}.unfiltered.passed.bam
done

# Filtering for high-confidence alignments with MAPQ >= 50
echo -e "\n\nNUMBER OF FILTERED ALIGNMENTS (MAPQ >= 50)"
for file in $filenames; do
	samtools view -h -F 260 -q 50 -o ${file%.bam}.filtered.bam ${file%.bam}.unfiltered.passed.bam
	echo $(samtools view -c ${file%.bam}.filtered.bam) ${file%.bam}.filtered.bam
	samtools index ${file%.bam}.filtered.bam
done

# Convert to BED format (filtered alignments)
echo -e "\nMaking BED file(s) of filtered alignments..."
for file in $filenames; do
	bedtools bamtobed -i ${file%.bam}.filtered.bam > ${file%.bam}.filtered.bed
done

# Make Bedgraph and BigWig files of filtered read coverage
echo -e "\nMaking Bedgraph and BigWig files of filtered read coverage..."
for file in $filenames; do
	genomeCoverageBed -bg -i ${file%.bam}.filtered.bed -g $chrom_sizes > ${file%.bam}.filtered.bgr
	LC_COLLATE=C sort -k1,1 -k2,2n ${file%.bam}.filtered.bgr > ${file%.bam}.filtered.sorted.bgr
	rm ${file%.bam}.filtered.bgr
	$bedGraphToBigWig ${file%.bam}.filtered.sorted.bgr $chrom_sizes ${file%.bam}.filtered.bw
done

# Redistributing 5hmC probabilities using modkit adjust-mods
echo -e "\n\nRunning modkit adjust-mods to redistribute 5hmC probabilities..."
for file in $filenames; do
	bam=${file%.bam}.filtered.bam
	echo -e "\nFILE: $bam"
	echo -e "Running command:\n  $modkit adjust-mods --ignore h --threads 4 --suppress-progress \
	--log-filepath adjustMods_ignoreH_${bam%.bam}.log $bam ${bam%.bam}.ignoredH.bam"
	$modkit adjust-mods --ignore h --threads 4 --suppress-progress \
		--log-filepath adjustMods_ignoreH_"${bam%.bam}".log $bam "${bam%.bam}".ignoredH.bam
	samtools index "${bam%.bam}".ignoredH.bam
done

# Binarizing methylation calls to yes/no with modkit call-mods
echo -e "\n\nBinarizing methylation calls to yes/no with modkit call-mods..."
for file in $filenames; do
	bam=${file%.bam}.filtered.ignoredH.bam
	echo -e "\nFILE: $bam"
	echo -e "Running command:\n  $modkit call-mods --threads 4 --suppress-progress --filter-threshold C:0.60 \
	--mod-threshold m:0.75 --log-filepath callmods_"${bam%.bam}".log $bam "${bam%.bam}".ModificationCalls.bam"
	$modkit call-mods --threads 4 --suppress-progress --filter-threshold C:0.60 --mod-threshold m:0.75 \
		--log-filepath callmods_"${bam%.bam}".log $bam "${bam%.bam}".ModificationCalls.bam
	samtools index "${bam%.bam}".ModificationCalls.bam
done

echo -e "\n\n\n*** ANALYSIS COMPLETE ***"
exit 0
