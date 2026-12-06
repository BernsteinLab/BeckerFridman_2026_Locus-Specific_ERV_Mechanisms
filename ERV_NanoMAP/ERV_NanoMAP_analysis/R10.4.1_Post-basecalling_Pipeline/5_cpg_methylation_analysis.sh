#!/bin/bash -l
# by Justin Becker
# Analysis of CpG methylation for R10.4.1 Nanopore (NanoMAP) sequencing data
# Computes CpG methylation pileups, averages over ERV promoters, and makes smoothened tracks
###############################################################################
# USAGE: 5_cpg_methylation_analysis.sh [BAM with 5mC probabilities] [(Custom) Genome FASTA] [BED of GCG motifs]

# Input requirements:
#	1) BAM file (eg, Dorado output) aligned to hg38 and containing 5mC methylation probabilities
#	   NOTE: Assumes 5mC as the only modification (eg, after "ignore h" step for conversion of 5hmC calls)
#	2) Genome FASTA file (hg38 or corrected for SNVs, but with same lengths/coordinates as hg38)
#	3) BED file indicating GCG motifs (gives coordinate and strand of the middle cytosine) for that genome

## qsub arguments
#$ -l h_vmem=20G
#$ -pe smp 4
#$ -binding linear:4
#$ -l h_rt=24:00:00
#$ -l os=RedHat7
#$ -cwd
#$ -r y
#$ -j y
#$ -o cpg_methylation_analysis.log
#$ -e cpg_methylation_analysis.error

# Number of parallel threads
NUM_THREADS="$(nproc)"
if [ "$NUM_THREADS" -lt 4 ]; then
	echo "ERROR: Script assumes at least 4 parallel threads"
	exit 1
fi

# Dotkits
reuse -q UGER
reuse -q BEDTools

# Software paths
modkit="/seq/epiprod02/Justin/software/modkit_v0.3.1/dist/modkit"
THIS_SCRIPT_DIR=$(readlink -f $(dirname "$0"))
script_directory=$THIS_SCRIPT_DIR/scripts__methylation
filterMethylBED_PoolStrands=$script_directory/filterMethylBED_PoolStrands_MinCoverage.py
averageValuesPerElement=$script_directory/averageValuesPerElement.py

# Element annotations
annotation_directory=$THIS_SCRIPT_DIR/annotations
erv_promoters=$annotation_directory/First500bp_of_ERV_Proviruses.AllTypes.StitchedTogetherWithAdjacentLTRs.RepeatMasker.hg38.OnlyMainChromosomes.SimplifiedNames.V2annotations.sorted.bed

# parameters
coverage_threshold="5"  #minimum number of called reads for a CpG to be analyzed
min_number_sites="1"  #minimum number of CpG sites per ERV promoter to include in analysis

# Check for valid inputs
EXPECTED_ARGS=3
if [ $# -ne $EXPECTED_ARGS ]; then
	echo "Usage: $0 [EXPERIMENT].ignoredH.bam [custom_genome.fasta] [GCG_motifs.bed]"
	exit 1
fi
bam=$1
ref=$2
gcg=$3
if [[ ! -r "$bam" ]]; then
	echo -e "\nERROR! Cannot find input BAM file: $bam"
	exit 2
fi
sample_name=`basename $bam`
if [[ ! -r "$ref" ]]; then
	echo -e "\nERROR! Cannot find reference genome FASTA: $ref"
	exit 3
fi
if [[ ! -r "$gcg" ]]; then
	echo -e "\nERROR! Cannot find BED file of GCG motifs: $gcg"
	exit 4
fi

D=`date "+%Y%m%d"`
echo "*** Analysis of CpG methylation: $sample_name ***"
echo "* Date: ${D} *"
echo "Input file: $(realpath "$bam")"

# Computing CpG methylation pileups
echo -e "\n\nComputing methylation pileups per CpG..."
mkdir -p ../methylation_cpggpc
methyl_bed=${sample_name%.bam}".CpG_methylation_Pileups.StrandSpecific.75pM-60pC.bed"
$modkit pileup --threads 4 --motif CG 0 --reference $ref --filter-threshold C:0.60 --mod-threshold m:0.75 --with-header --suppress-progress --log-filepath ../methylation_cpggpc/pileupMods_cpg_"${sample_name%.bam}".75pM-60pC.log $bam ../methylation_cpggpc/$methyl_bed

# Removing GCGs from CpG pileups (strand-specific exclusion)
echo -e "\nRemoving GCGs from CpG pileups (strand-specific exclusion)..."
cd ../methylation_cpggpc
bedtools intersect -v -s -header -a $methyl_bed -b $gcg > ${methyl_bed%.bed}".withoutGCGs.bed"

# Combining strands and applying coverage threshold
echo -e "\nCombining strands and applying a coverage threshold of $coverage_threshold ..."
python $filterMethylBED_PoolStrands ${methyl_bed%.bed}".withoutGCGs.bed" CG $coverage_threshold

# Intersecting methylation pileups with ERV promoters
echo -e "\nIntersecting methylation pileups with ERV promoters..."
cpg_bedgraph=${sample_name%.bam}".CpG_methylation_Pileups.75pM-60pC.withoutGCGs.StrandsCombined.AtLeast"$coverage_threshold"Calls.bedgraph"
intersection_bed=${cpg_bedgraph%.bedgraph}".Intersected_with_ERV_promoters.bed"
bedtools intersect -wo -a $erv_promoters -b $cpg_bedgraph > $intersection_bed

# Averaging methylation values per ERV promoter
echo -e "\nAVERAGING CpG METHYLATION VALUES PER ERV PROMOTER..."
echo "Minimum number of analyzed CpGs per ERV: $min_number_sites"
sample_name="${sample_name%.ignoredH}" #trimming ".ignoredH" from sample name if present
sample_name="${sample_name%.filtered}" #trimming ".filtered" from sample name if present
output_name=$sample_name".CpGMethylationRates_AveragePerERVpromoter.AtLeast"$coverage_threshold"Calls.AtLeast"$min_number_sites"Site.txt"
python $averageValuesPerElement $intersection_bed 10 $min_number_sites $output_name
if [[ ! -s "$output_name" ]] || (( $(wc -l < "$output_name") <= 1 )); then
	echo -e "\nERROR: File of ERV methylation averages'$output_name' not found or has only header. Exiting..."
	exit 5
fi
echo -e "\tWrote file of average methylation per ERV promoter: $output_name"

echo -e "\n\n\n*** ANALYSIS COMPLETE ***"
exit 0
