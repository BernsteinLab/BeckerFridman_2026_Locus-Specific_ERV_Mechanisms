#!/bin/bash -l
# by Justin Becker
# Analysis and Visualization of CpG methylation for R10.4.1 Nanopore (NanoMAP) sequencing data
# Computes CpG methylation pileups, averages over ERV promoters, and makes tracks with and without smoothing
##########################################################################################
# USAGE: 5_cpg_methylation_analysis_and_visualization.sh [BAM with 5mC probabilities] [Coverage_threshold] [(Custom) Genome FASTA] [BED of GCG motifs] [BSgenome_NAME]

# Input requirements:
#	1) BAM file (eg, Dorado output) aligned to hg38 and containing 5mC methylation probabilities
#	   NOTE: Assumes 5mC as the only modification (eg, after "ignore h" step for conversion of 5hmC calls)
#	2) Coverage threshold = minimum number of methylation calls per CpG, to include in downstream analysis (eg, 5)
#	3) Genome FASTA file (hg38 or corrected for SNVs, but with same lengths/coordinates as hg38) which has a .fai index
#	4) BED file indicating GCG motifs (gives coordinate and strand of the middle cytosine) for that genome
#	5) The name of the installed BSgenome library for the genome being analyzed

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
reuse -q .r-3.6.0-bioconductor
reuse -q .igvtools-2.4.16

# Software paths
modkit="/seq/epiprod02/Justin/software/modkit_v0.3.1/dist/modkit"
THIS_SCRIPT_DIR=$(readlink -f $(dirname "$0"))
script_directory=$THIS_SCRIPT_DIR/scripts__methylation
filterMethylBED_PoolStrands=$script_directory/filterMethylBED_PoolStrands_MinCoverage.py
averageValuesPerElement=$script_directory/averageValuesPerElement.py
makeTiledTracks=$script_directory/make_tiled_methylation_tracks_customGenome.R

# Element annotations
annotation_directory=$THIS_SCRIPT_DIR/annotations
erv_promoters=$annotation_directory/First500bp_of_ERV_Proviruses.AllTypes.StitchedTogetherWithAdjacentLTRs.RepeatMasker.hg38.OnlyMainChromosomes.SimplifiedNames.V2annotations.sorted.bed

# parameters
coverage_threshold="8"  #minimum number of called reads for a CpG to be analyzed
min_number_sites="1"  #minimum number of CpG sites per ERV promoter to include in analysis
smoothing_window="100" #window for smoothing of methylation bedgraph

# Check for valid inputs
EXPECTED_ARGS=5
if [ $# -ne $EXPECTED_ARGS ]; then
	echo "Usage: $0 [EXPERIMENT].ignoredH.bam [Coverage_threshold] [custom_genome.fasta] [GCG_motifs.bed] [BSgenome_NAME]"
	exit 1
fi
bam=$1
coverage_threshold=$2
ref=$3
gcg=$4
BSgenome=$5
if [[ ! -r "$bam" ]]; then
	echo -e "\nERROR! Cannot find input BAM file: $bam"
	exit 2
fi
if [[ ! -r "$ref" ]] || [[ ! -s "$ref".fai ]]; then
	echo -e "\nERROR! Cannot find reference genome FASTA or its index: $ref"
	exit 3
fi
if [[ ! -r "$gcg" ]]; then
	echo -e "\nERROR! Cannot find BED file of GCG motifs: $gcg"
	exit 4
fi

# Parsing sample name from input BAM file
sample_name=`basename ${bam%.bam}`
sample_name=${sample_name%.ignoredH} #trimming ".ignoredH" from sample name if present
sample_name=${sample_name%.filtered} #trimming ".filtered" from sample name if present


### START ANALYSIS
D=`date "+%Y%m%d"`
echo "*** ANALYSIS OF CpG METHYLATION: $sample_name ***"
echo "* Date: ${D} *"
echo "Input file: $(realpath "$bam")"

# Computing CpG methylation pileups
echo -e "\nCOMPUTING METHYLATION PILEUPS PER CpG USING MODKIT..."
mkdir -p ../methylation_cpggpc
methyl_bed=$sample_name".CpG_methylation_Pileups.StrandSpecific.75pM-60pC.bed"
$modkit pileup --threads 4 --motif CG 0 --reference $ref --filter-threshold C:0.60 --mod-threshold m:0.75 --with-header --suppress-progress --log-filepath ../methylation_cpggpc/pileupMods_cpg_"$sample_name".75pM-60pC.log $bam ../methylation_cpggpc/$methyl_bed

# Removing GCGs from CpG pileups (strand-specific exclusion)
echo -e "\nREMOVING GCGs FROM CpG PILEUPS (STRAND-SPECIFIC EXCLUSION)..."
cd ../methylation_cpggpc
bedtools intersect -v -s -header -a $methyl_bed -b $gcg > ${methyl_bed%.bed}".withoutGCGs.bed"

# Combining strands and applying coverage threshold
echo -e "\nCOMBINING STRANDS AND APPLYING A COVERAGE TRESHOLD OF $coverage_threshold ..."
python $filterMethylBED_PoolStrands ${methyl_bed%.bed}".withoutGCGs.bed" CG $coverage_threshold
cpg_bedgraph=$sample_name".CpG_methylation_Pileups.75pM-60pC.withoutGCGs.StrandsCombined.AtLeast"$coverage_threshold"Calls.bedgraph" #output filename
if [ ! -s $cpg_bedgraph ]; then
	echo -e "\nERROR running script $filterMethylBED_PoolStrands"
	echo "Strand-combined methylation bedgraph '$cpg_bedgraph' not found or empty. Exiting..."
	exit 5
fi

# Intersecting methylation pileups with ERV promoters
echo -e "\nINTERSECTING METHYLATION PILEUPS WITH ERV PROMOTERS..."
intersection_bed=${cpg_bedgraph%.bedgraph}".Intersected_with_ERV_promoters.bed"
bedtools intersect -wo -a $erv_promoters -b $cpg_bedgraph > $intersection_bed

# Averaging methylation values per ERV promoter
echo -e "\nAVERAGING CpG METHYLATION VALUES PER ERV PROMOTER..."
echo "Minimum number of analyzed CpGs per ERV: $min_number_sites"
output_name=$sample_name".CpGMethylationRates_AveragePerERVpromoter.AtLeast"$coverage_threshold"Calls.AtLeast"$min_number_sites"Site.txt"
python $averageValuesPerElement $intersection_bed 10 $min_number_sites $output_name
if [[ ! -s "$output_name" ]] || (( $(wc -l < "$output_name") <= 1 )); then
	echo -e "\nERROR: File of ERV methylation averages'$output_name' not found or has only header. Exiting..."
	exit 6
fi
echo -e "\tWrote file of average methylation per ERV promoter: $output_name"

# For visualization, extending methylation intervals to 'tiles' and smoothing
echo -e "\n\nFOR VISUALIZATION: EXTENDING WIDTH OF CpGs TO 'TILES' AND SMOOTHING..."
Rscript $makeTiledTracks $cpg_bedgraph CG avgSmooth $smoothing_window $BSgenome

# Converting bedgraphs to TDFs
echo -e "\nMAKING TDF TRACKS..."
makeTDF () {
	local filename=$1
	local igv=${filename%.bedgraph}.igv
	local tdf=${igv%.igv}.tdf
	echo -e 'Chromosome\tStart\tEnd\tFeature\tMethylation' > $igv
	awk -F'\t' -v OFS='\t' '$2 ~ /^[0-9]+$/ && $3 ~ /^[0-9]+$/ {print $1, $2, $3, ".", $4}' $filename >> $igv
	igvtools toTDF $igv $tdf $ref && rm $igv
	if [ -s $tdf ]; then
	echo "Successfully made track: $tdf"
	fi
}
makeTDF $cpg_bedgraph #note function will skip header
makeTDF ${cpg_bedgraph%.bedgraph}_tiled.bedgraph
makeTDF ${cpg_bedgraph%.bedgraph}_smooth.bedgraph

echo -e "\n\n*** ANALYSIS COMPLETE ***"
exit 0
