#!/bin/bash -l
# by Justin Becker
# Computes average accessibility (open run) signal over ERV promoters and converts to z-scores
###############################################################################
# USAGE: 4_compute_ERV_promoter_accessibility.sh [BigWig file(s) of accessibility signal / open runs without smoothing]

# Requirements for input BigWig file(s):
#	- "_open_runs.bw" files (unsmoothened) produced by 3_accessibility_signal.sh script

## qsub arguments
#$ -l h_vmem=20G
#$ -l h_rt=06:00:00
#$ -l os=RedHat7
#$ -cwd
#$ -r y
#$ -j y
#$ -o compute_ERV_promoter_accessibility.log
#$ -e compute_ERV_promoter_accessibility.error

# Dotkits
reuse -q UGER
reuse -q Python-3.6
reuse -q BEDTools

# Software paths
bigWigToWig=/seq/epiprod02/Justin/software/bin/bigWigToWig
THIS_SCRIPT_DIR=$(readlink -f $(dirname "$0"))
script_directory=$THIS_SCRIPT_DIR/scripts__analyze_accessibility
simplifyWig=$script_directory/simplifyWig.py
mergeScript=$script_directory/poolNearbySites_v2.py
pruneBED=$script_directory/pruneBED.py
filterRegions=$script_directory/filterRegions_basedOnSumScore.py
averageSignal=$script_directory/averageOpenRunSignal_andCoverage.py
calculateZscores=$script_directory/calculateAccessibilityZscores.py

# Element annotations
annotation_directory=$THIS_SCRIPT_DIR/annotations
erv_promoters=$annotation_directory/First500bp_of_ERV_Proviruses.AllTypes.StitchedTogetherWithAdjacentLTRs.RepeatMasker.hg38.OnlyMainChromosomes.SimplifiedNames.V2annotations.sorted.bed
erv_bed=$annotation_directory/ERV_Proviruses.AllTypes.StitchedTogetherWithAdjacentLTRs.RepeatMasker.hg38.OnlyMainChromosomes.SimplifiedNames.V2annotations.sorted.bed
fivePrimeLTRs=$annotation_directory/5pLTRs_of_ERVProviruses.With5pLTRtype.hg38.OnlyMainChromosomes.SimplifiedNames.V2annotations.sorted.bed

# Check for valid inputs
sampleCount=0
for file in "$@"; do
	if [ ! "${file:(-13)}" = "_open_runs.bw" ]; then
		echo "ERROR: input file(s) must be BigWig files ending in '_open_runs.bw'"
		exit 1
	elif [ ! -f $file ]; then
		echo "ERROR: Unable to open BigWig file $file"
		exit 1
	fi
	((sampleCount++))
done
filenames=`basename -a $@`
for bigwig in $filenames; do
	sample=${bigwig%_open_runs.bw}
	coverage_bedgraph=${sample}.filtered.sorted.bgr
	if [ ! -f $coverage_bedgraph -a ! -f ../coverage/$coverage_bedgraph ]; then
		echo "ERROR: Unable to find coverage bedgraph file $coverage_bedgraph"
		exit 1
	fi
done
	


D=`date "+%Y%m%d"`

echo "*** Analysis Started ***"
echo "* Date: ${D} *"
echo -e "\nAnalyzed files:"
for file in "$@"; do
	echo "$file"
done

# Converting BigWig to Wig (keeping fixed bin size)
echo -e "\nConverting BigWig to Wig..."
for bigwig in "$@"; do
	wig=`basename ${bigwig%.bw}.wig`
	$bigWigToWig $bigwig $wig
done
echo "Removing genome-section header lines..."
for bigwig in $filenames; do
	python $simplifyWig ${bigwig%.bw}.wig
	rm ${bigwig%.bw}.wig
done

# Determine regions in which accessibility was computed (per sample basis)
echo -e "\nDetermining 'analyzedDomains' in which accessibility was computed..."
for bigwig in $filenames; do
	name=${bigwig%.bw}
	if [ "$sampleCount" -gt 1 ]; then
		echo $name
	fi
	wig=${name}.JustBins.wig
	python $mergeScript $wig 0 -o analyzedDomains_${name}.bed
done

# Removing data at the edges (50 bp) of each analyzed domain
echo -e "\nPruning 50 bp from the edges of the 'analyzedDomains'..."
for bigwig in $filenames; do
	name=${bigwig%.bw}
	if [ "$sampleCount" -gt 1 ]; then
		echo $name
	fi
	python $pruneBED analyzedDomains_${name}.bed 50
done
echo -e "\nFiltering the accessibility data to bins inside of 'pruned' domains..."
for bigwig in $filenames; do
	name=${bigwig%.bw}
	wig=${name}.JustBins.wig
	domains=analyzedDomains_${name}.Pruned50bp.bed
	bedtools intersect -u -f 0.80 -a $wig -b $domains > ${wig%.wig}.Pruned50bp.wig
done

# Identifying which ERV promoters (500 bp) have at least 70% (350 bp) covered by pruned analyzed domains
echo -e "\nIntersecting ERV promoters (first 500 bp) with pruned analyzed domains..."
for bigwig in $filenames; do
	name=${bigwig%.bw}
	domains=analyzedDomains_${name}.Pruned50bp.bed
	overlap_file=ERVproviruses_First500bp_OverlappingAnalyzedDomains_${name}.Pruned50bp.bed
	bedtools intersect -wo -a $erv_promoters -b $domains > $overlap_file
done
echo -e "\nIdentifying ERV promoters with at least 350 bp of pruned accessibility data:"
for bigwig in $filenames; do
	name=${bigwig%.bw}
	overlap_file=ERVproviruses_First500bp_OverlappingAnalyzedDomains_${name}.Pruned50bp.bed
	python $filterRegions $erv_promoters $overlap_file -1 350
	wc -l ${overlap_file//_Overlapping/_AtLeast350bpOverlapping}
	rm $overlap_file
done

# Intersecting accessibility signal bins with covered ERV promoters
echo -e "\nIntersecting accessibility data with ERV promoters covered per experiment..."
for bigwig in $filenames; do
	name=${bigwig%.bw}
	ervs=ERVproviruses_First500bp_AtLeast350bpOverlappingAnalyzedDomains_${name}.Pruned50bp.bed
	wig=${name}.JustBins.Pruned50bp.wig
	bedtools intersect -wo -F 0.50 -a $ervs -b $wig > ${name%_open_runs}_OpenRunSignalBins_Overlapping_ERVProvirusesFirst500bp_AtLeast350bpCovered.bed
done

# Defining the regions within covered ERV promoters that were analyzed (between 350 and 500 bp in total)
echo -e "\nDefining the regions within covered ERV promoters that were anlalyzed per experiment experiment..."
for bigwig in $filenames; do
	name=${bigwig%.bw}
	ervs=ERVproviruses_First500bp_AtLeast350bpOverlappingAnalyzedDomains_${name}.Pruned50bp.bed
	domains=analyzedDomains_${name}.Pruned50bp.bed
	bedtools intersect -a $ervs -b $domains > ${name%_open_runs}_OverlapOf_ERVProvirusesFirst500bp_withAnalyzedDomainsPruned50bp_OnlyERVProvirusesWithAtLeast350bpCoverage.bed
done

# Intersecting the Filtered Read Coverage with the covered ERV promoters
echo -e "\nIntersecting the filtered read coverage with ERV promoters covered per experiment..."
for bigwig in $filenames; do
	sample=${bigwig%_open_runs.bw}
	analyzedERVpromoters=${sample}_OverlapOf_ERVProvirusesFirst500bp_withAnalyzedDomainsPruned50bp_OnlyERVProvirusesWithAtLeast350bpCoverage.bed
	coverage_bedgraph=${sample}.filtered.sorted.bgr
	if [ ! -f $coverage_bedgraph ]; then
		coverage_bedgraph=../coverage/$coverage_bedgraph
	fi
	if [ "$sampleCount" -gt 1 ]; then
		echo $sample
	fi
	echo "  Coverage bedgraph file: $coverage_bedgraph"
	echo -e "Running command:\n\
	  [bedtools intersect -wo -a $analyzedERVpromoters -b $coverage_bedgraph > ${sample}_OverlapOf_AnalyzedPortionOfERVProvirusFirst500bp_withFilteredReadCoverage.bed]"
	bedtools intersect -wo -a $analyzedERVpromoters -b $coverage_bedgraph > ${sample}_OverlapOf_AnalyzedPortionOfERVProvirusFirst500bp_withFilteredReadCoverage.bed
	if [ "$sampleCount" -gt 1 ]; then
		echo ""
	fi
done

# Average the Accessibility/Open-Run Signals and Read Coverage per ERV promoter
echo -e "\nAverage the Accessibility Signal and Read Coverage per ERV promoter..."
for bigwig in $filenames; do
	name=${bigwig%.bw}
	sample=${name%_open_runs}
	ervs=ERVproviruses_First500bp_AtLeast350bpOverlappingAnalyzedDomains_${name}.Pruned50bp.bed
	open_run_signals=${sample}_OpenRunSignalBins_Overlapping_ERVProvirusesFirst500bp_AtLeast350bpCovered.bed
	coverage=${sample}_OverlapOf_AnalyzedPortionOfERVProvirusFirst500bp_withFilteredReadCoverage.bed
	python $averageSignal $ervs $open_run_signals $coverage $sample
	echo "Wrote file: AverageOpenRunSignal_PerERVProvirusFirst500bp_${sample}.bed"
done

# Calculating Accessibility Z-scores and Merging samples (if more than 1) into a single table
if [ "$sampleCount" -gt 1 ]; then
	echo -e "\nMERGING SAMPLES AND CALCULATING ACCESSIBILITY Z-SCORES..."
else
	echo -e "\nCALCULATING ACCESSIBILITY Z-SCORES..."
fi
sample_tables=""
for bigwig in $filenames; do
	sample=${bigwig%_open_runs.bw}
	sample_tables="$sample_tables AverageOpenRunSignal_PerERVProvirusFirst500bp_${sample}.bed"
done
sample_tables=$(echo $sample_tables) # removes leading whitespace
python $calculateZscores $erv_bed $fivePrimeLTRs $sample_tables

echo -e "\n*** ANALYSIS COMPLETE ***"
exit 0
