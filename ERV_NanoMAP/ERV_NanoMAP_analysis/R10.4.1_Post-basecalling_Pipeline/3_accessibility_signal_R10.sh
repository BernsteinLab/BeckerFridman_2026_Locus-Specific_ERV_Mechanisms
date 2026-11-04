#!/bin/bash -l
# 3_accessibility_signal_R10.sh analyzes NanoMAP data for continuous open runs of GpC methylation (accessibility)

# USAGE: 3_accessibility_signal_R10.sh -f [METHYLATION_BAM_FILE] -L [LOCI_BED_FILE] -G [Corrected_Genome_FASTA] -M [CGCCG_motif_BED] \
#			-B [BSgenome_NAME] > accessibility_signal_[FILE_PREFIX].log 2>&1

# Script obtains read-level CpG/GpC methylation calls within specified loci
# and then generates RData files to identify continuous open runs of GpC methylation (accessibility).
# User must provide the following preceded by the appropriate flag:
# 	A BAM file with methylation calls, eg output of modkit call-mods (-f)
# 	A 4-column BED file of loci (-L)
#	A genome FASTA file (-G), which can be customized for analyzed sample
#	A BED file of CGCCG motifs specifying the coordinate of the central cytosine, which is excluded (-M)
#	The name of the installed BSgenome library for the genome being analyzed (-B)

# Requires 16 parallel threads (for last R analysis step)

## qsub arguments
#$ -l h_vmem=8G
#$ -pe smp 16
#$ -binding linear:16
#$ -l h_rt=24:00:00
#$ -l os=RedHat7
#$ -cwd
#$ -r y
#$ -j y
#$ -o accessibility_signal.log
#$ -e accessibility_signal.error

# Number of parallel threads
NUM_THREADS="$(nproc)"
if [ "$NUM_THREADS" -lt 16 ]; then
	echo "ERROR: Script assumes at least 16 parallel threads"
	exit 1
fi

# Dotkits (RedHat7)
source /broad/software/scripts/useuse
reuse -q Python-3.9
reuse -q .r-3.6.0-bioconductor

# Infer pipeline directory
SCRIPT_DIR=$(readlink -f $(dirname "$0"))

# Additional software/paths
modkit="/seq/epiprod02/Justin/software/modkit_v0.3.1/dist/modkit"
excludeMotif="${SCRIPT_DIR}/scripts__accessibility_signal/excludeMotif.py"
convertCallsToBed="${SCRIPT_DIR}/scripts__accessibility_signal/readLevelMethylationCalls_toBED.py"
analysis="${SCRIPT_DIR}/scripts__accessibility_signal/r_analysis_forR10_CustomGenome.R"

# Parse inputs and store parmeters in appropriate variables
while [ $# -gt 0 ]
do
	case $1 in
		-f)
			shift
			calledBam=$1
			shift
			;;
		-L)
			shift
			loci=$(readlink -f $1)
			loci_name=`basename $1`
			loci_dir=`dirname $1`
			intervals=$loci_dir/intervals_${loci_name#loci_}
			shift
			;;
		-G)
			shift
			genome_fasta=$1
			shift
			;;
		-M)
			shift
			cgccg_motifs=$1
			shift
			;;
		-B)
			shift
			BSgenome=$1
			shift
			;;
		*)
			echo "ERROR: Unknown flag"
			exit 1
			;;
	esac
done

# Check working directory
if [ -d ./workspace/ ]; then
	cd ./workspace
fi

# Check for valid inputs
if [ ! -f "$calledBam" ]; then
	echo "ERROR: Missing BAM file with methylation calls"
	exit 2
fi

if [ ! -f "$loci" ]; then
	echo "ERROR: Missing loci BED file"
	exit 2
fi

if [ ! -f "$intervals" ]; then
	echo "ERROR: Missing 3-column BED file of loci/intervals: $intervals"
	exit 2
fi

if [ ! -f "$genome_fasta" ]; then
	echo "ERROR: Missing (custom) genome FASTA file"
	exit 2
fi

if [ ! -f "$cgccg_motifs" ]; then
	echo "ERROR: Missing BED file of CGCCG motifs"
	exit 2
fi

if [[ -z $BSgenome || ! -f "/seq/epiprod02/Justin/genomes/nanopore_corrected/R_objects/${BSgenome}.gcg_strands.rds" ]]; then
	echo "ERROR: Genome not specified or no corresponding GCG motif R object found:"
	echo "  /seq/epiprod02/Justin/genomes/nanopore_corrected/R_objects/${BSgenome}.gcg_strands.rds"
	exit 2
fi

# Extract sample name prefix from BAM file
PREFIX=`basename ${calledBam%.bam}`
PREFIX="${PREFIX//.ModificationCalls/}"
PREFIX="${PREFIX//.ignoredH/}"
PREFIX="${PREFIX//.75pM-60pC/}"
PREFIX="${PREFIX%.filtered}"

D=`date "+%Y%m%d"`
echo "*** Analysis Started for Sample: $PREFIX ***"
echo "* Date: ${D} *"

# Extracting read-level methylation calls within covered loci
echo -e "\nExtracting CpG methylation calls within covered loci..."
echo -e "Running command:\n\
	[$modkit extract --threads 8 --motif CG 0 --reference $genome_fasta --include-bed $intervals --no-filtering --suppress-progress --log-filepath extractCalledMods_cpg_${PREFIX}_inCoveredERVDomains.log $calledBam ${PREFIX}_cpg_methylation_reads_in_loci.tsv]"
$modkit extract --threads 8 --motif CG 0 --reference $genome_fasta --include-bed $intervals --no-filtering --suppress-progress --log-filepath extractCalledMods_cpg_${PREFIX}_inCoveredERVDomains.log $calledBam ${PREFIX}_cpg_methylation_reads_in_loci.tsv

echo -e "\nExtracting GpC methylation calls within covered loci..."
echo -e "Running command:\n\
	[$modkit extract --threads 8 --motif GC 1 --reference $genome_fasta --include-bed $intervals --no-filtering --suppress-progress --log-filepath extractCalledMods_gpc_${PREFIX}_inCoveredERVDomains.log $calledBam ${PREFIX}_gpc_methylation_reads_in_loci.tsv]"
$modkit extract --threads 8 --motif GC 1 --reference $genome_fasta --include-bed $intervals --no-filtering --suppress-progress --log-filepath extractCalledMods_gpc_${PREFIX}_inCoveredERVDomains.log $calledBam ${PREFIX}_gpc_methylation_reads_in_loci.tsv

# Removing GpC methylation calls that fall in CGCCG motifs
echo -e "\nRemoving GpC methylation calls that fall in CGCCG motifs..."
echo -e "Running command:\n\
	[python $excludeMotif ${PREFIX}_gpc_methylation_reads_in_loci.tsv $cgccg_motifs ${PREFIX}_gpc_methylation_reads_in_loci.ExcludedCGCCGs.tsv]"
python $excludeMotif ${PREFIX}_gpc_methylation_reads_in_loci.tsv $cgccg_motifs ${PREFIX}_gpc_methylation_reads_in_loci.ExcludedCGCCGs.tsv
rm ${PREFIX}_gpc_methylation_reads_in_loci.tsv

# Converting read-level methylation TSV files to BED format
echo -e "\nConverting read-level CpG methylation calls to BED format..."
echo -e "Running command:\n\
	[python $convertCallsToBed ${PREFIX}_cpg_methylation_reads_in_loci.tsv CpG $PREFIX]"
python $convertCallsToBed ${PREFIX}_cpg_methylation_reads_in_loci.tsv CpG $PREFIX

echo -e "\nConverting read-level GpC methylation calls to BED format..."
echo -e "Running command:\n\
	[$convertCallsToBed ${PREFIX}_gpc_methylation_reads_in_loci.ExcludedCGCCGs.tsv GpC $PREFIX]"
python $convertCallsToBed ${PREFIX}_gpc_methylation_reads_in_loci.ExcludedCGCCGs.tsv GpC $PREFIX

# Sorting methylation BED files
echo -e "\nSorting CpG methylation BED file..."
sort --parallel=8 -k1,1 -k2,2n -k4,4 ${PREFIX}_cpg_methylation_reads.bed > ${PREFIX}_cpg_methylation_reads.sorted.bed
echo "Sorting GpC methylation BED file..."
sort --parallel=8 -k1,1 -k2,2n -k4,4 ${PREFIX}_gpc_methylation_reads.bed > ${PREFIX}_gpc_methylation_reads.sorted.bed
echo "Deleting unsorted methylation BED files..."
rm -f ${PREFIX}_cpg_methylation_reads.bed ${PREFIX}_gpc_methylation_reads.bed
mv ${PREFIX}_cpg_methylation_reads.sorted.bed ${PREFIX}_cpg_methylation_reads.bed
mv ${PREFIX}_gpc_methylation_reads.sorted.bed ${PREFIX}_gpc_methylation_reads.bed

# MAIN STEP: R analysis to call continuous stretches of GpC methylation (accessibility open runs)
echo -e "\n\nMAIN STEP: Running R_analysis script to calculate accessibility open runs..."
mkdir -p rdata
echo -e "Running command:\n\
	[Rscript $analysis $loci ${PREFIX}_cpg_methylation_reads.bed ${PREFIX}_gpc_methylation_reads.bed $BSgenome]"
Rscript $analysis $loci ${PREFIX}_cpg_methylation_reads.bed ${PREFIX}_gpc_methylation_reads.bed $BSgenome

echo -e "\n*** Analysis Finished ***"
