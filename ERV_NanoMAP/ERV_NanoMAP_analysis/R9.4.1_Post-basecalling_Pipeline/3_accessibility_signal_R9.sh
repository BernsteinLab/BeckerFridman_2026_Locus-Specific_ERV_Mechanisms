#!/bin/bash
# 3_accessibility_signal_R9.sh analyzes NanoMAP data for continuous open runs of GpC methylation (accessibility)
# by Kevin Dong (core R_analysis algorithm same as Battaglia et al, 2022); minor modifications by Justin Becker

# USAGE: 3_accessibility_signal_R9.sh -n [FILE_PREFIX] -L [LOCI_BED_FILE] > accessibility_signal_[FILE_PREFIX].log 2>&1

# Script obtains read-level CpG/GpC methylation calls within specified loci
# and then generates RData files to identify continuous open runs of GpC methylation (accessibility).
# User must provide the following preceded by the appropriate flag:
# 	A prefix for file names (-n)
# 	A 4-column BED file of loci (-L)

# Assumes the following methylation call TSV files exist from 1_primary_analysis.sh:
#	[PREFIX]_cpg_methylation_calls.tsv
#	[PREFIX]_cpg_methylation_calls.tsv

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
reuse -q .r-3.6.0-bioconductor

# Infer pipeline directory
SCRIPT_DIR=$(readlink -f $(dirname "$0"))

# Additional software/paths
filter_meth_calls="${SCRIPT_DIR}/scripts/filter_calls.R"
analysis="${SCRIPT_DIR}/scripts/r_analysis.R"
np_frequency_cpg="${SCRIPT_DIR}/scripts/calculate_methylation_frequency_cpg_reads.py"
np_frequency_gpc="${SCRIPT_DIR}/scripts/calculate_methylation_frequency_gpc_reads.py"

# Parse inputs and store parmeters in appropriate variables
while [ $# -gt 0 ]
do
	case $1 in
		-n)
			shift
			PREFIX=$1
			shift
			;;
		-L)
			shift
			loci=$(readlink -f $1)
			shift
			;;
		*)
			echo "ERROR: Unknown flag"
			exit 1
			;;
	esac
done

if [ -z $PREFIX ]; then
	echo "ERROR: Filename prefix must be provided with -n flag"
	exit 1
fi

# Check working directory
if [ -d ./workspace/ ]; then
	cd ./workspace
fi

# Check for valid inputs
if [ ! -f "$loci" ]; then
	echo "ERROR: Missing loci BED file"
	exit 2
elif [ ! -f ${PREFIX}_cpg_methylation_calls.tsv -o ! -f ${PREFIX}_gpc_methylation_calls.tsv ]; then
	echo "ERROR: Methylation calls .tsv files for CpG and GpC"
	exit 2
fi

D=`date "+%Y%m%d"`
echo "*** Analysis Started ***"
echo "* Date: ${D} *"

echo "Filtering methylation calls for loci..."
echo -e "Running command:\n\
	[Rscript $filter_meth_calls $loci ${PREFIX}_cpg_methylation_calls.tsv ${PREFIX}_cpg_methylation_calls_in_loci.tsv]"
Rscript $filter_meth_calls $loci ${PREFIX}_cpg_methylation_calls.tsv ${PREFIX}_cpg_methylation_calls_in_loci.tsv
echo -e "Running command:\n\
	[Rscript $filter_meth_calls $loci ${PREFIX}_gpc_methylation_calls.tsv ${PREFIX}_gpc_methylation_calls_in_loci.tsv]"
Rscript $filter_meth_calls $loci ${PREFIX}_gpc_methylation_calls.tsv ${PREFIX}_gpc_methylation_calls_in_loci.tsv

echo "Generating read-level methylation BEDs..."
echo -e "Running command:\n\
	[$np_frequency_cpg -s -i ${PREFIX}_cpg_methylation_calls_in_loci.tsv > ${PREFIX}_cpg_methylation_reads.bed]"
$np_frequency_cpg -s -i ${PREFIX}_cpg_methylation_calls_in_loci.tsv > \
	${PREFIX}_cpg_methylation_reads.bed
echo -e "Running command:\n\
	[$np_frequency_gpc -s -i ${PREFIX}_gpc_methylation_calls_in_loci.tsv > ${PREFIX}_gpc_methylation_reads.bed]"
$np_frequency_gpc -s -i ${PREFIX}_gpc_methylation_calls_in_loci.tsv > \
	${PREFIX}_gpc_methylation_reads.bed

echo "Running R_analysis script to calculate accessibility open runs..."
mkdir -p rdata
echo -e "Running command:\n\
	[Rscript $analysis $loci ${PREFIX}_cpg_methylation_reads.bed ${PREFIX}_gpc_methylation_reads.bed]"
Rscript $analysis $loci ${PREFIX}_cpg_methylation_reads.bed ${PREFIX}_gpc_methylation_reads.bed

echo "*** Analysis Finished ***"
