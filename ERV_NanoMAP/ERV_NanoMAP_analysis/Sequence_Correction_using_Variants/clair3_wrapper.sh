#!/bin/bash -l
# clair3_wrapper.sh implements Clair3 to call non-reference variants in a Nanopore sequencing BAM file

# USAGE: clair3_wrapper.sh [ONT BAM file] [Clair3 model] [Sample name] [Minimum coverage threshold] [Optional: Loci BED]

# Requires at least 8 parallel threads

## qsub arguments
#$ -l h_vmem=40G
#$ -pe smp 8
#$ -binding linear:8
#$ -l h_rt=168:00:00
#$ -l os=RedHat7
#$ -cwd
#$ -r y
#$ -j y
#$ -o clair3_wrapper.log
#$ -e clair3_wrapper.error

# Check expected number of command-line arguments
if [ $# -ne 4 -a $# -ne 5 ]; then
	echo "Usage: $0 [ONT BAM file] [Clair3 model] [Sample name] [Minimum coverage threshold] [Optional: Loci BED]"
	exit 1
fi

# Check number of parallel threads
NUM_THREADS="$(nproc)"
if [ "$NUM_THREADS" -lt 8 ]; then
	echo "ERROR: Script assumes at least 8 parallel threads"
	exit 2
fi

# Environment and Dotkits
conda activate clair3
reuse -q Samtools

# File paths
ref="/seq/epiprod02/kdong/SofiaSandbox/NanoNOMe/hg38.chrXYM.fa"
model_dir="/seq/epiprod02/Justin/software/clair3_models"
output="$PWD"

# Parse command line arguments
bam=$(readlink -f "$1")
model="$model_dir"/"$2"
name="$3"
min_coverage="$4"
loci="$5"

# Main command (without and with loci specified)
if [ -z $loci ]; then
	run_clair3.sh --sample_name=$name --bam_fn=$bam --ref_fn=$ref --threads=8 --platform="ont" --model_path=$model --min_coverage=$min_coverage --fast_mode --output=$output
else
	loci=$(readlink -f "$loci")
	run_clair3.sh --sample_name=$name --bam_fn=$bam --bed_fn=$loci --ref_fn=$ref --threads=8 --platform="ont" --model_path=$model --min_coverage=$min_coverage --fast_mode --output=$output
fi

echo -e "\n*** Analysis Finished ***"
exit 0
