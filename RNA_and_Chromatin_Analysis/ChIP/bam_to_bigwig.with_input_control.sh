#!/bin/bash -l
# original Author: dfridman
# Created Time: Thu Sep 11 2025
#
###############################################################################
# INPUTS: 
# $1  -> hg38 aligned ChIP BAM (uniquely aligned, PCR duplicates removed, indexed)
# $2  -> matched control BAM, processed the same way
# $3  -> Output file name prefix (.bw is appended)

#$ -cwd
#$ -j y
#$ -o job_outputs/
#$ -pe smp 4
#$ -R y
#$ -binding linear:4
#$ -l h_vmem=20G
#$ -l h_rt=72:59:00

reuse -q UGER
reuse -q Python-3.9
reuse -q GCC-5.2

source "$(dirname "$0")/config.sh"

reuse -q Anaconda3
source activate ${CONDA_ENV}

input_test_bam=$1
input_control_bam=$2
output_prefix=$3

# BAM has unique reads & PCR duplicates removed.
# log2(ChIP/control) with SES scaling; hg38 effective genome size.
# 25 bp bins; extend single-end reads to fragment length.
# Filter known artifacts; keep only MQ>=1 just in case.
# ***ADJUST EXTENDREADS BASED ON ESTIMATED FRAGMENT LENGTH*** 
# macs2 predictd -i bam -g hs --verbose 3
# KLF5 LoVo ExtendReads=277; TEAD4 HCT116 ExtendReads=105

bamCompare \
	-b1 ${input_test_bam} -b2 ${input_control_bam} \
	--operation log2 \
	--scaleFactorsMethod SES \
	--pseudocount 1 \
	--effectiveGenomeSize 2913022398 \
	--binSize 25 \
	--extendReads 277 \
	--blackListFileName ${HG38_BLACKLIST} \
	--minMappingQuality 1 \
	-o ${output_prefix}.bw

