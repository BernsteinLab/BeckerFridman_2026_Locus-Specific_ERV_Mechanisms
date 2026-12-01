#!/bin/bash -l
# original Author: dfridman
# Created Time: Fri Sep 12 2025
#
###############################################################################
# INPUTS: 
# $1 -> Input Matrix
# $2 -> Output file prefix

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

input_matrix=$1
output_prefix=$2

plotProfile -m ${input_matrix} \
	--plotType se \
	--averageType mean \
	--legendLocation upper-right \
	--plotFileFormat pdf \
	--dpi 300 \
	--plotTitle '' \
	--regionsLabel "" "" \
	--colors "#7030A0" "#999999" \
	-o ${output_prefix}_metaprofile.pdf \
	--outFileNameData ${output_prefix}_metaprofile.tsv
