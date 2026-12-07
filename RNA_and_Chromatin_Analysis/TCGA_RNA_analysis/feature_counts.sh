#!/bin/bash -l

###############################################################################
# Daniel Fridman
# 01-05-2024
# Description: Step 4a - Transcript Count Quantification (using featureCounts)
# Input files: 
#               - BAM file (after post-alignment filtering) OR Directory containing multiple BAM files
#               - SAF file (containing Features/Loci to quantify reads over)
# Input options:
#               -p (paired-end); default: single-end
#               -s INT (0/1/2) - non-stranded, forward-stranded, or reverse-stranded library; default: 0 (non-stranded)
#               --OUT Output File path/name.txt
# Files Produced:
#               - txt file of read count quantification
#               - featureCounts run summary file 
# Designed for use on the Broad Institute server
#      - NOTE: assumes featureCounts usage from subread 2.0.3 package
###############################################################################

#$ -cwd
#$ -j y
#$ -o job_outputs/
#$ -pe smp 4
#$ -R y
#$ -binding linear:4
#$ -l h_vmem=16G
#$ -l h_rt=48:59:00

# Sourced before argument parsing: config.sh also defines SAF and OUT, which the
# command-line values must override
source "$(dirname "$0")/config.sh"
featureCounts=${FEATURECOUNTS}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --SAF)
	    shift
	    SAF="$1"
	    shift
	    ;;
        --bam_dir)
	    shift
	    bam_dir="$1"
	    shift
	    ;;
	-p)
	    p=true
	    shift
	    ;;
	-s)
	    stranded=true
	    shift
	    s="$1"
	    shift
	    ;;
	--OUT)
	    shift
	    OUT="$1"
	    shift
            ;;
	*)
	    echo "Unknown option: $1"
	    exit 1
	    ;;
    esac
done

D=`date "+%Y%m%d"`																				
echo "*** Analysis Started ***"																		
echo "* Date: ${D}"

if [ "$p" = true ]; then
    echo "processing paired-end data..."
    if [ "$stranded" = true ]; then
        echo "processing stranded data... Strand: $s"
        "$featureCounts" -T 4 -p --countReadPairs -s $s -a ${SAF} -F SAF -o ${OUT} ${bam_dir}/*.bam 
    else
        echo "processing non-stranded data..."
	"$featureCounts" -T 4 -p --countReadPairs -a ${SAF} -F SAF -o ${OUT} ${bam_dir}/*.bam
    fi
else
    echo "processing single-end data..."
    if [ "$stranded" = true ]; then
        echo "processing stranded data... Strand: $s"
	"$featureCounts" -T 4 -s $s -a ${SAF} -F SAF -o ${OUT} ${bam_dir}/*.bam
    else
        echo "processing non-stranded data..."
	"$featureCounts" -T 4 -a ${SAF} -F SAF -o ${OUT} ${bam_dir}/*.bam
    fi
fi

