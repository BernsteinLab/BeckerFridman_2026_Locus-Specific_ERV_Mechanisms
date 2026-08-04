#!/bin/bash -l

###############################################################################
# Daniel Fridman
# 01-05-2024
# Description: Transcript Count Quantification (using featureCounts)
# Input files: 
#               - BAM file (after post-alignment filtering) OR Directory containing multiple BAM files
#               - SAF file (containing Features/Loci to quantify reads over)
# Input options:
#               -p (paired-end); default: single-end
#               -s INT (0/1/2) - non-stranded, forward-stranded, or reverse-stranded library; default: 0 (non-stranded)
#               -L (long-read data); default: short-read
#               --5_prime_overlap (long-read only) assign read position to 5' end (--read2pos 5); default: off
#               --suffix FILE_SUFFIX file suffix to glob in bam_dir (e.g. .cram); default: .bam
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

# Required dotkits and software paths
featureCounts=/seq/epiprod02/Justin/software/subread-2.0.3-Linux-x86_64/bin/featureCounts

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
	-L)
	    long_read=true
	    shift
	    ;;
	--5_prime_overlap)
	    five_prime_overlap=true
	    shift
	    ;;
	-s)
	    stranded=true
	    shift
	    s="$1"
	    shift
	    ;;
	--suffix)
	    shift
	    suffix="$1"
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

suffix="${suffix:-.bam}"

D=`date "+%Y%m%d"`																				
echo "*** Analysis Started ***"																		
echo "* Date: ${D}"

read2pos_flag=""
if [ "$five_prime_overlap" = true ]; then
    read2pos_flag="--read2pos 5"
fi

if [ "$long_read" = true ]; then
    echo "processing long-read data..."
    if [ "$five_prime_overlap" = true ]; then
        echo "5' overlap mode: assigning read position to 5' end (--read2pos 5)..."
    fi
    if [ "$stranded" = true ]; then
        echo "processing stranded data... Strand: $s"
        "$featureCounts" -T 4 -L -s $s $read2pos_flag -O -a ${SAF} -F SAF -o ${OUT} ${bam_dir}/*${suffix}
    else
        echo "processing non-stranded data..."
        "$featureCounts" -T 4 -L $read2pos_flag -O -a ${SAF} -F SAF -o ${OUT} ${bam_dir}/*${suffix}
    fi
elif [ "$p" = true ]; then
    echo "processing paired-end data..."
    if [ "$stranded" = true ]; then
        echo "processing stranded data... Strand: $s"
        "$featureCounts" -T 4 -p --countReadPairs -s $s -a ${SAF} -F SAF -o ${OUT} ${bam_dir}/*${suffix}
    else
        echo "processing non-stranded data..."
	"$featureCounts" -T 4 -p --countReadPairs -a ${SAF} -F SAF -o ${OUT} ${bam_dir}/*${suffix}
    fi
else
    echo "processing single-end data..."
    if [ "$stranded" = true ]; then
        echo "processing stranded data... Strand: $s"
	"$featureCounts" -T 4 -s $s -a ${SAF} -F SAF -o ${OUT} ${bam_dir}/*${suffix}
    else
        echo "processing non-stranded data..."
	"$featureCounts" -T 4 -a ${SAF} -F SAF -o ${OUT} ${bam_dir}/*${suffix}
    fi
fi

