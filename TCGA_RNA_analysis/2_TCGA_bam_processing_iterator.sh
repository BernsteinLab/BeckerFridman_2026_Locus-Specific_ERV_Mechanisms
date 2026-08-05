#!/bin/bash

source "$(dirname "$0")/config.sh"

mkdir ${OUT_DIRECTORY}/processed_bam_files/

# Iterate through subdirectories
for subdirectory in "${PARENT_DIRECTORY}"/*; do
    if [ -d "$subdirectory" ]; then
        # Skip the new directory
        if [ "$subdirectory" == "${PARENT_DIRECTORY}/processed_bam_files" ]; then
	    continue
	fi
        echo "Processing files in $subdirectory"
	# Change to the subdirectory
        cd "$subdirectory"
	
	# Run the BAM processing script on each BAM file
	for bam_file in *.bam; do
	    if [ -f "$bam_file" ]; then
	        echo "Submitting job for $bam_file"
	        qsub "${BAM_PROCESSING_SCRIPT}" "${subdirectory}/${bam_file}" "${FILTER_TYPE}" "${OUT_DIRECTORY}"
	    fi
	done
															            
        # Move back to the parent directory
	cd "${PARENT_DIRECTORY}"
    fi
done

echo "BAM processing jobs submitted for all subdirectories."
