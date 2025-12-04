#!/bin/bash

# Set the path to the directory containing subdirectories
# parent_directory="/seq/epiprod02/dfridman/Bernstein_lab/public_datasets/TCGA/Controlled_Access/TCGA_COAD/temp"
# parent_directory="/seq/epiprod02/dfridman/Bernstein_lab/public_datasets/TCGA/Controlled_Access/TCGA_COAD/solid_tissue_normal/bam" 
# parent_directory="/seq/epiprod02/dfridman/Bernstein_lab/public_datasets/TCGA/Controlled_Access/TCGA_COAD/primary_tumor/bam/primary_tumor_w_matched_normal"
# parent_directory="/seq/epiprod02/dfridman/Bernstein_lab/public_datasets/TCGA/Controlled_Access/TCGA_COAD/primary_tumor/bam/primary_tumor_all"
# parent_directory="/broad/hptmp/dfridman/TCGA/KIRC/bam/tumor"
parent_directory="/broad/hptmp/dfridman/TCGA/PRAD/RNA_seq/bam"
out_directory="/seq/epiprod02/dfridman/Bernstein_lab/public_datasets/TCGA/Controlled_Access/TCGA_PRAD/primary_tumor/bam/"

# Set the path to the BAM processing script
bam_processing_script="/seq/epiprod02/dfridman/Bernstein_lab/scripts/TCGA_analysis_pipeline/TCGA_post_alignment_processing.sh"

# Filter for unique reads only
filter_type="unique"

mkdir ${out_directory}/processed_bam_files/

# Iterate through subdirectories
for subdirectory in "$parent_directory"/*; do
    if [ -d "$subdirectory" ]; then
        # Skip the new directory
        if [ "$subdirectory" == "${parent_directory}/processed_bam_files" ]; then
	    continue
	fi
        echo "Processing files in $subdirectory"
	# Change to the subdirectory
        cd "$subdirectory"
	
	# Run the BAM processing script on each BAM file
	for bam_file in *.bam; do
	    if [ -f "$bam_file" ]; then
	        echo "Submitting job for $bam_file"
	        qsub "$bam_processing_script" "${subdirectory}/${bam_file}" "${filter_type}" "${out_directory}"
	    fi
	done
															            
        # Move back to the parent directory
	cd "$parent_directory"
    fi
done

echo "BAM processing jobs submitted for all subdirectories."
