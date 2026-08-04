#!/bin/bash
# Script to aggregate locus-level TPM from individual TE counts
# Usage: python aggregate_locus_TPM.py <counts_file> <loci_file> <output_dir> <output_prefix>

while [[ $# -gt 0 ]]; do
case "$1" in
        --directory)
                shift
                directory="$1"
                shift
                ;;
        --locus_file)
                shift
                locus_file="$1"
                shift
                ;;
        --ERV_family_name)
                shift
                erv_family_name="$1"
                shift
                ;;
        --output_dir)
                shift
                output_dir="$1"
                shift
                ;;
        *)
                echo "Unknown option $1"
                exit 1
                ;;
esac
done

for file in "$directory"*_counts.txt; do
    echo "Processing $file"
    fout=$(basename "$file")
    out_prefix="${fout%_counts.txt}"
    out_prefix="${out_prefix}_${erv_family_name}"
    # Compute aggregate locus TPM
    python /seq/epiprod02/dfridman/Bernstein_lab/scripts/TCGA_analysis_pipeline/aggregate_locus_TPM.py \
        --Counts "$file" \
        --Loci "$locus_file" \
        --out_dir "$output_dir" \
        --out_prefix "$out_prefix"
done
