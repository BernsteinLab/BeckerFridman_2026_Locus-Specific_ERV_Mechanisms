#!/bin/bash

# Generate average mappability score for first 500bp (promoter) of all annotated ERV Proviruses
annot_dir=/seq/epiprod02/dfridman/Bernstein_lab/RepeatMasker/hg38/
out_dir=/seq/epiprod02/dfridman/Bernstein_lab/NanoNOMe_ATAC_comparison/ERV_Proviruses
script_path=/seq/epiprod02/dfridman/Bernstein_lab/scripts
ERV_annotation=${annot_dir}/ERV_Proviruses.first500bp.AllTypes.StitchedTogetherWithAdjacentLTRs.RepeatMasker.hg38.NoAltContigs.SimplifiedNames.sorted.bed
# ERV_annotation=${annot_dir}/ERV_Proviruses_with_5_prime_LTR_first500bp.sorted.bed
atac_bgr=/seq/epiprod02/dfridman/Bernstein_lab/public_datasets/ENCODE_ATAC_seq/A549/custom_peak_calling/ENCSR032RGS_unique_read_filtered/ATAC_unique_read_filt_FoldChange.fc.signal.sorted.bedgraph
intersect_bed=${out_dir}/ERV_A549_atac_bedgraph.intersect.bed
out=${out_dir}/ERV_Proviruses.first500bp.AllTypes.StitchedTogetherWithAdjacentLTRs.RepeatMasker.hg38.NoAltContigs.SimplifiedNames.A549_Avg_ATAC_Signal.Unique_read_Signal_FoldChange.sorted.txt
# out=${out_dir}/ERV_Proviruses.first500bp.with_5Prime_LTR.Avg_k50.Umap.MultiTrackMappability.sorted.txt

# bedtools map -a ${ERV_annotation} -b ${mappability_bgr} -c 4 -o mean > ${out}
bedtools intersect -a ${ERV_annotation} -b ${atac_bgr} -wo -sorted > ${intersect_bed}

python ${script_path}/weighted_mean.bedgraph.py --intersected_bed ${intersect_bed} --out ${out}
