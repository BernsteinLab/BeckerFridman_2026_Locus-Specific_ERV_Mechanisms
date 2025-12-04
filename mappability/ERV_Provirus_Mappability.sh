#!/bin/bash

# Generate average mappability score for first 500bp (promoter) of all annotated ERV Proviruses
dir=/seq/epiprod02/dfridman/Bernstein_lab/RepeatMasker/hg38/
script_path=/seq/epiprod02/dfridman/Bernstein_lab/scripts
ERV_annotation=${dir}/ERV_Proviruses.first500bp.AllTypes.StitchedTogetherWithAdjacentLTRs.RepeatMasker.hg38.NoAltContigs.SimplifiedNames.sorted.bed
# ERV_annotation=${dir}/ERV_Proviruses_with_5_prime_LTR_first500bp.sorted.bed
mappability_bgr=${dir}/mappability/k100.Umap.MultiTrackMappability.WithZerovalues.bgr
intersect_bed=${dir}/mappability/ERV_bed.k100.umapMappability.intersect.bed
out=${dir}/mappability/ERV_Proviruses.first500bp.AllTypes.StitchedTogetherWithAdjacentLTRs.RepeatMasker.hg38.NoAltContigs.SimplifiedNames.Avg_k100.Umap.MultiTrackMappability.sorted.txt
# out=${dir}/mappability/ERV_Proviruses.first500bp.with_5Prime_LTR.Avg_k50.Umap.MultiTrackMappability.sorted.txt

# bedtools map -a ${ERV_annotation} -b ${mappability_bgr} -c 4 -o mean > ${out}
bedtools intersect -a ${ERV_annotation} -b ${mappability_bgr} -wo -sorted > ${intersect_bed}

python ${script_path}/weighted_mean.bedgraph.py --intersected_bed ${intersect_bed} --out ${out}
