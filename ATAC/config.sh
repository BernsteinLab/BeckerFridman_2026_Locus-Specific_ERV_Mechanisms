#!/bin/bash
# original Author: dfridman
#
###############################################################################
# Shared paths and parameters, sourced by the scripts in this directory. Modify
# the fields below accordingly.

PROJECT_DIR="/seq/epiprod02/dfridman/Bernstein_lab"

# RepeatMasker ERV annotations for hg38 (trailing slash kept as in the original
# scripts, so paths built from it contain a double slash)
ANNOTATION_DIR="${PROJECT_DIR}/RepeatMasker/hg38/"

# Directory holding weighted_mean.bedgraph.py
SCRIPT_DIR="${PROJECT_DIR}/scripts"

# UCSC command-line utilities; bedClip is called from here (trailing slash kept
# as in the original script)
SOFTWARE_DIR="${PROJECT_DIR}/software/UCSC_commands/"

###############################################################################
# ATAC_peak_calling.sh

# hg38 + EBV chromosome sizes, used by bedtools slop and bedClip
CHROM_SIZES="${PROJECT_DIR}/public_datasets/GRCh38_EBV.chrom.sizes.tsv"

###############################################################################
# ERV_Proviruses.A549_ATAC_bedgraph_weighted_mean.sh

OUT_DIR="${PROJECT_DIR}/NanoNOMe_ATAC_comparison/ERV_Proviruses"

# Basename shared by the ERV annotation and the weighted-mean output table
ERV_BED="ERV_Proviruses.first500bp.AllTypes.StitchedTogetherWithAdjacentLTRs.RepeatMasker.hg38.NoAltContigs.SimplifiedNames"
ERV_ANNOTATION="${ANNOTATION_DIR}/${ERV_BED}.sorted.bed"
# ERV_ANNOTATION="${ANNOTATION_DIR}/ERV_Proviruses_with_5_prime_LTR_first500bp.sorted.bed"

# A549 ENCODE ATAC-seq fold-change bedgraph, i.e. the sorted fc.signal output of
# ATAC_peak_calling.sh run on the unique-read-filtered ENCSR032RGS BAM
ATAC_BGR="${PROJECT_DIR}/public_datasets/ENCODE_ATAC_seq/A549/custom_peak_calling/ENCSR032RGS_unique_read_filtered/ATAC_unique_read_filt_FoldChange.fc.signal.sorted.bedgraph"

# bedtools intersect output (ERV annotation x bedgraph) and the per-locus
# weighted mean signal table computed from it
INTERSECT_BED="${OUT_DIR}/ERV_A549_atac_bedgraph.intersect.bed"
WEIGHTED_MEAN_OUT="${OUT_DIR}/${ERV_BED}.A549_Avg_ATAC_Signal.Unique_read_Signal_FoldChange.sorted.txt"
# WEIGHTED_MEAN_OUT="${OUT_DIR}/ERV_Proviruses.first500bp.with_5Prime_LTR.Avg_k50.Umap.MultiTrackMappability.sorted.txt"
