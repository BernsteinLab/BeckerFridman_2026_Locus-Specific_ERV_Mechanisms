#!/bin/bash
# original Author: dfridman
#
###############################################################################
# Shared paths and parameters, sourced by the scripts in this directory. Modify
# the fields below accordingly.

PROJECT_DIR="/seq/epiprod02/dfridman/Bernstein_lab"

# RepeatMasker ERV annotations for hg38 (trailing slash kept as in the original
# script, so paths built from it contain a double slash)
ANNOTATION_DIR="${PROJECT_DIR}/RepeatMasker/hg38/"

# Directory holding weighted_mean.bedgraph.py
SCRIPT_DIR="${PROJECT_DIR}/scripts"

# Umap mappability track, the bedtools intersect output and the averaged score
# table all live here
MAPPABILITY_DIR="${ANNOTATION_DIR}/mappability"

###############################################################################
# ERV_Provirus_Mappability.sh

# Basename shared by the ERV annotation and the averaged mappability table
ERV_BED="ERV_Proviruses.first500bp.AllTypes.StitchedTogetherWithAdjacentLTRs.RepeatMasker.hg38.NoAltContigs.SimplifiedNames"
ERV_ANNOTATION="${ANNOTATION_DIR}/${ERV_BED}.sorted.bed"
# ERV_ANNOTATION="${ANNOTATION_DIR}/ERV_Proviruses_with_5_prime_LTR_first500bp.sorted.bed"

# Umap k100 multi-track mappability bedgraph, zero-mappability intervals kept
MAPPABILITY_BGR="${MAPPABILITY_DIR}/k100.Umap.MultiTrackMappability.WithZerovalues.bgr"

# bedtools intersect output (ERV annotation x mappability bedgraph) and the
# per-locus weighted mean mappability table computed from it by
# weighted_mean.bedgraph.py
INTERSECT_BED="${MAPPABILITY_DIR}/ERV_bed.k100.umapMappability.intersect.bed"
OUT="${MAPPABILITY_DIR}/${ERV_BED}.Avg_k100.Umap.MultiTrackMappability.sorted.txt"
# OUT="${MAPPABILITY_DIR}/ERV_Proviruses.first500bp.with_5Prime_LTR.Avg_k50.Umap.MultiTrackMappability.sorted.txt"
