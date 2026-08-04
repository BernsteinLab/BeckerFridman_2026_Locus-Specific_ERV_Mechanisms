#!/bin/bash -l
# original Author: dfridman
#
###############################################################################
# Step 6: attribute predicted accessibility to individual nucleotides by Shapley
# feature attribution, using the tool described on the ChromBPNet tutorial's
# "Generate contribution score bigwigs" page
# (https://github.com/kundajelab/chrombpnet/wiki/Generate-contribution-score-bigwigs).
#
# Scored over the 2114 bp window centered 500 bp into each ERV, i.e.
# REGIONS_CONTRIB, which leaves out the separate upstream windows scored in step
# 5. Attribution is taken against chrombpnet_nobias.h5 so that scores reflect TF
# sequence preference rather than Tn5 bias.
#
# Projected SHAP values are read out of the .h5 and drawn as scaled nucleotide
# logos by ChromBPNet_nucleotide_logo.ipynb.
#
# Requires a GPU and REGIONS_CONTRIB from
# ChromBPNet_Prediction_Coordinate_Generation.ipynb.

set -e
cd `dirname $0`
source ./config.sh

mkdir -p ${PREDICTIONS}

chrombpnet contribs_bw \
	-m ${CHROMBPNET_OUTDIR}/models/chrombpnet_nobias.h5 \
	-r ${REGIONS_CONTRIB} \
	-g ${GENOME_CORRECTED} \
	-c ${CHROM_SIZES} \
	-pc profile counts \
	-op ${PREDICTIONS}/${CELL}_ATAC_NanoporeCorrectedSNVs_contribution_scores

# Yields .profile_scores.h5 and .counts_scores.h5, each holding raw, shap, and
# projected_shap arrays of shape (n_regions, 4, 2114), matching .bw tracks, and
# .interpreted_regions.bed giving the row order of those arrays.
echo "Contribution scores in ${PREDICTIONS}"
