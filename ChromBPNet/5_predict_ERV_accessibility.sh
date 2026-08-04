#!/bin/bash -l
# original Author: dfridman
#
###############################################################################
# Step 5: predict accessibility across ERV promoter windows, using the tool
# described on the ChromBPNet tutorial's "Prediction bigwigs" page
# (https://github.com/kundajelab/chrombpnet/wiki/Generate-prediction-bigwigs).
#
# Coverage spans the 5'-most kb of each ERV together with the kb directly
# upstream. Because ChromBPNet reads 2114 bp and emits a 1000 bp profile around
# the coordinate in column 10 of the BED10, REGIONS_PRED places window centers
# 500 bp inside the ERV and 500 bp inside the upstream window, on the strand of
# the element. Prediction runs against the NanoMAP SNV-corrected genome.
#
# Requires a GPU and REGIONS_PRED from
# ChromBPNet_Prediction_Coordinate_Generation.ipynb.

set -e
cd `dirname $0`
source ./config.sh

mkdir -p ${PREDICTIONS}

chrombpnet pred_bw \
	-bm ${CHROMBPNET_OUTDIR}/models/bias_model_scaled.h5 \
	-cm ${CHROMBPNET_OUTDIR}/models/chrombpnet.h5 \
	-cmb ${CHROMBPNET_OUTDIR}/models/chrombpnet_nobias.h5 \
	-r ${REGIONS_PRED} \
	-g ${GENOME_CORRECTED} \
	-c ${CHROM_SIZES} \
	-op ${PREDICTIONS}/${CELL}_ATAC_bw_NanoporeCorrectedSNVs_predictions_LTR_start_500bp_offset_with_Upstream1kbWindow

# Yields _bias.bw, _chrombpnet.bw (uncorrected, directly comparable to observed
# ATAC), and _chrombpnet_nobias.bw (bias-corrected), each alongside a _preds.bed
# of the regions that survived filtering.
echo "Prediction bigwigs in ${PREDICTIONS}"
