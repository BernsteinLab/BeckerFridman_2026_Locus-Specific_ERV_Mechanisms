#!/bin/bash -l
# original Author: dfridman
#
###############################################################################
# Step 4: train the bias-factorized ChromBPNet model, correcting against the
# HCT116 bias model from step 3. Follows the ChromBPNet tutorial's "Training
# bias-factorized ChromBPNet" step
# (https://github.com/kundajelab/chrombpnet/wiki/ChromBPNet-training).
#
# Requires a GPU.

set -e
cd `dirname $0`
source ./config.sh

chrombpnet pipeline \
	-ibam ${MERGED_BAM} \
	-d ${DATA_TYPE} \
	-g ${GENOME} \
	-c ${CHROM_SIZES} \
	-p ${PEAKS} \
	-n ${NONPEAKS} \
	-fl ${FOLD_JSON} \
	-b ${BIAS_MODEL} \
	-o ${CHROMBPNET_OUTDIR}

# Confirm from ${CHROMBPNET_OUTDIR}/evaluation/overall_report.html that
# chrombpnet_nobias.h5 picked up TF motifs and carries no leftover Tn5 signal.
# Leftover bias means the HCT116 model did not transfer to this dataset.
echo "Models in ${CHROMBPNET_OUTDIR}/models/ - review ${CHROMBPNET_OUTDIR}/evaluation/overall_report.html"
