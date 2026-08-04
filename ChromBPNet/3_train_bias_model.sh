#!/bin/bash -l
# original Author: dfridman
#
###############################################################################
# Step 3: train a Tn5 enzymatic bias model on whole-genome HCT116 ATAC-seq
# merged across isogenic replicates. Follows the ChromBPNet tutorial's
# "Training bias model" step
# (https://github.com/kundajelab/chrombpnet/wiki/Bias-model-training).
#
# Run once, for HCT116 only; step 4 reuses the result for both cell lines.
# Watch out that -b here is the bias threshold factor, whereas -b in
# `chrombpnet pipeline` (step 4) is a path to the trained bias model.
#
# Requires a GPU.

set -e
cd `dirname $0`
source ./config.sh

if [ "${CELL}" != "${BIAS_CELL}" ]; then
	echo "Bias model is trained on ${BIAS_CELL} only - set CELL=\"${BIAS_CELL}\" in config.sh"
	exit 1
fi

chrombpnet bias pipeline \
	-ibam ${MERGED_BAM} \
	-d ${DATA_TYPE} \
	-g ${GENOME} \
	-c ${CHROM_SIZES} \
	-p ${PEAKS} \
	-n ${NONPEAKS} \
	-fl ${FOLD_JSON} \
	-b ${BIAS_THRESHOLD_FACTOR} \
	-o ${BIAS_OUTDIR}/ \
	-fp ${BIAS_CELL}

# Before continuing, read ${BIAS_OUTDIR}/evaluation/overall_report.html and check
# that the Tn5 motif was learned, that no TF motifs were, and that Pearson R in
# peaks and non-peaks is in the expected range (R=0.26 and R=0.65 here). Retrain
# with a different bias threshold factor if any of the three fails.
echo "Bias model: ${BIAS_MODEL} - review ${BIAS_OUTDIR}/evaluation/overall_report.html"
