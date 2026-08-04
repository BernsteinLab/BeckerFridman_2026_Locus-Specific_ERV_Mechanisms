#!/bin/bash
# These example commands will run the ChromBPNet pipeline for predicting ERV
# promoter accessibility and its underlying sequence determinants.
#
# Requires an NVIDIA GPU with drivers and CUDA, plus the NVIDIA Container Toolkit
# on the host. Check that nvidia-smi reports the GPU before starting.
#
# Every step runs inside the ChromBPNet docker image. On the host, mount the data
# directory onto /home:
# 	 $ docker run -u $(id -u):$(id -g) -v /mnt/newdisk/data:/home \
# 	     -it --rm --memory=100g --gpus device=0 kundajelab/chrombpnet:latest
#
# Then, inside the container, set CELL in config.sh and run the steps in order.
# Steps 3-6 need the GPU. Run steps 1-2 once per cell line.

script_dir="/home/chrombpnet/scripts"
cd ${script_dir}
source ./config.sh

./1_download_inputs.sh   > 1_download_inputs_${CELL}.log   2>&1

./2_preprocess_inputs.sh > 2_preprocess_inputs_${CELL}.log 2>&1
# 		-> merged BAM, blacklist-filtered peaks, GC-matched non-peaks, fold_0.json

# Tn5 bias is cell-type agnostic, so the bias model is trained once on HCT116 and
# reused. Inspect its QC report before going on.
if [ "${CELL}" == "${BIAS_CELL}" ]; then
	./3_train_bias_model.sh > 3_train_bias_model.log 2>&1
else
	echo "Step 3 skipped - reusing ${BIAS_MODEL}"
fi

./4_train_chrombpnet_model.sh > 4_train_chrombpnet_model_${CELL}.log 2>&1
# 		-> bias_model_scaled.h5, chrombpnet.h5, chrombpnet_nobias.h5

# Build the BED10 prediction windows before steps 5-6, and copy them into
# ${ANNOTATIONS}:
# 	 ChromBPNet_Prediction_Coordinate_Generation.ipynb
# 		-> ...IncludingUpstream1kbWindow_and_HERVK7_UpstreamPromoter...BED10.bed  (step 5)
# 		-> ...Including_HERVK7_UpstreamPromoter...BED10.bed                       (step 6)

./5_predict_ERV_accessibility.sh > 5_predict_ERV_accessibility_${CELL}.log 2>&1
# 		-> predicted accessibility tracks in BIGWIG format

./6_ERV_contribution_scores.sh > 6_ERV_contribution_scores_${CELL}.log 2>&1
# 		-> per-nucleotide SHAP contribution scores as .h5 and BIGWIG

# Finally, plot scaled nucleotide logos from the projected SHAP values and match
# seqlets against JASPAR transcription factor motifs:
# 	 ChromBPNet_nucleotide_logo.ipynb
