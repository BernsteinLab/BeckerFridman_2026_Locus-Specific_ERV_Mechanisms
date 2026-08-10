#!/bin/bash -l

source "$(dirname "$0")/config.sh"

### Include -p for paired-end, or remove for single-end
feature_counts_job_ID=$(qsub ${FEATURE_COUNTS_SCRIPT} \
    --SAF ${SAF} -p \
       --bam_dir ${BAM_PATH} \
       --OUT ${OUT})
feature_counts_job_ID=$(echo "$feature_counts_job_ID" | awk '{print $3}')

# Wait for both jobs to complete
echo "Waiting for job 1 (ID: $feature_counts_job_ID) to complete..."

# If both jobs completed successfully, run another script
    # Run another script that depends on the output of script1.sh and script2.sh
    qsub -hold_jid $feature_counts_job_ID ${COUNTS_TO_FPKM_SCRIPT} --counts ${OUT} \
    					--sample_sheet ${SAMPLE_SHEET} \
					--out_dir ${FPKM_OUT_DIR} \
					--out_prefix ${FPKM_OUT_PREFIX}



