#!/bin/bash

# Generate average mappability score for first 500bp (promoter) of all annotated ERV Proviruses
source "$(dirname "$0")/config.sh"

# bedtools map -a ${ERV_ANNOTATION} -b ${mappability_bgr} -c 4 -o mean > ${WEIGHTED_MEAN_OUT}
bedtools intersect -a ${ERV_ANNOTATION} -b ${ATAC_BGR} -wo -sorted > ${INTERSECT_BED}

python ${SCRIPT_DIR}/weighted_mean.bedgraph.py --intersected_bed ${INTERSECT_BED} --out ${WEIGHTED_MEAN_OUT}
