#!/bin/bash
# original Author: dfridman
#
###############################################################################
# Shared paths and parameters, sourced by the scripts in this directory. Modify
# the fields below accordingly.

PROJECT_DIR="/seq/epiprod02/dfridman/Bernstein_lab"

# Conda environment with deepTools (bamCompare, computeMatrix, plotProfile)
CONDA_ENV="/seq/epiprod02/dfridman/myenv"

# ENCODE hg38 blacklist, excluded by bamCompare
HG38_BLACKLIST="${PROJECT_DIR}/public_datasets/ENCODE_cCREs/hg38_blacklist.bed.gz"

# Region BEDs supplied to computeMatrix (copies are in regions/)
REGION_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/regions"

###############################################################################
# KLF5 ChIP-seq in LoVo (GSE51290), aligned here and normalized to histone H3

KLF5_DIR="${PROJECT_DIR}/public_datasets/non_consortium_GEO_data/LoVo/ChIP-seq"
KLF5_BAM="${KLF5_DIR}/LoVoDTT0_KLF5_ChIP_SRR1005201_UniquelyAligned_single_DupsRemoved.sorted.bam"
H3_BAM="${KLF5_DIR}/LoVoDTT0_H3_InputControl_ChIP_SRR1005198_UniquelyAligned_single_DupsRemoved.sorted.bam"
# bamCompare output prefix; .bw is appended
KLF5_PREFIX="${KLF5_DIR}/LoVoDTT0_KLF5_ChIP_SRR1005201_UniquelyAligned_single_DupsRemoved.ChIP_vs_H3_Input_log2"

###############################################################################
# ENCODE HCT116 bigWigs, used as downloaded

# TEAD4 signal p-value over input (ENCSR000BVJ)
TEAD4_BW="${PROJECT_DIR}/public_datasets/ENCODE_ChIP_seq/HCT116/TEAD4/TEAD4_ChIP_SignalPValue_ENCFF522VGP.bigWig"

# H3K9me3 fold over input (ENCSR179BUC)
H3K9ME3_BW="${PROJECT_DIR}/public_datasets/ENCODE_ChIP_seq/HCT116/H3K9me3/ENCFF254TIW.bigWig"

###############################################################################
# Output directories for deepTools matrices and profiles

TF_OUT_DIR="${PROJECT_DIR}/ERV_TF_binding_analysis"
EPI_OUT_DIR="${PROJECT_DIR}/ERV_epigenomic_analysis"
