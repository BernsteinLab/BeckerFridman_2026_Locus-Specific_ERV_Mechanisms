#!/bin/bash
# original Author: dfridman
#
###############################################################################
# Shared paths and parameters, sourced by the scripts in this directory. Modify
# the fields below accordingly.

PROJECT_DIR="/seq/epiprod02/dfridman/Bernstein_lab"

###############################################################################
# Pangenome_polymorphism_dbSNPCommon_SNVs_and_all_SVs.sh

# Human pangenome variant calls, split by decomposed allele length into the
# ${SV_VCF_prefix} and ${SNV_VCF_prefix} VCFs read by the script
VCF_DIR="${PROJECT_DIR}/genome_reference/pangenome/variant_calls"

# dbSNP 155 common variants, BED format
DBSNP_COMMONVARS_BED="${VCF_DIR}/dbSnp155Common.bed"

# RepeatMasker HERVK provirus annotation (hg38); the loci of interest that
# pangenome SVs are intersected against
LOCUS_COORD="${PROJECT_DIR}/RepeatMasker/hg38/HERVK_Proviruses.AllTypes.StitchedTogetherWithAdjacentLTRs.RepeatMasker.hg38.NoAltContigs.SimplifiedNames.sorted.bed"

# Holds intermediate_files/ plus the merged VCF and the PLINK LD tables
OUT_DIR="${VCF_DIR}/ERV_Polymorphism_pipeline_out/HERVK_dbSNPCommon_SNV_and_all_SV_v2"
