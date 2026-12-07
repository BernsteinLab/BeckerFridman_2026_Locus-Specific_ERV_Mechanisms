#!/bin/bash
# original Author: dfridman
#
###############################################################################
# Shared paths and parameters, sourced by every numbered script in this
# directory. Modify the fields below accordingly.
#
# Paths are as used on the Broad Institute UGER cluster. Commented-out
# assignments are alternative cohorts / sample groups the pipeline has been run
# on; swap one in for the active line below it to switch.

# TCGA cohort to process
COHORT="PRAD"

PROJECT_DIR="/seq/epiprod02/dfridman/Bernstein_lab"
SOFTWARE_DIR="${PROJECT_DIR}/software"

# This pipeline directory. Steps 2, 4 and 5 submit their sibling scripts and
# Python helpers from here by absolute path.
SCRIPTS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# GDC controlled-access data, one subdirectory per TCGA cohort
TCGA_DIR="${PROJECT_DIR}/public_datasets/TCGA/Controlled_Access"
COHORT_DIR="${TCGA_DIR}/TCGA_${COHORT}"

# Expression quantification outputs
ANALYSIS_DIR="${PROJECT_DIR}/TCGA_analysis"

# Scratch space holding BAMs as downloaded from the GDC
SCRATCH_DIR="/broad/hptmp/dfridman/TCGA"

###############################################################################
# Step 1: GDC download

GDC_CLIENT="${SOFTWARE_DIR}/gdc-client/bin/gdc-client"

# gdc-client parallelism and HTTP chunk size
NUM_PROCESSES=8
CHUNK_SIZE=2048

###############################################################################
# Step 2: BAM processing iterator

# Set the path to the directory containing subdirectories (one per file, as
# written by gdc-client in step 1)
# PARENT_DIRECTORY="${TCGA_DIR}/TCGA_COAD/temp"
# PARENT_DIRECTORY="${TCGA_DIR}/TCGA_COAD/solid_tissue_normal/bam"
# PARENT_DIRECTORY="${TCGA_DIR}/TCGA_COAD/primary_tumor/bam/primary_tumor_w_matched_normal"
# PARENT_DIRECTORY="${TCGA_DIR}/TCGA_COAD/primary_tumor/bam/primary_tumor_all"
# PARENT_DIRECTORY="${SCRATCH_DIR}/KIRC/bam/tumor"
PARENT_DIRECTORY="${SCRATCH_DIR}/${COHORT}/RNA_seq/bam"

# Destination for the processed BAMs; step 3 writes into its
# processed_bam_files/ subdirectory
OUT_DIRECTORY="${COHORT_DIR}/primary_tumor/bam/"

# Set the path to the BAM processing script (step 3), submitted once per BAM
BAM_PROCESSING_SCRIPT="${SCRIPTS_DIR}/3_TCGA_post_alignment_processing.sh"

# Filter for unique reads only
FILTER_TYPE="unique"

###############################################################################
# Step 3: post-alignment processing

PICARD="/seq/software/picard-public/current/picard.jar"

###############################################################################
# Step 4: expression quantification

FEATURE_COUNTS_SCRIPT="${SCRIPTS_DIR}/feature_counts.sh"
COUNTS_TO_FPKM_SCRIPT="${SCRIPTS_DIR}/Counts_to_FPKM.sh"
COUNTS_TO_FPKM_PY="${SCRIPTS_DIR}/Counts_to_FPKM.py"

# subread 2.0.3
FEATURECOUNTS="/seq/epiprod02/Justin/software/subread-2.0.3-Linux-x86_64/bin/featureCounts"

# Python environment for Counts_to_FPKM.py (pandas, numpy)
CONDA_ENV="/seq/epiprod02/dfridman/myenv"

# featureCounts SAF annotation combining RefSeq NM features with RepeatMasker
# ERV proviruses, minus the ERVs that overlap those features
REPEATMASKER_DIR="${PROJECT_DIR}/RepeatMasker/hg38"
# SAF="${REPEATMASKER_DIR}/RefseqNMGenes.AndERVProvirusesfromRepeatMasker.CombinedFile.MinusERVsOverlappingGenes.hg38.NoAltContigs.sorted.saf"
SAF="${REPEATMASKER_DIR}/RefseqNMExons.AndERVProvirusesfromRepeatMasker.CombinedFile.MinusERVsOverlappingExons50pOnEitherStrand.hg38.NoAltContigs.sorted.saf"

# Processed BAMs produced by step 3
# BAM_PATH="${TCGA_DIR}/TCGA_COAD/processed_bam_files/paired_end"
# BAM_PATH="${TCGA_DIR}/TCGA_COAD/primary_tumor/bam/primary_tumor_w_matched_normal/processed_bam_files/paired_end"
# BAM_PATH="${TCGA_DIR}/TCGA_COAD/primary_tumor/bam/primary_tumor_w_matched_normal/processed_bam_files/single_end"
# BAM_PATH="${TCGA_DIR}/TCGA_COAD/primary_tumor/bam/primary_tumor_all/processed_bam_files/paired_end/"
# BAM_PATH="${TCGA_DIR}/TCGA_COAD/primary_tumor/bam/primary_tumor_all/processed_bam_files/single_end/"
# BAM_PATH="${TCGA_DIR}/TCGA_LUAD/bam/processed_bam_files/paired_end/"
# BAM_PATH="${TCGA_DIR}/TCGA_LUAD/bam/solid_tissue_normal/processed_bam_files/"
# BAM_PATH="${TCGA_DIR}/TCGA_KIRC/primary_tumor/bam/primary_tumor_all/processed_bam_files/paired_end"
BAM_PATH="${COHORT_DIR}/primary_tumor/bam/processed_bam_files/paired_end"

# Sample group being quantified; appears in both the featureCounts output
# filename and the FPKM output prefix
SAMPLE_LABEL="TCGA_${COHORT}_primary_tumor_subset_paired_end"

QUANT_DIR="${ANALYSIS_DIR}/TCGA_${COHORT}/polyA_RNA_seq/expression_quant/Final_quant_overlapping_exons_and_ERVs"

# featureCounts count table
# OUT="${ANALYSIS_DIR}/TCGA_COAD/polyA_RNA_seq/expression_quant/featureCounts_TCGA_COAD_UniquelyAligned_transcripts_overlapping_RefSeqGenes_and_nonoverlapping_ERVs.2.txt"
# OUT="${ANALYSIS_DIR}/TCGA_COAD/polyA_RNA_seq/expression_quant/Final_quant_overlapping_exons_and_ERVs/featureCounts_TCGA_COAD_primary_tumor_all_paired_end_UniquelyAligned_transcripts_overlapping_RefSeqExons_and_nonoverlapping_ERVs.txt"
# OUT="${ANALYSIS_DIR}/TCGA_LUAD/polyA_RNA_seq/expression_quant/Final_quant_overlapping_exons_and_ERVs/featureCounts_TCGA_LUAD_primary_tumor_all_paired_end_UniquelyAligned_transcripts_overlapping_RefSeqExons_and_nonoverlapping_ERVs.txt"
# OUT="${ANALYSIS_DIR}/TCGA_LUAD/polyA_RNA_seq/expression_quant/Final_quant_overlapping_exons_and_ERVs/featureCounts_TCGA_LUAD_solid_tissue_normal_paired_end_UniquelyAligned_transcripts_overlapping_RefSeqExons_and_nonoverlapping_ERVs.txt"
# OUT="${ANALYSIS_DIR}/TCGA_KIRC/polyA_RNA_seq/expression_quant/Final_quant_overlapping_exons_and_ERVs/featureCounts_TCGA_KIRC_solid_tissue_normal_paired_end_UniquelyAligned_transcripts_overlapping_RefSeqExons_and_nonoverlapping_ERVs.txt"
OUT="${QUANT_DIR}/featureCounts_${SAMPLE_LABEL}_UniquelyAligned_transcripts_overlapping_RefSeqExons_and_nonoverlapping_ERVs.txt"

# GDC sample sheet, used by Counts_to_FPKM.py to map file IDs to TCGA barcodes
# SAMPLE_SHEET="${TCGA_DIR}/TCGA_COAD/metadata/TCGA_COAD_gdc_sample_sheet.2024-02-29.tsv"
# SAMPLE_SHEET="${TCGA_DIR}/TCGA_LUAD/gdc_sample_sheet.2024-07-01.tsv"
# SAMPLE_SHEET="${TCGA_DIR}/TCGA_LUAD/bam/solid_tissue_normal/gdc_sample_sheet.2025-05-22.tsv"
# SAMPLE_SHEET="${TCGA_DIR}/TCGA_KIRC/primary_tumor/gdc_sample_sheet.2025-06-19.tsv"
SAMPLE_SHEET="${COHORT_DIR}/primary_tumor/bam/gdc_sample_sheet.2025-10-22.tsv"

FPKM_OUT_DIR="${QUANT_DIR}/"
# FPKM_OUT_PREFIX="TCGA_LUAD_primary_tumor_all_paired_end_unique_reads_only"
FPKM_OUT_PREFIX="${SAMPLE_LABEL}_unique_reads_only"

###############################################################################
# Step 5: aggregate locus-level TPM

AGGREGATE_LOCUS_TPM_SCRIPT="${SCRIPTS_DIR}/aggregate_locus_TPM.py"
