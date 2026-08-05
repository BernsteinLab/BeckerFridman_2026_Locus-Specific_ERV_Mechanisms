#!/bin/bash
# original Author: dfridman
#
###############################################################################
# Shared paths and parameters, sourced by the mapping and post-alignment
# processing scripts in this directory. Modify the fields below accordingly.
#
# All paths are on the Broad Institute server, where these scripts were run as
# qsub jobs.

# Shared lab storage root that the genome indices and software below live under
EPIPROD_DIR="/seq/epiprod02"

# Directory of per-genome-build subdirectories. Bowtie_mapping.sh takes the
# build name as its first argument and expects it to name both the
# subdirectory and, inside its bowtie_index/ directory, the bowtie2 index
# basename (i.e. ${GENOME_DIR}/<build>/bowtie_index/<build>).
GENOME_DIR="${EPIPROD_DIR}/jingyi/sharedata/genome"

# Trim Galore v0.6.7, and the cutadapt it is pointed at with
# --path_to_cutadapt. CUTADAPT is left unquoted so the leading ~ is expanded
# to the submitting user's home directory at assignment time.
SOFTWARE_DIR="${EPIPROD_DIR}/Justin/software"
TRIM_GALORE="${SOFTWARE_DIR}/TrimGalore-0.6.7/trim_galore"
CUTADAPT=~/.local/bin/cutadapt

# Picard jar used by both post-alignment processing scripts for MarkDuplicates
PICARD_JAR="/seq/software/picard-public/current/picard.jar"

# Conda environment activated by STAR_mapping_TE_optim_12_05_23.sh
CONDA_ENV="/broad/hptmp/dfridman/myenv"

# Directory the STAR mapping script was run against; unused as written, kept
# from the original as an example of the per-dataset FASTQ directory
# FASTQ_DIR="${EPIPROD_DIR}/dfridman/Bernstein_lab/public_datasets/non_consortium_GEO_data/HCT116/Ribo-seq/SRR10846534/"
