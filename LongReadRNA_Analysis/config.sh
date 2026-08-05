#!/bin/bash
# original Author: dfridman
#
###############################################################################
# Shared paths and parameters, sourced by the scripts in this directory. Modify
# the fields below accordingly.
#
# Paths are absolute locations on the Broad Institute server the scripts were
# written for; everything else (input BAMs, primer FASTAs, SAF annotations,
# output directories) is passed in on the command line.

# Project root holding the reference genome
PROJECT_DIR="/seq/epiprod02/dfridman/Bernstein_lab"

# hg38 reference FASTA that pbmm2 aligns the Iso-Seq reads against in
# PacBio_isoseq_pipeline.require_polyA.sh
GENOME="${PROJECT_DIR}/genome_reference/hg38/hg38.fa"

# Root of the shared software installs
SOFTWARE_DIR="/seq/epiprod02/Justin/software"

# featureCounts executable from the subread 2.0.3 package, used by
# featureCounts_w_LongRead.sh
FEATURECOUNTS="${SOFTWARE_DIR}/subread-2.0.3-Linux-x86_64/bin/featureCounts"
