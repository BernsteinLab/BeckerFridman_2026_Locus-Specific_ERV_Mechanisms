#!/bin/bash
# original Author: dfridman
#
###############################################################################
# Shared paths and parameters, sourced by the scripts in this directory. Modify
# the fields below accordingly.
#
# The reference genome, feature BED and motif file are passed to
# Extract_Motif_Coord.sh on the command line (--ref/--features/--motif) and are
# therefore not set here.

# Cluster location of the helper scripts called by the scripts in this
# directory
SCRIPT_DIR="/seq/epiprod02/dfridman/Bernstein_lab/scripts"

# FIMO_to_BED.py (a copy is kept alongside this config) converts the fimo.tsv
# emitted by MEME's fimo into BED
FIMO_TO_BED="${SCRIPT_DIR}/FIMO_to_BED.py"
