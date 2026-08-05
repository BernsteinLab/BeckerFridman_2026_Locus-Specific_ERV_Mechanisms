#!/bin/bash
# original Author: dfridman
#
###############################################################################
# Shared paths and parameters, sourced by the scripts in this directory. Modify
# the fields below accordingly.

PROJECT_DIR="/seq/epiprod02/dfridman/Bernstein_lab"

# Locally installed alignment/phylogenetics software (trailing slash kept as in
# the original script, so paths built from it contain a double slash)
SOFTWARE_DIR="${PROJECT_DIR}/software/"

# RepeatMasker ERV annotations for hg38
ANNOTATION_DIR="${PROJECT_DIR}/RepeatMasker/hg38"

# Version-pinned tool binaries under SOFTWARE_DIR
MAFFT="${SOFTWARE_DIR}/mafft-7.525-with-extensions/bin/mafft"
PRANK="${SOFTWARE_DIR}/prank/bin/prank"
TRIMAL="${SOFTWARE_DIR}/trimal-1.5.0/source/trimal"
IQTREE="${SOFTWARE_DIR}/iqtree-2.4.0-Linux-intel/bin/iqtree2"

###############################################################################
# phylogenetic_tree.mafft_E-INS-i.increased_iter.FINAL.sh

# HERVH 5' LTR (LTR7B/C/Y) sequences on the main chromosomes, extracted from the
# Clair3 homozygous-variant Nanopore-corrected HCT116 A63 genome; MSA input. A
# FASTA with this basename is also checked into this directory.
FEATURE_FASTA="/seq/epiprod02/Justin/genomes/nanopore_corrected/HCT116_A63/5pLTRs/HERVH_LTR7BCY_5pLTR_sequences.V2annotations.MainChromosomes.NanoporeCorrected.HCT116.A63.Clair3.CustomHomozygous.IncludingIndels.StrandSpecificSeq.fasta"
# FEATURE_FASTA="${ANNOTATION_DIR}/HERVH_5pLTR_sequences.FilteredForLTR7_Y_B_C.MainChromosomes.NanoporeCorrected.HCT116.A63.Clair3.CustomHomozygous.IncludingIndels.StrandSpecificSeq.fasta"

# Inputs of the commented-out bedtools getfasta step, i.e. the HERVH 5' LTR
# coordinates and the reference genome the sequences would be pulled from
# FEATURES="${ANNOTATION_DIR}/HERVH_Proviruses_with_5_prime_LTR7all.LTR_Coordinate_w_ERV_Provirus_Name.bed"
# REF="/seq/epiprod02/jingyi/sharedata/genome/hg38/fasta/hg38.chrXYM.fa"

# Holds the MAFFT alignment, the PRANK/trimAl intermediates and the IQ-TREE
# output
OUTDIR="${ANNOTATION_DIR}/HERVH_LTR7all_phylogenetic_tree/FINAL_HERVH_5pLTR_phylogenetic_tree_mafft_E-INS-i_iqtree_iter_2500"
