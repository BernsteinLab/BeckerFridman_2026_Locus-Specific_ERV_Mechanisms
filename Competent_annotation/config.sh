#!/bin/bash
# original Author: dfridman
#
###############################################################################
# Shared paths and parameters, sourced by the scripts in this directory. Modify
# the fields below accordingly.

PROJECT_DIR="/seq/epiprod02/dfridman/Bernstein_lab"
REPEATMASKER_DIR="${PROJECT_DIR}/RepeatMasker/hg38"
TREE_DIR="${REPEATMASKER_DIR}/HERVH_LTR7all_phylogenetic_tree"

# BLAST target (makeblastdb -in): strand-specific FASTA of HERVH LTR7B/C/Y
# 5' LTR sequences on the main chromosomes, Nanopore-corrected with Clair3
# homozygous variants (HCT116, ExpA63, indels included). The commented-out
# alternatives are the earlier 5' LTR set under REPEATMASKER_DIR and the
# RepeatMasker solo-LTR7 set.
# TARGET="${REPEATMASKER_DIR}/HERVH_5pLTR_sequences.FilteredForLTR7_Y_B_C.MainChromosomes.NanoporeCorrected.HCT116.A63.Clair3.CustomHomozygous.IncludingIndels.StrandSpecificSeq.fasta"
TARGET="/seq/epiprod02/Justin/genomes/nanopore_corrected/HCT116_A63/5pLTRs/HERVH_LTR7BCY_5pLTR_sequences.V2annotations.MainChromosomes.NanoporeCorrected.HCT116.A63.Clair3.CustomHomozygous.IncludingIndels.StrandSpecificSeq.fasta"
# TARGET="${TREE_DIR}/hg38.RepeatMasker.Solo.LTR7.filt.fasta"

# BLAST query: the 44 bp insertion sequence (a copy is kept alongside this
# config as insertion_sequence.44bp.fa)
QUERY="${TREE_DIR}/insertion_sequence.44bp.fa"

# Output directory; the commented-out alternative is a separate run directory
# under TREE_DIR
# OUTDIR="${TREE_DIR}/Final_HERVH_Classification_w_475/"
OUTDIR="${TREE_DIR}/Solo_LTR7_44bp_search/"
