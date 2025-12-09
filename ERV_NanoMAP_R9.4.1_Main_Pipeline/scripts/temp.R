# Modified version of original "r_analysis.R" script by Kevin Dong
# 	- Requires specification of a custom BSgenome library
#		- Assumes GCG strand object can be found at path: "/seq/epiprod02/Justin/genomes/nanopore_corrected/R_objects/[BSgenome_library].gcg_strands.rds"
# 	- Also modified script so that threshold for merging methylation sites is a distance of 1 (aka, no merging) -- for R10.4.1 chemistry / Dorado output
# Justin Becker, 02-26-2025

# Call this script with loci BED filename (args[1]),
# CpG BED file (args[2]), GpC BED file (args[3]), and custom BSgenome library (args[4])

args <- commandArgs(trailingOnly=F)

# Infer scripts director
scripts.dir <- dirname(gsub('--file=', '', args[0])) #modified given increased number of command-line arguments
utils.dir <- paste0(scripts.dir, '/../../util/')
print(scripts.dir)
print(utils.dir)
print()

args <- commandArgs(trailingOnly=TRUE)
print(args[1])
print(args[2])
print(args[3])
print(args[4])
