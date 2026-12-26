# This script takes a methylation BED/bedgraph and computes methylation signal over "tiles"  
# by Kevin Dong; modified by Justin Becker to accept any custom genome

# Call this script with BED/bedgraph filename (args[1]) followed by methylation type (args[2], CG or GC).
# Available outputs determined by flag (args[3]): avg, Smooth, or avgSmooth
# Specify smoothing window (args[4]), half the width will be added on each side.
# Can specify a custom BSGenome library (args[5]); otherwise "BSgenome.Hsapiens.UCSC.hg38" is default.

# Input BED/bedgraph file requirement: 5th and 6th columns give # methyl calls and # total calls.

args <- commandArgs(trailingOnly=F)

# Infer scripts director
scripts.dir <- dirname(gsub('--file=', '', args[4]))
utils.dir <- paste0(scripts.dir, '/../../util/')

args <- commandArgs(trailingOnly=TRUE)

# Load libraries and functions
source(paste0(utils.dir, 'helper_functions.r'))
source(paste0(utils.dir, 'pipeline_functions.r'))
genome_name <- if (length(args) >= 5) args[5] else "BSgenome.Hsapiens.UCSC.hg38"
message(paste("Loading Specified BSgenome library", genome_name, "..."))
suppressMessages(library(genome_name, character.only = TRUE))

# References - R objects for CpG and GpC tiles for custom genome
cpg_tiles.path <- paste0('/seq/epiprod02/Justin/genomes/nanopore_corrected/R_objects/', genome_name, '.all_cpg_tiles.rds')
gpc_tiles.path <- paste0('/seq/epiprod02/Justin/genomes/nanopore_corrected/R_objects/', genome_name, '.all_gpc_tiles.rds')

# Read methylation bedgraph and store data
message('Loading methylation BED file...')
gr <- import.bedGraph(args[1], extraCols=c(meth='integer', total='integer'),
				 colnames=c('chrom', 'start', 'end', 'score', 'meth', 'total'))
gr <- keepStandardChromosomes(gr, pruning.mode='coarse')
gr$score <- gr$meth / gr$total

# Averaging within tiles
if(grepl('avg', args[3])){
	message('Averaging...')
	
	outfile <- paste0(tools::file_path_sans_ext(basename(args[1])), '_tiled.bedgraph')
	
	
	tiles <- readRDS(ifelse(args[2]=='CG', cpg_tiles.path, gpc_tiles.path))
	hits <- findOverlaps(tiles, gr)
	tiles$score <- NA
	tiles$score[queryHits(hits)] <- gr$score[subjectHits(hits)]

	export.bedGraph(sort(tiles[!is.na(tiles$score)]), outfile)
	message(sprintf("Output successfully written to %s", outfile))
}

# Smoothing
if(grepl('Smooth', args[3])){
	message('Smoothing...')

	write_smooth_tdf(gr, args[4], ifelse(args[2]=='CG', cpg_tiles.path, gpc_tiles.path),
					 paste0(tools::file_path_sans_ext(basename(args[1])), '_smooth.bedgraph'))
}
