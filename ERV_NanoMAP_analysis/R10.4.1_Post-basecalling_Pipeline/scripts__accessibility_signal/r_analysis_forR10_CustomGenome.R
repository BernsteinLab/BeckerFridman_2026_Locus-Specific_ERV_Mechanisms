# Modified version of original "r_analysis.R" script by Kevin Dong
# 	- Requires specification of a BSgenome library, allowing input of a custom genome
#		- Assumes GCG strand object can be found at path: "/seq/epiprod02/Justin/genomes/nanopore_corrected/R_objects/[BSgenome_library].gcg_strands.rds"
# 	- Also modified script so that threshold for merging methylation sites is a distance of 1 (aka, no merging) -- for R10.4.1 chemistry / Dorado output
# Justin Becker, 03-01-2025

# Call this script with loci BED filename (args[1]),
# CpG BED file (args[2]), GpC BED file (args[3]),
# and specified BSgenome library (args[4])

args <- commandArgs(trailingOnly=F)

# Infer scripts director
scripts.dir <- dirname(gsub('--file=', '', args[4]))
utils.dir <- paste0(scripts.dir, '/../../util/')

args <- commandArgs(trailingOnly=TRUE)

# Load libraries and functions
source(paste0(utils.dir, 'helper_functions.r'))
source(paste0(utils.dir, 'pipeline_functions.r'))
genome_name <- args[4]
message(paste("Loading Specified BSgenome library", genome_name, "..."))
library(genome_name, character.only = TRUE) #load custom BSgenome library; hg38 reference version "BSgenome.Hsapiens.UCSC.hg38"
suppressMessages(library("doParallel"))
suppressMessages(library("foreach"))
suppressMessages(library("GenomicFeatures"))
suppressMessages(library("Gviz"))
suppressMessages(library("org.Hs.eg.db"))

genome <- get(genome_name)
cl <- makeCluster(16, outfile='log.txt') #TODO: parameterize
registerDoParallel(cl)

# References
gcg.path <- paste0('/seq/epiprod02/Justin/genomes/nanopore_corrected/R_objects/', genome_name, '.gcg_strands.rds') #GCG strand R-object for custom genome

# Load files and write RDS files
gcg <- readRDS(gcg.path)
loci <- import.bed(args[1])
cpg.bed <- args[2]
cpg.out <- gsub("_cpg_methylation_reads.bed", "_hcg_reduc.rds", cpg.bed)
gpc.bed <- args[3]
gpc.out <- gsub("_gpc_methylation_reads.bed", "_gch_reduc.rds", gpc.bed)
prefix <- gsub("_cpg_methylation_reads.bed", "", cpg.bed)

message("Importing CpG files...")
# Skip if previously done
hcg <- tryCatch(readRDS(cpg.out), error=function(e){return(NULL)})
if (is.null(hcg)){
	cpg <- readMethyl(cpg.bed, 'CG')
	hcg <- exclude_gcg(cpg[cpg %over% loci], gcg, 'CG')

	# Remove for memory
	rm(cpg)
	saveRDS(hcg, file=cpg.out, version=2)
}

message("Importing GpC files...")
# Skip if previously done
gch <- tryCatch(readRDS(gpc.out), error=function(e){return(NULL)})
if (is.null(gch)){
	gpc <- readMethyl(gpc.bed, 'GC')
	gch <- exclude_gcg(gpc[gpc %over% loci], gcg, 'GC')

	# Remove for memory
	rm(gpc)
	saveRDS(gch, file=gpc.out, version=2)
}

# Save 
short_c <- 80
long_c <- 80
linker <- 80

message("Saving methylation matrices...")
tic <- Sys.time()
tmp <- foreach(i=seq(length(loci)), .packages=c(genome_name)) %dopar% {
	locus <- loci[i]
	
	message(paste(i, locus$name))

	CpG <- diNT(locus, 'CG')
	GpC <- diNT(locus, 'GC')

	GCG <- CpG[CpG %over% GpC]
	CGC <- findCGC(locus)

	meMat.cg <- meMat(locus, hcg, CpG)
	meMat.gc <- meMat(locus, gch, GpC)

	if (nrow(meMat.gc) == 0){
		message("0 Coverage")
		return(NULL)
	}

	groups <- findGroups(locus, thresh=1) #modified for R10.4.1/dorado data, to suppress merging of nearby sites

	CpG_mer <- groups[groups %over% CpG]
	GpC_mer <- shift(groups[shift(groups,1) %over% GpC],1)

	# Tally GCG
	CpG_mer$tot <- tallyHits(CpG_mer, CpG)

	CpG_mer$gcg_p <- tallyHits(CpG_mer, GCG)
	CpG_mer$gcg_p[is.na(CpG_mer$gcg_p)] <- 0

	CpG_mer$gcg_m <- tallyHits(CpG_mer, resize(CGC, width=1, fix='start'))
	CpG_mer$gcg_m[is.na(CpG_mer$gcg_m)] <- 0

	GpC_mer$tot <- tallyHits(GpC_mer, GpC)

	GpC_mer$gcg_p <- tallyHits(GpC_mer, GCG)
	GpC_mer$gcg_p[is.na(GpC_mer$gcg_p)] <- 0

	GpC_mer$gcg_m <- tallyHits(GpC_mer, resize(CGC, width=1, fix='start'))
	GpC_mer$gcg_m[is.na(GpC_mer$gcg_m)] <- 0
	
	CpG_mer$p <- (CpG_mer$gcg_p / CpG_mer$tot) < 0.5
	CpG_mer$m <- (CpG_mer$gcg_m / CpG_mer$tot) < 0.5
	GpC_mer$p <- (GpC_mer$gcg_p / GpC_mer$tot) < 0.5
	GpC_mer$m <- (GpC_mer$gcg_m / GpC_mer$tot) < 0.5
	CpG_fil <- CpG_mer[(CpG_mer$gcg_p / CpG_mer$tot) < 0.5 | 
					   (CpG_mer$gcg_m / CpG_mer$tot) < 0.5]
	GpC_fil <- GpC_mer[(GpC_mer$gcg_p / GpC_mer$tot) < 0.5 | 
					   (GpC_mer$gcg_m / GpC_mer$tot) < 0.5]
	
	meMat.cg.f <- mergeMat(meMat.cg, CpG, CpG_fil, strands=T)
	meMat.gc.f <- mergeMat(meMat.gc[dev(meMat.gc) < 0.3 & rowMeans(meMat.gc, na.rm=T) > 0.02,,drop=F], 
						   GpC, GpC_fil, strands=T)
	
	if (nrow(meMat.gc.f) == 0){
		message("SKIP")
		return(NULL)
	}
	
	# Determine closed runs in NA aware manner
	closed_runs <- apply(meMat.gc.f, 1, function(row){
		nas <- findRuns(as.logical(row), val=NA)
		closed <- findRuns(as.logical(row), val=0)
		if (nrow(closed) == 0){
			return(data.frame())
		}
		stitched <- stitchRuns(closed, nas)
		stitchedDist(stitched, GpC_fil)  
	})

	# Infer open runs from closed runs
	open_runs <- lapply(closed_runs, function(closed_run){
		if (nrow(closed_run) > 1){
			starts <- closed_run$ends[-nrow(closed_run)]
			starts[starts %% 1 == 0] <- starts[starts %% 1 == 0] + 1
			ends <- closed_run$starts[-1]
			ends[ends %% 1 == 0] <- ends[ends %% 1 == 0] - 1
			temp.df <- data.frame(starts=starts, ends=ends)
			minDist <- runDistMin(temp.df, GpC_fil)
			maxDist <- runDistMax(temp.df, GpC_fil)
			cov <- ends - starts
			start <- closed_run$end[-nrow(closed_run)]
			end <- closed_run$start[-1]
			dist <- end-start + 1
			left <- closed_run$dist[-nrow(closed_run)]
			right <- closed_run$dist[-1]
			
			df <- data.frame(starts=starts, ends=ends, cov=cov, start=start, end=end, 
							 dist=dist, minDist=minDist, maxDist=maxDist, left=left, 
							 right=right)
			return(df)
		}
		return(data.frame())
	})

	save(CpG_fil, GpC_fil, meMat.cg.f, meMat.gc.f, closed_runs, open_runs, 
		 file=sprintf('rdata/%s-run.RData', loci$name[i]), version=2)
	
	return(NULL)
}
toc <- Sys.time()
print(toc - tic)

message("Saving run matrices")
tic <- Sys.time()
tmp <- foreach(i=seq(length(loci))) %dopar% {
	locus <- loci[i]
	message(paste(i, locus$name))
	test <- tryCatch(load(sprintf('rdata/%s-run.RData',locus$name)), 
					 error=function(e){return(NULL)}, 
					 warning=function(w){message(paste0(locus$name, ' empty'))})
    
    if (is.null(test)){
        return(NULL)
    }
	open_run.qc <- sapply(open_runs, function(el){sum(el$dist > 500)})

	if(sum(open_run.qc < 2) == 0){
		return(NULL)
	}
	# Create GRanges from run data frames
	closed.df <- do.call(rbind, closed_runs[open_run.qc < 2])

	if (nrow(closed.df) == 0){
		closed.gr <- GRanges()
	} else {
		closed.gr <- GRanges(seqnames(locus), IRanges(closed.df$start, closed.df$end))
		closed.gr$dist <- closed.df$dist
		closed.gr$minDist <- closed.df$minDist
		closed.gr$maxDist <- closed.df$maxDist
	}
	
	open.df <- do.call(rbind, open_runs[open_run.qc < 2])

	if (nrow(open.df) == 0){
		open.gr <- GRanges()
	} else {
		open.gr <- GRanges(seqnames(locus), IRanges(open.df$start, open.df$end))
		open.gr$dist <- open.df$dist
		open.gr$minDist <- open.df$minDist
		open.gr$maxDist <- open.df$maxDist

		open.gr$left <- open.df$left
		open.gr$right <- open.df$right
	}

	# Tiles
	tiles <- tile(locus, width=5)[[1]]
	tiles <- resize(tiles, width=1, fix='center')

	# Calculate total run coverage
	tiles$tot <- tallyHits(tiles, c(open.gr, closed.gr, ignore.mcols=T))
	
	# Calculate filtered open run coverage
	tiles$open <- tallyHits(tiles, open.gr[!(open.gr$dist < linker & 
											 open.gr$right > long_c & 
											 open.gr$left > long_c)])
	
	tiles$closed <- tallyHits(tiles, closed.gr[closed.gr$dist <= short_c])

	runMat.open <- runMat(meMat.gc.f, GpC_fil, open_runs, locus, 5, 'open')
	runMat.linker <- runMat(meMat.gc.f, GpC_fil, open_runs, locus, 5, 'linker')

	runMat.short <- runMat(meMat.gc.f, GpC_fil, closed_runs, locus, 5, 'short')
	runMat.mono <- runMat(meMat.gc.f, GpC_fil, closed_runs, locus, 5, 'mono')
	runMat.di <- runMat(meMat.gc.f, GpC_fil, closed_runs, locus, 5, 'di')
	runMat.tri <- runMat(meMat.gc.f, GpC_fil, closed_runs, locus, 5, 'tri')

	save(runMat.open, runMat.linker, runMat.short, runMat.mono, runMat.di, runMat.tri, 
		 tiles, open_run.qc, file=sprintf('rdata/%s-runMat.RData', locus$name), version=2)

	return(NULL)
}
toc <- Sys.time()
print(toc - tic)

# Generate BigWig Tracks
message("Generating BigWigs...")

write_bw(loci, 'open', prefix, smooth=F)
write_bw(loci, 'open', prefix,  smooth=T)
write_bw(loci, 'short', prefix,  smooth=F)

stopCluster(cl)
