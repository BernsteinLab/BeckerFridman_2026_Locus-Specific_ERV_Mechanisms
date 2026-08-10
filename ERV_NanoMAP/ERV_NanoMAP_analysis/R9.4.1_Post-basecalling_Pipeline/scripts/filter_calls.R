# Call this script with loci BED filename (args[1])
# methylation calls file (args[2]),
# and output filename (args[3])

args <- commandArgs(trailingOnly=T)

suppressMessages(library("data.table"))
suppressMessages(library("rtracklayer"))

loci <- import.bed(args[1])
calls <- fread(args[2])

gr <- GRanges(calls$chromosome, IRanges(calls$start + 1, calls$start))

subset <- calls[gr %over% loci,]

write.table(subset, file=args[3], row.names=F, quote=F, sep='\t')
