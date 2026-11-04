#!/usr/bin/env Python3

#### Script: readLevelMethylationCalls_toBED.py
#### Justin S. Becker
#### January 5, 2025
#### Reformats read-level methylation calls (from modkit extract) to BED file format.
####	Coordinates will specify position of modified cytosine on reference strand (so + and - strands give same coordinate)


# USAGE: Python3 readLevelMethylationCalls_toBED.py ['modkit extract' OUTPUT FILE] [CpG or GpC] [SAMPLE NAME]
# 	Assumes the following information in the provided modkit file:
#		- * Assumes a single header line (will be skipped) *
#		- Read ID is in column 1 (python index 0)
#		- Chromosomal coordinate (per modkit extract format) is in column 3 (python index 2).
#				- NOTE: minus strand reads give coordinate for reference-strand G / minus-strand C
#		- Chromosome is in column 4 (python index 3)
#		- Read strand is in column 6 (python index 5)
#		- Methylation quality/probability is in column 11 (python index 10)
#		- Modification code (eg, 'm' for methylation) is in column 12 (python index 11)
#		- Query kmer (or basecalled kmer sequence) is in column 15 (python index 14), with the modified base as the 3rd letter

# Output file format: BED6 file
#		- Coordinates will be for reference/top-strand C, even for minus-strand reads (so will be adjusted from input modkit coordinates)
#		- 4th column will be read ID
#		- 5th column will contain either '0' (for unmethylated) or '1' (for methylated)
#		- 6th column will give strand
#		- Will maintain order from modkit output (not sorted by coordinate)

import sys

# The main function
def main(args):
	# Parse command-line arguments
	usage_string = '\nUSAGE: Python3 ' + args[0].split('/')[-1] + ' [\'modkit extract\' OUTPUT FILE] [CpG or GpC] [SAMPLE NAME]\n'
	if len(args) != 4:
		sys.exit(usage_string)
	modCalls_filename, motif, sample_name = args[1:]
	motif = motif.lower()
	if motif == 'cpg': # If CpG-context methylation calling specified:
		strand_adjust = -1 #the coordinates of minus-strand sites will be DECREASED by 1 in the output BED (to match reference/top strand C)
	elif motif == 'gpc': # If GpC-context methylation calling specified:
		strand_adjust = 1  #the coordinates of minus-strand sites will be INCREASED by 1 in the output BED (to match reference/top strand C)
	else:
		sys.exit(usage_string + '\nERROR: Either \"CpG\" or \"GpC\" methylation calling must be specified.\n')
	try: 
		f = open(modCalls_filename)
	except FileNotFoundError:
		sys.exit(usage_string + '\nERROR: input file not found.\n')
	output_name = sample_name + '_' + motif + '_methylation_reads.bed'
	output = open(output_name, 'w')
	
	# Main algorithm: for each line/modification call, reorder columns and round methylation probability to 1 or 0
	line = f.readline()
	line = f.readline() # skip header
	while line != '':
		t = line.split('\t')
		read_id = t[0]
		coord = int(t[2]) # chromosomal coordinate according to 'modkit extract' format
		chrom = t[3]
		strand = t[5]
		methylProb = round(float(t[10])) #Round probability to integer (0 or 1)
		mod_code = t[11]
		if mod_code != 'm':
			sys.exit('Non-methyl modification reported on line:\n' + line + 'Exiting...')		
		query_kmer = t[14]
		if query_kmer[2] != 'C':
			sys.exit('Non-cytosine basecall reported on line:\n' + line + 'Exiting...')
		if strand == '-':
			coord += strand_adjust
		w = output.write('\t'.join( [chrom, str(coord), str(coord + 1), read_id, str(methylProb), strand] ) + '\n')
		line = f.readline()
	
	f.close()
	output.close()

# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
