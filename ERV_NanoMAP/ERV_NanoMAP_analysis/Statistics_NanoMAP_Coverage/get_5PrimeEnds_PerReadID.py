#!/usr/bin/env Python3

# Justin S. Becker
# Takes BED files of read alignments and creates BED file of 5' nucleotides per READ ID
#		Eg, the first nucleotide for + strand reads, and the last nucleotide for - strand reads

# Input requirements:
#	- BED file(s) with 6 columns; read ID is assumed in 4th column and strand must be in 6th column
#	- NOTE: If a read ID has multiple alignments, the 5' most alignment is used.
#			Alignments split across multiple chromosomes will be discarded.

import sys

# The main function
def main(args):
	# parse command-line arguments
	usage_string = '\nUSAGE: Python3 ' + args[0] + ' [BED file, or list of BED files]'
	if len(args) < 2:
		sys.exit(usage_string)
	bed_files = args[1:]
	
	# run main algorithm on each file
	for file in bed_files:
		get_5Prime_Ends(file)

# Core algorithm
def get_5Prime_Ends(bed):
	# read BED
	f = open(bed)
	lines = f.readlines()
	f.close()
	
	# Find any read IDs with multiple liness in BED file (split alignments)
	read_ids, split_alignments = set(), set()
	for line in lines:
		t = line.rstrip('\n').split('\t')
		this_id = t[3]
		if this_id in read_ids:
			split_alignments.add(this_id)
		else:
			read_ids.add(this_id)
	
	# Collect the lines for any split alignments
	split_lines = dict()
	for line in lines:
		t = line.rstrip('\n').split('\t')
		this_id = t[3]
		if this_id in split_alignments:
			split_lines[this_id] = split_lines.get(this_id, []) + [ line ]
	
	# Output the lines for split alignments
	output_name = 'SplitAlignments.' + bed
	output = open(output_name, 'w')
	for split_id, lines in split_lines.items():
		for line in lines:
			w = output.write(line)
			
	output.close()
	print('Wrote file: ' + output_name)
		
# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
