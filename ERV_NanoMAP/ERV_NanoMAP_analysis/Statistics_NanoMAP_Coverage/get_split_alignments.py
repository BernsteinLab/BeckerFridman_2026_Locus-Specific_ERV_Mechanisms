#!/usr/bin/env Python3

# Justin S. Becker
# Takes BED file(s) of read alignments and creates new BED file(s) containing only "split alignments,"
#		where split alignments are multiple alignments (multiple lines) for the same read ID

# Input requirements:
#	- BED file(s) with 4 columns; read ID is assumed in 4th column

import sys

# The main function
def main(args):
	# Parse command-line arguments
	usage_string = '\nUSAGE: Python3 ' + args[0] + ' [BED file, or list of BED files]'
	if len(args) < 2:
		sys.exit(usage_string)
	bed_files = args[1:]
	
	# Run main algorithm on each file
	for file in bed_files:
		get_split_alignments(file)

# Core algorithm
def get_split_alignments(bed):
	# Read BED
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
	print('\nWrote file: ' + output_name)
	
	# Report rate at which read IDs have split alignments
	split_alignment_rate = round(100 * len(split_alignments) / float(len(read_ids)), 2)
	print('\tSplit alignment rate: ' + str(split_alignment_rate) + '%')
		
# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
