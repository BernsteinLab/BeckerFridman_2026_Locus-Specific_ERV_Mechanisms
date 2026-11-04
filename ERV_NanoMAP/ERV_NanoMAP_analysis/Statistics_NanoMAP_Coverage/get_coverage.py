#!/usr/bin/env Python3

# Justin S. Becker
# Takes BED file(s) and reports aggregate BP coverage per file

# Input requirements:
#	- BED file(s) with at least 3 columns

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
		bed_coverage(file)

# Core algorithm
def bed_coverage(bed):
	# Read BED
	f = open(bed)
	lines = f.readlines()
	f.close()
	
	# Add up coverage
	coverage = 0
	for line in lines:
		t = line.rstrip('\n').split('\t')
		coverage += int(t[2]) - int(t[1])
	
	# Print file name and aggregate coverage
	print(bed + '\t' + f"{coverage:,d}")
		
# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
