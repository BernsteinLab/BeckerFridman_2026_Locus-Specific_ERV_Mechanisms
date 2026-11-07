#!/usr/bin/env Python3

#### Script: get5PrimeEnds.py
#### Justin S. Becker
#### 07-09-2022
#### Takes a BED file of genomic regions, and makes a BED file of just the 5'-most basepair of reach region

# USAGE: Python3 [PATH]/get5PrimeEnds.py [input BED]

# Input requirements:
#	- Input file must be formatted as a BED file with at least 6 columns
#	- Strand information must be provided on each line (in the 6th column)

# Note: Original coordinates of the genomic region are saved in the 4th column of the output file: "[start]-[stop]"

import sys

# global variables
usage_string = '\nPython3 [PATH]/get5PrimeEnds.py [input BED]\n'

# The main function
def main(args):
	# parse command-line arguments
	if len(args) != 2: #if incorrect number of command-line arguments
		sys.exit(usage_string)
	bed_file = args[1]
	
	# open input and output files
	f = open(bed_file)
	line = f.readline()
	outputFileName = '.'.join( bed_file.split('.')[:-1] ) + '.CutSites.bed'
	w = output = open(outputFileName, 'w')
	
	# main algorithm
	while line != '':
		t = line.rstrip('\n').split('\t')
		if len(t) < 6:
			sys.exit('\nERROR! Input file must have at least 6 columns on every line.\n')
		w = output.write(t[0] + '\t')
		if t[5] == '+':
			w = output.write(t[1] + '\t' + str(int(t[1]) + 1) + '\t')
		elif t[5] == '-':
			w = output.write(str(int(t[2]) - 1) + '\t' + t[2] + '\t')
		else:
			sys.exit('\nERROR! Not all lines have strand information in 6th column. Exiting.\n')
		w = output.write('-'.join(t[1:3]) + '\t')
		w = output.write('\t'.join(t[4:]) + '\n')
		line = f.readline()
		
	# close input and output files
	f.close()
	output.close()
    
# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
