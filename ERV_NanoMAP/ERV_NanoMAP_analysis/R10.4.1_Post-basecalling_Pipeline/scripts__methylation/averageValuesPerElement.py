#!/usr/bin/env Python3

#### Justin S. Becker
#### 06-10-2025
#### Takes a table of values per genomic element (often multiple lines/values per element)
#### 	and computes the average value per element. Not weighted by genomic length.

# Input file requirements
#	- Tab-delimited, without header
#	- Assumes element names are in the 4th column (python index 3)
#	- Requires specification of the column containing values (specifying column '10' will mean python index 9)

import sys
import numpy as np

# The main function
def main(args):
	usage_string = '\nUSAGE: Python3 ' + args[0] + '[INPUT FILE] [VALUE COLUMN] [MIN_NUM_SITES_PER_ELEMENT] [OUTPUT_FILE]\n'
	if len(args) != 5:
		sys.exit(usage_string)
	
	# parse command-line arguments
	intersection_file = args[1]
	value_column = int( args[2] ) - 1
	min_num_sites = int( args[3] )
	output_file = args[4]
	
	# read input "intersection file" and keep track of the methylation scores per element
	scores = dict()
	f = open(intersection_file)
	line = f.readline()
	while line != '':
		t = line.rstrip('\n').split('\t')
		element, this_score  = t[3], float( t[value_column] )
		try:
			scores[element].append(this_score)
		except KeyError:
			scores[element] = [ this_score ]
		line = f.readline()
	f.close()
	
	# initialize output file and header
	output = open(output_file, 'w')
	output.write('element\tnum_sites\tavg_value\n')
	
	# for each element, write the average of the sites (per section) and the number of sites per section
	num_elements = 0
	for element in sorted(scores.keys()):
		num_sites = len(scores[element])
		if num_sites >= min_num_sites:
			num_elements += 1
			avg_score = round(np.mean(scores[element]), 3)
			w = output.write(element + '\t' + str(num_sites) + '\t' + str(avg_score) + '\n')

	output.close()
	print('Reported methylation values for ' + str(num_elements) + ' elements.\n')

# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
