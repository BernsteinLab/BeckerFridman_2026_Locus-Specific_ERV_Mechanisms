#!/usr/bin/env Python3

# Justin S. Becker
# Filters a BED file based on a minimum interval length, and names/numbers the intervals that pass this filter

# USAGE: Python3 filterBED_length.py [BED file] [Minimum Length] [Interval Name Prefix]

# Results written to standard output
# Intervals are numbered in the order they are written, with name format: [PREFIX]_#[X]

import sys

# The main function
def main(args):
	# Parse command-line arguments
	usage_string = '\nUSAGE: Python3 ' + args[0] + ' [BED file] [Minimum Length] [Interval Name Prefix]\n'
	if len(args) != 4:
		sys.exit(usage_string)
	bed, length_cutoff, prefix = args[1:]
	try:
		cutoff = int(length_cutoff)
	except ValueError:
		sys.exit(usage_string + 'Minimum Length must be an integer.\n')
	
	# Read input BED	
	f = open(bed)
	lines = f.readlines()
	f.close()
	
	# Core algorithm: print lines passing interval-length filter, and number them
	counter = 0
	for line in lines:
		t = line.rstrip('\n').split('\t')
		if int(t[2]) - int(t[1]) >= cutoff:
			counter += 1
			interval_name = prefix + "#" + str(counter)
			try:
				t[3] = interval_name
			except KeyError:
				t.append(interval_name)
			print('\t'.join(t))
	
# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
