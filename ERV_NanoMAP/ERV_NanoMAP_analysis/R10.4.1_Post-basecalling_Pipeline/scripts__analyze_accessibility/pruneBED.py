#!/usr/bin/env Python3

#### Script: pruneBED.py
#### Justin S. Becker
#### March 18, 2025
#### Takes a BED file of genomic domains and remove a specified number of basepairs from BOTH ENDS of each domain

# USAGE: Python3 pruneBED.py [region BED file] [# of basepairs to remove from each end] 

import sys

# The main function
def main(args):
	# Parse command-line arguments
	usage_string = '\nUSAGE: Python3 ' + args[0].split('/')[-1] + ' [region BED file] [# of basepairs to remove from each end]\n'
	if len(args) != 3:
		sys.exit(usage_string)
	bedfile, distance = args[1], args[2]
	try:
		distance = int(distance)
	except ValueError:
		sys.exit(usage_string + '\nERROR: number of basepairs must be an integer.\n')
	
	f = open(bedfile)
	line = f.readline()
	output = open(bedfile[:-4] + '.Pruned' + str(distance) + 'bp.bed', 'w')
	while line != '':
		t = line.rstrip('\n').split('\t')
		new_start = int(t[1]) + distance
		new_end = int(t[2]) - distance
		if new_end > new_start:
			t[1] = str(new_start)
			t[2] = str(new_end)
			w = output.write('\t'.join(t) + '\n')
		else:
			print('Warning - domain removed after pruning: ' + line.rstrip('\n'))
		line = f.readline()
	f.close()
	output.close()

# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
