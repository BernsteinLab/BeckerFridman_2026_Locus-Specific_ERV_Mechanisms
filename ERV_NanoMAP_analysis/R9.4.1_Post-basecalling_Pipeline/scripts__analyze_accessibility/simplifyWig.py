#!/usr/bin/env Python3

#### Script: simplifyWig.py
#### Justin S. Becker
#### March 18, 2025
#### Removes genome-section header lines from a WIG file, producing a bedgraph/wig file with just genomic bins

# USAGE: Python3 simplifyWig.py [WIG file] 

import sys

# The main function
def main(args):
	# Parse command-line arguments
	usage_string = '\nUSAGE: Python3 ' + args[0].split('/')[-1] + ' [WIG file]\n'
	if len(args) != 2:
		sys.exit(usage_string)
	wigfile = args[1]
	
	f = open(wigfile)             
	line = f.readline()
	output = open(wigfile[:-4] + '.JustBins.wig', 'w')
	while line != '':
		if line[0] != '#':
			w = output.write(line)
		line = f.readline()
	f.close()
	output.close()

# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
