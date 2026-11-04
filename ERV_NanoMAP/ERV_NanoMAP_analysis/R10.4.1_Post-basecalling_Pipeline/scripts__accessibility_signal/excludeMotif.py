#!/usr/bin/env Python3

#### Script: excludeMotif.py
#### Justin S. Becker
#### Filters TSV file of methylation calls to remove cytosines at specified motifs

# USAGE: Python3 excludeMotif.py [METHYLATION_TSV] [MOTIF_BED] [OUTPUT_TSV_NAME]
# 	Input requirements:

import sys

# The main function
def main(args):
	# Parse command-line arguments
	usage_string = '\nUSAGE: Python3 ' + args[0].split('/')[-1] + ' [METHYLATION_TSV] [MOTIF_BED] [OUTPUT_TSV_NAME]\n'
	if len(args) != 4:
		sys.exit(usage_string)
	tsv, motif_file, output_name = args[1:]
	
	# Make nested dictionary of motifs to exclude
	f = open(motif_file)
	line = f.readline()
	motifs = dict()
	motifs['+'] = dict()
	motifs['-'] = dict()
	while line != '':
		t = line.rstrip('\n').split('\t')
		chrom, pos, strand = t[0], t[1], t[5]
		try:
			motifs[strand][chrom].add(pos)
		except KeyError:
			motifs[strand][chrom] = { pos }
		line = f.readline()	
	f.close()

	# Main algorithm: Filter TSV file to remove sites matching motif
	f = open(tsv)
	line = f.readline()
	output = open(output_name, 'w')
	w = output.write(line) #write header
	line = f.readline()
	num_excluded = 0
	while line != '':
		t = line.split('\t')
		chrom, pos, strand = t[3], t[2], t[5]
		if pos not in motifs[strand][chrom]:
			w = output.write(line)
		else:
			num_excluded += 1
		line = f.readline()
	f.close()
	output.close()
	print('Wrote file: ' + output_name)
	print('Excluded a total of ' + str(num_excluded) + ' methylation sites/lines.')	

# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
