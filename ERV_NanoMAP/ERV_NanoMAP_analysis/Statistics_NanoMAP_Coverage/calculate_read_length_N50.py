#!/usr/bin/env Python3

# Justin S. Becker
# takes BED files of read alignments and calculates read length N50 (and other percentiles)

# Input requirements:
#	- BED file(s) with at least 4 columns; 4th column is assumed to be read ID
#	- NOTE: read lengths from the same read ID will be summed together into a single read

# USAGE: python calculate_read_length_N50.py ${NANOMAP_EXPERIMENT_NAME}.filtered.bed > ReadLengthAnalysis_${NANOMAP_EXPERIMENT_NAME}.txt

import sys

# Global variables
percentiles = [0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90]

# The main function
def main(args):
	# parse command-line arguments
	usage_string = '\nUSAGE: Python3 ' + args[0] + ' [BED file, or list of BED files]'
	if len(args) < 2:
		sys.exit(usage_string)
	bed_files = args[1:]

	# print header that includes various percentile cutoffs
	percentiles.sort() #enforce ascending percentile order
	n_values = [ 'N' + str(int(100*p)) for p in percentiles]
	print('FILE\tNum_Read_IDs\tTotal_coverage\t%Split_alignments\t' + '\t'.join(n_values))
	
	# run main algorithm on each file
	for file in bed_files:
		get_N50(file)

# Core algorithm
def get_N50(bed):
	# read BED
	f = open(bed)
	lines = f.readlines()
	f.close()
	
	# Tally up lengths per read ID and total sequence coverage
	total_length = 0
	lengths_per_id = dict()
	split_read_ids = set() # keep track of read IDs that have multiple split alignments
	for line in lines:
		t = line.rstrip('\n').split('\t')
		read_id = t[3]
		length = int(t[2]) - int(t[1])
		total_length += length
		if read_id in lengths_per_id:
			lengths_per_id[read_id] += length
			split_read_ids.add(read_id)
		else:
			lengths_per_id[read_id] = length
	
	# report filename, number of read IDs, and total sequence coverage
	num_read_ids = len(lengths_per_id)
	print(bed + '\t' + f"{num_read_ids:,d}" + '\t' + f"{total_length:,d}", end='')
	
	# report percentage of read IDs that are split into multiple alignments
	split_alignment_rate = round(100 * len(split_read_ids) / float(num_read_ids), 2)
	print('\t' + str(split_alignment_rate) + '%', end='')
	
	# Determine the length cutoffs that correspond to the percentiles times to the total coverage
	cutoffs = [round(total_length * p) for p in percentiles]
	
	# Make list of read lengths, sorted in descending order
	read_lengths = sorted( lengths_per_id.values(), reverse = True)
	
	# Loop through the read lengths (descending order), printing them whenever a cutoff value is reached
	i = 0 # index in the list of cutoffs/percentiles
	length_so_far = 0
	for read in read_lengths:
		length_so_far += read
		while length_so_far >= cutoffs[i]:
			print('\t' + f"{read:,d}", end='')
			i += 1
			if i == len(cutoffs):
				print()
				return

# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
