#!/usr/bin/env Python3

# Justin S. Becker
# Takes a BED file of genomic regions and distributes them among a specified number of files,
#		such that the resulting BED files have roughly even coverage, but maintaining order.

import sys, os

# The main function
def main(args):
	# Parse command-line arguments
	usage_string = '\nUSAGE: Python3 ' + args[0] + ' [BED file] [Number of files to create]\n'
	if len(args) != 3:
		sys.exit(usage_string)
	bed_file = args[1]
	num_files_string = args[2]
	try:
		num_files = int(num_files_string)
	except ValueError:
		sys.exit(usage_string) 
	
	# Read input BED file
	f = open(bed_file)
	lines = f.readlines()
	f.close()
	
	# Calculate total coverage
	coverage = 0
	for line in lines:
		t = line.rstrip('\n').split('\t')
		coverage += int(t[2]) - int(t[1])
	print('\nInput file has total coverage\t' + f"{coverage:,d}")
	
	# Calculate ideal coverage per each output file
	coverage_limit = coverage / float(num_files)
	coverage_limit_int = round(coverage_limit)
	print('Resulting files will have average coverage\t' + f"{coverage_limit_int:,d}")
	
	# Construct output file prefix
	output_prefix = bed_file.split('/')[-1]
	if output_prefix[-4:] == '.bed':
		output_prefix = output_prefix[:-4]
	output_prefix += '.'
	
	# Initialize first subgenome
	subgenome_counter = 1
	subgenome_counter_string = "subgenome_" + "{:03d}".format(subgenome_counter)
	os.makedirs(subgenome_counter_string, exist_ok=True)
	output = open(subgenome_counter_string + '/' + output_prefix + subgenome_counter_string + '.bed', 'w')
	
	# Core algorithm
	coverage_tracker = 0
	for line in lines:
		if coverage_tracker > coverage_limit: #switch to new output file once coverage limit reached 
			output.close()
			coverage_tracker = 0
			subgenome_counter += 1
			subgenome_counter_string = "subgenome_" + "{:03d}".format(subgenome_counter)
			os.makedirs(subgenome_counter_string, exist_ok=True)
			output = open(subgenome_counter_string + '/' + output_prefix + subgenome_counter_string + '.bed', 'w')	
		t = line.rstrip('\n').split('\t')
		coverage_tracker += int(t[2]) - int(t[1])
		w = output.write(line)
	output.close()
	print('\nSuccessfully divided BED file into ' + str(subgenome_counter) + ' subgenomes.\n')

# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
