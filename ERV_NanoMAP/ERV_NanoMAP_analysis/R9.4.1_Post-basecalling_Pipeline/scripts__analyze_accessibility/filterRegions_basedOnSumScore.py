#!/usr/bin/env Python3

#### Script: filterRegions_basedOnSumScore.py
#### Justin S. Becker
#### March 12, 2025
#### Filters BED file for only regions with a minimum sum of scores in another file (eg, bedtools intersect file)
####	Designed to select regions with at least a certain amount of aggregate overlapping basepairs
#		after running 'bedtools intersect -wo' with the BED file as the "a file"

# USAGE: Python3 filterRegions_basedOnSumScore.py [region BED file] [score file] [score column Python index] [cutoff sum (integer)]
#	Assumes the score is an integer and can be found in the score file in the specified column (python index)
#	Assumes the region names are listed in the 3rd index (4th column) of both input files
#	Output file format is same as input BED (filtered for regions with total score equal or greater to cutoff score),
#		but region names are trimmed of any text after '//' delimiter

import sys

# The main function
def main(args):
	### Parse command-line arguments
	usage_string = '\nUSAGE: Python3 ' + args[0].split('/')[-1] + ' [region BED file] [score file] [score column Python index] [cutoff sum (integer)]\n'
	if len(args) != 5:
		sys.exit(usage_string)
	bed_name, score_filename, score_column, cutoff_sum = args[1:]
	
	# Convert score column to an integer
	try:
		score_column = int(score_column)
	except ValueError:
		sys.exit(usage_string + '\nERROR: score column must be an integer (python index).\n')
	if score_column == 3:
		sys.exit(usage_string + '\nERROR: score column cannot be index 3, since that is where region names are expected to be found.\n')
	
	# Convert cutoff sum to an integer
	try:
		cutoff_sum = int(cutoff_sum)
	except ValueError:
		sys.exit(usage_string + '\nERROR: cutoff score should be a positive integer.\n')
	if cutoff_sum < 0:
		sys.exit(usage_string + '\nERROR: cutoff score should be a positive integer.\n')
	
	# Open input files
	try: 
		bed_file = open(bed_name)
	except FileNotFoundError:
		sys.exit(usage_string + '\nERROR: input BED file not found.\n')
	try:
		score_file = open(score_filename)
	except FileNotFoundError:
		sys.exit(usage_string + '\nERROR: input score file not found.\n')	
	
	# Construct output filename
	output_name = score_filename.replace('_Overlapping', '_AtLeast' + str(cutoff_sum) + 'bpOverlapping')
	if output_name == score_filename:
		output_name = score_filename[:-4] + '_AtLeast' + str(cutoff_sum) + '.bed'
	
	### Main algorithm
	# Total the scores associated with each element in the score file
	score_lines = score_file.readlines(); score_file.close()
	element_scores = dict()
	for line in score_lines:
		t = line.rstrip('\n').split('\t')
		element, score = t[3], int(t[score_column])
		element_scores[element] = score + element_scores.get(element, 0)

	# Re-write BED file, now only including elements whose total score equals or exceeds the cutoff score
	bed_lines = bed_file.readlines(); bed_file.close()
	output = open(output_name, 'w')
	for line in bed_lines:
		t = line.rstrip('\n').split('\t')
		if element_scores.get(t[3], -1) >= cutoff_sum:
			t[3] = t[3].split('//')[0]
			w = output.write('\t'.join(t) + '\n')
		
	output.close()
	print('Wrote file: ' + output_name)

# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
