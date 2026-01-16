#!/usr/bin/env Python3

#### Script: averageOpenRunSignal_andCoverage.py
#### Justin S. Becker
#### March 18, 2025
#### Takes in BED files of ERV Promoters intersected with Signal Values and Coverage Values,
####	and returns the average of both statistics per ERV Promoter

# Assumes:
#	- The Signal Values and Coverage Values are in the second-to-last tab of their respective files
#	- For Coverage Value file, assumes number of basepairs for that interval is listed in last column (eg, output of bedtools intersect -wo)
#	- The ERV names are listed in the 3rd column
#	- * Assumes signal bins are approximately the same size * (computes standard average, not a length-weighted average )
#			Whereas for coverage a weighted average is computed, using the number of basepairs in the last column
#	- All ERVs in the "Included ERV" BED have values for signal and coverage
#	- Output file is named for "AverageOpenRunSignal_PerERVProvirusFirst500bp", but code can be adapted for other types of elements or signals

# USAGE: Python3 averageOpenRunSignal_andCoverage.py [BED of Included ERVs] [BED of Open Run Bins Per ERV] [BED of Coverage Per ERV] [sample name]

import sys
import numpy as np

# The main function
def main(args):
	# Parse command-line arguments
	usage_string = '\nUSAGE: Python3 ' + args[0].split('/')[-1] + ' [BED of Included ERVs]' +\
					' [BED of Open Run Bins Per ERV] [BED of Coverage Per ERV] [sample name]\n'
	if len(args) != 5:
		sys.exit(usage_string)
	included_ERVs, open_run_bins, coverage_file, sample_name = args[1:]
	
	# Get path to directory for writing output file
	path = open_run_bins.split('/')
	if len(path) == 1:
		output_directory = ''
	else:
		output_directory = '/'.join(path[:-1]) + '/'
	
	# First, make a list of the Open Run Signal values per ERV Provirus First 500 bp
	signal = dict()
	f = open(open_run_bins)
	lines = f.readlines(); f.close()
	for line in lines:
		t = line.rstrip('\n').split('\t')
		provirus, score = t[3], float( t[-2] )
		try:
			signal[provirus].append( score )
		except KeyError:
			signal[provirus] = [ score ]
	
	# Second, compute the sum of [coverage * weight(# of bp)] per ERV provirus, as well as the sum of the weights
	#	To enable calculation of weighted average
	weighted_coverage, weights = dict(), dict()
	f = open(coverage_file)
	lines = f.readlines(); f.close()
	for line in lines:
		t = line.rstrip('\n').split('\t')
		provirus, coverage, num_bp = t[3], int(t[-2]), int(t[-1])
		try:
			weighted_coverage[provirus] += coverage * num_bp
			weights[provirus] += num_bp
		except KeyError:
			weighted_coverage[provirus] = coverage * num_bp
			weights[provirus] = num_bp
	
	# Finally, for each ERV Provirus First 500 bp with sufficient coverage, compute the average open run signal
	# and the weigthed average coverage, and output to a new BED file.		
	f = open(included_ERVs)
	lines = f.readlines(); f.close()
	output = open(output_directory + 'AverageOpenRunSignal_PerERVProvirusFirst500bp_' + sample_name + '.bed', 'w')
	w = output.write('chr\tstart_first500bp\tstop_first500bp\tERV_provirus\tAvgOpenRunSignal_first500bp\tERV_strand\tAvgReadCoverage_first500bp\n')
	for line in lines:
		t = line.rstrip('\n').split('\t')
		provirus = t[3]
		scores = np.array( signal[provirus] )
		avg_signal = round(np.mean(scores), 5)
		avg_coverage = round(weighted_coverage[provirus] / float(weights[provirus]), 1)
		t[4] = str(avg_signal)
		t.append( str(avg_coverage) )
		w = output.write('\t'.join(t) + '\n')
	
	output.close()

# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
