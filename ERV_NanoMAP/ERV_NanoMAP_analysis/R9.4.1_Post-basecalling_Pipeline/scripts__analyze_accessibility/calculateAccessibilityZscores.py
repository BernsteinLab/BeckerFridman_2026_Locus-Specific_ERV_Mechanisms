#!/usr/bin/env Python3

#### Script: calculateAccessibilityZscores.py
#### Justin S. Becker
#### Takes in tables of average accessibility signals (open runs) per element and calculates z-scores
####		If multiple input files, merges into a single table.

# Input table requirements:
#	- Tab-delimited
#	- Element Name in 4th column
#	- Average accessibility signal (open runs) per element in the 5th column
#	- Average coverage per element in the 6th column
#	- Assumes also that element names are also included in the annotation file of 5'LTR repeat types

# USAGE: Python3 calculateAccessibilityZscores.py [ERV BED] [5'LTR annotations] [Sample-Specific Table(s) of Accessibility Signal and Coverage per ERV]

import sys
import numpy as np

# The main function
def main(args):
	# Parse command-line arguments and check that files can be opened
	usage_string = '\nUSAGE: Python3 ' + args[0].split('/')[-1] + ' [ERV BED] [5\'LTR annotations]' +\
		' [Sample-Specific Table(s) Accessibility Signal and Coverage per ERV]'
	if len(args) < 4:
		sys.exit(usage_string)
	erv_file = args[1]; f = open(erv_file); f.close()
	ltr_file = args[2]; f = open(ltr_file); f.close()
	files = args[3:]
	for file in files:
		f = open(file); f.close
	num_reps = len(files)
	samples = [file[:-4].replace('AverageOpenRunSignal_PerERVProvirusFirst500bp_', '') for file in files]
	
	# Collecting signal & coverage values per sample, and then calculating z-score
	coverage, signal, zscores = dict(), dict(), dict()
	averages, stdevs = list(), list()
	for i in range(num_reps):
		f = open(files[i])
		lines = f.readlines(); f.close()
		thisRepSignals = list()
		for line in lines[1:]:
			t = line.rstrip('\n').split('\t')
			provirus = t[3]
			if provirus not in signal:
				signal[provirus] = [''] * num_reps
				coverage[provirus] = [''] * num_reps
				zscores[provirus] = [''] * num_reps
			signal[provirus][i] = t[4]
			coverage[provirus][i] = t[6]
			thisRepSignals.append( float(t[4]) )
		averages.append( np.mean(thisRepSignals) )
		stdevs.append( np.std(thisRepSignals) )
		for provirus in zscores:
			if signal[provirus][i] != '':
				thisZscore = ( float(signal[provirus][i]) - averages[-1] ) / stdevs[-1]
				zscores[provirus][i] = str(round(thisZscore, 3))
	
	# Printing summary statistics for each sample - Accessibility Avg and STDev, and threshold for z-score of 3
	for i in range(num_reps):
		if i == 0:
			print('SAMPLE\tOpenRunAvg\tOpenRunSTDev\tCutoffForZscore3')
		zscore3 = averages[i] + (3 * stdevs[i])
		print(samples[i] + '\t' + str(round(averages[i], 5)) + '\t' + str(round(stdevs[i], 5)) + '\t' + str(round(zscore3, 5)))
	
	# Getting coordinates of all ERVs (sorted list)
	ervs = list()
	f = open(erv_file)
	lines = f.readlines(); f.close()
	for line in lines:
		ervs.append( line.rstrip('\n').split('\t') )
		
	# Collecting the repeat type of the 5'LTR for all ERV proviruses that have 5'LTRs
	ltrs = dict()
	f = open(ltr_file)
	lines = f.readlines(); f.close()    
	for line in lines:
		t = line.rstrip('\n').split('\t')
		erv, ltr_family = t[3], t[6]
		ltrs[ erv ] = ltr_family
		
	# Write ERVs that have data to output file, maintaining their sort order
	output_name = 'SampleSummary_OpenRunAverageAndZscores_andAverageCoverage_PerERVProvirusFirst500bp.txt'
	if num_reps == 1:
		output_name = samples[0] + '_' + output_name
	output = open(output_name, 'w')
	header = 'chrom\terv_start\terv_stop\terv_provirus\terv_length\terv_strand'
	header += '\t5pLTR_type'
	header += '\t' + '\t'.join([s + '_Coverage' for s in samples])
	header += '\t' + '\t'.join([s + '_Signal' for s in samples])
	header += '\t' + '\t'.join([s + '_Zscore' for s in samples])
	w = output.write(header + '\n')
	for erv in ervs:
		provirus = erv[3]
		if provirus in signal:
			w = output.write('\t'.join(erv))
			w = output.write('\t' + ltrs.get(provirus, ''))
			w = output.write('\t' + '\t'.join(coverage[provirus]))
			w = output.write('\t' + '\t'.join(signal[provirus]))
			w = output.write('\t' + '\t'.join(zscores[provirus]) + '\n')
			
	output.close()
	print('Successfully wrote file: ' + output_name)

# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
