#!/usr/bin/env Python3

#### Script: poolNearbySites_v2.py
#### Justin S. Becker
#### 07-09-2022
#### Takes a sorted BED file of genomic intervals and merges/pools all intervals that are overlapping or within a certain distance.
####	- If "-s" is specified, will sum the values in the specified column (for each set of pooled genomic intervals)
####			(Column should be specified as 1 for the 1st column, 2 for the 2nd column, etc.)
####	- Otherwise, the number of merged lines is counted (for each set of pooled genomic intervals)
####	- Strand information is ignored and intervals are merged regardless of strand

# USAGE: Python3 [PATH]/poolNearbySites_v2.py [sorted BED file of genomic intervals] [maximum distance between intervals that will be merged]
#				[optional: -o OUTPUT_FILENAME] [optional: -s COLUMN_TO_SUM]

# Input requirements: tab-delimited BED must be sorted by chromosome and ascending start coordinate. Header will be automatically skipped.
# Output filename be in sorted BED format (5 columns). The number of merged/pooled lines will be written to the 5th column.

#  If the output filename is not specified with '-o', and the maximum distance between sites to be merged is greater than 0:
#		then the output file will have ending "PooledSites.Within[XXX]bp.bed"
#  If the output filename is not specified with '-o', and the maximum distance between sites to be merged is set to 0:
#		then the output file will have ending ".PooledNeighboringSites.bed"

import sys

# global variables
usage_string = '\nScript poolNearbySites_v2.py: Takes a sorted BED file of genomic intervals and merges all intervals that are overlapping or within a certain distance.\n' +\
				'\nUSAGE: Python3 [PATH]/poolNearbySites_v2.py [sorted BED file of genomic intervals] [maximum distance between intervals that will be merged] ' +\
				'[optional: -o OUTPUT_FILENAME] [optional: -s COLUMN_TO_SUM]\n\n'+\
				'\t- If \"-s\" is specified, will sum the values in the specified column (for each set of pooled genomic intervals).\n' +\
				'\t\t\t(\"-s 5\" indicates the 5th column.)\n' +\
				'\t- Otherwise, the number of merged lines is counted (for each set of pooled genomic intervals).\n' +\
				'\t- Strand information is ignored and intervals are merged regardless of strand.\n'

# The main function
def main(args):
	# parse command-line arguments
	if '-o' in args: #if an output filename was specified
		outFile_specified = True
		outFile_index = args.index('-o')
		x = args.pop(outFile_index)
		try:
			outputName = args.pop(outFile_index)
		except IndexError:
			sys.exit(usage_string + '\nOutput filename not specified.\n')
	else:
		outFile_specified = False
		
	if '-s' in args: #if values are to be summed in a specified column
		summing = True
		summing_arg_index = args.index('-s')
		x = args.pop(summing_arg_index)
		try:
			summing_column = int( args.pop(summing_arg_index) ) - 1 #converts column number to Python index (eg, 0 for column 1)
		except ValueError:
			sys.exit(usage_string + '\nSumming Column Number must be an integer.\n')
	else:
		summing = False
		unit = 1  #will add one for each line merged
		
	if len(args) !=3: #check that remaining number of arguments is correct
		sys.exit(usage_string)
	try:
		max_distance = int(args[2])
	except ValueError:
		sys.exit(usage_string + 'ERROR: distance between intervals must be an integer.\n')
	
	# Open file of domains
	filename = args[1]
	f = open(filename); line = f.readline()
	# check whether first line is a header that should be skipped
	t = line.rstrip('\n').split('\t')
	try:
		x, y = int(t[1]), int(t[2])
	except ValueError:
		line = f.readline()  #skips header
	
	# Construct output filename if it was not specified, and open output file
	if not outFile_specified:
		if max_distance == 0:
			outputName = '.'.join( filename.split('.')[:-1] ) + '.PooledNeighboringSites.bed'
		else:
			outputName = '.'.join( filename.split('.')[:-1] ) + '.PooledSites.Within' + str(max_distance) + 'bp.bed'
	output = open(outputName, 'w')
	
	# Initialize tracking variables
	chrSeen = [ '' ]  # ordered list of all chromosomes analyzed (to detect improper sorting)
	domainCount, domainCoverage = 0, 0
	
	# Loop through domains, sewing together any domains that overlap or are within max_distance base-pairs
	while line != '':
		t = line.rstrip('\n').split('\t')
		try:
			chrom, domainStart, domainStop = t[0], int(t[1]), int(t[2])
		except Exception as e:
			sys.exit('\nERROR: File not in BED format.\n')
		if summing:
			unit = getValue(t[summing_column])
		if chrom != chrSeen[-1]: #if this line is on a new chromosome
			if chrom in chrSeen:  #if "new chromosome" was previously seen, report error with file sorting
				sys.exit('\nERROR: BED file is not sorted by chromosome.\n')
			chrSeen.append(chrom)
		line = f.readline(); lastStart = domainStart
		merging_sum = unit #initiate sum among merged lines
		# keep sewing together domains until a domain is on a different chromosome or starts more than max_distance beyond domainStop
		while line != '':
			t = line.rstrip('\n').split('\t')
			try:
				chrom, start, stop = t[0], int(t[1]), int(t[2])
			except Exception as e:
				sys.exit('\nERROR: Input file not in BED format.\n')
			if chrom != chrSeen[-1]: #if new line is on another chromosome, break loop to stop sewing together domains
				break
			if start < lastStart: #if domain starts before previous domain on chromosome, report error with file sorting
				sys.exit('\nERROR: BED file is not sorted.\n')
			if start > domainStop + max_distance: #if next domain starts more than max_distance after domainStop, break loop to stop sewing together domains
				break
			domainStop = max(stop, domainStop)  #otherwise, elongate domain
			if summing:
				unit = getValue(t[summing_column])
			merging_sum += unit
			line = f.readline(); lastStart = start
		#write merged domain to output file
		w = output.write(chrSeen[-1] + '\t' + str(domainStart) + '\t' + str(domainStop) + '\t.\t' + str(merging_sum) + '\n')
		domainCount += 1
		domainCoverage += domainStop - domainStart
	f.close()
	output.close()
	print('\nNumber of domains after merging: ' + formatInt(domainCount))
	print('Number of base-pairs covered by the merged domains: ' + formatInt(domainCoverage)+' bp\n')


# return the value of a string that is either an integer or a floating point number
def getValue(s):
	if '.' in s:
		try:
			v = float(s)
		except ValueError:
			sys.exit('ERROR: Input file does not not have a number in the specified column.')
	else:
		try:
			v = int(s)
		except ValueError:
			sys.exit('ERROR: Input file does not not have a number in the specified column.')
	return v
		
# formats an integer with commas as thousands-separators
def formatInt(x):
    if x < 0:
        return '-' + formatInt(-x)
    result = ''
    while x >= 1000:
        x, r = divmod(x, 1000)
        result = ",%03d%s" % (r, result)
    return "%d%s" % (x, result)
  
# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
