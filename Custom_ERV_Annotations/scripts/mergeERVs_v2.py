#!/usr/bin/env Python3

#### Script: mergeERVs_v2.py
#### Justin S. Becker
#### 10-04-2021; updated 01-02-2022
#### Takes a sorted BED file of LTR- or ERV-type repeats, and merges nearby repeats to find full-length ERVs.
#### Version2: Modified how flanking LTRs are distinguished from internal proviral elements (the latter is identified based on '-int' string, otherwise assumed to be an LTR)

# USAGE: Python3 [PATH]/mergeERVs_v2.py [sorted BED file of repeats] [maximum distance between repeats that will be merged]

# Input requirements:
#	- Tab-delimited BED file must be sorted by chromosome and ascending start coordinate. If there is a header, it will be skipped automatically.
#	- Repeat type should be listed in the 4th column (ahead of any '/' delimiter within that column, if there is any).
#
# Notes about algorithm:
#	- If strand information is specified in the 6th column ('+' or '-'), then domains will be merged only if they are on the same strand.
#	- Merged repeats will only be reported if they contain at least one repeat that is an ERV-internal element (eg, has a name that ends with '-int').
#	- If merged repeat has multiple different types of LTRs (non '-int' type) at the beginning or end, flanking LTR repeats will be pruned such that
#			there is only one type of LTR at the beginning and one type at the end.
#
# Output filename will ending '.MergedIntoFullLengthERVs.Within[XXX]bp.bed' and will be in sorted BED format (no header).

import sys

# global variables
usage_string = '\nScript mergeERVs_v2.py: Takes a sorted BED file of LTR- or ERV-type repeats, and merges nearby repeats to find full-length ERVs.'+\
'\n\nUSAGE: Python3 [PATH]/mergeERVs_v2.py [sorted BED file of repeats] [maximum distance between repeats that will be merged]'+\
'\n\nInput requirements:'+\
'\n - Tab-delimited BED file must be sorted by chromosome and ascending start coordinate. If there is a header, it will be skipped automatically.'+\
'\n - Repeat type should be listed in the 4th column (ahead of any \'/\' delimiter within that column, if there is any).'+\
'\n\nNotes about algorithm:'+\
'\n - If strand information is specified in the 6th column (\'+\' or \'-\'), then domains will be merged only if they are on the same strand.'+\
'\n - Merged repeats will only be reported if they contain at least one repeat that is an ERV-internal element (eg, has a name that ends with \'-int\').'+\
'\n - If merged repeat has multiple different types of LTRs (non \'-int\' type) at the beginning or end, flanking LTR repeats will be pruned such that'+\
'\n\tthere is only one type of LTR at the beginning and one type at the end.'+\
'\n\nOutput filename will ending \'.MergedIntoFullLengthERVs.Within[XXX]bp.bed\' and will be in sorted BED format (no header).\n'

# The main function
def main(args):
	if len(args) !=3:
		sys.exit(usage_string)
	try:
		max_distance = int(args[2])
	except ValueError:
		sys.exit(usage_string + 'ERROR: distance between domains must be an integer.\n')
	
	# Open file of domains
	filename = args[1]
	f = open(filename); line = f.readline()
	# check whether first line is a header that should be skipped
	t = line.rstrip('\n').split('\t')
	try:
		x, y = int(t[1]), int(t[2])
	except Exception as e:
		line = f.readline()  #skips header
	
	# Construct output filename by modifying the input filename
	if filename.endswith('.bed'):
		filename = filename[:-4]
	outputName = filename + '.MergedIntoFullLengthERVs.Within' + str(max_distance) + 'bp.bed'
	output = open(outputName, 'w')
	
	# Initialize tracking variables
	chrSeen = [ '' ]  # ordered list of all chromosomes analyzed (to detect improper sorting)
	mergedDomainCount, totalCoverage = 0, 0
	
	# Loop through repeats, sewing together repeats that overlap or are within max_distance base-pairs
	while line != '':
		t = line.rstrip('\n').split('\t')
		try:
			chrom, startPositions, stopPositions = t[0], [ int(t[1]) ], [ int(t[2]) ]
		except Exception as e:
			sys.exit('\nERROR: File not in BED format.\n')
		try:
			domainNames = [ t[3].split('/')[0] ] #grabs name of line (up until '/' delimiter), and starts list of names
		except IndexError:
			sys.exit('\nERROR: Script assumes ERV/LTR names are in 4th column.\n')			
		try:
			domainStrand = t[5] #grabs strand (if specified)
		except IndexError:
			domainStrand = '0'
		if chrom != chrSeen[-1]: #if this line is on a new chromosome
			if chrom in chrSeen:  #if "new chromosome" was previously seen, report error with file sorting
				sys.exit('\nERROR: BED file is not sorted by chromosome.\n')
			chrSeen.append(chrom)
		line = f.readline()
		# keep sewing together repeats until a repeat is on a different chromosome or starts more than max_distance beyond last repeat
		while line != '':
			t = line.rstrip('\n').split('\t')
			try:
				chrom, start, stop = t[0], int(t[1]), int(t[2])
			except Exception as e:
				sys.exit('\nERROR: File not in BED format.\n')
			try:
				strand = t[5]
			except IndexError:
				strand = '0'
			if chrom != chrSeen[-1]: #if new line is on another chromosome, break loop to stop sewing together repeats
				break
			if start < startPositions[-1]: #if repeat starts before previous one on same chromosome, report error with file sorting
				sys.exit('\nERROR: BED file is not sorted.\n')
			if start > max(stopPositions) + max_distance: #if next repeat starts more than max_distance after last stop, break loop to stop sewing together repeats
				break
			if domainStrand in ['+', '-'] and strand != domainStrand: #if next domain is on a different strand, break loop to stop sewing together domains
				break
			#If this line passes the above conditions, add this element to the list as part of a common domain
			startPositions.append(start)
			stopPositions.append(stop)
			try:
				domainNames.append( t[3].split('/')[0] )
			except IndexError:
				sys.exit('\nERROR: Script assumes ERV/LTR names are in 4th column.\n')
			line = f.readline()
		#Now that components of domain have been assembled, find which components are non-LTRs (eg, internal ERV elements)
		nonLTRs = [ ] #will store the positions/indices of the non-LTRs
		for i in range(len(domainNames)):
			if domainNames[i].endswith('-int'):  ###KEY EDIT FOR SCRIPT VERSION 2
				nonLTRs.append(i)	
		#Only will write domain if it contains sequences other than LTRs
		if len(nonLTRs) > 0:
			#Prune LTRs from end of the domain, such that there is only one type of LTR after the last non-LTR
			for i in range(nonLTRs[-1] + 2, len(domainNames)):
				if domainNames[i] != domainNames[ nonLTRs[-1] + 1 ]:
					domainNames = domainNames[:i]
					startPositions = startPositions[:i]
					stopPositions = stopPositions[:i]
					break
			#Prune LTRs from the beginning of the domain, such that there is only one type of LTR before the first non-LTR
			for i in reversed(range(0, nonLTRs[0]-1)):
				if domainNames[i] != domainNames[ nonLTRs[0] - 1 ]:
					domainNames = domainNames[i+1:]
					startPositions = startPositions[i+1:]
					stopPositions = stopPositions[i+1:]
					break
			#Determine start and stop positions of final domain, and write it to output file
			domainStart = startPositions[0]
			domainStop = max(stopPositions)
			domainLength = domainStop - domainStart
			totalCoverage += domainLength
			mergedDomainCount += 1
			w = output.write(chrSeen[-1] + '\t' + str(domainStart) + '\t' + str(domainStop) + '\t' + ','.join(domainNames) + '\t' + str(domainLength))
			if domainStrand in ['+', '-']:  #if there is strand information, write it to output file
				w = output.write('\t' + domainStrand)
			w = output.write('\n')
	f.close()
	output.close()
	print('Number of domains after merging: ' + formatInt(mergedDomainCount))
	print('Number of base-pairs covered by the merged domains: ' + formatInt(totalCoverage)+' bp\n')

	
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
