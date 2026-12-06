#!/usr/bin/env Python3

#### Script: filterMethylBED_PoolStrands_MinCoverage.py
#### Justin S. Becker
#### July 29, 2024
#### Filters a Methyl-BED file (eg, from modkit) by pooling strands and then applying a minimum-coverage filter;
####	produces a bedgraph

# USAGE: Python3 filterMethylBED_PoolStrands_MinCoverage.py [Methyl-BED (eg, modkit pileup ouput)] [CG or GC] [MINIMUM METHYLATION CALLS]
# 	- Designed to work on MethylBED created by modkit pileup software. Header is tolerated/ignored.
#	- 4th column of input MethylBED should have 'm' in 4th column to indicate methylation. Other values (eg, 'h' for hydroxymethylation) will cause script to exit with error.
#	- Input methylBED should be sorted (with chromosomes grouped and in ascending chromosomal order)
#	- ASSUMES POSITIONS OF PAIRED STRANDS SHOULD BE OFFSET BY 1 (in both start and stop coordinate)

# Output file format: Bedgraph
#	- Coordinates will be with respect to + strand modified base (so - strand entries will be shifted by 1)
#	- 4th column: % methylation
#	- 5th column: # of methylation events
#	- 6th column: Total number of called events (methylation + unmethylated)
#   - will have header

import sys

# The main function
def main(args):
	# Parse command-line arguments
	usage_string = '\nUSAGE: Python3 ' + args[0].split('/')[-1] + ' [Methyl-BED (eg, modkit ouput)] [CG or GC] [MINIMUM METHYLATION CALLS]\n'
	if len(args) != 4:
		sys.exit(usage_string)
	methylBED, motif, min_methylation_calls = args[1:]
	if motif in ['CG', 'cg']: # If CpG-context methylation calling specified:
		first_strand = '+' #then in the input file the + strand will be listed first for strand pairs
		strand_adjust = -1 #and the coordinates of minus-strand sites will be DECREASED by 1 in the output bedgraph
	elif motif in ['GC', 'gc']: # If GpC-context methylation calling specified:
		first_strand = '-' #then in the input file the - strand will be listed first for strand pairs
		strand_adjust = 1 #and the coordinates of minus-strand kmers in BED file will be expected to be INCREASED by 1 in the strand-pooled bedgraph
	else:
		sys.exit(usage_string + '\nERROR: Either \"CG\" or \"GC\" methylation calling must be specified.\n')
	try:
		min_methylation_calls = int( min_methylation_calls )
	except ValueError:
		sys.exit(usage_string + '\nERROR: [MINIMUM METHYLATION CALLS] must be an integer.\n')
	try: 
		f = open(methylBED)
	except FileNotFoundError:
		sys.exit(usage_string + '\nERROR: input BED FILE not found.\n')
	
	# Initialize output file and write header
	output_name = methylBED.replace('.StrandSpecific', '').rstrip('.bed') + '.StrandsCombined.AtLeast' + str(min_methylation_calls) + 'Calls.bedgraph'
	output = open(output_name, 'w')
	w = output.write('#chrom\tmodification_start\tmodification_end\tpercent_modified\tnumReads_modified\tnumReads_called\n')
	
	# Initialize counter variables
	num_passed = 0 #counter for number of methylation sites passing threshold
	percent_sum = 0.0 #will sum the % methylation among sites with a sufficient number of calls
	
	# Check first line of input file and skip if it's a header
	line = f.readline()
	t = line.rstrip('\n').split('\t')
	if not t[1].isnumeric() or not t[2].isnumeric():
		line = f.readline()
		t = line.rstrip('\n').split('\t')
	
	# Begin reading input file and merging strands
	while line != '':
		if t[3] != 'm':
			sys.exit('ERROR! Input line does not have \'m\' in 4th column, indicating some other modification, on line:\n' + line + 'Exiting...\n')
		chrom, start, stop, strand = t[0], int(t[1]), int(t[2]), t[5]
		num_methyl, num_total = int(t[11]), int(t[9])
		line = f.readline()
		t = line.rstrip('\n').split('\t')
		if strand == first_strand and line != '' and t[5] != strand and t[0] == chrom:
			if int(t[1]) == start + 1 and int(t[2]) == stop + 1:
				num_methyl += int(t[11])
				num_total += int(t[9])
				line = f.readline()
				t = line.rstrip('\n').split('\t')
		if num_total >= min_methylation_calls:
			if strand == '-':
				start += strand_adjust
				stop += strand_adjust
			percent_methyl = round(100 * num_methyl / num_total, 2)
			num_passed += 1
			percent_sum += percent_methyl
			w = output.write('\t'.join( [chrom, str(start), str(stop), str(percent_methyl), str(num_methyl), str(num_total)] ) + '\n')
	
	f.close()
	output.close()
	average_percent_methylation = round(percent_sum/num_passed, 2)
	print(str(average_percent_methylation) + '\t' + output_name)

# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
