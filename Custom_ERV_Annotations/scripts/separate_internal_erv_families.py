#!/usr/bin/env Python3

# Justin S. Becker
# Makes separate BED files for each internal ERV family plus one file for all non-internal repeats

# Requirements for input BED file (BED6 format):
#	- Lists RepeatMasker LTR repeats
#	- Repeat name in the 4th column (before any "/" delimiter)
#	- ERV-internal repeats have names ending in "-int"; any other repeats are "non-internal"
#	- Strand info in the 6th column

# USAGE: Python3 separate_internal_erv_families.py [BED file of RepeatMasker LTRs] [Output Name for Non-internal Repeats]

import sys

# The main function
def main(args):
	# Parse command-line arguments
	usage_string = '\nUSAGE: Python3 ' + args[0] + ' [BED file of RepeatMasker LTRs] [Output Name for Non-internal Repeats]'
	if len(args) != 3:
		sys.exit(usage_string)
	ltr_bed, nonInternal_output_name = args[1:]
	
	# Initialize intput and output Non-internal LTR BED
	f = open(ltr_bed)
	line = f.readline()
	ltr_bed_name = ltr_bed.split('/')[-1] #input file basename
	nonIntLTRs = open(nonInternal_output_name, 'w')
	
	# Main algorithm: Loop through LTRs and write them to separate files based on ERV-internal family or non-internal repeat
	erv_types = dict() #dictionary of output files for each ERV-internal repeat family
	while line != '':
		t = line.rstrip('\n').split('\t')
		ltr_name = t[3].split('/')[0] #Repeat name before '/' delimiter
		if ltr_name.endswith('-int'):
			try:
				w = erv_types[ltr_name].write(line)
			except KeyError:
				erv_types[ltr_name] = open(ltr_name + '.' + ltr_bed_name, 'w')
				w = erv_types[ltr_name].write(line)
		else:
			w = nonIntLTRs.write(line)
		line = f.readline()
	
	# Close input and output files
	f.close()
	nonIntLTRs.close()
	for erv_name in erv_types:
		erv_types[erv_name].close()
	
# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
