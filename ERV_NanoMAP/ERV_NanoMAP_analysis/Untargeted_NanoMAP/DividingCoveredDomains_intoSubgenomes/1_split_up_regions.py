#!/usr/bin/env Python3

# Justin S. Becker
# Takes BED file of genomic regions and splits them up when they exceed a specified size.

# USAGE: Python3 1_split_up_regions.py [BED file] [Number of kb per bin when splitting up regions]

# Doesn't use strand information; will number regions in output file
# Output regions will be sorted if input file was sorted.


import sys

# Global variables
min_bin_multiple = 1.5  #Region will be split up if it is this amount times the bin size

# The main function
def main(args):
	# Parse command-line arguments
	usage_string = '\nUSAGE: Python3 ' + args[0] + ' [BED file] [Number of kb per bin when splitting up regions]\n'
	if len(args) != 3:
		sys.exit(usage_string)
	bed_file = args[1]
	bin_kb_string = args[2] #bin size in kb
	try:
		bin_size = int(bin_kb_string) * 1000
	except ValueError:
		sys.exit(usage_string) 
	
	# Read input BED file
	f = open(bed_file)
	lines = f.readlines()
	f.close()
	
	# Construct output BED name, will write to current directory
	output_name = bed_file.split('/')[-1]
	if output_name[-4:] == '.bed':
		output_name = output_name[:-4]
	output_name += '.SplitUpWith' + bin_kb_string + 'kbIntervals.bed'
	output = open(output_name, 'w')
	
	# Core algorithm
	region_count = 0
	for line in lines:
		region_count += 1
		t = line.rstrip('\n').split('\t')
		start, stop = int(t[1]), int(t[2])
		if stop <= start:
			sys.exit('ERROR: Not in BED format on line: ' + line)
		if (stop - start) <= min_bin_multiple * bin_size: #if region does not need to be split up
			w = output.write('\t'.join(t[:3]) + '\tregion_' + str(region_count) + '\n')
		else:
			chrom = t[0]
			boundary = ((start + bin_size) // bin_size) * bin_size #round up to nearest multiple of bin size
			# Write first region up to nearest multiple of bin size
			w = output.write('\t'.join([chrom, t[1], str(boundary), 'region_' + str(region_count)]) + '\n')
			# Then keep writing bin-sized intervals up until end of region
			while boundary < stop:
				region_count += 1
				w = output.write(chrom + '\t' + str(boundary) + '\t')
				boundary += bin_size
				w = output.write(str(min(boundary, stop)) + '\t' + 'region_' + str(region_count) + '\n')
	
	output.close()
	print('\nSplit up ' + str(len(lines)) + ' regions into ' + str(region_count) + ' regions.')
	print('Wrote new file: ' + output_name + '\n')
	
# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
