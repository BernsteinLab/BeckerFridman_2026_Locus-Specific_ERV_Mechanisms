#!/usr/bin/env Python3

#### Script: combineFastas.py
#### Justin S. Becker
#### Sept 29, 2024
#### Concatenates the FASTA files in a specified directory (eg, the outputs of GATK FastaAlternateReferenceMaker) into a single file in a specified order

# USAGE: Python3 combineFastas.py [INPUT DIRECTORY] [INTERVAL_LIST FILE] [OUTPUT FASTA]

import sys

# The main function
def main(args):
	# Parse command-line arguments
	usage_string = '\nUSAGE: Python3 ' + args[0].split('/')[-1] + ' [INPUT DIRECTORY] [INTERVAL_LIST FILE] [OUTPUT FASTA]\n'
	if len(args) != 4:
		sys.exit(usage_string)
	directory, interval_list_file, output_fasta  = args[1:]
	if directory[-1] != '/':
		directory += '/'
	f = open(interval_list_file)
	interval_lines = f.readlines()
	f.close()
	output = open(output_fasta, 'w')
	names_seen = set()
	for interval_line in interval_lines:
		if interval_line[0] == '@':
			continue
		t = interval_line.rstrip('\n').split('\t')
		name = t[4]
		if name in names_seen:
			sys.exit('\nERROR! REDUNDANTLY NAMED INTERVALS IN INPUT FILE!\n\n')
		names_seen.add( name )
		fasta = open(directory + name + '.fasta')
		fasta_lines = fasta.readlines()
		fasta.close()
		header = fasta_lines[0].split()
		header[0] = '>' + name
		w = output.write(' '.join(header) + '\n')
		for fasta_line in fasta_lines[1:]:
			w = output.write(fasta_line)

	output.close()
	
# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
