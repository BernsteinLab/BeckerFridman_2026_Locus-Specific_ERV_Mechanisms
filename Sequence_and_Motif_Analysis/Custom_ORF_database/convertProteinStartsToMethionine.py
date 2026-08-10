#!/usr/bin/env Python3

#### Justin S. Becker
#### 08-28-2025
#### Re-writes protein FASTA file, replacing any non-methionine first amino acids to methionine

# Input FASTA file requirements
#	- Each protein sequence should be contained on one line (no line breaks)

import sys

# The main function
def main(args):
	usage_string = '\nUSAGE: Python3 ' + args[0] + ' [INPUT FASTA FILE]\n'
	if len(args) != 2:
		sys.exit(usage_string)
	
	# parse command-line arguments and construct output filename
	input_fasta = args[1]
	f = open(input_fasta); line = f.readline()
	if 'StartCodonsWithExactTranslations' in input_fasta:
		output_filename = input_fasta.replace('StartCodonsWithExactTranslations', 'StartCodonsConvertedToMethionine')
	else:
		output_filename = input_fasta
		#trim suffix
		if output_filename[-3:] == '.fa':
			output_filename = output_filename[:-3]
		elif output_filename[-6:] == '.fasta':
			output_filename = output_filename[:-6]
		output_filename = output_filename + '.StartCodonsConvertedToMethionine.Protein.fasta'
	output = open(output_filename, 'w')
	
	# main algorithm: re-write each sequence header and sequence, converting non-M starts to M
	while line != '':
		# check that this line is a header and re-write it exactly to output file
		if line[0] != '>':
			sys.exit('\nERROR! Input FASTA not formatted with sequence header on every other line. Exiting prematurely...\n')
		w = output.write(line)
		# Move to next line and write it as is, except force first letter to 'M'
		line = f.readline()
		w = output.write('M' + line[1:])
		line = f.readline()
	f.close()
	output.close()
	print('\nWrote new file: ' + output_filename)

# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
