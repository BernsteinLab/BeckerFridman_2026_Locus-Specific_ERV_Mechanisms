#!/usr/bin/env Python3

#### Justin S. Becker
#### 07-21-2025; edited 08-27-2025
#### Produce amino acid translations for all ORFs (3 sense reading frames) for input FASTA file, using 'orffinder' python package
#		ORFs will be reported if they have at least 8 amino acids before the STOP codon.
#		Allows 6 possible start codons (see variable below);
#			EDIT: Non-ATG starts are translated into their Non-Methionine Amino acids (rather than converting to M)
#					Output filenames end in: ".6StartCodonsWithExactTranslations.Protein.fasta"

# Input FASTA file requirements
#	- Sequence names should be unique to avoid overwriting

import sys
from Bio import SeqIO
from orffinder import orffinder
starts = ['ATG', 'CTG', 'GTG', 'TTG', 'ATT', 'ACG']

# The main function
def main(args):
	usage_string = '\nUSAGE: Python3 ' + args[0] + ' [INPUT FASTA FILE]\n'
	if len(args) != 2:
		sys.exit(usage_string)
	
	# parse command-line arguments and construct output filename
	input_fasta = args[1]
	output_filename = input_fasta
	if output_filename[-3:] == '.fa':
		output_filename = output_filename[:-3]
	elif output_filename[-6:] == '.fasta':
		output_filename = output_filename[:-6]
	output_filename = output_filename.replace('.StrandSpecificSeq', '') + '.AllORFsInAll3Frames.6StartCodonsWithExactTranslations.Protein.fasta'
	
	# main algorithm: read sequences one at a time, get ORFs from ORFfinder, filter for sense frames, write to output file
	sequences = list(SeqIO.parse(input_fasta, "fasta"))
	print('\n' + str(len(sequences)) + ' nucleotide sequences found in input file.')
	output = open(output_filename, 'w')
	orf_counter = 0
	seqs_read = set() # keep track of sequence names to catch redundancies
	for seq in sequences:
		name = seq.id
		if name in seqs_read:
			sys.exit('\nERROR! Sequence name ' + name + ' is redundant in input fasta. Exiting prematurely...\n')
		seqs_read.add(name)
		# key orffinder command
		orfs = orffinder.getORFProteins(seq, minimum_length=27, start_codons=starts, remove_nested=False, trim_trailing=False, return_loci=True)
		# filter for sense frames only
		orfs = [o for o in orfs if o['sense'] == '+']
		orf_counter += len(orfs)
		# write each ORF to output file
		for i in range(len(orfs)):
			orf = orfs[i]
			# name each ORF with its ORF number and incorporate position and frame info; label nonATG vs ATG starts
			if orf['protein'][0] != 'M':
				w = output.write('>' + name + '_nonATGstart_ORF' + str(i+1) + '_' + str(orf['start']) + '-' + str(orf['end']) + '_frame' + str(orf['frame']) + '\n')
			else:
				w = output.write('>' + name + '_ATGstart_ORF' + str(i+1) + '_' + str(orf['start']) + '-' + str(orf['end']) + '_frame' + str(orf['frame']) + '\n')
			w = output.write(str(orf['protein']) + '\n')

	output.close()
	print('\n' + str(orf_counter) + ' ORFs written to output file: ' + output_filename + '\n')

# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
