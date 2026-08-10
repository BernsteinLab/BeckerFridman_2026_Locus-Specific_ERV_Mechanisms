#!/usr/bin/env Python3

#### Script: strandSpecificFasta_v2.py
#### Justin S. Becker
#### April 21, 2025; v2 version April 25, 2025 updated to allow handling of non-nucleotide sequences like N's (sequences removed)
#### Takes a FASTA file and converts sequences to strand-specific sequences based on strand information in BED file.
#### 	This way, sequences on minus strand are converted to reverse complement.
####	NOTE: any line breaks within the sequence will be removed.

# USAGE: Python3 strandSpecificFasta_v2.py [BED file] [FASTA file]

import sys

# The main function
def main(args):
	# Parse command-line arguments
	usage_string = '\nUSAGE: Python3 ' + args[0].split('/')[-1] + ' [BED file] [FASTA file]\n'
	if len(args) != 3:
		sys.exit(usage_string)
	bed, fasta = args[1:]
	
	# Read input BED file and store strand information
	f = open(bed)
	lines = f.readlines()
	f.close()
	strand_info = dict()
	for line in lines:
		t = line.rstrip('\n').split('\t')
		name, strand = t[3], t[5]
		if name in strand_info:
			sys.exit('ERROR: redundant entry ' + name + ' in BED file. Exiting...')
		if strand not in ['+', '-']:
			sys.exit('ERROR: unable to find stand info for entry ' + name + ' in BED file. Exiting...')
		strand_info[name] = strand
	
	# Re-write fasta file, converting minus-strand sequences to reverse complement
	f = open(fasta)
	line = f.readline()
	if fasta[-6:] == '.fasta':
		fasta = fasta[:-6]
	elif fasta[-3:] == '.fa':
		fasta = fasta[:-3]
	output_name = fasta.replace('.TopStrand', '').replace('.ReferenceStrand', '') + '.StrandSpecificSeq.fasta'
	output = open(output_name, 'w')
	seqs_written = set()
	while line != '':
		if line[0] != '>':
			sys.exit('ERROR: Expected header line in FASTA file on line: ' + line + 'Exiting...')
		seq_name = line[1:].rstrip('\n').split()[0]
		if seq_name not in strand_info:
			sys.exit('ERROR: No entry for sequence ' + seq_name + ' in BED file. Exiting...')
		strand = strand_info[seq_name]
		line = f.readline()
		seq = ''
		while line != '' and line[0] != '>':
			seq += line.rstrip('\n').upper()
			line = f.readline()
		if strand == '-':
			seq = reverse_complement(seq)
		if seq == -1 or 'N' in seq:
			print('WARNING: Sequence ' + seq_name + ' contains non-nucleotide letter. Removing from output...')
			continue
		w = output.write('>' + seq_name + '(' + strand + ')\n')
		w = output.write(seq + '\n')
		seqs_written.add(seq_name)
	f.close()
	output.close()
	print('\nWrote ' + str(len(seqs_written)) + ' strand-specific sequences to output file:\n' + output_name + '\n')
	missing_seqs = set(strand_info.keys()).difference(seqs_written)
	if len(missing_seqs) != 0:
		print('WARNING: ' + str(len(missing_seqs)) + ' entries in the BED file were not written to the FASTA file.\n')

# Function for returning the reverse complement of a sequence
def reverse_complement(seq):
	rev = ''
	for s in reversed(seq):
		if s in ['A', 'a']:
			rev += 'T'
		elif s in ['T', 't']:
			rev += 'A'
		elif s in ['C', 'c']:
			rev += 'G'
		elif s in ['G', 'g']:
			rev += 'C'
		else:
			print('ERROR: found non-nucleotide letter ' + s)
			return(-1)
	return rev

# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
