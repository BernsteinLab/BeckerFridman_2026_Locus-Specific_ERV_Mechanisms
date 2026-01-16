#!/usr/bin/env Python3

#### Script: computeSequenceVariationRate.py
#### Justin S. Becker
#### May 27, 2025
#### Takes a multiple sequence alignment FASTA file, determines the consensus sequence for a specified subset of elements,
##		And outputs a table of the rate of variation from consensus per nucleotide and per sliding window.

# Assumes all aligned sequences are of the same length and only have ACTG nucleotides or "-" as missing values

# USAGE: Python3 computeSequenceVariationRate.py [MSA FASTA file] [Comma-separated list of elements of interest, or "all"]

# required packages
import sys
import copy
import numpy as np

# global variables
maxMissingValues = 0.5 #fraction of sequences that must lack a nucleotide to remove position from consensus
gaplessConsensus = False #if true, consensus will not have any missing nucleotides/gaps, and only be chosen from nucleotides present
slidingWindows = [5, 8, 10]
	
# The main function
def main(args):
	# Parse command-line arguments and construct output file suffix
	usage_string = '\nUSAGE: Python3 ' + args[0].split('/')[-1] + ' [MSA FASTA file] [Comma-separated list of elements of interest, or \"all\"]\n'
	if len(args) != 3:
		sys.exit(usage_string)
	msa_file = args[1]
	elements_ofInterest = args[2].split(',')
	output_suffix = msa_file
	if output_suffix.endswith('.fa'):
		output_suffix = output_suffix[:-3]
	elif output_suffix.endswith('.fasta'):
		output_suffix = output_suffix[:-6]
	elif output_suffix.endswith('.aln-fasta'):
		output_suffix = output_suffix[:-10]
	
	# Read MSA FASTA file and make a list of the nucleotides present at each position in the alignment
	sequences = getSequences(msa_file) #get dictionary of sequences
	nucleotideLists = compileNucleotidesPerPosition(list(sequences.values())) #get list of nucleotide lists
	if elements_ofInterest[0] == 'all':
		nucleotideLists_ofInterest = copy.deepcopy(nucleotideLists)
	else:
		missingElements = set(elements_ofInterest).difference(set(sequences.keys()))
		if len(missingElements) > 0:
			sys.exit('ERROR: cannot find sequences for elements: ' + ', '.join(missingElements))
		nucleotideLists_ofInterest = compileNucleotidesPerPosition([sequences[x] for x in elements_ofInterest])
	
	# Remove positions from the MSA that have missing values at more than the specified threshold fraction of the elements of interest
	nucleotideLists = [nucleotideLists[i] for i in range(len(nucleotideLists)) if nucleotideLists_ofInterest[i].count('-') < maxMissingValues * len(nucleotideLists_ofInterest[i])]
	nucleotideLists_ofInterest = [nucList for nucList in nucleotideLists_ofInterest if nucList.count('-') < maxMissingValues * len(nucList)]
	if len(nucleotideLists) != len(nucleotideLists_ofInterest):
		sys.exit('Script error: filtered sequence lengths are different for overall alignment and elements of interest.\n')
	
	# For overall alignment: count the number of each nucleotide (or missing value) at each position; use this to create a consensus sequence
	nucleotideHistograms = getNucleotideHistograms(nucleotideLists) #get list of counts dictionaries
	consensusSeq_overall = getConsensus(nucleotideHistograms) #get consensus sequences as a list
	
	# Among sequences of interest: count the number of each nucleotide (or missing value) at each position; use this to create a consensus sequence
	nucleotideHistograms_ofInterest = getNucleotideHistograms(nucleotideLists_ofInterest)
	consensusSeq_ofInterest = getConsensus(nucleotideHistograms_ofInterest)
	consensus_output_name = 'ConsensusSequences_' + output_suffix + '.fasta'
	output = open(consensus_output_name, 'w')
	if elements_ofInterest[0] != 'all':
		w = output.write('>ConsensusSequence_AmongElementsOfInterest_' + output_suffix + '\n')
		w = output.write(''.join(consensusSeq_ofInterest) + '\n')
	w = output.write('>OverallConsensusSequence_' + output_suffix + '\n')
	w = output.write(''.join(consensusSeq_overall) + '\n')
	output.close()
	print('\nWrote Consensus Sequences to file: ' + consensus_output_name)
	
	# Calculate rate of variation from consensus per nucleotide and per sliding window
	variationPerPosition = computeVariationPerPosition(nucleotideHistograms, consensusSeq_ofInterest) #get list of floats
	variationPerWindow = list()
	for slidingWindow in slidingWindows:
		variationPerWindow.append( slidingWindowTransformation(variationPerPosition, slidingWindow) ) #append list of floats
		
	# Write sequence variation results to output file
	if elements_ofInterest[0] != 'all':
		variation_output_name = 'VariationRateFromConsensusOfInterest_' + output_suffix + '.txt'
	else:
		variation_output_name = 'VariationRateFromOverallConsensus_' + output_suffix + '.txt'
	output = open(variation_output_name, 'w')
	w = output.write('position\tconsensus_base\tvariation_per_nucleotide')
	for w in slidingWindows:
		w = output.write('\t' + str(w) + 'bpWindow_variation')
	w = output.write('\n')
	for i in range(len(consensusSeq_ofInterest)):
		w = output.write(str(i+1) + '\t' + consensusSeq_ofInterest[i])
		w = output.write('\t' + str(round(variationPerPosition[i], 3)))
		for j in range(len(slidingWindows)):
			w = output.write('\t' + str(round(variationPerWindow[j][i], 3)))
		w = output.write('\n')
	output.close()
	print('\nWrote Sequence Variation Rates to file: ' + variation_output_name + '\n')


# Reads FASTA file and returns dictionary of sequences
def getSequences(fasta):
	seqs = dict()
	f = open(fasta)
	line = f.readline()
	while line != '':
		if line[0] != '>':
			sys.exit('ERROR: improperly formatted FASTA file. Expected sequence header. Exiting...')
		seq_name = line[1:].rstrip('\n')
		if seq_name in seqs:
			sys.exis('ERROR: redundant sequence names in FASTA file. Exiting...')
		line = f.readline()
		if line == '' or line[0] == '>':
			sys.exit('ERROR: improperly formatted FASTA file. Missing sequence for sequence name ' + seq_name + ' -- Exiting...')
		seqs[seq_name] = line.rstrip('\n').upper()
		line = f.readline()
		while line != '' and line[0] != '>':
			seqs[seq_name] += line.rstrip('\n').upper()
			line = f.readline()
	f.close()
	return(seqs)

# Creates, for each position in the MSA, a list of all the nucleotides across the different sequences
def compileNucleotidesPerPosition(seqs):
	nucLists = [[] for x in range(len(seqs[0]))]
	for seq in seqs:
		if len(seq) != len(nucLists):
			sys.exit('ERROR: sequences to not all have the same length! Exiting...')
		for i in range(len(seq)):
			nucLists[i].append(seq[i])
	return(nucLists)

# Converts a list of lists of nucleotides into a list of counts per nucleotide (or "-" for missing values)	
def getNucleotideHistograms(nucLists):
	hists = list()
	for nucList in nucLists:
		hists.append( {'A': 0, 'C': 0, 'T': 0, 'G': 0, '-': 0})
		for nuc in nucList:
			try:
				hists[-1][nuc] += 1
			except KeyError:
				sys.exit('ERROR: Non-nucleotide sequence encountered! Exiting...')
	return(hists)

# Computes the consensus (nucleotide-only, no missing values) from a list of the nucleotide counts at each position
def getConsensus(histograms):
	consensus = list()
	for hist in histograms:
		ranking = sorted(hist, key=hist.get, reverse=True)
		if gaplessConsensus and ranking[0] == '-':
			consensus.append(ranking[1])
		else:
			consensus.append(ranking[0])
	return(consensus)	

# Computes the rate of variation from consensus at each nucleotide, using a list of nucleotide counts at each position
def computeVariationPerPosition(histograms, consensus):
	if len(consensus) != len(histograms):
		sys.exit('Length of consensus sequence does not match length of histogram per position. Exiting...')
	variation = list()
	for i in range(len(consensus)):
		total_seqs = sum(histograms[i].values())
		var = float(total_seqs - histograms[i][consensus[i]]) / total_seqs
		variation.append(var)
	return(variation)

# Transforms nucleotide-specific values into the average per sliding window of a specified size
def slidingWindowTransformation(scores, window):
	windowedScores = list()
	if len(scores) < 2 * window:
		sys.exit('Sliding window is too large relative to sequence consensus -- Exiting...')
	for i in range(len(scores)):
		window_start = int(i + 1 - (float(window)/2))
		window_end = int(i + 1 + (float(window)/2))
		interval = scores[max(0, window_start): min(window_end, len(scores))]
		windowedScores.append( np.mean(interval) )
	return(windowedScores)		

# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
