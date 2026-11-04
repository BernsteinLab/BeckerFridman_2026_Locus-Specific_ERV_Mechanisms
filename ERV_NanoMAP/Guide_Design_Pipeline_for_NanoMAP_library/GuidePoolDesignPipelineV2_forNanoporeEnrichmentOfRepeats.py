#!/usr/bin/env Python3
# Justin S. Becker, 2022-05-12
# Takes a set of input DNA sequences and designs a combination of CRISPR guides,
#		with negative-strand cuts coming before positive-strand cuts, all within ~500 bp,
#		to maximize the number of input sequences that are cut.
# *** This version is modified so that the guide cut sites are adjusted by relative comparison to nearby guides ***
# This version has also a 8% cutoff for a guide being included among the "best guides" (and a 2% max multicut threshold)
# Max distance between guides is set at 400 bp for each strand pool and 600 bp for the combination of both strand pools.

# REQUIRED PYTHON PACKAGES
import sys  #for parsing command-line arguments
import os  #for making directories and deleting files
from statistics import median  #for calculating medians
import numpy as np  #for calculating percentiles
import datetime  #for obtaining timestamp


# ANALYSIS PARAMETERS
# Command-line arguments (to specify the sequences being analyzed and variable analysis parameters)
usage_string = '\nUSAGE: ' + sys.argv[0] + ' [ELEMENT NAME] [INPUT FASTA FILE] [BACKGROUND FASTA FILE] [NUMBER OF GUIDES PER STRAND] [SEQUENCE MATCH THRESHOLD]\n'+\
	'\nELEMENT NAME = Name of element being analyzed; will be used for naming guides and files.\n'+\
	'\nINPUT FASTA FILE = FASTA file of sequences for which CRISPR guides will be designed\n'+\
	'\tNote: There should be NO LINE BREAKS within the DNA sequences. That is, each DNA sequence should fit on one line.\n'+\
	'\nBACKGROUND FASTA FILE = Optional FASTA file of \"background\" sequences to identify off-target cutting events.\n'+\
	'\tTo run without background file, simply enter \"0\"\n'+\
	'\tSequences in the Background file will be skipped if they match sequences in the Input file (this is not a problem).\n'+\
	'\tAgain, Background FASTA file also must have no line breaks within DNA sequences.\n'+\
	'\nNUMBER OF GUIDES PER STRAND = the number of guides to search for on EACH strand when constructing guide combinations (eg, 4).\n' +\
	'\tSo the full combination will have 2X this number off guides.\n' +\
	'\nSEQUENCE MATCH THRESHOLD = the fraction of input sequences that must be cut by both the negative- and positive-strand guide pools,\n'+\
	'\tin order for that combination to be considered.\n' +\
	'\tExample: 0.75  (must be decimal between 0 and 1)\n'
if len(sys.argv) != 6:
	sys.exit(usage_string)
element_label = sys.argv[1] #Custom name for the element type being analyzed (eg, HERVK)
fasta_file = sys.argv[2] #FASTA file of sequences for the element being analyzed (assumes no line breaks within each DNA sequence)
fasta = open(fasta_file)
background_file = sys.argv[3] #FASTA file of 'background elements' (eg, all ERV proviruses) -- assumes no line breaks within each DNA sequence
if len(background_file) <= 1: #If user did not enter a background file
	hasBackground = False
else:
	background = open(background_file)
	hasBackground = True
try:
	pool_len_per_strand = int(sys.argv[4]) #number of guides per strand, which searching for guide pools
	pool_match_threshold = float(sys.argv[5])  #The fraction of sequences that must be cut by both the negative- and positive-strand guide pools for those pools to be considered
	# Reasonable default value: ~0.75
	# If analysis is too slow or consumes too much memory, increase this value
	# If analysis produces too few guide combinations, decrease this value
except ValueError:
	sys.exit(usage_string)
if pool_match_threshold < 0 or pool_match_threshold > 1 or pool_len_per_strand < 1:
	sys.exit(usage_string)

# Fixed analysis parameters:
crrna_length = 20 #length of guide sequences to search for (does not include PAM)
thePAM = 'NGG' #PAM sequence (can be composed of "A"s, "C"s, "T"s, "G"s, and "Ns" for any nucleotide)
minimumPercentCut = 0.08 #minumum fraction of input sequences that a guide must cut to be considered
maxPercentMulticut = 0.02 #maximum fraction of input sequences that can be multiply cut (>1 cuts) for a guide to be considered
multicutThreshold_floor = 2 #the threshold for the max number of multiply cut sequences cannot drop below this value
max_distance_same_strand = 400 #maximum number of bp separating the guide cut sites on THE SAME STRAND, when constructing guide combinations
max_distance_opposite_strand = 600 #maximum number of bp separating the cut sites of ALL GUIDES (BOTH STANDS), when constructing guide combinations
min_gap_between_strand_pools = crrna_length - 3 #minimum gap between the last negative-strand guide and the first positive-strand guide (to avoid interference)
max_pools_per_strand = 10000 #maximum number of guide pools to find on each strand (will take the top-scoring pools if this limit is exceeded)

# Read input file of elements and report number of elements
print('\nElement being analyzed: ' + element_label)
fasta_lines = fasta.readlines(); fasta.close() #read input FASTA file
numElements = int( len(fasta_lines) / 2 ) #number of elements in the input FASTA file
print('FASTA file being analyzed: ' + fasta_file)
print('\t' + str(numElements) + ' elements in input file')
if hasBackground:
	print('Background FASTA file being compared to: ' + background_file)
else:
	print('Background FASTA file being compared to: None')

# Report analysis parameters to the screen
print('\nANALYSIS PARAMETERS:')
print('\t' + str(crrna_length) + ' nt guide length (not including PAM)')
print('\t' + thePAM + ' PAM sequence')
print('\t' + str(100*minimumPercentCut) + '% of input sequences must be cut for a guide to be considered')
bestGuide_NumCutThreshold = minimumPercentCut * numElements
if maxPercentMulticut * numElements < multicutThreshold_floor:
	bestGuide_MultiCutLimit = multicutThreshold_floor
	print('\t' + str(bestGuide_MultiCutLimit) + ' is the maximum number of input sequences that can be cut *multiple* times or else guide will be discarded')
else:
	bestGuide_MultiCutLimit = maxPercentMulticut * numElements
	print('\t' + str(100*maxPercentMulticut) + '% of input sequences is the maximum that can be cut *multiple* times or else guide will be discarded')
print('\t' + str(pool_len_per_strand) + ' guides per strand when searching for guide combinations')
print('\t' + str(max_distance_same_strand) + ' bp maximum separation among guides on the same strand')
print('\t' + str(max_distance_opposite_strand) + ' bp maximum separation among guides across both strands')
print('\t' + str(100*pool_match_threshold) + '% of sequences must be cut by both the negative- and positive-strand guide combinations')
print('\t' + str(max_pools_per_strand) + ' is the maximum number of guide pools per strand (will use top-scorers if this limit is reached)')

# Make output directory and construct filename suffixes
time_stamp = '_' + str(datetime.datetime.now()).replace(' ', '_').replace(':', '-').split('.')[0]
filename_suffix_GuideParameters = '_' + str(crrna_length) + 'ntGuides_' + thePAM + 'pam'
filename_suffix_ComboParameters = '_' + str(pool_len_per_strand) + 'GuideCombosPerStrand_Within' + str(max_distance_same_strand) + 'bpPerStrand_' + str(max_distance_opposite_strand) + 'bpBothStrands_' + str(pool_match_threshold) + 'MatchCutoff'
output_directory = 'GuideDesignV2_' + element_label + filename_suffix_ComboParameters + time_stamp + '/'
os.mkdir(output_directory)


# REQUIRED CUSTOM FUNCTIONS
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
			rev += 'N'
	return rev


# Function for testing if a given string matches a given PAM sequence ("N" in PAM sequence is ignored)	
def matchPAM(seq, PAM):
	if len(seq) != len(PAM):
		return False
	for i in range(len(PAM)):
		if PAM[i] != 'N' and PAM[i] != seq[i]:
			return False
	return True


#Function for returning a manifest of the different element types (and the number of each element type) in a set or list
def return_manifest(element_set):
	element_manifest = dict()
	for element_name in element_set:
		element_type = element_name.split('#')[0].split('_')[0] #the element type (before any numbering information)
		if element_type in element_manifest:
			element_manifest[element_type] += 1
		else:
			element_manifest[element_type] = 1
	element_manifest_list = [(element, tally) for element, tally in element_manifest.items()]
	element_manifest_list.sort(key = lambda x: x[1], reverse = True) #sort the manifest in descending number of elements per element type
	# now return manifest as a string, with entries separated by a comma
	return ','.join( [element + ':' + str(tally) for (element, tally) in element_manifest_list] )
				
		
# STEP 1: analyze the FASTA file of element sequences to find all possible guides and number of elements targeted
print('\nFINDING ALL GUIDE SEQUENCES IN INPUT FILE AND THE NUMBER OF ELEMENTS CUT...')
element_guides = dict()
element_sequences = dict()
pam_length = len(thePAM)
for line in range(0, len(fasta_lines), 2):
	element_name = fasta_lines[line].lstrip('>').split()[0]
	element_seq = fasta_lines[line+1].rstrip('\n').upper()
	element_sequences[element_name] = element_seq
	for i in range(crrna_length, len(element_seq)-(pam_length-1)):
		testPAM = element_seq[i:i+pam_length]
		if matchPAM(testPAM, thePAM):
			guide = element_seq[i-crrna_length:i]
			strand = '+'
			cut_site = i - 4
			if guide not in element_guides:
				element_guides[guide] = [list(), dict(), set(), list(), [cut_site], set(), '']
				element_guides[guide][1][element_name] = cut_site
			else:
				if element_name in element_guides[guide][1]:
					element_guides[guide][2].add(element_name)	
				else:
					element_guides[guide][1][element_name] = cut_site
					element_guides[guide][4].append(cut_site)
			element_guides[guide][0].append(strand)
			element_guides[guide][3].append(testPAM)
	for i in range(0, len(element_seq)-crrna_length-(pam_length-1)):
		testPAM = reverse_complement( element_seq[i:i+pam_length] )
		if matchPAM(testPAM, thePAM):
			guide = reverse_complement( element_seq[i+pam_length:i+pam_length+crrna_length] )
			strand = '-'
			cut_site = i + pam_length + 3
			if guide not in element_guides:
				element_guides[guide] = [list(), dict(), set(), list(), [cut_site], set(), '']
				element_guides[guide][1][element_name] = cut_site
			else:
				if element_name in element_guides[guide][1]:
					element_guides[guide][2].add(element_name)
				else:
					element_guides[guide][1][element_name] = cut_site
					element_guides[guide][4].append(cut_site)
			element_guides[guide][0].append(strand)
			element_guides[guide][3].append(testPAM)


# STEP 2 (OPTIONAL): Search through the list of "background" sequences to see how many times each guide cuts OTHER sequences
del(fasta_lines) #delete fasta_lines since element sequences are stored in element_sequences list
fifth_percentiles = list(range(5, 101, 5)) #percentiles in 5s, used for assessing progress through background file
if hasBackground:
	print('\nSEARCHING BACKGROUND FILE FOR ANY ADDITIONAL ELEMENTS WHERE GUIDES CUT...')
	background_lines = background.readlines()
	background.close()
	background_size = int( len(background_lines) / 2 ) #number of elements in background file
	# in order to report on progress in analyzing background file, calculate percentiles of the length of background file
	percentiles_of_background = [int(n) for n in np.percentile(range(background_size), fifth_percentiles)]
	for line in range(0, len(background_lines), 2):
		if int(line/2) in percentiles_of_background:
			thisPercentile = fifth_percentiles[ percentiles_of_background.index(int(line/2)) ]
			print('\t' + str(thisPercentile) + '% of background file analyzed')
		element_name = background_lines[line].lstrip('>').split()[0]
		element_seq = background_lines[line+1].rstrip('\n').upper()
		if element_seq in element_sequences.values(): #skip this sequence if it was already analyzed as part of the main input file
			continue
		for i in range(crrna_length, len(element_seq)-(pam_length-1)):
			testPAM = element_seq[i:i+pam_length]
			if matchPAM(testPAM, thePAM):
				guide = element_seq[i-crrna_length:i]
				if guide in element_guides:
					element_guides[guide][5].add(element_name)
		for i in range(0, len(element_seq)-crrna_length-(pam_length-1)):
			testPAM = reverse_complement( element_seq[i:i+pam_length] )
			if matchPAM(testPAM, thePAM):
				guide = reverse_complement( element_seq[i+pam_length:i+pam_length+crrna_length] )
				if guide in element_guides:
					element_guides[guide][5].add(element_name)


# STEP 3: Loop through the list of all guides (sorted in descending order of targets) and do the following:
#		- determine the most commonly cut strand, most commonly used PAM, and median cut site (in bp)
#		- write the results to an output file for "AllPossibleGuides"
#		- determine if the guide is a "best guide" (meaning it cuts more than a threshold number of elements, with fewer than a threshold number of multiply cut elements)
#		- if guide is a "best guide," assign the guide a unique number (rank) and write its information to the "BestGuides" output file
print('\nDETERMINING LIST OF \"BEST GUIDES\": THAT CUT MANY SEQUENCES ONCE and RARELY CUT MULTIPLE TIMES...')
bestGuides = list() #will store an ordered list of the "best guides" which cut many elements (but rarely cut multiple times)
bestGuides_ranks = dict() #will store the rank for each best guide when sorted by number of elements cut
allGuides_output = open(output_directory + element_label + '_AllPossibleGuides' + filename_suffix_GuideParameters + time_stamp + '.txt', 'w')
bestGuideFilename = output_directory + element_label + '_BestGuides' + filename_suffix_GuideParameters + time_stamp + '.txt'
bestGuides_output = open(bestGuideFilename, 'w')
header = 'guide_sequence\tstrand\t%ElementsCut\tNumElementsCut\t%Elements_wMultipleCuts\tNumElements_wMultipleCuts\tMostCommonPAM\tMedianCutSite_bp\tOn-TargetElementsCut\tNumOffTargetElementsCut\tOffTargetElementsCut\n'
w = allGuides_output.write(header)
w = bestGuides_output.write('guide_rank\t' + header)
for guide in sorted(sorted(element_guides.keys(), key = lambda x: len(element_guides[x][2])), key = lambda x: len(element_guides[x][1]), reverse=True):
	guide_data = element_guides[guide]
	guide_data[0] = max(set(guide_data[0]), key = guide_data[0].count)
	strand = guide_data[0]
	guide_data[3] = max(set(guide_data[3]), key = guide_data[3].count)
	pam = guide_data[3]
	guide_data[4] = median(guide_data[4])
	median_cut_site = guide_data[4]
	numMatches = len(guide_data[1])
	percentMatches = str( round(100 * numMatches / float(numElements), 2) ) + '%'
	numMulticuts = len(guide_data[2])
	percentMulticuts = str( round(100 * numMulticuts / float(numElements), 2) ) + '%'
	onTarget_manifest = return_manifest( guide_data[1].keys() ) #manifest of the different on-target element types (and number of each element type) from the input file that are targeted
	guide_data[6] = return_manifest( guide_data[5] ) #manifest of the different off-target element types (and number of each element type) from the background file that are targeted
	offTarget_manifest = guide_data[6]
	if hasBackground:
		num_other_elements_cut = str(len(guide_data[5]))
	else:
		num_other_elements_cut = ''
	output_line = '\t'.join((guide, strand, percentMatches, str(numMatches), percentMulticuts, str(numMulticuts), pam, str(median_cut_site), onTarget_manifest, num_other_elements_cut, offTarget_manifest))
	w = allGuides_output.write(output_line + '\n')
	if (numMatches >= bestGuide_NumCutThreshold) and (numMulticuts <= bestGuide_MultiCutLimit):
		bestGuides.append( [guide, strand, numMatches, numMulticuts, pam, median_cut_site] )
		bestGuides_ranks[guide] = len(bestGuides)
		w = bestGuides_output.write(str(bestGuides_ranks[guide]) + '\t' + output_line + '\n')


allGuides_output.close()
bestGuides_output.close()
print('\nNumber of total guide sequences detected:  ' + str(len(element_guides)))
print('Number of high-scoring guides detected:  ' + str(len(bestGuides)))
print('\tNumber on negative strand:  ' + str(len( [g[0] for g in bestGuides if g[1] == '-'] )))
print('\tNumber on positive strand:  ' + str(len( [g[0] for g in bestGuides if g[1] == '+'] )))



# STEP3B: ADJUST MEDIAN CUT SITE POSITIONS BY CHECKING RELATIVE DISTANCE TO NEARBY GUIDES ON ELEMENTS THEY CUT TOGETHER
print('\nADJUSTING GUIDE CUTE SITE POSITIONS BY CHECKING RELATIVE DISTANCE TO NEARBY GUIDES...')
bestGuides.sort(key = lambda x: x[5]) #sorting the Best Guides in ascending order of cut site
num_comparators = 50 #number of preceding guides to use to estimate a guide's position
min_num_comparators = 2 #minimum number of comparators needed in order to replace the median cut site with the adjusted cut site
original_cut_sites = dict() #to store current cut sites (medians), prior to adjustment
for i in range(len(bestGuides)):
	guide_info = bestGuides[i]
	guide = guide_info[0]
	original_cut_sites[guide] = element_guides[guide][4]
	cut_site_estimates = list()
	for j in reversed(range(i)): #loop backwards among preceding guides, will exit loop when enough data obtained
		comparator_info = bestGuides[j]
		comparator_guide = comparator_info[0]
		gaps_from_comparator = list()
		for element in element_guides[guide][1]:
			if element in element_guides[comparator_guide][1]:
				gaps_from_comparator.append(element_guides[guide][1][element] - element_guides[comparator_guide][1][element])
		if len(gaps_from_comparator) > 1:
			cut_site_estimates.append(comparator_info[5] + median(gaps_from_comparator))
		if len(cut_site_estimates) >= num_comparators:
			break
	if len(cut_site_estimates) >= min_num_comparators:
		adjusted_cut_site = median(cut_site_estimates)
		guide_info[5] = adjusted_cut_site
		element_guides[guide][4] = adjusted_cut_site


#Re-write file of Best Guides, now adding adjusted cut sites
f = open(bestGuideFilename)
best_lines = f.readlines()
f.close()
newBestGuideFilename = bestGuideFilename.replace('_BestGuides', '_BestGuides_AdjustedCutSites')
output = open(newBestGuideFilename, 'w')
header = best_lines[0].split('\t')
w = output.write('\t'.join(header[:8]) + '\tAdjustedCutSite_bp\t' + '\t'.join(header[8:]))
for line in best_lines[1:]:
	t = line.split('\t')
	guide = t[1]
	w = output.write('\t'.join(t[:8]) + '\t' + str(round(element_guides[guide][4], 1)) + '\t' + '\t'.join(t[8:]))
	
		
output.close()
os.remove(bestGuideFilename) #delete the original BestGuides output file without the Adjusted Cut Positions



# STEP 4: Find the minimal list of elements that together contain all the "best guides"
#			(this will be used to upload sequences to CHOPCHOP database)
# First, determine -- for each element -- which "best guides" target it
print('\nBelow are \"high-consensus sequences\" that together include all of the \"best guides\" identified:')
guides_per_element = dict()
for guide_info in bestGuides:
	guide = guide_info[0]
	for element_name in element_guides[guide][1].keys():
		try:
			guides_per_element[element_name].add( guide )
		except KeyError:
			guides_per_element[element_name] = { guide }


# Then find the "consensus elements" that together contain cut sites for all of the "best guides"
remaining_guides_per_element = dict( guides_per_element ) #make a copy of this dictionary from which we will remove data
consensus_elements = list()
guides_covered = set()
while len(guides_covered) < len(bestGuides):
	highest_coverage_element = max(remaining_guides_per_element, key = lambda x: len(remaining_guides_per_element[x]))
	guides_gained = set( remaining_guides_per_element[highest_coverage_element] )
	guides_covered = guides_covered.union(guides_gained)
	consensus_elements.append((highest_coverage_element, len(guides_gained)))
	del remaining_guides_per_element[highest_coverage_element]
	for element, guides in remaining_guides_per_element.items():
		remaining_guides_per_element[element] = guides.difference(guides_gained)


# Report these consensus elements to the screen and to output file
consensusElements_output = open(output_directory + element_label + '_ElementsContainingAllBestGuides' + filename_suffix_GuideParameters + time_stamp + '.fasta', 'w')
consensus_header = 'SEQUENCE_NAME\tNUMBER_OF_BEST_GUIDES_GAINED_FROM_ADDITION_OF_THIS_SEQUENCE'
w = consensusElements_output.write(consensus_header + '\n')
print('\t' + consensus_header)
for i in range(len(consensus_elements)):
	w = consensusElements_output.write('>' + consensus_elements[i][0] + '\t' + str(consensus_elements[i][1]) + '\n')
	w = consensusElements_output.write(element_sequences[ consensus_elements[i][0] ] + '\n')
	print(str(i+1) + '.\t' + consensus_elements[i][0] + '\t' + str(consensus_elements[i][1]))
	
consensusElements_output.close()

# Pause to accept user input of datafile from CHOPCHOP
chopchop_file = input('\nEnter name of concatenated file containing CHOPCHOP results for the indicated "consensus" sequences: ')


### ---- PAUSE POINT!
# HERE: User will upload the sequences of these "consensus elements" to CHOPCHOP, in order to obtain data about each guide.
#	1. One-by-one, each sequence should be separately analyzed by CHOPCHOP (https://chopchop.cbu.uib.no/)
#		- Under "For", specify "Nanopore Enrichment"
#		- Click "Paste Target" and paste FASTA sequence for the element into the box
#		- Click "Options"
#		- Change GC content range to 1 - 99 to maximize yield of recovered guide data
#		- Change Self-complementarity to "-1" to remove this constraint
#		- Click "Cas9" and verify that the Efficiency score is set to "Doench et al. 2016"
#	2. Results should be downloaded by clicking "Results Table as .tsv"
#	3. Modify the downloaded results files by adding a line break at the end of the file
#	4. Concatenate the results files for all the different sequences into a single tab-delimited text file.
#		- It is OK if the same guide is present multiple times in this concatenate file. (This will be handled below.)


# STEP 5: Determine which "best guides" have acceptable CHOPCHOP scores, and are therefore "curated guides"
# First, read and store the CHOPCHOP data that was provided
print('\nFINDING \"CURATED GUIDES\" WITH ACCEPTIBLE CHOPCHOP SCORES...')
f = open(chopchop_file)
chopchop_lines = f.readlines()
f.close()
chopchop = dict()
for line in chopchop_lines:
	if line.startswith('Rank'):
		continue
	t = line.rstrip('\n').split('\t')
	guide = t[1][:(-1*pam_length)]
	if guide not in chopchop:
		chopchop[guide] = [int(t[4]), int(t[5]), float(t[-1])]
	else:  # If this guide is a duplicate, take the higher efficiency score of the two entries
		old_efficiency = chopchop[guide][-1]
		new_efficiency = float( t[-1] )
		chopchop[guide][-1] = max(old_efficiency, new_efficiency)



# Re-write the BestGuides output file by adding the CHOPCHOP data to the final columns
# And curate the "best guides" for those with acceptable CHOPCHOP scores, aka "curated guides"
GC_min, GC_max = 35, 80  #minimum and maximum GC content that will be accepted
self_comp_max = 1  #maximum self-complementarity score that will be accepted
efficiency_min = 35  #minimum CHOPCHOP on-target efficiency score that will be accepted
curatedGuideSeqs = list()
f = open(newBestGuideFilename)
best_lines = f.readlines()
f.close()
output = open(newBestGuideFilename.replace('_BestGuides_AdjustedCutSites', '_BestGuides_AdjustedCutSites_withCHOPCHOPscores'), 'w')
w = output.write(best_lines[0].rstrip('\n') + '\tGC_content\tSelf-complementarity\tCHOPCHOP_Efficiency\n')
for line in best_lines[1:]:
	w = output.write(line.rstrip('\n'))
	t = line.rstrip('\n').split('\t')
	guide = t[1]
	guide_info = chopchop.get(guide, ['']*3)
	if guide in chopchop and guide_info[0] >= GC_min and chopchop[guide][0] <= GC_max and chopchop[guide][1] <= self_comp_max and chopchop[guide][2] >= efficiency_min:
		curatedGuideSeqs.append(guide)
	w = output.write('\t' + '\t'.join([str(g) for g in guide_info]) + '\n')
		
		
output.close()
os.remove(newBestGuideFilename) #delete the original BestGuides output file without the CHOPCHOP scores added


# Report the number of "curated guides" found for each strand
curatedGuides = [g for g in bestGuides if g[0] in curatedGuideSeqs]
negStrandCutters = [(g[0], g[5]) for g in curatedGuides if g[1]=='-'] #list of negative strand curated guide sequences with cut site
posStrandCutters = [(g[0], g[5]) for g in curatedGuides if g[1]=='+'] #list of positive strand curated guide sequences with cut site
print('Number of high-scoring guides with acceptable CHOPCHOP scores:  ' + str(len(curatedGuides)))
print('\tNumber on negative strand:  ' + str(len( negStrandCutters )))
print('\tNumber on positive strand:  ' + str(len( posStrandCutters )))

	
# STEP 6: Find "pools" of guides that cut close together on the same strand and together target a minimum fraction of the elements
# First, find nearby guide pools on the NEGATIVE STRAND that together target a minimum fraction of elements, set by pool_match_threshold
print('\nFINDING GUIDE POOLS ON THE NEGATIVE STRAND...')
neg_strand_pools = list()
negStrandCutters.sort(key = lambda x: x[1]) #sorting the negative-strand curated guides in order of cut site
tenth_percentiles = list(range(10, 101, 10)) #percentiles in 10s
percentiles_of_neg_guides = [int(n) for n in np.percentile(range(len(negStrandCutters)-1), tenth_percentiles)] #percentiles to determine progress through negative-strand curated guides
for i in range(len(negStrandCutters) - 1):
	first_guide, first_guide_position = negStrandCutters[i]
	if i in percentiles_of_neg_guides:
		thisPercentile = tenth_percentiles[ percentiles_of_neg_guides.index(i) ]
		print('\t' + str(thisPercentile) + '% of negative-strand guides analyzed to form pools')
	nearby_guides = [g[0] for g in negStrandCutters[i+1:] if g[1] <= first_guide_position + max_distance_same_strand]
	if len(nearby_guides) == 0:
		continue
	targets = [ set( element_guides[first_guide][1].keys() ) ]
	remaining_combo_len = min(pool_len_per_strand - 1, len(nearby_guides))
	guide_indexes = list(range(remaining_combo_len))
	remaining_guides = [nearby_guides[j] for j in guide_indexes]
	for guide in remaining_guides:
		targets.append( targets[-1].union( set( element_guides[guide][1].keys() ) ) )
	level = remaining_combo_len - 1
	while level >= 0:
		guides = [first_guide] + remaining_guides
		last_guide_position = element_guides[guides[-1]][4]
		numTargets = len(targets[-1])
		if numTargets >= pool_match_threshold * numElements:
			neg_strand_pools.append( [guides, numTargets, first_guide_position, last_guide_position] )
		while level >= 0 and guide_indexes[level] == len(nearby_guides) + level - remaining_combo_len:
			level -= 1
		if level >= 0:
			guide_indexes[level] += 1
			remaining_guides[level] = nearby_guides[guide_indexes[level]]
			targets[level + 1] = targets[level].union( set( element_guides[ remaining_guides[level] ][1].keys() ) )
			while level < remaining_combo_len - 1:
				level += 1
				guide_indexes[level] = guide_indexes[level - 1] + 1
				remaining_guides[level] = nearby_guides[guide_indexes[level]]
				targets[level + 1] = targets[level].union( set( element_guides[ remaining_guides[level] ][1].keys() ) )


# Write negative-strand pools to output file (sorted in descending order of number of elements cut)
print('\n\t' + str(len(neg_strand_pools)) + ' guide pools found on negative strand targeting at least ' + str(100*pool_match_threshold) + '% of elements')
negPoolFilename = output_directory + element_label + '_NegativeStrandPools' + filename_suffix_ComboParameters + time_stamp + '.txt'
pool_output = open(negPoolFilename, 'w')
pool_header = ['%ElementsCut_Pool', 'FirstCutSite(median)', 'LastCutSite(median)']
for attribute in ['GuideRank', 'GuideSequence', 'RelativeCutSite', '%ElementsCut', 'NumElementsMultiCut']:
	pool_header += [attribute] + ['Guide' + str(i) + '_' + attribute for i in range(1, pool_len_per_strand + 1)]
w = pool_output.write('\t'.join(pool_header) + '\n')
for pool in sorted(neg_strand_pools, key = lambda x: x[1], reverse=True):
	# if pool has fewer than the maximum number of guides, add 'empty' guide strings
	guides = pool[0] + ['' for i in range(pool_len_per_strand - len(pool[0]))]
	# for each pool, report the % elements cut, median first cut site, and median last cut site
	w = pool_output.write(str(round(100 * pool[1]/ float(numElements), 2)) + '%\t' + str(pool[2]) + '\t' + str(pool[3]))
	# write each guide's "rank" on the list of best guides
	w = pool_output.write('\t.\t' + '\t'.join( [str(bestGuides_ranks.get(guide, '')) for guide in guides] ))
	# write each guide's sequence
	w = pool_output.write('\t.\t' + '\t'.join(guides) + '\t.')
	# write cut distances for all guides relative to the first cut
	for guide in guides:
		if guide != '':
			w = pool_output.write('\t' + str(element_guides[guide][4] - element_guides[guides[0]][4]))
		else:
			w = pool_output.write('\t')
	w = pool_output.write('\t.')
	# write the percent of elements cut by each guide (alone)
	for guide in guides:
		if guide != '':
			w = pool_output.write('\t' + str(round(100 * len(element_guides[guide][1]) / float(numElements), 2)) + '%')
		else:
			w = pool_output.write('\t')
	w = pool_output.write('\t.')
	# write the number of elements that are multiply cut by each guide (alone)
	for guide in guides:
		if guide != '':
			w = pool_output.write('\t' + str(len(element_guides[guide][2])))
		else:
			w = pool_output.write('\t')
	w = pool_output.write('\n')
	
# Report the number of negative strand guide pools found that target the specified fraction of elements
# If there are more than a maximum number of pools, then take the top-scoring pools
pool_output.close()
if len(neg_strand_pools) > max_pools_per_strand:
	neg_strand_pool_scores = [pool[1] for pool in neg_strand_pools]
	neg_strand_pool_scores.sort(reverse = True)
	limit_threshold = neg_strand_pool_scores[max_pools_per_strand - 1]
	neg_strand_pools = [pool for pool in neg_strand_pools if pool[1] >= limit_threshold]
	print('\n\tUsing the ' + str(len(neg_strand_pools)) + ' top-scoring negative-strand pools that target at least ' + str(round(100*limit_threshold/numElements, 2)) + '% of elements')
	del(neg_strand_pool_scores)


# Next, find nearby guide pools on the POSITIVE STRAND that together target a minimum fraction of elements, set by pool_match_threshold
print('\nFINDING GUIDE POOLS ON THE POSITIVE STRAND...')
pos_strand_pools = list()
posStrandCutters.sort(key = lambda x: x[1]) #sorting the positive-strand curated guides in order of cut site
percentiles_of_pos_guides = [int(n) for n in np.percentile(range(len(posStrandCutters)-1), tenth_percentiles)] #percentiles to determine progress through positive-strand curated guides
for i in range(len(posStrandCutters) - 1):
	first_guide, first_guide_position = posStrandCutters[i]
	if i in percentiles_of_pos_guides:
		thisPercentile = tenth_percentiles[ percentiles_of_pos_guides.index(i) ]
		print('\t' + str(thisPercentile) + '% of positive-strand guides analyzed to form pools')
	nearby_guides = [g[0] for g in posStrandCutters[i+1:] if g[1] <= first_guide_position + max_distance_same_strand]
	if len(nearby_guides) == 0:
		continue
	targets = [ set( element_guides[first_guide][1].keys() ) ]
	remaining_combo_len = min(pool_len_per_strand - 1, len(nearby_guides))
	guide_indexes = list(range(remaining_combo_len))
	remaining_guides = [nearby_guides[j] for j in guide_indexes]
	for guide in remaining_guides:
		targets.append( targets[-1].union( set( element_guides[guide][1].keys() ) ) )
	level = remaining_combo_len - 1
	while level >= 0:
		guides = [first_guide] + remaining_guides
		last_guide_position = element_guides[guides[-1]][4]
		numTargets = len(targets[-1])
		if numTargets >= pool_match_threshold * numElements:
			pos_strand_pools.append( [guides, numTargets, first_guide_position, last_guide_position] )
		while level >= 0 and guide_indexes[level] == len(nearby_guides) + level - remaining_combo_len:
			level -= 1
		if level >= 0:
			guide_indexes[level] += 1
			remaining_guides[level] = nearby_guides[guide_indexes[level]]
			targets[level + 1] = targets[level].union( set( element_guides[ remaining_guides[level] ][1].keys() ) )
			while level < remaining_combo_len - 1:
				level += 1
				guide_indexes[level] = guide_indexes[level - 1] + 1
				remaining_guides[level] = nearby_guides[guide_indexes[level]]
				targets[level + 1] = targets[level].union( set( element_guides[ remaining_guides[level] ][1].keys() ) )
				
# Write positive-strand pools to output file (sorted in descending order of number of elements cut)
print('\n\t' + str(len(pos_strand_pools)) + ' guide pools found on positive strand targeting at least ' + str(100*pool_match_threshold) + '% of elements')
posPoolFilename = output_directory + element_label + '_PositiveStrandPools' + filename_suffix_ComboParameters + time_stamp + '.txt'
pool_output = open(posPoolFilename, 'w')
pool_header = ['%ElementsCut_Pool', 'FirstCutSite(median)', 'LastCutSite(median)']
for attribute in ['GuideRank', 'GuideSequence', 'RelativeCutSite', '%ElementsCut', 'NumElementsMultiCut']:
	pool_header += [attribute] + ['Guide' + str(i) + '_' + attribute for i in range(1, pool_len_per_strand + 1)]
w = pool_output.write('\t'.join(pool_header) + '\n')
for pool in sorted(pos_strand_pools, key = lambda x: x[1], reverse=True):
	# if pool has fewer than the maximum number of guides, add 'empty' guide strings
	guides = pool[0] + ['' for i in range(pool_len_per_strand - len(pool[0]))]
	# for each pool, report the % elements cut, median first cut site, and median last cut site
	w = pool_output.write(str(round(100 * pool[1]/ float(numElements), 2)) + '%\t' + str(pool[2]) + '\t' + str(pool[3]))
	# write each guide's "rank" on the list of best guides
	w = pool_output.write('\t.\t' + '\t'.join( [str(bestGuides_ranks.get(guide, '')) for guide in guides] ))
	# write each guide's sequence
	w = pool_output.write('\t.\t' + '\t'.join(guides) + '\t.')
	# write cut distances for all guides relative to the first cut
	for guide in guides:
		if guide != '':
			w = pool_output.write('\t' + str(element_guides[guide][4] - element_guides[guides[0]][4]))
		else:
			w = pool_output.write('\t')
	w = pool_output.write('\t.')
	# write the percent of elements cut by each guide (alone)
	for guide in guides:
		if guide != '':
			w = pool_output.write('\t' + str(round(100 * len(element_guides[guide][1]) / float(numElements), 2)) + '%')
		else:
			w = pool_output.write('\t')
	w = pool_output.write('\t.')
	# write the number of elements that are multiply cut by each guide (alone)
	for guide in guides:
		if guide != '':
			w = pool_output.write('\t' + str(len(element_guides[guide][2])))
		else:
			w = pool_output.write('\t')
	w = pool_output.write('\n')

# Report the number of positive strand guide pools found that target the specified fraction of elements
# If there are more than a maximum number of pools, then take the top-scoring pools
pool_output.close()
if len(pos_strand_pools) > max_pools_per_strand:
	pos_strand_pool_scores = [pool[1] for pool in pos_strand_pools]
	pos_strand_pool_scores.sort(reverse = True)
	limit_threshold = pos_strand_pool_scores[max_pools_per_strand - 1]
	pos_strand_pools = [pool for pool in pos_strand_pools if pool[1] >= limit_threshold]
	print('\n\tUsing the ' + str(len(pos_strand_pools)) + ' top-scoring positive-strand pools that target at least ' + str(round(100*limit_threshold/numElements, 2)) + '% of elements')
	del(pos_strand_pool_scores)


# STEP 7: Analyze all combinations of nearby negative- and positive-strand guide pools (in that order)
print('\nFINDING BEST COMBINATIONS OF NEGATIVE- AND POSITIVE-STRAND GUIDE POOLS...')
# First, simply count the number of possible combinations (without analyzing) to enable reporting of progress
combo_number = 0
for neg_pool in neg_strand_pools:
	pos_pools_in_range = [pool for pool in pos_strand_pools if pool[2] >= neg_pool[3] + min_gap_between_strand_pools and pool[3] <= neg_pool[2] + max_distance_opposite_strand]
	combo_number += len(pos_pools_in_range)
print('\n\tFound ' + str(combo_number) + ' combinations of nearby negative- and positive-strand guide pools.')
if combo_number == 0:
	print('\nERROR: No suitable combinations found of nearby negative- and positive-strand guide pools for match threshold ' + str(pool_match_threshold))
	print('Recommend reducing the match threshold, or increasing the number of guides per strand pool.\n')
	quit()
# Now, analyze guide combinations for various properties related to the elements they cut
print('\n\tANALYZING GUIDE COMBINATIONS...')
full_combo_list = list() # will store data about each combination of negative- and positive-strand guide pools
neg_strand_pools.sort(key = lambda x: x[3]) # sort negative-strand pools in order of the LAST cutting guide
											# this sort is import to be able to easily exclude positive-strand pools that are to the left of this
first_usable_pos_pool = 0 # will store index of element in pos_strand_pools to determine pos_stand_pools that are no longer needed
cut_percentiles = [5, 10, 20, 30, 50, 70, 80, 90, 95] # percentiles to report for distributions of cut distances
combo_counter = 0  # to track progress in analyzing guide combinations
percentiles_of_combos = [int(n) for n in np.percentile(range(combo_number), fifth_percentiles)] # percentiles to determine progress through combinations
for neg_pool in neg_strand_pools:
	if len(pos_strand_pools) == 0: #if all the positive strand pools have already been analyzed and removed from the list
		break
	# loop past positive strand pools whose first cut is too far to the left (relative to last cut of negative strand)
	while pos_strand_pools[first_usable_pos_pool][2] < neg_pool[3] + min_gap_between_strand_pools:
		first_usable_pos_pool += 1
		if first_usable_pos_pool == len(pos_strand_pools): #if there are no positive-strand pools sufficiently to the right of the negative-strand pool
			pos_strand_pools = []
			pos_pools_in_range = []
			break
	else: #if there are still possible positive-strand pools
		pos_strand_pools = pos_strand_pools[first_usable_pos_pool:] #eliminate positive strand pools that are too far to the left
		first_usable_pos_pool = 0 #reset this index to 0
		# find positive strand pools whose last cut is within the maximum distance of the first cut on the negative strand
		pos_pools_in_range = [pool for pool in pos_strand_pools if pool[3] <= neg_pool[2] + max_distance_opposite_strand]
	if len(pos_pools_in_range) == 0:
		continue
	neg_pool_guides = neg_pool[0] + ['' for i in range(pool_len_per_strand - len(neg_pool[0]))]
	neg_pool_leftcut, neg_pool_rightcut, neg_pool_multicuts, neg_pool_offTargets = dict(), dict(), set(), set()
	for guide in neg_pool[0]:
		for element, cut in element_guides[guide][1].items():
			neg_pool_leftcut[element] = min(cut, neg_pool_leftcut.get(element, cut+1))
			neg_pool_rightcut[element] = max(cut, neg_pool_leftcut.get(element, cut-1))
		neg_pool_multicuts = neg_pool_multicuts.union( element_guides[guide][2] )
		neg_pool_offTargets = neg_pool_offTargets.union( element_guides[guide][5] )
	neg_pool_targets = set( neg_pool_leftcut.keys() )
	percent_neg_pool_targets = round(100 * len(neg_pool_targets) / numElements, 2)
	for pos_pool in pos_pools_in_range:
		if combo_counter in percentiles_of_combos:
			thisPercentile = fifth_percentiles[ percentiles_of_combos.index(combo_counter) ]
			print('\t' + str(thisPercentile) + '% of guide combinations analyzed')
		combo_counter += 1
		pos_pool_guides = pos_pool[0] + ['' for i in range(pool_len_per_strand - len(pos_pool[0]))]
		full_combo_guides = neg_pool_guides + pos_pool_guides
		if len(pos_pool) == 4:
			pos_pool += [dict(), dict(), set(), set()]
			for guide in pos_pool[0]:
				for element, cut in element_guides[guide][1].items():
					pos_pool[4][element] = min(cut, pos_pool[4].get(element, cut+1))
					pos_pool[5][element] = max(cut, pos_pool[5].get(element, cut-1))
				pos_pool[6] = pos_pool[6].union( element_guides[guide][2] )
				pos_pool[7] = pos_pool[7].union( element_guides[guide][5] )
		pos_pool_leftcut, pos_pool_rightcut, pos_pool_multicuts, pos_pool_offTargets = pos_pool[4:]
		pos_pool_targets = set( pos_pool_leftcut.keys() )
		percent_pos_pool_targets = round(100 * len(pos_pool_targets) / numElements, 2)
		either_combo_targets = pos_pool_targets.union(neg_pool_targets)
		percent_either_combo_targets = round(100 * len(either_combo_targets) / numElements, 2)
		both_combo_targets = pos_pool_targets.intersection(neg_pool_targets)
		percent_both_combo_targets = round(100 * len(both_combo_targets) / numElements, 2)
		combined_score = percent_either_combo_targets + percent_both_combo_targets
		total_multicuts = neg_pool_multicuts.union(pos_pool_multicuts)
		percent_total_multicuts = round(100 * len(total_multicuts) / numElements, 2)
		onTarget_manifest = return_manifest(either_combo_targets)
		offTargets = neg_pool_offTargets.union(pos_pool_offTargets)
		num_offTargets = len(offTargets)
		offTarget_manifest = return_manifest(offTargets)
		distance_AllGuides = round(pos_pool[3] - neg_pool[2], 1)
		distance_NegGuides = round(neg_pool[3] - neg_pool[2], 1)
		distance_PosGuides = round(pos_pool[3] - pos_pool[2], 1)
		distance_BetweenStrands = round(pos_pool[2] - neg_pool[3], 1)
		first_cut = original_cut_sites[neg_pool_guides[0]] #the original unadjusted median cut site for the leftmost negative guide
		num_inverted_cut_order, num_interfering_strand_cuts = 0, 0
		guide_span_distribution, strand_separation_distribution = list(), list()
		for element in both_combo_targets:
			if pos_pool_leftcut[element] + pam_length + 4 < neg_pool_rightcut[element]:
				num_inverted_cut_order += 1
			elif pos_pool_rightcut[element] < neg_pool_rightcut[element] + min_gap_between_strand_pools:
				num_interfering_strand_cuts += 1
			elif pos_pool_leftcut[element] < neg_pool_leftcut[element] + min_gap_between_strand_pools:
				num_interfering_strand_cuts += 1 
			guide_span_distribution.append( pos_pool_rightcut[element] - neg_pool_leftcut[element] )
			strand_separation_distribution.append( pos_pool_leftcut[element] - neg_pool_rightcut[element] )
			guide_span_percentiles = np.percentile(guide_span_distribution, cut_percentiles)
			strand_separation_percentiles = np.percentile(strand_separation_distribution, cut_percentiles)
		full_combo_list.append( [full_combo_guides, combined_score, percent_either_combo_targets, percent_both_combo_targets, percent_neg_pool_targets, percent_pos_pool_targets, percent_total_multicuts, onTarget_manifest, num_offTargets, offTarget_manifest, distance_AllGuides, distance_NegGuides, distance_PosGuides, distance_BetweenStrands, num_inverted_cut_order, num_interfering_strand_cuts, first_cut, guide_span_percentiles, strand_separation_percentiles] )

print('\n\t' + str(combo_counter) + ' combinations analyzed of nearby negative- and positive-strand guide pools.')


# STEP 8: Write data about each guide combination (negative + positive strand guide pools) to output file
#		  (Results will be sorted so that higher-scoring guide combinations are at the top, but the table should be visually inspected)
print('\nREPORTING RESULTS TO OUTPUT FILE...\n')
#Sort guide combinations in order of "combined score" (primary sort, descending) and other parameters
full_combo_list.sort(key = lambda x: x[10]) #quinary sort key: distance separating all guide cut sites (ascending)
full_combo_list.sort(key = lambda x: x[8], reverse = True) #quaternary sort: number of off-target cuts from the background file
full_combo_list.sort(key = lambda x: x[15]) #tertiary sort key: number of times the positive and negative strand cuts will interfere with each other / are mutually exclusive (ascending)
full_combo_list.sort(key = lambda x: x[14]) # secondary sort key: number of times the positive strand gets cut before negative strand (ascending)
full_combo_list.sort(key = lambda x: x[1], reverse = True) #primary sort key: combined score (descending)
#Open output file and construct header
comboFilename = output_directory + element_label + '_BestGuideCombinations' + filename_suffix_ComboParameters + time_stamp + '.txt'
combo_output = open(comboFilename, 'w')
combo_header = ['ComboRank', 'ComboScore_OutOf200', '%ElementsCut_EitherStrand', '%ElementsCut_BothStrands', '%ElementsCut_NegStrand', '%ElementsCut_PosStrand', '%ElementsMultiplyCut_byAnyGuide', 'On-TargetElementsCut_EitherStrand', 'NumOff-TargetElementsCut_EitherStrand', 'Off-TargetElementsCut_EitherStrand']
combo_header += ['CutDistance_AllGuides_(medians)', 'CutDistance_NegStrandGuides_(medians)', 'CutDistance_PosStrandGuides_(medians)', 'CutDistance_BetweenStrands_(medians)', 'NumPosStrandCutsBeforeNegStrand', 'NumInterferingPosAndNegStrandCuts', 'FirstCutSite(UnadjustedMedian)']
for distribution in ['GuideSpan', 'SeparationBetweenStrandCuts']:
	combo_header += [distribution] + [str(p) + 'thPercentile_' + distribution for p in cut_percentiles]
for attribute in ['GuideRank', 'RelativeCutSite', 'Sequence', '%ElementsCut', 'NumElementsMultiCut', 'On-TargetElementsCut', 'MedianCutSite(bp)', 'CHOPCHOPEfficiency', 'SelfComplementarity', 'GCcontent', 'SequenceWithPAM', 'Strand', 'NumOtherElementsCut', 'OtherElementsCut']:
	combo_header += [attribute] + ['Guide' + str(i) + '_' + attribute for i in range(1, (2*pool_len_per_strand) + 1)]
w = combo_output.write('\t'.join(combo_header) + '\n')
#Write data for the best combinations
for i in range(len(full_combo_list)):
	combo_data = full_combo_list[i]
	guides = combo_data[0]
	# write the rank of the combination in the 1st column
	w = combo_output.write(str(i+1))
	# write "combined score" for combination in 2nd column
	w = combo_output.write('\t' + str(combo_data[1]))
	# write percentage of elements targeted: cut on either strand, cut on both strands, cut on neg strand, cut on pos strand, multiply cut by any single guide
	w = combo_output.write('\t' + '\t'.join( [str(score) + '%' for score in combo_data[2:7]] ))
	# write various statistics about on-target elements cut, off-target target cuts, and numerical cut sites
	w = combo_output.write('\t' + '\t'.join( [str(statistic) for statistic in combo_data[7:17]] ))
	# write the percentiles of the distribution of distances between the first and last cut sites (when both strands are cut)
	w = combo_output.write('\t.\t' + '\t'.join( [str(round(x)) for x in combo_data[-2]] ))
	# write the percentiles of the distribution of distances between nearest negative and positive strand cut sites (when both strands are cut)
	w = combo_output.write('\t.\t' + '\t'.join( [str(round(x)) for x in combo_data[-1]] ))
	# write each guide's "rank" on the list of best guides
	w = combo_output.write('\t.\t' + '\t'.join( [str(bestGuides_ranks.get(guide, '')) for guide in guides] ) + '\t.')
	# write cut distances for all guides relative to the first cut
	for guide in guides:
		if guide != '':
			w = combo_output.write('\t' + str(round(element_guides[guide][4] - element_guides[guides[0]][4], 1)))
		else:
			w = combo_output.write('\t')
	# write each guide's sequence (without PAM)
	w = combo_output.write('\t.\t' + '\t'.join(guides) + '\t.')
	# write the percent of elements cut by each guide (alone)
	for guide in guides:
		if guide != '':
			w = combo_output.write('\t' + str(round(100 * len(element_guides[guide][1]) / float(numElements), 2)) + '%')
		else:
			w = combo_output.write('\t')
	w = combo_output.write('\t.')
	# write the number of elements that are multiply cut by each guide (alone)
	for guide in guides:
		if guide != '':
			w = combo_output.write('\t' + str(len(element_guides[guide][2])))
		else:
			w = combo_output.write('\t')
	w = combo_output.write('\t.')
	# write a manifest of the different on-target element types (and the number of each type) from the input file that are cut by each guide
	for guide in guides:
		if guide != '':
			w = combo_output.write('\t' + return_manifest(element_guides[guide][1].keys()))
		else:
			w = combo_output.write('\t')
	# write each guide's adjusted cut site (in bp)
	w = combo_output.write('\t.\t' + '\t'.join( [str(round(element_guides.get(guide, [''])[4], 1)) for guide in guides] ))
	# write each guide's CHOPCHOP on-target efficiency score
	w = combo_output.write('\t.\t' + '\t'.join( [str(chopchop.get(guide, [''])[2]) for guide in guides] ))
	# write each guide's self-complementarity score (per CHOPCHOP)
	w = combo_output.write('\t.\t' + '\t'.join( [str(chopchop.get(guide, [''])[1]) for guide in guides] ))
	# write each guide's GC content
	w = combo_output.write('\t.\t' + '\t'.join( [str(chopchop.get(guide, [''])[0]) for guide in guides] ))
	# write each guide's sequence (with PAM)
	w = combo_output.write('\t.\t' + '\t'.join( [guide + element_guides.get(guide, [''])[3] for guide in guides] ))
	# write each guide's strand
	w = combo_output.write('\t.\t' + '\t'.join( [element_guides.get(guide, [''])[0] for guide in guides] ) + '\t.')
	# write number of OTHER elements cut by each guide (if background file supplied) 
	for guide in guides:
		if guide != '':
			w = combo_output.write('\t' + str(len(element_guides[guide][5])))
		else:
			w = combo_output.write('\t')
	# write tally of OTHER elements cut by each guide (if background file supplied)
	w = combo_output.write('\t.\t' + '\t'.join( [element_guides.get(guide, [''])[6] for guide in guides] ))
	w = combo_output.write('\n')


combo_output.close()
