#!/usr/bin/env Python3

# Justin S. Becker
# Aggregate/sort the ATAC Giggle Scores per TE family from Ivancevic et al Supplemental Table S1

import numpy as np

# Input and output tables
filtered_te_table = 'TableS1_top_23_TEs_after_filtering_Ivancevic2024.txt'
output_table = 'Top_23_TEs_with_their_giggle_scores_aggregated_across_cancers.txt'

# Read and store data from Filtered Table of Top 23 TEs from Ivancevic et al Table S1
f = open(filtered_te_table)
lines = f.readlines()
f.close()
tes = dict()
for line in lines[1:]:
	t = line.rstrip('\n').split('\t')
	name, giggle = t[1], float(t[5])
	try:
		tes[name].append(giggle)
	except KeyError:
		tes[name] = [ giggle ]

# Sort each list of odds ratios per TE (descending), and insert average and median at the beginning of the list
for name in tes:
	tes[name].sort(reverse=True)
	tes[name].insert(0, np.median( tes[name] ))
	tes[name].insert(0, np.mean( tes[name][1:] ))

# Write values to output table, one line per TE, sorted by descending top giggle score
output = open(output_table, 'w')
w = output.write('TE_family\tAverage_GiggleScore\tMedian_GiggleScore\tGiggleScores...\n')
for name, scores in sorted(tes.items(), key=lambda item: float(item[1][2]), reverse=True):
	w = output.write(name + '\t' + '\t'.join([str(round(s, 3)) for s in scores]) + '\n')

output.close()
