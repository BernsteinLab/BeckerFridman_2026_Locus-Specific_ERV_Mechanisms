#!/usr/bin/env Python3

# Justin S. Becker
# Take lists of ERVs (first tab-delimited column) and report count per targeted ERV clade

from glob import glob

# Translations of ERV families into targeted clades
clades = {'HERVH-int': 'HERVH',
			'HERVK-int': 'HERVK',
			'HERVE-int': 'HERVE', 'HERVE_a-int': 'HERVE',
			'HERV9-int': 'HERV9', 'HERV9N-int': 'HERV9', 'HERV9NC-int': 'HERV9',
			'HERVK9-int': 'HERVK9',
			'HERVL-int': 'HERVL',
			'HERVIP10F-int': 'HERVIP', 'HERVIP10FH-int': 'HERVIP', 'HERVIP10B3-int': 'HERVIP', 'HERVI-int': 'HERVIP',
			'Harlequin-int': 'HARLEQUIN',
			'HERVK11-int': 'HERVK11'}

# Numerical index of column in tab-delimited files where ERV name will be listed
erv_index = 0

# Print header (sorted order of clades)
clade_order = sorted( set(clades.values()) )
print('CLADE\t' + '\t'.join(clade_order))

# Loop through files and report number of ERV proviruses in each clade			
for file in sorted(glob('ListOfCoveredERVs*.txt')) + glob('List_of_ERV_Proviruses*.txt'):
	f = open(file)
	lines = f.readlines()
	f.close()
	counts = {name:0 for name in clade_order}
	for line in lines:
		element = line.rstrip('\n').split('\t')[erv_index]
		if '_Provirus_#' not in element:
			continue
		family, number = element.split('_Provirus_#')
		if family in clades:
			thisClade = clades[family]
			counts[thisClade] += 1
	print(file + '\t' + '\t'.join([str(counts[x]) for x in clade_order]))
