#!/usr/bin/env Python3

#### Script: translateName.py
#### Justin S. Becker
#### February 26, 2024
#### Translate one string to another using a reference table

# Input specifications:
# 	- Reference table should be supplied as a tab-delimited text file with at least two columns
#	- Script will translate a string found in 1st column into the corresponding string in the 2nd column

import sys

# The main function
def main(args):
	usage_string = '\nUSAGE: Python3 ' + args[0] + ' [REFERENCE TABLE] [QUERY]\n'
	if len(args) != 3:
		sys.exit(usage_string)
	translation_file, query = args[1:]
	
	# Make dictionary from input translation file
	translations = dict()
	f = open(translation_file)
	line = f.readline()
	while line != '':
		t = line.rstrip('\n').split('\t')
		if t[0] in translations:
			sys.exit('ERROR: translation file has multiple entries for item: ' + t[0])
		translations[ t[0] ] = t[1]
		line = f.readline()
	f.close()
	
	# print translation of query
	if query in translations:
		print(translations[query])	
    
# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
