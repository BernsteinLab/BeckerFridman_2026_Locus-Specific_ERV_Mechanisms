#!/usr/bin/env Python3

#### Script: filterFile_exactNumber.py
#### Justin S. Becker
#### 04-01-2024
#### Takes a tab-delimited text file; writes a new file of only lines where a specified column EXACTLY equals a certain value

# USAGE: Python3 [PATH]/filterFile_exactNumber.py [input file] [column containing value] [specified value] [optional: -h if header]
#				[optional: -o OUTPUT_FILENAME]

# Input specifications:
# 	- If -h is specified, then the first line of input file will automatically be written to output file (header).
# 	- "Column containing value" should be an integer (1 for 1st column, 2 for 2nd column, etc)
# 	- Specified value can be an integer or floating point number. Lines will be written to output file if the number exactly equal to this specified_value.

# If output filename is not specified with '-o', then output filename will end with '.LinesEqualTo[XXX].[suffix]'

import sys

# global variables
usage_string = '\nUSAGE: Python3 [PATH]/filterFile_exactNumber.py [input file] [column containing value] [specified value] '+\
			   '[optional: -h if header] [optional: -o OUTPUT_FILENAME]\n\n' +\
			   'Input requirements:\n' +\
			   ' 	- If -h is specified, then the first line of input file will automatically be written to output file (header).\n' +\
			   ' 	- \"Column containing value\" should be an integer (1 for 1st column, 2 for 2nd column, etc)\n' +\
			   ' 	- Specified value can be an integer or floating point number. Lines will be written to output file if the number exactly equal to this specified_value.\n'

# The main function
def main(args):
	#parse command-line arguments
	if '-h' in args: #if there is a header that should be written to output file
		header = True
		args.remove('-h')
	else:
		header = False
	
	if '-o' in args: #if an output filename was specified
		outFile_specified = True
		outFile_index = args.index('-o')
		x = args.pop(outFile_index)
		try:
			output_filename = args.pop(outFile_index)
		except IndexError:
			sys.exit(usage_string + '\nOutput filename not specified.\n')
	else:
		outFile_specified = False
		
	if len(args) != 4: #if incorrect number of (remaining) command-line arguments
		sys.exit(usage_string)
	
	input_file = args[1]
	try:
		column = int(args[2]) - 1  #converts column to Python index (eg, 1st column becomes 0)
	except ValueError:
		sys.exit(usage_string + '\nSpecified column must be a number.\n')
	
	value_string = args[3]
	if '.' in value_string:
		isFloat = True
		try:
			specified_value = float(value_string)
		except ValueError:
			sys.exit(usage_string + '\nSpecified value must be an integer or floating point number.\n')
	else:
		isFloat = False
		try:
			specified_value = int(value_string)
		except ValueError:
			sys.exit(usage_string + '\nSpecified value must be an integer or floating point number.\n')
	
	#construct output filename if it was not specified
	if not outFile_specified:
		file_suffix = input_file.split('.')[-1]
		output_filename = '.'.join( input_file.split('.')[:-1] ) + '.LinesEqualTo' + value_string + '.' + file_suffix
	
	#open input and output files
	f = open(input_file); line = f.readline()
	output = open(output_filename, 'w')
		
	#write header to output file if -h specified
	if header:
		w = output.write(line)
		line = f.readline()
	
	#main algorithm for filtering lines
	while line != '':
		t = line.rstrip('\n').split('\t')
		if isFloat:
			try:
				query_value = float( t[column] )
			except ValueError:
				sys.exit('\nERROR: Input file does not always have a number in column ' + str(column+1) + '.\n')
		else:
			try:
				query_value = int( t[column] )
			except ValueError:
				sys.exit('\nERROR: Input file does not always have a number in column ' + str(column+1) + '.\n')
		if query_value == specified_value:
			w = output.write(line)
		line = f.readline()
	
	#close files
	output.close()
	f.close()
    
# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
