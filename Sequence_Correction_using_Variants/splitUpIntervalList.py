#!/usr/bin/env Python3

#### Script: splitUpIntervalList.py
#### Justin S. Becker
#### Sept 14, 2024
#### Takes a Picard/GATK interval_list file and splits up into separate files for each interval (with header)

# USAGE: Python3 splitUpIntervalList.py [INPUT_INTERVAL_LIST] [DESTINATION_PATH]

import sys

# The main function
def main(args):
	# Parse command-line arguments
	usage_string = '\nUSAGE: Python3 ' + args[0].split('/')[-1] + ' [INPUT_INTERVAL_LIST] [DESTINATION_PATH]\n'
	if len(args) != 3:
		sys.exit(usage_string)
	interval_list_file, directory = args[1:]
	if directory[-1] != '/':
		directory += '/'
	f = open(interval_list_file)
	line = f.readline()
	header = ''
	names_seen = set()
	while line[0] == '@':
		header += line
		line = f.readline()
	while line != '':
		t = line.rstrip('\n').split('\t')
		name = t[4]
		if name in names_seen:
			sys.exit('\nERROR! REDUNDANTLY NAMED INTERVALS IN INPUT FILE!\n\n')
		names_seen.add( name )
		output = open(directory + name + '.interval_list', 'w')
		w = output.write(header + line)
		output.close()
		line = f.readline()

	f.close()
	print('\nCompleted splitting of interval list file into ' + str(len(names_seen)) + ' separate files.')
	print('\tEach with a header of ' + str(len(header.split('\n')) - 1) + ' lines.\n')
	

# The following code is executed upon command-line invocation
if __name__ == '__main__': main(sys.argv)
