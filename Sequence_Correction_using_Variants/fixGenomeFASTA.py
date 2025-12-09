# Reformats sequence header lines of FASTA file to list the chromosome names
# (For fixing output of "alternatereference_20241001.sh" for whole genome reference correction)
# Code updated 06-02-2025

def fixGenomeFASTA(fasta):
	outputName = fasta.rstrip('.fasta').rstrip('.fa') + '.fixed.fa'
	f = open(fasta); line = f.readline()
	output = open(outputName, 'w')
	while line != '':
		if line[0] == '>':
			coord = line[1:].rstrip('\n').split()[1]
			chrom, rest = coord.split(':')
			w = output.write('>' + chrom + '\n')
			print(chrom)
		else:
			w = output.write(line)
		line = f.readline()
	f.close()
	output.close()
