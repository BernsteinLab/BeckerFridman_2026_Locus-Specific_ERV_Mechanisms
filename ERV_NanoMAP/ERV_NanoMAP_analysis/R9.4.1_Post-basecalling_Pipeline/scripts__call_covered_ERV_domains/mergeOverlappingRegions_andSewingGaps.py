#!/usr/bin/env Python3

#### Script: mergeOverlappingRegions_andSewingGaps.py
#### Justin S. Becker
#### January 3, 2025
#### Take a sorted BED file and sew together adjacent regions if they overlap or are separated by specified 'gap regions'
####	In the process, keep track of regions merged and adjust names when sewing over an element end.

# USAGE: Python3 mergeOverlappingRegions_andSewingGaps.py [SORTED BED FILE OF INPUT REGIONS OVERLAPPING COVERED ELEMENTS]
#														  [INTERSECTION FILE OF GAP-COVERAGE REGIONS OVERLAPPING COVERED ELEMENTS]
#														  [OUTPUT FILENAME]

import sys
usageString = '\nUSAGE: Python3 ' + sys.argv[0].split('/')[-1] + ' [SORTED BED FILE OF INPUT REGIONS OVERLAPPING COVERED ELEMENTS]' +\
															 ' [INTERSECTION FILE OF GAP-COVERAGE REGIONS OVERLAPPING COVERED ELEMENTS]' +\
															 ' [OUTPUT FILENAME]'
if len(sys.argv) != 4:
	sys.exit(usageString)
domainsForCoveredElements, overlappingGapRegions, outputFilename = sys.argv[1:]

#Make a list (set) of the "gap regions" on each chromosome
#	"Gap regions" are where the coverage drops to one below the threshold coverage,
#		and they are also required to be within ERVs or flanking regions
#	Gap regions will be included when merging domains below, if they fall between two regions
#		of sufficient coverage from the same ERV or its flanks
f = open(overlappingGapRegions)
lines = f.readlines()
f.close()
gapRegions = dict()
for line in lines:
	t = line.rstrip('\n').split('\t')
	chrom, start, stop = t[0], int(t[1]), int(t[2])
	try:
		gapRegions[ chrom ].add( (start,stop) )
	except KeyError:
		gapRegions[ chrom ] = set()
		gapRegions[ chrom ].add( (start,stop) )


# Merge overlapping regions in a sorted BED file:
#		- The final merged regions will be numbered ("region_1", "region_2", etc) in the 4th column.
#		- The names of the original regions being merged will be recorded in the 5th column, separated by a ; delimiter
#		- However, names ending in "_flank" (signifying that they overlap an ERV flank but not the ERV itself) will be removed,
#				unless there are only flanking regions in the final merged segment, in which case these names will be retained.
#		- IMPORTANT: in addition to merging overlapping regions, this function will sew together nearby regions
#				that are exactly separated by a "gap region" (one minus coverage threshold, as defined above)
#		- If the above "gap-filling" step above creates new coverage over an ERV end, the names written to the 5th column are adjusted
#				accordingly (eg, so that merging a right "_flank" and a "_middle" produces a "_right" coverage domain).
f = open(domainsForCoveredElements); line = f.readline()
output = open(outputFilename, 'w')
chrSeen = [ '' ]
initialRegionCount, mergedRegionCount = 0, 0
while line != '':
	initialRegionCount += 1
	t = line.rstrip('\n').split('\t')
	chrom, regionStart, regionStop = t[0], int(t[1]), int(t[2])
	namesMerged = [ t[3] ]
	if chrom != chrSeen[-1]:
		if chrom in chrSeen:
			sys.exit('ERROR!! BED file ' + domainsForCoveredElements + ' is not sorted by chromosome.\nEXITING...')
		chrSeen.append(chrom)
	line = f.readline(); lastStart = regionStart
	while line != '':
		t = line.rstrip('\n').split('\t')
		chrom, start, stop, name = t[0], int(t[1]), int(t[2]), t[3]
		if chrom != chrSeen[-1]:
			break
		if start < lastStart:
			sys.exit('ERROR!! BED file ' + domainsForCoveredElements + ' is not sorted.\nEXITING...')
		if start > regionStop:
			if (regionStop, start) in gapRegions.get(chrom, []):
				gapSize = start - regionStop
				print('Merging ' + str(gapSize) + '-bp below-threshold gap on ' + chrom + ' between ' + str(regionStop) + ' and ' + str(start))
				if name.endswith('_middle'):
					erv = name[:-7]
					if erv + '_flank' in namesMerged and erv + '_left' not in namesMerged:
						name = erv + '_left'
						print('\tMerging left flank and middle, now covering left side of ERV ' + erv)
				if name.endswith('_flank'):
					erv = name[:-6]
					if erv + '_middle' in namesMerged and erv + '_right' not in namesMerged:
						name = erv + '_right'
						print('\tMerging middle and right flank, now covering right side of ERV ' + erv)
					elif erv + '_left' in namesMerged and erv + '_right' not in namesMerged:
						name = erv + '_right'
						print('\tMerging left side and right flank, now covering right side of ERV ' + erv)
			else:
				break
		regionStop = max(stop, regionStop)
		if name not in namesMerged:
			namesMerged.append(name)
		initialRegionCount += 1
		line = f.readline(); lastStart = start
	mergedRegionCount += 1
	erv_overlaps = [e for e in namesMerged if not e.endswith('_flank')]
	if len(erv_overlaps) > 0:
		regionName = ';'.join(erv_overlaps)
	else:
		regionName = ';'.join(namesMerged)
	w = output.write(chrSeen[-1] + '\t' + str(regionStart) + '\t' + str(regionStop) + '\tregion_' + str(mergedRegionCount) + '\t' + regionName + '\n')

f.close()
output.close()
print('\n' + str(initialRegionCount) + ' genomic regions merged into ' + str(mergedRegionCount) + ' regions.\n')
