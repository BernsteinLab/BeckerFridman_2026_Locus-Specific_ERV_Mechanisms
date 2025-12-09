#!/usr/bin/env Python3

#### Script: filterRegions_KeepIfElementCoveredAtEitherEnd.py
#### Justin S. Becker
#### January 2, 2025
#### Filter file of covered regions overlapping ERVs and/or their flanking regions, and retain only those regions
####	for ERVs that have sufficient coverage at one or both ERV ends. In the process, re-name the retained regions
####	based on whether they overlap the ERV left-side, right-side, middle region, whole ERV, or just flanking region

# USAGE: Python3 filterRegions_KeepIfElementCoveredAtEitherEnd.py [BED FILE OF INPUT REGIONS OVERLAPPING ELEMENTS AND/OR FLANKS]
#																  [REGIONS INTERSECTED WITH ELEMENT LEFT ENDS]
#																  [REGIONS INTERSECTED WITH ELEMENT RIGHT ENDS]
#																  [REGIONS INTERSECTED WITH ELEMENTS]
#																  [SAMPLE NAME]
#																  [MINIMUM COVERAGE THRESHOLD]
#																  [OUTPUT FILENAME]

import sys
usageString = '\nUSAGE: Python3 ' + sys.argv[0].split('/')[-1] + ' [BED FILE OF INPUT REGIONS OVERLAPPING ELEMENTS AND/OR FLANKS]' +\
															 ' [REGIONS INTERSECTED WITH ELEMENT LEFT ENDS]' +\
															 ' [REGIONS INTERSECTED WITH ELEMENT RIGHT ENDS]' +\
															 ' [REGIONS INTERSECTED WITH ELEMENTS]' +\
														     ' [SAMPLE NAME]' +\
														     ' [MINIMUM COVERAGE THRESHOLD]' +\
															 ' [OUTPUT FILENAME]'			
if len(sys.argv) != 8:
	sys.exit(usageString)
inputRegionFile, leftOverlapsFile, rightOverlapsFile, elementOverlapFile, sampleName, minCoverage, outputFilename = sys.argv[1:]

# Make a list (set) of the ERVs with sufficient coverage at their LEFT end, and the corresponding domains of coverage that overlap the left end
leftERVs, leftDomains = set(), set()
f = open(leftOverlapsFile)
lines = f.readlines(); f.close()
for line in lines:
	t = line.split('\t')
	if t[3] != t[9]: #require that the coverage region and the overlapping element end be for the same matching element
		continue
	if t[3] in leftERVs:
		sys.exit('ERROR!! Multiple left-sided domains for ERV ' + t[3] + '\nEXITING...')
	leftERVs.add( t[3] )
	leftDomains.add( '\t'.join(t[:6])) # domain coordinates
	

# Make a list (set) of the ERVs with sufficient coverage at their right end, and the corresponding domains of coverage that overlap the right end
rightERVs, rightDomains = set(), set()
f = open(rightOverlapsFile)
lines = f.readlines(); f.close()
for line in lines:
	t = line.split('\t')
	if t[3] != t[9]: #require that the coverage region and the overlapping element end be for the same matching element
		continue
	if t[3] in rightERVs:
		sys.exit('ERROR!! Multiple right-sided domains for ERV ' + t[3] + '\nEXITING...')
	rightERVs.add( t[3] )
	rightDomains.add( '\t'.join(t[:6]))


# Merge both lists and determine which ERVs have bidirectional or unidirectional coverage	
coveredERVs = leftERVs.union(rightERVs)
coveredProviruses = {e for e in coveredERVs if '_Provirus_#' in e}
print('Number of ERVs with overlaps on their left end:  ' + str(len(leftERVs)))
print('Number of ERVs with overlaps on their right end:  ' + str(len(rightERVs)))
print('Number of ERVs with overlaps on either end:  ' + str(len(coveredERVs)))
print('Number of ERV that are proviruses and have overlaps on either end:  ' + str(len(coveredProviruses)) + '\n')

bidirectional_proviruses, unidirectional_proviruses, bidirectional_repeats, unidirectional_repeats = set(), set(), set(), set()
for erv in coveredERVs:
	if erv in leftERVs and erv in rightERVs:
		if '_Provirus_#' in erv:
			bidirectional_proviruses.add( erv )
		else:
			bidirectional_repeats.add( erv )
	else:
		if '_Provirus_#' in erv:
			unidirectional_proviruses.add( erv )
		else:
			unidirectional_repeats.add( erv )

print(str(len(coveredProviruses)) + ' ERV proviruses have sufficient coverage at one or both ends.' +\
	'\n' + str(len(coveredERVs) - len(coveredProviruses)) + ' non-provirus ERV-int repeats have sufficient coverage at one or both ends.' +\
	'\n\n' + str(len(bidirectional_proviruses)) + ' ERV proviruses have sufficient coverage at BOTH ends.' +\
	'\n' + str(len(bidirectional_repeats)) + ' non-provirus ERV-int repeats have sufficient coverage at BOTH ends.' +\
	'\n\n' + str(len(unidirectional_proviruses)) + ' ERV proviruses have sufficient coverage at only one end.' +\
	'\n' + str(len(unidirectional_repeats)) + ' non-provirus ERV-int repeats have sufficient coverage at only one end.\n')

# Write list of covered ERVs to output file, recording their bidirectional or unidirectional status
coveredElementList_filename = 'ListOfCoveredERVs.ProvirusesAndERV-intRepeats.' + minCoverage + 'XCoverageAtEitherEnd.AtLeast1kb.' + sampleName + '.txt'
output = open(coveredElementList_filename, 'w')
for erv in sorted(list(bidirectional_proviruses)):
	w = output.write(erv + '\t' + 'bidirectional_provirus' + '\n')
	
for erv in sorted(list(bidirectional_repeats)):
	w = output.write(erv + '\t' + 'bidirectional_repeat' + '\n')
	
for erv in sorted(list(unidirectional_proviruses)):
	w = output.write(erv + '\t' + 'unidirectional_provirus' + '\n')
	
for erv in sorted(list(unidirectional_repeats)):
	w = output.write(erv + '\t' + 'unidirectional_repeat' + '\n')

output.close()
print('Wrote file of Covered ERVs:\n    ' + coveredElementList_filename)

#Make a list (set) of which regions of coverage overlap the "body" of the ERV (as opposed to only the flanks)
#This will help when renaming regions below.
bodyDomains = set()
f = open(elementOverlapFile)
lines = f.readlines(); f.close()
for line in lines:
	t = line.split('\t')
	if t[3] != t[9]: #require that the coverage region and the overlapping element end be for the same matching element
		continue
	bodyDomains.add( '\t'.join(t[:6]))
	

#Filter file of covered ERV+flanking regions to retain only those with sufficient coverage at one or both ERV ends
#In the process, re-name the retained regions based on whether they overlap the ERV left-side, right-side, middle region, whole ERV, or just flanking region
f = open(inputRegionFile)
lines = f.readlines()
f.close()
output = open(outputFilename, 'w')
for line in lines:
	t = line.rstrip('\n').split('\t')
	if t[3] not in coveredERVs:
		continue
	domain = '\t'.join(t[:6])
	if domain in leftDomains:
		if domain in rightDomains:
			t[3] += '_whole'
		else:
			t[3] += '_left'
	elif domain in rightDomains:
		t[3] += '_right'
	elif domain in bodyDomains:
		t[3] += '_middle'
	else:
		t[3] += '_flank'
	w = output.write('\t'.join(t[:6]) + '\n')
		
output.close()
