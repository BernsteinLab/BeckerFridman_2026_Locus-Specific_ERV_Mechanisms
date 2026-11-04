#!/bin/bash -l
# original Author: Justin Becker
# Created: January 3, 2025
# Calls regions of sufficient coverage over ERVs and their 10-kb flanks
###############################################################################
# INPUTS: $1 -> genome-coverage bedgraph of filtered reads ([EXPERIMENT].filtered.sorted.bgr)

## qsub arguments
#$ -l h_vmem=20G
#$ -l h_rt=12:00:00
#$ -l os=RedHat7
#$ -cwd
#$ -r y
#$ -j y
#$ -o call_covered_ERV_domains.log
#$ -e all_covered_ERV_domains.error

reuse -q UGER
reuse -q Python-3.6
reuse -q BEDTools

coverageMin="8"
gapMin="7"

EXPECTED_ARGS=1
if [ $# -ne $EXPECTED_ARGS ]; then
	echo "Usage: $0 [EXPERIMENT].filtered.sorted.bgr"
	exit 1
fi

# Scripts
THIS_SCRIPT_DIR=$(readlink -f $(dirname "$0"))
script_directory=$THIS_SCRIPT_DIR/scripts__call_covered_ERV_domains
filterScript=$script_directory/filterFile_MinNumber.py
mergeScript=$script_directory/poolNearbySites_v2.py
filterExactScript=$script_directory/filterFile_exactNumber.py
filterCoveredEnds=$script_directory/filterRegions_KeepIfElementCoveredAtEitherEnd.py
mergeDomainsAndGaps=$script_directory/mergeOverlappingRegions_andSewingGaps.py
if [[ ! -x $filterScript || ! -x $mergeScript || ! -x $filterExactScript || ! -x $filterCoveredEnds || ! -x $mergeDomainsAndGaps ]] ; then
	echo -e "\nERROR: Cannot find all scripts or they are not executable:\n${filterScript}\n${mergeScript}"
	echo -e "${filterExactScript}\n${filterCoveredEnds}\n${mergeDomainsAndGaps}"
	exit 2
fi

# Element annotations
elementName="ERV"
annotation_directory=$THIS_SCRIPT_DIR/annotations
elements=$annotation_directory/ERV_Proviruses.AndNonRedundantERV-intElements.RepeatMasker.hg38.NoAltContigs.SimplifiedNames.sorted.bed
elementsWithFlanks=$annotation_directory/10kbFlanksAddedTo.ERV_Proviruses.AndNonRedundantERV-intElements.RepeatMasker.hg38.NoAltContigs.SimplifiedNames.sorted.bed
elementLeftEnds=$annotation_directory/FirstNucleotideOf.ERV_Proviruses.AndNonRedundantERV-intElements.RepeatMasker.hg38.NoAltContigs.SimplifiedNames.sorted.bed
elementRightEnds=$annotation_directory/LastNucleotideOf.ERV_Proviruses.AndNonRedundantERV-intElements.RepeatMasker.hg38.NoAltContigs.SimplifiedNames.bed
if [[ ! -f $elements || ! -f $elementsWithFlanks || ! -f $elementLeftEnds || ! -f $elementRightEnds ]] ; then
	echo -e "\nERROR: Cannot find all element annotation files:\n${elements}\n${elementsWithFlanks}"
	echo -e "${elementLeftEnds}\n${elementRightEnds}"
	exit 3
fi

# Removing input file suffixes to get sample name
name=`basename "${1%.bgr}"`
name="${name%.bedgraph}"
name="${name%.sorted}"
name="${name%.filtered}"
echo -e "\n** CALLING COVERED ${elementName} DOMAINS FOR SAMPLE '$name' **\n"
saveDirectory="savedIntermediateFiles_CallingCovered${elementName}domains_$name"
if [ -d $saveDirectory ]; then
	echo -e "ERROR: Directory already exists for saving intermediate files: ${saveDirectory}\nExiting..."
	exit 4
fi
mkdir $saveDirectory

# 1. Filtering bedgraph for regions above coverage minimum
echo "STEP 1: FILTERING FOR REGIONS OF" $coverageMin"X COVERAGE"
coverageRegions=$name"."$coverageMin\XCoverageRegions.bgr
python $filterScript $1 4 $coverageMin -o $coverageRegions
if [ ! -s $coverageRegions ]; then
	echo -e "\nERROR: filtering failed in script $filterScript"
	echo "File '$coverageRegions' not found or empty. Exiting..."
	exit 5
fi
echo "Wrote temporary file:" $coverageRegions

# 2. Merging adjacent regions of sufficient coverage into domains
echo -e "\nSTEP 2: MERGING ADJACENT REGIONS OF" $coverageMin"X COVERAGE TO FORM DOMAINS"
coverageDomains=$name"."$coverageMin\XCoverageDomains.bed
python $mergeScript $coverageRegions 0 -o $coverageDomains
if [ ! -s $coverageDomains ]; then
	echo -e "\nERROR: merging failed in script $mergeScript"
	echo "File '$coverageDomains' not found or empty. Exiting..."
	exit 6
fi
echo "Wrote file:" $coverageDomains

# 3. Filtering bedgraph for regions with coverage exactly equal to the gap minimum
echo -e "\nSTEP 3: FILTERING FOR REGIONS OF EXACTLY" $gapMin"X COVERAGE (will use as potential gap regions)"
gapRegions=$name".exactly"$gapMin\XCoverageRegions.bed
python $filterExactScript $1 4 $gapMin -o $gapRegions
if [ ! -s $gapRegions ]; then
	echo -e "\nERROR: filtering failed in script $filterExactScript"
	echo "File '$gapRegions' not found or empty. Exiting..."
	exit 7
fi
echo "Wrote Gap Region file:" $gapRegions

# 4. Intersecting coverage domains with elements of interest including their flanking regions
echo -e "\nSTEP 4: INTERSECTING DOMAINS OF" $coverageMin"X COVERAGE WITH ELEMENTS OF INTEREST AND THEIR FLANKING REGIONS"
coverageDomainsOverlapping=${coverageDomains%.bed}".Overlapping${elementName}sPlus10kbFlanks.bed"
bedtools intersect -a $elementsWithFlanks -b $coverageDomains > $coverageDomainsOverlapping
if [ ! -s $coverageDomainsOverlapping ]; then
	echo -e "\nERROR: bedtools intersection failed; file '$coverageDomainsOverlapping' not found or empty. Exiting..."
	exit 8
fi
echo "Wrote temporary overlap file:" $coverageDomainsOverlapping

# 5. Filter these overlap regions to retain regions only >= 1 kb.
echo -e "\nSTEP 5: FILTERING REGIONS OF INTEREST WITH AT LEAST" $coverageMin"X COVERAGE TO REMOVE THOSE SMALL THAN 1 KB"
coverageDomainsOverlappingFiltered=${coverageDomainsOverlapping%.bed}".1kbCutoff.bed"
awk '{if($3-$2 >= 1000) print}' $coverageDomainsOverlapping > $coverageDomainsOverlappingFiltered
if [ ! -s $coverageDomainsOverlappingFiltered ]; then
	echo -e "\nERROR: no regions of greater than 1 KB found. Exiting..."
	exit 9
fi
echo "Wrote filtered overlap file:" $coverageDomainsOverlappingFiltered

echo -e "\nComparison of number of domains before and after length filtering:"
wc -l $coverageDomainsOverlapping
wc -l $coverageDomainsOverlappingFiltered

# 6. Intersecting the gap regions (of exactly the coverage of the gap minimum) with the elements of interest including their flanking regions
echo -e "\nSTEP 6: INTERSECTING GAP REGIONS OF EXACTLY" $gapMin"X COVERAGE WITH ELEMENTS OF INTEREST AND THEIR FLANKING REGIONS"
overlappingGapRegions=${gapRegions%.bed}".Overlapping${elementName}sPlus10kbFlanks.bed"
bedtools intersect -a $elementsWithFlanks -b $gapRegions > $overlappingGapRegions
echo "Wrote temporary file of Overlapping Gap Regions:" $overlappingGapRegions

# 7. Determining which potential coverage regions overlap the left end, right end, or any part of the elements (as opposed to the flanks)
echo -e "\nSTEP 7: DETERMINING WHICH COVERAGE REGIONS OVERLAP THE LEFT END, THE RIGHT END, OR ANY PART OF THE ELEMENTS"
leftOverlaps=${coverageDomains%.bed}".1kbCutoff.OverlappingLEFTendOf${elementName}s.bed"
bedtools intersect -wo -a $coverageDomainsOverlappingFiltered -b $elementLeftEnds > $leftOverlaps
echo "Wrote temporary file:" $leftOverlaps

rightOverlaps=${coverageDomains%.bed}".1kbCutoff.OverlappingRIGHTendOf${elementName}s.bed"
bedtools intersect -wo -a $coverageDomainsOverlappingFiltered -b $elementRightEnds > $rightOverlaps
echo "Wrote temporary file:" $rightOverlaps

elementOverlaps=${coverageDomains%.bed}".1kbCutoff.Overlapping${elementName}s.bed"
bedtools intersect -wo -a $coverageDomainsOverlappingFiltered -b $elements > $elementOverlaps
echo "Wrote temporary file:" $elementOverlaps

if [[ ! -s $leftOverlaps || ! -s $rightOverlaps || ! -s $elementOverlaps ]]; then
	echo -e "\nERROR: bedtools intersections failed; at least one of these files is empty or missing:"
	echo -e "${leftOverlaps}\n${rightOverlaps}\n${elementOverlaps}"
	echo "Exiting..."
	exit 10
fi

# 8. Filtering regions only for elements that have at least one end sufficiently covered
echo -e "\nSTEP 8: FILTERING REGIONS TO RETAIN ONLY THOSE FOR ELEMENTS THAT HAVE AT LEAST ONE END SUFFICIENTLY COVERED"
domainsForCoveredElements=${coverageDomainsOverlappingFiltered%.bed}".Only${elementName}sWithCoveredEnds.bed"
python $filterCoveredEnds $coverageDomainsOverlappingFiltered $leftOverlaps $rightOverlaps $elementOverlaps $name $coverageMin $domainsForCoveredElements
if [ ! -s $domainsForCoveredElements ]; then
	echo -e "\nERROR: filtering failed in script $filterCoveredEnds"
	echo "File '$domainsForCoveredElements' not found or empty. Exiting..."
	exit 11
fi
echo -e "Wrote file of regions overlapping covered ${elementName}s or their flanks:\n    $domainsForCoveredElements"

# 9. Sort retained regions, rename file as ".sorted.bed"
echo -e "\n\nSTEP 9: SORTING RETAINED REGIONS BY CHROMOSOME AND COORDINATE"
sort -k1,1 -k2,2n -k3,3n $domainsForCoveredElements > ${domainsForCoveredElements%.bed}".sorted.bed"
rm $domainsForCoveredElements
domainsForCoveredElements=${domainsForCoveredElements%.bed}".sorted.bed"
echo "Wrote sorted file '$domainsForCoveredElements' and deleted unsorted version."

# 10. Merging overlapping regions and sewing over "gaps" that are exactly the specified amount of gap coverage
echo -e "\nSTEP 10: MERGING OVERLAPPING REGIONS AND SEWING TOGETHER GAPS (if they are exactly the specified amount of gap coverage)"
coveredElementDomains="Covered${elementName}domains_"${name}".bed"
python $mergeDomainsAndGaps $domainsForCoveredElements $overlappingGapRegions $coveredElementDomains
if [ ! -s $coveredElementDomains ]; then
	echo -e "\nERROR: filtering failed in script $mergeDomainsAndGaps"
	echo "Final file of domains '$coveredElementDomains' not found or empty. Exiting..."
	exit 12
fi
echo -e "\n\nWrote final file of covered element domains:\n    $coveredElementDomains"

# Re-write same file with only the first 4 columns (without 5th-column element information) for use in downstream scripts
cut -d $'\t' -f 1-4 $coveredElementDomains > loci_$coveredElementDomains
echo -e "Plus 4-column version of the same file:\n    loci_$coveredElementDomains"

# Re-write same file with only the first 3 columns (without region names) for use in downstream scripts (eg, modkit extract)
cut -d $'\t' -f 1-3 $coveredElementDomains > intervals_$coveredElementDomains
echo -e "And 3-column version of the same file:\n    intervals_$coveredElementDomains"

# Directory cleanup - saving some intermediate files and removing the rest
echo -e "\nCleaning up directory and saving intermediate files..."
mv $coverageDomainsOverlappingFiltered $domainsForCoveredElements $gapRegions $saveDirectory
rm $coverageRegions $coverageDomainsOverlapping $overlappingGapRegions $leftOverlaps $rightOverlaps $elementOverlaps

echo -e "\n*** FINISHED CALLING COVERED ${elementName} DOMAINS FOR SAMPLE '$name' ***"
echo -e "-------------------------------------------------\n\n\n"
exit 0
