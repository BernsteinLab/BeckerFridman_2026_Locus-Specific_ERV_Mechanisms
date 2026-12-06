#!/bin/bash -l
# by Justin Becker
# Creates annotations of ERV proviruses by stitching together individual LTR repeats in RepeatMasker
###############################################################################
# USAGE: annotate_ERV_proviruses.sh

# Requirements:
#	- Bedtools and Python3 loaded
#	- $LTRs = LTR annotation file BED6 format with Repeat Name in 4th column (before any "/" delimiter)

# Software paths 
THIS_SCRIPT_DIR=$(readlink -f $(dirname "$0"))
script_directory=$THIS_SCRIPT_DIR/scripts
separate_internal_erv_families=$script_directory/separate_internal_erv_families.py
mergeERVs=$script_directory/mergeERVs_v2.py
lengthFilter=$script_directory/filterBED_length.py

# Annotation files
annotation_directory=$THIS_SCRIPT_DIR/annotations
LTRs=$annotation_directory/LTR.elements.hg38_RepeatMasker_2021-08-13.bed  #key starting annotation file

# Parameters
mergingLength=500  #maximum distance between LTR repeats for them to be merged
cutoffLength=2000  #stitched together proviruses must be at least this minimum length

# Results files/directories (to be created)
ltrs_name=`basename $LTRs`
nonInt_LTRs="NonInternalRepeats_"$ltrs_name #file will be created to store non-internal LTRs
putativeProviruses="Unfiltered_Putative_Proviruses_AllLengths" #directory will store putative proviruses before length and other filters
resultsPrefix="ERV_Proviruses.AtLeast"$cutoffLength"bp" #prefix for files of ERV proviruses created

# Check valid inputs and no conflicting intermediate/final files already exist
if [[ ! -r "$LTRs" ]]; then
	echo -e "\nERROR! Input BED file does not exist: $LTRs"
	exit 1
fi
if [[ -f "$nonInt_LTRs" ]]; then
    echo -e "\nERROR! Matching file of non-internal repeats already exists: $nonInt_LTRs"
    exit 2
fi
intermediate_files_to_be_created=( *-int."$ltrs_name"* )
if [[ -e "${intermediate_files_to_be_created[0]}" ]]; then
    echo -e "\nERROR! Matching internal '-int' files already exist."
    exit 3
fi
if [[ -d "$putativeProviruses" ]]; then
    echo -e "\nERROR! Subdirectory for storing putative/unfiltered proviruses already exist."
    exit 4
fi
final_files_to_be_created=( "$resultsPrefix"*.bed )
if [[ -e "${final_files_to_be_created[0]}" ]]; then
    echo -e "\nERROR! Files matching the format of final results files already exist: $final_files_to_be_created"
    exit 5
fi

echo "*** CONSTRUCTING ERV PROVIRUSES FROM REPEATMASKER LTR REPEATS ***"
echo "Input file: $LTRs"

# Making separate BED files for each internal ERV family plus one file for all non-internal repeats
echo -e "\nMaking separate BED files for each internal ERV family plus one file for all non-internal repeats..."
python $separate_internal_erv_families $LTRs $nonInt_LTRs
echo "Number of repeats per file:"
wc -l $nonInt_LTRs *-int.$ltrs_name

# Concatenating each family-specific ERV-internal file with the BED file of all non-internal LTRs
echo -e "\nConcatenating each family-specific ERV-internal file with the BED file of all non-internal LTRs..."
for erv_family_file in *-int.$ltrs_name; do
	cat $nonInt_LTRs >> $erv_family_file
done

# Sorting the concatenated files by chromosome and start coordinate
echo -e "\nSorting the concatenated files by chromosome and start coordinate..."
for erv_family_file in *-int.$ltrs_name; do
	bedtools sort -i $erv_family_file > ${erv_family_file%.bed}".sorted.bed"
done
sleep 10
rm *-int.$ltrs_name

# KEY STEP: MERGING ADJACENT REPEATS WITHIN A DEFINED INTERVAL
#	Requires at least one internal repeat and allows at most one non-internal repeat type at each end
echo -e "\n\nKEY STEP: Merging adjacent repeats within an interval of $mergingLength..."
for erv_family_file in *-int.${ltrs_name%.bed}.sorted.bed; do
	echo $erv_family_file
	python $mergeERVs $erv_family_file $mergingLength
done
sleep 10
rm *-int.${ltrs_name%.bed}.sorted.bed
mkdir $putativeProviruses
mv *-int.${ltrs_name%.bed}.sorted.MergedIntoFullLengthERVs.Within${mergingLength}bp.bed $putativeProviruses

# Applying length cutoff and numbering proviruses per family that pass this filter
echo -e "\n\nApplying $cutoffLength bp length cutoff and numbering proviruses per family that pass this filter..."
for erv_family_file in $putativeProviruses/*-int.${ltrs_name%.bed}.sorted.MergedIntoFullLengthERVs.Within${mergingLength}bp.bed; do
	filename=`basename $erv_family_file`
	erv_family_name="${filename%%.*}" #ERV family name before '.' delimiter
	provirus_name_prefix=$erv_family_name"_Provirus_"
	python $lengthFilter $erv_family_file $cutoffLength $provirus_name_prefix >> ${resultsPrefix}.WithAltContigs.bed
done

# Sorting proviruses by chromosome and start coordinate 
echo -e "\nSorting proviruses by chromosome and start coordinate..."
sort -k1,1 -k2,2n ${resultsPrefix}.WithAltContigs.bed > ${resultsPrefix}.WithAltContigs.sorted.bed
echo -e "\tWrote file:" ${resultsPrefix}.WithAltContigs.sorted.bed
rm ${resultsPrefix}.WithAltContigs.bed

# Removing alt contigs
echo -e "\nRemoving alt contigs..."
awk -F'\t' '$1 !~ /_alt$/' ${resultsPrefix}.WithAltContigs.sorted.bed > ${resultsPrefix}.NoAltContigs.sorted.bed
echo -e "\tWrote file:" ${resultsPrefix}.NoAltContigs.sorted.bed

# Removing 'non-traditional chromosomes' (keeping only chr1-22, X, Y, M) 
echo -e "\nRemoving non-traditional chomosomes that contain an underscore (eg, keeping only chr1-22, X, Y, M)..."
awk -F'\t' '$1 !~ /_/' ${resultsPrefix}.NoAltContigs.sorted.bed > ${resultsPrefix}.FINAL_OnlyMainChromosomes.sorted.bed
echo -e "\tWROTE FINAL FILE:" ${resultsPrefix}.FINAL_OnlyMainChromosomes.sorted.bed "\n"

exit 0
