#!/bin/bash -l
# original Author: Justin Becker
# Created: Sun Feb 27, 2024
# Downloads paired-end FASTQ files from SRA repository, trims adapters, and runs SalmonTE (homo sapiens, expressionType = "count")
# 	*** Modified to allow a list of SRA accessions
###############################################################################
# INPUTS: $1 -> SRR accession or list of SRA accessions (separated by comma);
#		  $2 -> a "translation table" text file with SRA accession in 1st column and sample name in 2nd column

#$ -cwd
#$ -j y
#$ -o job_outputs/
#$ -l h_vmem=25G
#$ -l h_rt=47:59:00

reuse -q UGER
reuse -q Anaconda3
reuse SRAtoolkit

# Infer pipeline directory
SCRIPT_DIR=$(readlink -f $(dirname "$0"))

# Software paths
translate=${SCRIPT_DIR}/scripts/translateName.py
trim=/seq/epiprod02/Justin/software/TrimGalore-0.6.7/trim_galore
salmonTE=/seq/epiprod02/dfridman/Bernstein_lab/SalmonTE/SalmonTE.py


EXPECTED_ARGS=2
if [ $# -ne $EXPECTED_ARGS ]; then
	echo "Usage: '$0' [SRA_ACCESSION OR COMMA-SEPARATED LIST OF ACCESSIONS] [SRA_TO_NAME_TRANSLATION_FILE]"
	exit 1
fi

# Check whether translation file is readable
if [ ! -r $2 ]; then
	echo "ERROR: Cannot open SRA-to-Name Translation File."
	exit 2
fi

# Check for script to translate sample names
if [ ! -x $translate ]; then
	echo "ERROR: cannot find script to translate sample names."
	exit 3
fi

for sra in ${1//,/ }
do
echo "*** ANALYZING SEQUENCING RUN $sra ***"

# Look up sample name corresponding to the SRA accession
name=$(python $translate $2 $sra)
if [ -z $name ]; then
	echo "ERROR: No sample name translation found for the supplied SRA accession."
	exit 4
fi
echo "Sequencing run $sra corresponds to sample name $name"


# Check that no directory already exists for the SRA accession
if [ -d ./$sra ]; then
	echo "ERROR: Directory already exists for that SRA accession. Exiting..."
	exit 5
fi

# Check that no directory already exists for that sample name, and then create one
if [ -d ./$name ]; then
	echo "ERROR: Directory already exists for sample name:" $name " -- Exiting..."
	exit 6
fi
mkdir $name

# Downloading FASTQs
echo -e "\nDOWNLOADING SRA FILE:" $sra
prefetch $sra
sleep 10
echo -e "\nCONVERTING TO FASTQs..."
fasterq-dump $sra
echo -e "\nFASTQs DOWNLOADED:"
echo $(ls "$sra"*.fastq)

# Renaming FASTQs
if [ -f $name\_R1.fastq ] || [ -f $name\_R2.fastq ] ; then
	echo -e "\nERROR: Fastqs already exist for this sample name:" $name
	exit 7
fi
echo -e "\nRENAMING FASTQs:\n\
	${sra}_1.fastq -> ${name}_R1.fastq\n\
	${sra}_2.fastq -> ${name}_R2.fastq"
mv $sra\_1.fastq $name\_R1.fastq
mv $sra\_2.fastq $name\_R2.fastq
echo -e "\nDELETING SRA DIRECTORY..."
rm -r $sra

# Trim adapters, delete original FASTQs
echo -e "\nTRIMMING ADAPTERS WITH TRIMGALORE..."
$trim --dont_gzip --path_to_cutadapt ~/.local/bin/cutadapt --paired --output_dir $name $name\_R1.fastq $name\_R2.fastq
echo -e "\n\nDELETING ORIGINAL FASTQs..."
rm -f $name\_R1.fastq $name\_R2.fastq

# Run SalmonTE (homo sapiens, 'count' mode)
echo -e "\n\nRUNNING SALMON_TE.  With command:\n\
	[$salmonTE quant --reference=hs --exprtype=count --outpath=$name ${name}/${name}_R1_val_1.fq ${name}/${name}_R2_val_2.fq]\n"
$salmonTE quant --reference=hs --exprtype=count --outpath=$name $name/$name\_R1_val_1.fq $name/$name\_R2_val_2.fq
echo -e "\n\nDELETING TRIMMED FASTQs AND TRIMMING REPORTS..."
rm -f $name/$name\_R1_val_1.fq $name/$name\_R2_val_2.fq $name/$name\_R1.fastq_trimming_report.txt $name/$name\_R2.fastq_trimming_report.txt

echo -e "\n*** Analysis Finished for SRA accession $sra / sample $name ***"
echo -e "-------------------------------------------------\n\n\n"
done

exit 0
