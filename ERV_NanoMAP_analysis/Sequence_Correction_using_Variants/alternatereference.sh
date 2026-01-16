#!/bin/bash -l
###############################################################################

#$ -cwd
#$ -j y
#$ -o job_outputs/
#$ -l h_vmem=20G
#$ -l h_rt=72:59:00

reuse -q Python-3.9
reuse -q .gatk-4.2.3.0
reuse -q Picard-Tools
reuse -q Samtools

# Infer pipeline directory
SCRIPT_DIR=$(readlink -f $(dirname "$0"))

# References and scripts
reference="/seq/epiprod02/kdong/SofiaSandbox/NanoNOMe/hg38.chrXYM.fa"
splitIntervals=${SCRIPT_DIR}/scripts/splitUpIntervalList.py
combineFastas=${SCRIPT_DIR}/scripts/combineFastas.py

while [[ $# -gt 0 ]]; do
    case "$1" in
        --ref)
	    shift
            reference="$1"
            shift
            ;;
        --vcf)
	    shift
            vcf="$1"
            shift
            ;;
        --intervals)
	    shift
            intervals="$1"
	    	include_interval=true
            shift
            ;;
        --out)
	    shift
            out="$1"
            shift
            ;;
        *)
            echo "Unknown option: $1"
            exit 1
            ;;
    esac
done

if [ -z $vcf ] || [ -z $out ]; then
	echo "ERROR: MISSING INPUT FILES"
	echo "Usage: $0 --vcf {VCF_file} --out {OUTPUT_FASTA} [optional: --ref {REFERENCE_FASTA} (default: 'hg38.chrXYM.fa')] [optional: --intervals {BED or INTERVAL_LIST}]"
	exit 2
fi


D=`date "+%Y%m%d"`"_"`date "+%s"`

echo "*** Analysis Started ***"
echo "* Date: ${D}"

# Check Interval File - if BED provided, convert to valid Interval
if [ "$include_interval" = true ]; then
    if [ "${intervals:(-4)}" = ".bed" ]; then
    	ref_dict=`basename $reference`.dict
    	interval_list=`basename "${intervals%.bed}.interval_list"`
    	# make reference dictionary if one does not exist in current working directory
    	if [ ! -f $ref_dict ] ; then
        	echo -e "\nMaking reference dictionary:" $ref_dict
        	java -jar $PICARD CreateSequenceDictionary \
            	-R $reference \
            	-O $ref_dict
		fi
		echo -e "\nConverting BED file to GATK interval_list file:" $interval_list
        java -jar $PICARD BedToIntervalList \
            -I $intervals \
            -O $interval_list \
            -SD $ref_dict \
            --SORT false
    else
    	interval_list=$intervals
    fi
    
    # Make a unique directory into which we will put separate temporary files for each interval
    directory=$D\_`basename "${interval_list%.interval_list}"`
    if [ -d $directory ] ; then
    	echo -e "\nERROR: directory $directory already exists. Exiting...\n"
    	exit 3
    fi
    mkdir $directory
    echo -e "\nSplitting interval_list file into separate files for each interval, into directory:" $directory
    python $splitIntervals $interval_list $directory
fi

# Create VCF index if none available
if [ ! -f "$vcf".idx ] ; then
	echo -e "\nIndexing VCF file" $vcf
	gatk IndexFeatureFile -I $vcf
fi

# Run AlternateReferenceMaker
if [ "$include_interval" = true ]; then
	echo -e "\nMAKING ALTERNATIVE REFERENCE FASTA FILE FOR EACH INTERVAL:"
	for single_interval in "$directory"/*.interval_list
	do
		name=`basename "${single_interval%.interval_list}"`
		echo -e "\n$name"
    	gatk FastaAlternateReferenceMaker \
        	-R $reference \
        	-O $directory"/$name".fasta \
        	-L $single_interval \
        	-V $vcf \
        	--verbosity ERROR \
        	--QUIET true
    done
    rm -f "$directory"/*.interval_list "$directory"/*.dict "$directory"/*.fasta.fai 
    echo -e "\n\nCOMBINING THE FASTA FILES INTO A SINGLE FASTA FILE:" $out
    python $combineFastas $directory $interval_list $out
else
    gatk FastaAlternateReferenceMaker \
        -R $reference \
        -O $out \
        -V $vcf
fi

exit 0
