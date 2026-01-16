#!/bin/bash
# 1_primary_analysis.sh executes the first pipeline for analyzing R9.4.1 NanoMAP data
# by Kevin Dong (Battaglia et al, 2022); minor modifications by Justin Becker

# USAGE: 1_primary_analysis.sh --convertFast5 --index --align --filter --meth -n [FASTQ_PREFIX] -f [FAST5 DIRECTORY_OR_TARBALL] > primary_analysis_[FASTQ_PREFIX].log 2>&1

# Converts FAST5 files from VBZ compression to GZIP compression, if necessary (--convertFast5)
# Performs FastQ indexing with nanopolish (--index)
# Aligns FastQ to Hg38 using minimap2 (--align)
# Filters out poorly mapped alignments and converts to BED, Bedgraph, and BigWig formats (--filter)
# Performs CpG and GpC methylation detection (--meth)
# User must provide the following preceded by the appropriate flag:
# Working directory (-wd) with the QSUB command
# Optionally provide a prefix for file names (-n)
# If using --index, path to FAST5 directory or tarball (-f)

## qsub arguments
#$ -l h_vmem=8G
#$ -pe smp 8
#$ -binding linear:8
#$ -l h_rt=24:00:00
#$ -l os=RedHat7
#$ -cwd
#$ -r y
#$ -j y
#$ -o primary_analysis.log
#$ -e primary_analysis.error

# Number of parallel threads
NUM_THREADS="$(nproc)"
if [ "$NUM_THREADS" -lt 8 ]; then
	echo "ERROR: Script assumes at least 8 parallel threads"
	exit 1
fi

# Dotkits
source /broad/software/scripts/useuse
reuse -q .minimap2-2.11
reuse -q Samtools
reuse -q BEDTools
reuse -q Anaconda3
reuse -q .htslib-1.8
reuse -q GCC-5.2
reuse -q .jdk-10-2018.3.20
reuse -q .gatk-4.2.0.0
reuse -q Picard-Tools

# Infer pipeline directory
SCRIPT_DIR=$(readlink -f $(dirname "$0"))

## Additional software/paths
ref="/seq/epiprod02/kdong/SofiaSandbox/NanoNOMe/hg38.chrXYM.fa"
chrom_sizes="/seq/epiprod02/Justin/genomes/chrom_sizes/hg38.chrom.sizes"
compress_fast5="/home/unix/becker/.local/bin/compress_fast5" #https://github.com/nanoporetech/ont_fast5_api
bedGraphToBigWig="/seq/epiprod02/Justin/software/make_tracks_Broad_server_hg38/bedGraphToBigWig"
nanopolish="/seq/epiprod02/kdong/software/nanopolish-13.2/nanopolish"
nanopolish_meth="/seq/epiprod02/kdong/software/nanopolish-cpggpc/nanopolish"
np_frequency_cpg="${SCRIPT_DIR}/scripts/calculate_methylation_frequency_cpg_strands.py"
np_frequency_gpc="${SCRIPT_DIR}/scripts/calculate_methylation_frequency_gpc_strands.py"
hdf5_env="/seq/epiprod02/kdong/environments/hdf5"

eval "$(conda shell.bash hook)"
conda activate ${hdf5_env}
export HDF5_PLUGIN_PATH=/broad/software/free/Linux/redhat_7_x86_64/pkgs/anaconda3_2020.07/bin:$HDF_PLUGIN_PATH
echo "$(which h5repack)"

# Defaults
PREFIX="output"
index=false
convertFast5=false
align=false
filter=false
realign=false
meth=false

# Parse inputs and store parmeters in appropriate variables
while [ $# -gt 0 ]
do
	case $1 in
		-f)
			shift
			FILE=$1
			shift
			;;
		-n)
			shift
			PREFIX=$1
			shift
			;;
		--convertFast5)
			convertFast5=true
			shift
			;;
		--index)
			index=true
			shift
			;;
		--align)
			align=true
			shift
			;;
		--filter)
			filter=true
			shift
			;;
		--meth)
			meth=true
			shift
			;;
		*)
			echo "ERROR: Unknown flag"
			exit 1
			;;
	esac
done

# Check for valid inputs
if [ "$convertFast5" = true -o "$index" = true ]; then
	# Check if Fast5 is given
	if [ ! -f "$FILE" -a ! -d "$FILE" ]; then
		echo "ERROR: Missing FAST5 directory"
		exit 1
	fi

	# If FAST5 tarball provided, extract files
	if [ "${FILE:(-7)}" = ".tar.gz" ]; then
		DIR=$(echo `basename ${FILE}` | sed 's/.\{7\}$//')
		if [ ! -d "$DIR" ]; then
			echo "Extracting FAST5 files from $FILE..."
			tar -xvzf $FILE
		else
			echo "ERROR: Directory already exists for extracting tarball"
			exit 1
		fi
		FILE=$DIR
	fi
fi

D=`date "+%Y%m%d"`

echo "*** Analysis Started ***"
echo "* Date: ${D} *"

# Convert FAST5 files from VBZ compression to GZIP compression
if [ "$convertFast5" = true ]; then
	echo "Converting FAST5 files from VBZ compression to GZIP compression..."

	# Make directory for converted FAST5 files
	fast5_gzip="${FILE%/}_gzip/"
	if [ ! -d $fast5_gzip ]; then
		mkdir $fast5_gzip
	fi
	
	echo -e "Running command:\n\
	[$compress_fast5 -i $FILE -s $fast5_gzip -c gzip -t 8]"
	$compress_fast5 -i $FILE -s $fast5_gzip -c gzip -t 8
	FILE=$fast5_gzip
fi

# Nanopolish index
if [ "$index" = true ]; then
	echo "Indexing FastQ with Nanopolish..."

	# Check working directory
	DIR=""
	if [ -d ./workspace/ ]; then
		DIR="./workspace/"
	fi

	# Get absolute directory of fast5
	fast5_dir=$(readlink -f $FILE)
	echo -e "Running command:\n\
	[$nanopolish index -d $fast5_dir ${DIR}${PREFIX}.fastq]"
	$nanopolish index -d $fast5_dir ${DIR}${PREFIX}.fastq
fi

# Minimap alignment
if [ "$align" = true ]; then
	echo "Aligning reads with minimap2..."

	# Check working directory
	DIR=""
	if [ -d ./workspace/ ]; then
		DIR="./workspace/"
	fi
	echo -e "Running command:\n\
	[minimap2 -a -t 8 -x map-ont --secondary=no $ref ${DIR}${PREFIX}.fastq | samtools sort -T tmp -o ${DIR}${PREFIX}.bam && samtools index ${DIR}${PREFIX}.bam]"
	minimap2 -a -t 8 -x map-ont --secondary=no $ref ${DIR}${PREFIX}.fastq | \
		samtools sort -T tmp -o ${DIR}${PREFIX}.bam && samtools index ${DIR}${PREFIX}.bam
fi

# Filter
if [ "$filter" = true ]; then
	echo "Filtering alignments for MapQ > 50..."	

	# Check working directory
	DIR=""
	if [ -d ./workspace/ ]; then
		DIR="./workspace/"
	fi

	echo -e "Running command:\n\
	[samtools view -bh -q 50 ${DIR}${PREFIX}.bam > ${DIR}${PREFIX}.filtered.bam]"
	samtools view -bh -q 50 ${DIR}${PREFIX}.bam > ${DIR}${PREFIX}.filtered.bam
	
	samtools index ${DIR}${PREFIX}.filtered.bam
	
	num_alignments=$(samtools view -c ${DIR}${PREFIX}.filtered.bam)
	echo "Number of filtered alignments: $num_alignments"
	
	# Make BED file of filtered alignments
	bedtools bamtobed -i ${DIR}${PREFIX}.filtered.bam > ${DIR}${PREFIX}.filtered.bed
	
	# Make Bedgraph and BigWig files of filtered read coverage
	genomeCoverageBed -bg -i ${DIR}${PREFIX}.filtered.bed -g $chrom_sizes > ${DIR}${PREFIX}.filtered.bgr
	LC_COLLATE=C sort -k1,1 -k2,2n ${DIR}${PREFIX}.filtered.bgr > ${DIR}${PREFIX}.filtered.sorted.bgr
	rm ${DIR}${PREFIX}.filtered.bgr
	$bedGraphToBigWig ${DIR}${PREFIX}.filtered.sorted.bgr $chrom_sizes ${DIR}${PREFIX}.filtered.bw
fi

# Call CpG and GpC methylation
if [ "$meth" = true ]; then
	echo "Calling methylation with Nanopolish..."

	# Check working directory
	DIR=""
	if [ -d ./workspace/ ]; then
		DIR="./workspace/"
	fi

	meth_bam=${DIR}${PREFIX}.filtered.bam
	# Check if filter step has run previously
	if [ ! -f "$meth_bam" ]; then
		meth_bam = ${DIR}${PREFIX}.bam
	fi

	# Call both methylation types simultaneously
	echo -e "Running command:\n\
	[$nanopolish_meth call-methylation --methylation=cpggpc -t 8 -r ${DIR}${PREFIX}.fastq -b $meth_bam -g $ref > ${DIR}${PREFIX}_methylation_calls.tsv]"
	$nanopolish_meth call-methylation --methylation=cpggpc -t 8 -r ${DIR}${PREFIX}.fastq \
		-b $meth_bam -g $ref > ${DIR}${PREFIX}_methylation_calls.tsv

	echo "Tabulating methylation frequencies..."
	# Create separate file for CpG
	awk 'BEGIN{FS="\t";OFS="\t"} NR == 1 || $11 == "CG" {print $1, $2, $3, $4, $5, $6, $7, $8, $9, $10, $12}' \
		${DIR}${PREFIX}_methylation_calls.tsv > ${DIR}${PREFIX}_cpg_methylation_calls.tsv
	echo -e "Running command:\n\
	[$np_frequency_cpg -i ${DIR}${PREFIX}_cpg_methylation_calls.tsv > ${DIR}${PREFIX}_cpg_methylation.bed]"
	$np_frequency_cpg -i ${DIR}${PREFIX}_cpg_methylation_calls.tsv > \
		${DIR}${PREFIX}_cpg_methylation.bed
	awk '{total += $5}; END {print "Average CpG Methylation: " total / NR}' \
		${DIR}${PREFIX}_cpg_methylation.bed

	# Create separate file for GpC
	awk 'BEGIN{FS="\t";OFS="\t"} NR == 1 || $11 == "GC" {print $1, $2, $3, $4, $5, $6, $7, $8, $9, $10, $12}' \
		${DIR}${PREFIX}_methylation_calls.tsv > ${DIR}${PREFIX}_gpc_methylation_calls.tsv
	echo -e "Running command:\n\
	[$np_frequency_gpc -i ${DIR}${PREFIX}_gpc_methylation_calls.tsv > ${DIR}${PREFIX}_gpc_methylation.bed]"
	$np_frequency_gpc -i ${DIR}${PREFIX}_gpc_methylation_calls.tsv > \
		${DIR}${PREFIX}_gpc_methylation.bed
	awk '{total += $5}; END {print "Average GpC Methylation: " total / NR}' \
		${DIR}${PREFIX}_gpc_methylation.bed
fi

echo "*** Analysis Finished ***"
