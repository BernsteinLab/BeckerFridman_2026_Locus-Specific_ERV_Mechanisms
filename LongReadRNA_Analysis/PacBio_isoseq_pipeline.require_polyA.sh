#!/bin/bash -l
# original Author: Daniel Fridman
# Created Time: Tue May 5 14:25:00 2026
# 
###############################################################################
# input arguments: $1 <- segmented.demultiplexed.fl.bam; $2 <- primer_barcodes.fasta; $3 <- output_directory

#$ -cwd
#$ -j y
#$ -o job_outputs/
#$ -pe smp 8
#$ -R y
#$ -binding linear:8
#$ -l h_vmem=16G
#$ -l h_rt=48:59:00

reuse -q Anaconda3

source activate isoseq_env

EXPECTED_ARGS=3
if [ $# -ne $EXPECTED_ARGS ];
then
echo "Usage: '$0' genome file p_or_s (use 4 core)"
exit
fi

input_bam=$1
primer_set=$2
out=$3

file_prefix=${1%.bam}
file_prefix=${file_prefix##*/}

mkdir -p "$out" || exit 1

export TMPDIR="$out/tmp_${JOB_ID:-$$}_${file_prefix}"
echo "TMPDIR: ${TMPDIR}"
mkdir -p "$TMPDIR" || exit 1

cleanup_tmpdir() {
	if [[ -n "$TMPDIR" && -d "$TMPDIR" && "$TMPDIR" == "$out"/tmp_* ]]; then
		rm -rf -- "$TMPDIR"
	fi
}

trap cleanup_tmpdir EXIT

ref=/seq/epiprod02/dfridman/Bernstein_lab/genome_reference/hg38/hg38.fa

echo "processing ${primer_set} ${out}/${file_prefix}.movieX.flnc.bam"
isoseq refine ${input_bam} ${primer_set} ${out}/${file_prefix}.movieX.flnc.bam --require-polya

echo "processing ${out}/${file_prefix}.movieX.flnc.bam ${out}/${file_prefix}.clustered.bam"
isoseq cluster2 ${out}/${file_prefix}.movieX.flnc.bam ${out}/${file_prefix}.clustered.bam

echo "processing ${out}/${file_prefix}.all_reads.mapped.bam"
pbmm2 align --preset ISOSEQ --sort ${out}/${file_prefix}.movieX.flnc.bam ${ref} ${out}/${file_prefix}.all_reads.mapped.bam

echo "processing ${out}/${file_prefix}.mapped.bam"
pbmm2 align --preset ISOSEQ --sort ${out}/${file_prefix}.clustered.bam ${ref} ${out}/${file_prefix}.consensus.mapped.bam

echo "processing ${out}/${file_prefix}.collapsed.gff"
isoseq collapse --do-not-collapse-extra-5exons --max-5p-diff 100 --max-3p-diff 100 ${out}/${file_prefix}.consensus.mapped.bam ${out}/${file_prefix}.movieX.flnc.bam ${out}/${file_prefix}.collapsed.max100.gff
