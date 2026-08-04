#!/bin/bash -l
# original Author: dfridman
#
###############################################################################
# Step 2: consolidate replicates, drop blacklisted peaks, define chromosome
# folds, and sample GC-matched background regions. Follows the ChromBPNet
# tutorial's "Preprocessing" step
# (https://github.com/kundajelab/chrombpnet/wiki/Preprocessing).
#
# Uses Samtools (v1.6) and Bedtools (v2.30.0), both in the chrombpnet image.

set -e
cd `dirname $0`
source ./config.sh

mkdir -p ${WORKDIR} ${SPLITS}

# The ENCODE paired-end BAMs are already quality-filtered and deduplicated, so
# they are merged as-is. Tn5 shifting is left to chrombpnet, which estimates the
# shift from the reads at training time.
bams=""
for acc in ${BAM_ACCESSIONS}; do
	bams="${bams} ${DOWNLOADS}/${acc}.bam"
done

samtools merge -f ${DOWNLOADS}/${CELL}_ATAC.unsorted.bam ${bams}
samtools sort -@4 ${DOWNLOADS}/${CELL}_ATAC.unsorted.bam -o ${MERGED_BAM}
samtools index ${MERGED_BAM}
rm ${DOWNLOADS}/${CELL}_ATAC.unsorted.bam

# Padding the blacklist by 1057 bp keeps any peak whose 2114 bp receptive field
# would reach into a blacklisted region out of the training set.
bedtools slop -i ${BLACKLIST} -g ${CHROM_SIZES} -b 1057 > ${DOWNLOADS}/blacklist_slop1057.bed
bedtools intersect -v -a ${DOWNLOADS}/${PEAK_ACCESSION}.bed.gz -b ${DOWNLOADS}/blacklist_slop1057.bed > ${PEAKS}

# Folds are defined over chr1-chr22, chrX, chrY, which are the first 24 lines of
# the ENCODE chrom sizes file; -op appends .json to give ${FOLD_JSON}.
head -n 24 ${CHROM_SIZES} > ${CHROM_SIZES_SUBSET}

chrombpnet prep splits \
	-c ${CHROM_SIZES_SUBSET} \
	-tcr chr1 chr3 chr6 \
	-vcr chr8 chr20 \
	-op ${SPLITS}/${FOLD}

# Writes ${NONPEAKS}. Expect ~10 min; if it stalls well past that, shorten the
# binning stride with -st.
chrombpnet prep nonpeaks \
	-g ${GENOME} \
	-p ${PEAKS} \
	-c ${CHROM_SIZES} \
	-fl ${FOLD_JSON} \
	-br ${BLACKLIST} \
	-o ${WORKDIR}/${CELL}_output

echo "${CELL} training inputs ready: ${MERGED_BAM}, ${PEAKS}, ${NONPEAKS}"
