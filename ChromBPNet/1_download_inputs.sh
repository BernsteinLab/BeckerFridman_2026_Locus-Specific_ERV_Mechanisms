#!/bin/bash -l
# original Author: dfridman
#
###############################################################################
# Step 1: fetch the hg38 reference, ENCODE blacklist, ATAC-seq BAMs, and MACS2
# peak calls. Download targets follow the ChromBPNet tutorial's "Download test
# data" step (https://github.com/kundajelab/chrombpnet/wiki/Download-test-data),
# with HCT116/A549 accessions substituted for the tutorial's K562 example.

set -e
cd `dirname $0`
source ./config.sh

mkdir -p ${DOWNLOADS}

encode="https://www.encodeproject.org/files"

wget -q -O ${GENOME}.gz ${encode}/GRCh38_no_alt_analysis_set_GCA_000001405.15/@@download/GRCh38_no_alt_analysis_set_GCA_000001405.15.fasta.gz
gunzip -f ${GENOME}.gz

wget -q -O ${CHROM_SIZES} ${encode}/GRCh38_EBV.chrom.sizes/@@download/GRCh38_EBV.chrom.sizes.tsv
wget -q -O ${BLACKLIST} ${encode}/${BLACKLIST_ACCESSION}/@@download/${BLACKLIST_ACCESSION}.bed.gz
wget -q -O ${DOWNLOADS}/${PEAK_ACCESSION}.bed.gz ${encode}/${PEAK_ACCESSION}/@@download/${PEAK_ACCESSION}.bed.gz

for acc in ${BAM_ACCESSIONS}; do
	wget -q -O ${DOWNLOADS}/${acc}.bam ${encode}/${acc}/@@download/${acc}.bam
done

echo "${CELL} inputs downloaded to ${DOWNLOADS}"
