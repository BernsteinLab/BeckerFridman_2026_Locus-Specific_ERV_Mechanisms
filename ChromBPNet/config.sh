#!/bin/bash
# original Author: dfridman
#
###############################################################################
# Shared paths and parameters, sourced by every numbered script in this
# directory. Modify the fields below accordingly.
#
# Paths are container-internal: example_ChromBPNet.sh bind-mounts the host data
# directory onto /home, so WORKDIR sits underneath that mount.

# Cell line to model: HCT116 or A549
CELL="A549"

WORKDIR="/home/chrombpnet"
DOWNLOADS="${WORKDIR}/downloads"
SPLITS="${WORKDIR}/splits"
ANNOTATIONS="${WORKDIR}/annotations"
PREDICTIONS="${WORKDIR}/${CELL}_predictions"

# hg38 reference from ENCODE (GRCh38_no_alt_analysis_set_GCA_000001405.15,
# GRCh38_EBV.chrom.sizes), downloaded by 1_download_inputs.sh
GENOME="${DOWNLOADS}/hg38.fa"
CHROM_SIZES="${DOWNLOADS}/hg38.chrom.sizes"
CHROM_SIZES_SUBSET="${DOWNLOADS}/hg38.chrom.subset.sizes"   # chr1-22,X,Y only
BLACKLIST="${DOWNLOADS}/blacklist.bed.gz"
BLACKLIST_ACCESSION="ENCFF356LFX"

# Isogenic replicates of filtered ATAC-seq BAMs and the matching MACS2
# pseudoreplicated peak calls, both from ENCODE
if [ "${CELL}" == "HCT116" ]; then
	BAM_ACCESSIONS="ENCFF724QHH ENCFF927YUB"
	PEAK_ACCESSION="ENCFF296ZZB"
	SNV_GENOME="hg38.chrXYM.HCT116_NanoporeCorrected_ExpA63_Clair3_OnlyHomozygousSNVs.fa"
elif [ "${CELL}" == "A549" ]; then
	BAM_ACCESSIONS="ENCFF607DTB ENCFF616DYV ENCFF701BDT"
	PEAK_ACCESSION="ENCFF899OMR"
	SNV_GENOME="hg38.chrXYM.A549_NanoporeCorrected_ExpA51_Clair3_OnlyHomozygousSNVs.fa"
else
	echo "CELL must be HCT116 or A549"
	exit 1
fi

MERGED_BAM="${DOWNLOADS}/${CELL}_ATAC.merged.bam"
PEAKS="${WORKDIR}/${CELL}_peaks_no_blacklist.bed"
NONPEAKS="${WORKDIR}/${CELL}_output_negatives.bed"

FOLD="fold_0"
FOLD_JSON="${SPLITS}/${FOLD}.json"

DATA_TYPE="ATAC"
BIAS_THRESHOLD_FACTOR="0.5"

# Tn5 bias is cell-type agnostic, so one bias model trained on HCT116 serves
# both cell lines. Step 3 therefore only runs with CELL="HCT116"; step 4 reads
# BIAS_MODEL either way.
BIAS_CELL="HCT116"
BIAS_OUTDIR="${WORKDIR}/${BIAS_CELL}_bias_model"
BIAS_MODEL="${BIAS_OUTDIR}/models/${BIAS_CELL}_bias.h5"
CHROMBPNET_OUTDIR="${WORKDIR}/${CELL}_chrombpnet_model"

# NanoMAP SNV-corrected genome, from
# ../ERV_NanoMAP/Sequence_Correction_using_Variants/alternatereference.sh. Substituted for
# hg38 at prediction time so non-reference variation is accounted for.
GENOME_CORRECTED="${DOWNLOADS}/${SNV_GENOME}"

# BED10 windows from ChromBPNet_Prediction_Coordinate_Generation.ipynb. Column
# 10 holds the offset of the 1 kb prediction window's center from the region
# start. REGIONS_PRED covers the ERV 5' kb plus the kb upstream; REGIONS_CONTRIB
# covers only the ERV-internal window.
ERV_BED="ERV_Proviruses.AllTypes.StitchedTogetherWithAdjacentLTRs.RepeatMasker.hg38.OnlyMainChromosomes.SimplifiedNames"
REGIONS_PRED="${ANNOTATIONS}/${ERV_BED}.IncludingUpstream1kbWindow_and_HERVK7_UpstreamPromoter.no_dup_coord.sorted.BED10.bed"
REGIONS_CONTRIB="${ANNOTATIONS}/${ERV_BED}.Including_HERVK7_UpstreamPromoter.no_dup_coord.sorted.BED10.bed"
