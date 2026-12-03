#!/bin/bash
# These example commands generate and test the aggregate ChIP-seq profiles over HERVH
# 5'LTRs: KLF5 (LoVo) and TEAD4 (HCT116) binding at accessible competent vs.
# non-competent loci (Figure S4J-K), and H3K9me3 (HCT116) at accessible (n=7)
# vs. closed (n=28) competent loci (Figure S3M).
#
# Set the paths in config.sh first. Each qsub job must finish before the next
# step that uses its output.

script_dir="$(cd "$(dirname "$0")" && pwd)"
align_dir="${script_dir}/../alignment_and_filtering"
source ${script_dir}/config.sh

###############################################################################
# KLF5 ChIP-seq in LoVo (GSE51290): KLF5 GSM1242268/SRR1005201, matched histone
# H3 control GSM1242257/SRR1005198. Single-end FASTQs from SRA, renamed as below.

cd ${KLF5_DIR}
qsub ${align_dir}/Bowtie_mapping.sh hg38 LoVoDTT0_KLF5_ChIP_SRR1005201.fastq s
qsub ${align_dir}/Bowtie_mapping.sh hg38 LoVoDTT0_H3_InputControl_ChIP_SRR1005198.fastq s
# 		-> *_single.sam

qsub ${align_dir}/Bowtie_post_alignment_processing.sh LoVoDTT0_KLF5_ChIP_SRR1005201_single.sam
qsub ${align_dir}/Bowtie_post_alignment_processing.sh LoVoDTT0_H3_InputControl_ChIP_SRR1005198_single.sam
# 		-> *_UniquelyAligned_single_DupsRemoved.sorted.bam
samtools index ${KLF5_BAM}
samtools index ${H3_BAM}

# Fragment length for --extendReads in bam_to_bigwig.with_input_control.sh
# (277 bp for KLF5):
# 	 macs2 predictd -i ${KLF5_BAM} -g hs --verbose 3

qsub ${script_dir}/bam_to_bigwig.with_input_control.sh ${KLF5_BAM} ${H3_BAM} ${KLF5_PREFIX}
# 		-> log2(KLF5/H3) bigWig

qsub ${script_dir}/DeepTools_readDist_w_options.sh --N_regions 2 \
	-R ${REGION_DIR}/Fully_Intact_Competent_AND_LoVo_Hyperaccessible_HERVH_5pLTR_coord.bed \
	-R ${REGION_DIR}/NON_Competent_HERVH_5pLTR_coord.bed \
	--N_scores 1 -S ${KLF5_PREFIX}.bw \
	-O ${TF_OUT_DIR}/matrix1_LoVo_KLF5_vs_H3_accessible_vs_NON-competent

qsub ${script_dir}/DeepTools_PlotProfile.sh \
	${TF_OUT_DIR}/matrix1_LoVo_KLF5_vs_H3_accessible_vs_NON-competent.Scaled_regions.mat.gz \
	${TF_OUT_DIR}/competent_HERVH_KLF5_vs_H3_accessible_vs_NON-competent_binding_Scaled_regions

# Significance: summed signal over the scaled LTR body (bins 100:200)
python ${script_dir}/profile_significance.py \
	${TF_OUT_DIR}/matrix1_LoVo_KLF5_vs_H3_accessible_vs_NON-competent.Scaled_regions.mat.gz 100:200
# 		-> n=15 vs. 971: U = 13533, p = 1.11e-08

###############################################################################
# TEAD4 ChIP-seq in HCT116: ENCODE signal p-value bigWig (ENCSR000BVJ)

wget -O ${TEAD4_BW} https://www.encodeproject.org/files/ENCFF522VGP/@@download/ENCFF522VGP.bigWig

qsub ${script_dir}/DeepTools_readDist_w_options.sh --N_regions 2 \
	-R ${REGION_DIR}/Fully_Intact_Competent_AND_HCT116_Hyperaccessible_HERVH_coord.bed \
	-R ${REGION_DIR}/NON_Competent_HERVH_5pLTR_coord.bed \
	--N_scores 1 -S ${TEAD4_BW} \
	-O ${TF_OUT_DIR}/matrix1_HCT116_TEAD4_vs_Control_SignalPValue

qsub ${script_dir}/DeepTools_PlotProfile.sh \
	${TF_OUT_DIR}/matrix1_HCT116_TEAD4_vs_Control_SignalPValue.Scaled_regions.mat.gz \
	${TF_OUT_DIR}/competent_HERVH_TEAD4_SignalPValue_binding_Scaled_regions

python ${script_dir}/profile_significance.py \
	${TF_OUT_DIR}/matrix1_HCT116_TEAD4_vs_Control_SignalPValue.Scaled_regions.mat.gz 100:200
# 		-> n=6 vs. 986: U = 4724, p = 0.0113

###############################################################################
# H3K9me3 ChIP-seq in HCT116: ENCODE fold-over-input bigWig (ENCSR179BUC).
# Competent HERVH loci split by HCT116 NanoMAP promoter accessibility; regions
# are the first 500 bp of each provirus.

wget -O ${H3K9ME3_BW} https://www.encodeproject.org/files/ENCFF254TIW/@@download/ENCFF254TIW.bigWig

qsub ${script_dir}/DeepTools_readDist_w_options.sh --N_regions 2 \
	-R ${REGION_DIR}/HCT116_NanoMAP_accessible_competent_HERVH_ERV_first_500bp.V2annot.bed \
	-R ${REGION_DIR}/HCT116_NanoMAP_closed_competent_HERVH_ERV_first_500bp.V2annot.bed \
	--N_scores 1 -S ${H3K9ME3_BW} \
	-O ${EPI_OUT_DIR}/HCT116_H3K9me3_FoldOverControl_competent_HERVH_all_37Loci_V2annot_acc_vs_inacc_07-16-26

qsub ${script_dir}/DeepTools_PlotProfile.sh \
	${EPI_OUT_DIR}/HCT116_H3K9me3_FoldOverControl_competent_HERVH_all_37Loci_V2annot_acc_vs_inacc_07-16-26.Scaled_regions.mat.gz \
	${EPI_OUT_DIR}/HCT116_H3K9me3_FoldOverControl_competent_HERVH_all_37Loci_V2annot_acc_vs_inacc_Scaled_regions_Profile

# Significance: summed signal over the upstream flank and region body (bins 0:200)
python ${script_dir}/profile_significance.py \
	${EPI_OUT_DIR}/HCT116_H3K9me3_FoldOverControl_competent_HERVH_all_37Loci_V2annot_acc_vs_inacc_07-16-26.Scaled_regions.mat.gz 0:200
# 		-> n=7 vs. 28: U = 41, p = 0.0173

# computeMatrix defaults in DeepTools_readDist_w_options.sh match the methods:
# scale-regions, 1 kb body, +/- 1 kb flanks, 10 bp bins, --missingDataAsZero
# --skipZeros. plotProfile reports mean +/- SEM. profile_significance.py
# (two-sided Mann-Whitney U) needs pandas and scipy in ${CONDA_ENV}.
