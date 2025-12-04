#!/bin/bash -l

featureCounts="/seq/epiprod02/dfridman/Bernstein_lab/scripts/TCGA_analysis_pipeline/feature_counts.sh"
# SAF="/seq/epiprod02/dfridman/Bernstein_lab/RepeatMasker/hg38/RefseqNMGenes.AndERVProvirusesfromRepeatMasker.CombinedFile.MinusERVsOverlappingGenes.hg38.NoAltContigs.sorted.saf"
SAF="/seq/epiprod02/dfridman/Bernstein_lab/RepeatMasker/hg38/RefseqNMExons.AndERVProvirusesfromRepeatMasker.CombinedFile.MinusERVsOverlappingExons50pOnEitherStrand.hg38.NoAltContigs.sorted.saf"
# bam_path="/seq/epiprod02/dfridman/Bernstein_lab/public_datasets/TCGA/Controlled_Access/TCGA_COAD/processed_bam_files/paired_end"
# bam_path="/seq/epiprod02/dfridman/Bernstein_lab/public_datasets/TCGA/Controlled_Access/TCGA_COAD/primary_tumor/bam/primary_tumor_w_matched_normal/processed_bam_files/paired_end"
# bam_path="/seq/epiprod02/dfridman/Bernstein_lab/public_datasets/TCGA/Controlled_Access/TCGA_COAD/primary_tumor/bam/primary_tumor_w_matched_normal/processed_bam_files/single_end"
# bam_path="/seq/epiprod02/dfridman/Bernstein_lab/public_datasets/TCGA/Controlled_Access/TCGA_COAD/primary_tumor/bam/primary_tumor_all/processed_bam_files/paired_end/"
# bam_path="/seq/epiprod02/dfridman/Bernstein_lab/public_datasets/TCGA/Controlled_Access/TCGA_COAD/primary_tumor/bam/primary_tumor_all/processed_bam_files/single_end/"
# bam_path="/seq/epiprod02/dfridman/Bernstein_lab/public_datasets/TCGA/Controlled_Access/TCGA_LUAD/bam/processed_bam_files/paired_end/"
# bam_path="/seq/epiprod02/dfridman/Bernstein_lab/public_datasets/TCGA/Controlled_Access/TCGA_LUAD/bam/solid_tissue_normal/processed_bam_files/"
# bam_path="/seq/epiprod02/dfridman/Bernstein_lab/public_datasets/TCGA/Controlled_Access/TCGA_KIRC/primary_tumor/bam/primary_tumor_all/processed_bam_files/paired_end"
bam_path="/seq/epiprod02/dfridman/Bernstein_lab/public_datasets/TCGA/Controlled_Access/TCGA_PRAD/primary_tumor/bam/processed_bam_files/paired_end"
# OUT="/seq/epiprod02/dfridman/Bernstein_lab/TCGA_analysis/TCGA_COAD/polyA_RNA_seq/expression_quant/featureCounts_TCGA_COAD_UniquelyAligned_transcripts_overlapping_RefSeqGenes_and_nonoverlapping_ERVs.2.txt"
# OUT="/seq/epiprod02/dfridman/Bernstein_lab/TCGA_analysis/TCGA_COAD/polyA_RNA_seq/expression_quant/Final_quant_overlapping_exons_and_ERVs/featureCounts_TCGA_COAD_primary_tumor_all_paired_end_UniquelyAligned_transcripts_overlapping_RefSeqExons_and_nonoverlapping_ERVs.txt" 
# OUT="/seq/epiprod02/dfridman/Bernstein_lab/TCGA_analysis/TCGA_LUAD/polyA_RNA_seq/expression_quant/Final_quant_overlapping_exons_and_ERVs/featureCounts_TCGA_LUAD_primary_tumor_all_paired_end_UniquelyAligned_transcripts_overlapping_RefSeqExons_and_nonoverlapping_ERVs.txt"
# OUT="/seq/epiprod02/dfridman/Bernstein_lab/TCGA_analysis/TCGA_LUAD/polyA_RNA_seq/expression_quant/Final_quant_overlapping_exons_and_ERVs/featureCounts_TCGA_LUAD_solid_tissue_normal_paired_end_UniquelyAligned_transcripts_overlapping_RefSeqExons_and_nonoverlapping_ERVs.txt"
# OUT="/seq/epiprod02/dfridman/Bernstein_lab/TCGA_analysis/TCGA_KIRC/polyA_RNA_seq/expression_quant/Final_quant_overlapping_exons_and_ERVs/featureCounts_TCGA_KIRC_solid_tissue_normal_paired_end_UniquelyAligned_transcripts_overlapping_RefSeqExons_and_nonoverlapping_ERVs.txt"
OUT="/seq/epiprod02/dfridman/Bernstein_lab/TCGA_analysis/TCGA_PRAD/polyA_RNA_seq/expression_quant/Final_quant_overlapping_exons_and_ERVs/featureCounts_TCGA_PRAD_primary_tumor_subset_paired_end_UniquelyAligned_transcripts_overlapping_RefSeqExons_and_nonoverlapping_ERVs.txt"
Counts_to_FPKM_script="/seq/epiprod02/dfridman/Bernstein_lab/scripts/TCGA_analysis_pipeline/Counts_to_FPKM.sh"
# sample_sheet="/seq/epiprod02/dfridman/Bernstein_lab/public_datasets/TCGA/Controlled_Access/TCGA_COAD/metadata/TCGA_COAD_gdc_sample_sheet.2024-02-29.tsv"
# sample_sheet="/seq/epiprod02/dfridman/Bernstein_lab/public_datasets/TCGA/Controlled_Access/TCGA_LUAD/gdc_sample_sheet.2024-07-01.tsv"
# sample_sheet="/seq/epiprod02/dfridman/Bernstein_lab/public_datasets/TCGA/Controlled_Access/TCGA_LUAD/bam/solid_tissue_normal/gdc_sample_sheet.2025-05-22.tsv"
# sample_sheet="/seq/epiprod02/dfridman/Bernstein_lab/public_datasets/TCGA/Controlled_Access/TCGA_KIRC/primary_tumor/gdc_sample_sheet.2025-06-19.tsv"
sample_sheet="/seq/epiprod02/dfridman/Bernstein_lab/public_datasets/TCGA/Controlled_Access/TCGA_PRAD/primary_tumor/bam/gdc_sample_sheet.2025-10-22.tsv"
FPKM_out_dir="/seq/epiprod02/dfridman/Bernstein_lab/TCGA_analysis/TCGA_PRAD/polyA_RNA_seq/expression_quant/Final_quant_overlapping_exons_and_ERVs/"
# FPKM_out_prefix="TCGA_LUAD_primary_tumor_all_paired_end_unique_reads_only"
FPKM_out_prefix="TCGA_PRAD_primary_tumor_subset_paired_end_unique_reads_only"

### Include -p for paired-end, or remove for single-end
feature_counts_job_ID=$(qsub ${featureCounts} \
    --SAF ${SAF} -p \
       --bam_dir ${bam_path} \
       --OUT ${OUT})
feature_counts_job_ID=$(echo "$feature_counts_job_ID" | awk '{print $3}')

# Wait for both jobs to complete
echo "Waiting for job 1 (ID: $feature_counts_job_ID) to complete..."

# If both jobs completed successfully, run another script
    # Run another script that depends on the output of script1.sh and script2.sh
    qsub -hold_jid $feature_counts_job_ID ${Counts_to_FPKM_script} --counts ${OUT} \
    					--sample_sheet ${sample_sheet} \
					--out_dir ${FPKM_out_dir} \
					--out_prefix ${FPKM_out_prefix}



