#!/bin/bash
# These example commands will run the R9.4.1 post-basecalling pipeline for ERV NanoMAP.
# Requires FASTQ file and directory (or tarball) of raw FAST5 files from Nanopore sequencer.
# Run within an interactive session with 16 cores:
# 	 $ ish -l h_vmem=8G -pe smp 16 -binding linear:16
#	 (16 cores required for script #3; all other steps can be run with 8 cores)

# Modify the four fields below accordingly:
script_dir="/seq/epiprod02/Justin/software/ERV_NanoMAP/ERV_NanoMAP_analysis/R9.4.1_Post-basecalling_Pipeline"
data_dir="/seq/epiprod02/Justin/A64_BEAS2B_ERV_NanoMAP/example/"
PREFIX="BEAS2B_ERV_NanoMAP_expA64" #prefix for FASTQ file, aka experiment name
FAST5_DIR="fast5.tar.gz" #tarball of FAST5 files, or "fast5/" if files extracted

cd $data_dir
# $ ls
# BEAS2B_ERV_NanoMAP_expA64.fastq  fast5.tar.gz

${script_dir}/1_primary_analysis.sh --convertFast5 --index --align --filter --meth -n ${PREFIX} \
	-f ${FAST5_DIR} > primary_analysis_${PREFIX}.log 2>&1

${script_dir}/2_call_covered_ERV_domains.sh ${PREFIX}.filtered.sorted.bgr > call_covered_ERV_domains_${PREFIX}.log 2>&1

${script_dir}/3_accessibility_signal_R9.sh -n ${PREFIX} -L loci_CoveredERVdomains_${PREFIX}.bed > \
	accessibility_signal_${PREFIX}.log 2>&1
# 		-> produces file of Accessibility Signal for visualization: ${PREFIX}_open_runs_smooth.bw

${script_dir}/4_compute_ERV_promoter_accessibility.sh ${PREFIX}_open_runs.bw > calculate_ERV_promoter_accessibility.log 2>&1
# 		-> produces table of Average Accessibility and Coverage per ERV promoter: ${PREFIX}_SampleSummary_OpenRunAverageAndZscores_andAverageCoverage_PerERVProvirusFirst500bp.txt

${script_dir}/5_visualize_methylation.sh --avg --bsm --smoo -n ${PREFIX} > \
	visualize_methylation_${PREFIX}.log 2>&1
# 		-> produces BAM file for visualization of read methylation in bisulfite mode: ${PREFIX}.converted.bam
