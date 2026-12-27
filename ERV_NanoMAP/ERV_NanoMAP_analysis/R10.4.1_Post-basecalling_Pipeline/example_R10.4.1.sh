#!/bin/bash
# These example commands will run the R10.4.1 post-basecalling pipeline for ERV NanoMAP.
# Requires Dorado output BAM file(s) aligned to hg38 genome with all-context 5mC/5hmC methylation calling

# For all steps except for Step #3, can run in an interactive shell with 4 cores:
# 	 $ ish -l h_vmem=20G -pe smp 4 -binding linear:4

# For 3_accessibility_signal_R10.sh, requires 16 cores:
# 	 $ ish -l h_vmem=8G -pe smp 16 -binding linear:16

# Modify the fields below accordingly:
script_dir="/seq/epiprod02/Justin/software/ERV_NanoMAP/ERV_NanoMAP_analysis/R10.4.1_Post-basecalling_Pipeline"
data_dir="/seq/epiprod02/Justin/A79_NCI-H1944_ERV_NanoMAP/bam/"
BAM="NCI-H1944_ERV_NanoMAP_expA79.bam"

cd $data_dir
PREFIX=`basename ${BAM%.bam}`

${script_dir}/1_read_filtering_and_methylation_calling.sh ${BAM} > read_filtering_and_methylation_calling_${PREFIX}.log 2>&1

${script_dir}/2_call_covered_ERV_domains.sh ${PREFIX}.filtered.sorted.bgr > call_covered_ERV_domains_${PREFIX}.log 2>&1

# If Custom Genome not previously generated, follow pipeline to create Custom Genome and install BSGenome library.
# Modify the fields below accordingly:
genome_fasta="/seq/epiprod02/Justin/genomes/nanopore_corrected/H1944_A79/hg38.chrXYM.H1944_NanoporeCorrected_ExpA79_Clair3_OnlyHomozygousSNVs.fa"
cgccg_motifs="/seq/epiprod02/Justin/genomes/nanopore_corrected/H1944_A79/CGCCG_motifs_postionOfCentralCytosine.hg38.chrXYM.H1944_NanoporeCorrected_ExpA79_Clair3_OnlyHomozygousSNVs.bed"
gcg_motifs="/seq/epiprod02/Justin/genomes/nanopore_corrected/H1944_A79/GCG_motifs_postionOfCytosine.hg38.chrXYM.H1944_NanoporeCorrected_ExpA79_Clair3_OnlyHomozygousSNVs.bed"
BSgenome="BSgenome.Hsapiens.Custom.H1944"

${script_dir}/3_accessibility_signal_R10.sh -f ${PREFIX}.filtered.ignoredH.ModificationCalls.bam -L loci_CoveredERVdomains_${PREFIX}.bed \
	-G ${genome_fasta} -M ${cgccg_motifs} -B ${BSgenome} > accessibility_signal_${PREFIX}.log 2>&1
# 		-> produces file of Accessibility Signal for visualization: ${PREFIX}_open_runs_smooth.bw

${script_dir}/4_compute_ERV_promoter_accessibility.sh ${PREFIX}_open_runs.bw > calculate_ERV_promoter_accessibility.log 2>&1
# 		-> produces table of Average Accessibility and Coverage per ERV promoter: ${PREFIX}_SampleSummary_OpenRunAverageAndZscores_andAverageCoverage_PerERVProvirusFirst500bp.txt

${script_dir}/5_cpg_methylation_analysis_and_visualization.sh ${PREFIX}.filtered.ignoredH.bam 5 ${genome_fasta} \
	${gcg_motifs} ${BSgenome} > cpg_methylation_analysis_${PREFIX}.log 2>&1
#		-> results files in directory: ../methylation_cpggpc
# 		-> produces table of Average CpG methylation per ERV promoter: ${PREFIX}_CpGMethylationRates_AveragePerERVpromoter.AtLeast5Calls.AtLeast1Site.txt
#		-> produces methylation tracks, eg: ${PREFIX}.CpG_methylation_Pileups.75pM-60pC.withoutGCGs.StrandsCombined.AtLeast5Calls_smooth.tdf
