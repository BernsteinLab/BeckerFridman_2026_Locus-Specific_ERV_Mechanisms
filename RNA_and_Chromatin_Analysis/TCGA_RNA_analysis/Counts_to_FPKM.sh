#!/bin/bash -l

###############################################################################
# Daniel Fridman
# Description: Step 4b - convert the featureCounts table to FPKM/TPM and map GDC
#              file IDs to TCGA barcodes (wrapper around Counts_to_FPKM.py).
#              Submitted by step 4 with -hold_jid on the featureCounts job.
# Input options:
#               --counts        featureCounts count table (step 4a output)
#               --sample_sheet  GDC sample sheet
#               --out_dir, --out_prefix
###############################################################################

#$ -cwd
#$ -j y
#$ -o job_outputs/
#$ -pe smp 4
#$ -R y
#$ -binding linear:4
#$ -l h_vmem=16G
#$ -l h_rt=48:59:00

while [[ $# -gt 0 ]]; do
	case "$1" in
		--counts)
			shift
			counts="$1"
			shift
			;;
		--sample_sheet)
			shift
			sample_sheet="$1"
			shift
			;;
		--control_5_prime)
			shift
			control_5_prime="$1"
			shift
			;;
		--control_3_prime)
			shift
			control_3_prime="$1"
			shift
			;;
		--out_dir)
			shift
			out_dir="$1"
			shift
			;;
		--out_prefix)
			shift
			out_prefix="$1"
			shift
			;;
		*)
			echo "Unknown option: $1"
			exit 1
			;;
	esac
done

source "$(dirname "$0")/config.sh"

reuse -q Anaconda3
source activate ${CONDA_ENV}

# Upstream-readthrough filtering (--filter --control_5_prime) was not used for the paper:
# python ${COUNTS_TO_FPKM_PY} --featureCounts ${counts} \
#         --sample_sheet_path ${sample_sheet} --filter --control_5_prime ${control_5_prime} \
# 	                                         --out_dir ${out_dir} --out_prefix ${out_prefix}

python ${COUNTS_TO_FPKM_PY} --featureCounts ${counts} \
        --sample_sheet_path ${sample_sheet} \
	--out_dir ${out_dir} --out_prefix ${out_prefix}
