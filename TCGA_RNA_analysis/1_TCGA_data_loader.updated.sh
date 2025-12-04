#!/bin/bash -l
###############################################################################

#$ -cwd
#$ -j y
#$ -o job_outputs/
#$ -pe smp 10
#$ -R y
#$ -binding linear:10
#$ -l h_vmem=10G
#$ -l h_rt=48:59:00

gdc_client=/seq/epiprod02/dfridman/Bernstein_lab/software/gdc-client/bin/gdc-client

while [[ $# -gt 0 ]]; do
    case "$1" in
        --manifest)
	    shift
	    manifest="$1"
	    shift
	    ;;
	--token)
            shift
	    token="$1"
	    shift
	    ;;
        --DIR)
	    shift
	    DIR="$1"
	    shift
	    ;;
	*)
	    echo "Unknown option: $1"
	    exit 1
	    ;;
    esac
done

num_processes=8
chunk_size=2048

# Download TCGA Files
${gdc_client} download -n ${num_processes} --http-chunk-size ${chunk_size} --retry-amount 6 -m "$manifest" -t "$token" -d "$DIR" --debug --log-file logfile.txt

echo "All downloads completed."
