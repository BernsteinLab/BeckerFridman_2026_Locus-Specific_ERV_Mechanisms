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

source "$(dirname "$0")/config.sh"

# Download TCGA Files
${GDC_CLIENT} download -n ${NUM_PROCESSES} --http-chunk-size ${CHUNK_SIZE} --retry-amount 6 -m "$manifest" -t "$token" -d "$DIR" --debug --log-file logfile.txt

echo "All downloads completed."
