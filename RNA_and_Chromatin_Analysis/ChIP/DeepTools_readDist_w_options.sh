#!/bin/bash -l
# original Author: dfridman
# Created Time: Tue Oct 31 2023
#
###############################################################################
# INPUTS: 
# -R  -> annotated loci (BED File(s)); 
# -S -> bigWig File(s); 
# --N_regions -> Number BED files
# --N_scores -> Number bigWig files
# -O  -> Output file name prefix 

#$ -cwd
#$ -j y
#$ -o job_outputs/
#$ -pe smp 2
#$ -R y
#$ -binding linear:2
#$ -l h_vmem=10G
#$ -l h_rt=24:59:00

reuse -q UGER
reuse -q Python-3.9
reuse -q GCC-5.2

source "$(dirname "$0")/config.sh"

reuse -q Anaconda3
source activate ${CONDA_ENV}

# Extract command line arguments without getopts
args=("$@")

# Initialize variables with default values
num_regions=0
num_scores=0
regions=()
scores=()
window_size=1000
region_body_length=1000
unscaled_5prime=0
unscaled_3prime=0
bin_size=10
output_file="output.txt"

# Process the arguments manually
for ((i=0; i<${#args[@]}; i++)); do
  case ${args[i]} in
    -R)
      regions+=("${args[i+1]}")
      echo $regions
      ;;
    -S)
      scores+=("${args[i+1]}")
      echo $scores
      ;;
    --N_regions)
      num_regions="${args[i+1]}"
      ;;
    --N_scores)
      num_scores="${args[i+1]}"
      ;;
    --window) # optional, default is 1000
      window_size="${args[i+1]}"
      ;;
    --region_body_length) # optional, default is 1000
      region_body_length="${args[i+1]}"
      ;;
    --unscaled5prime) # optional, default is 0
      unscaled_5prime="${args[i+1]}"
      ;;
    --unscaled3prime) # optional, default is 0
      unscaled_3prime="${args[i+1]}"
      ;;
    --bin_size) # optional, default is 10
      bin_size="${args[i+1]}"
      ;;
    -O)
      output_file="${args[i+1]}"
      ;;
    *)
      ;;
  esac
done

# Check if required options are provided
if [ "${#regions[@]}" -ne "$num_regions" ] || [ "${#scores[@]}" -ne "$num_scores" ]; then
  echo "Error: Incorrect number of arguments. Expected $((num_regions + num_scores)), but got $(( ${#regions[@]} + ${#scores[@]} ))."
  exit 1
fi

# Your ComputeMatrix command
computeMatrix reference-point --referencePoint center \
-b $window_size \
-a $window_size \
-R "${regions[@]}" \
-S "${scores[@]}" \
-o "$output_file"\.Center.mat.gz \
--outFileNameMatrix "$output_file"\.Scaled.tab \
--sortRegions no \
--missingDataAsZero --skipZeros

# Your ComputeMatrix command
computeMatrix scale-regions \
-b $window_size \
-a $window_size \
-R "${regions[@]}" \
-S "${scores[@]}" \
-o "$output_file"\.Scaled_regions.mat.gz \
-m $region_body_length \
--unscaled5prime $unscaled_5prime \
--unscaled3prime $unscaled_3prime \
--binSize $bin_size \
--sortRegions no \
--missingDataAsZero --skipZeros \
-p 2
