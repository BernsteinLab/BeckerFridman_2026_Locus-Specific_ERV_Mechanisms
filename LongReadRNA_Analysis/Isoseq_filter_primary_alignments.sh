#!/bin/bash -l

###############################################################################
# Daniel Fridman
# 06-04-2026
# Description: Filter BAM files to primary alignments at a minimum MAPQ
# Input files:
#               - Directory containing BAM files
# Input options:
#               --bam_dir  Directory containing input BAM files
#               --mapq     Minimum MAPQ value for filtering (-q flag)
#               --out_dir  Output directory; default: same as bam_dir
#               --suffix   File suffix to glob in bam_dir (must end in .bam); default: .bam
# Files Produced:
#               - {sample}.primary.mapq{mapq}.bam  (primary-only, MAPQ-filtered)
#               - {sample}.primary.mapq{mapq}.bam.bai  (BAI index)
# Notes:
#               -F 0x900 excludes secondary (0x100) and supplementary (0x800)
# Usage:
#   1. Run interactively to preview files and get the qsub command:
#        bash filter_primary_alignments.sh --bam_dir <dir> --mapq <mapq> [--out_dir <dir>] [--suffix <.bam>]
#   2. Submit the printed qsub -t command to dispatch one array task per BAM
# Designed for use on the Broad Institute server
###############################################################################

#$ -cwd
#$ -j y
#$ -o job_outputs/
#$ -R y
#$ -l h_vmem=8G
#$ -l h_rt=12:00:00

while [[ $# -gt 0 ]]; do
    case "$1" in
        --bam_dir)
            shift
            bam_dir="$1"
            shift
            ;;
        --mapq)
            shift
            mapq="$1"
            shift
            ;;
        --out_dir)
            shift
            out_dir="$1"
            shift
            ;;
        --suffix)
            shift
            suffix="$1"
            shift
            ;;
        *)
            echo "Unknown option: $1"
            exit 1
            ;;
    esac
done

if [ -z "$bam_dir" ] || [ -z "$mapq" ]; then
    echo "Usage: $0 --bam_dir <dir> --mapq <mapq> [--out_dir <dir>] [--suffix <.bam>]"
    exit 1
fi

suffix="${suffix:-.bam}"
out_dir="${out_dir:-$bam_dir}"

shopt -s nullglob
bam_files=("${bam_dir}/"*"${suffix}")
n_bams=${#bam_files[@]}

if [ "$n_bams" -eq 0 ]; then
    echo "ERROR: No files matching ${bam_dir}/*${suffix}"
    exit 1
fi

# ── Array job task mode ───────────────────────────────────────────────────────
if [ -n "$SGE_TASK_ID" ]; then
    bam="${bam_files[$((SGE_TASK_ID - 1))]}"
    base=$(basename "$bam" .bam)
    out_bam="${out_dir}/${base}.primary.mapq${mapq}.bam"

    D=`date "+%Y%m%d"`
    echo "*** Task ${SGE_TASK_ID} / ${n_bams} ***"
    echo "* Date:   ${D}"
    echo "* Input:  ${bam}"
    echo "* Output: ${out_bam}"
    echo "* MAPQ:   ${mapq}"

    samtools view -b -F 0x900 -q "${mapq}" "${bam}" > "${out_bam}"
    samtools index "${out_bam}"

    echo "*** Task Complete ***"
    exit 0
fi

# ── Interactive mode: preview files and print qsub command ───────────────────
mkdir -p "$out_dir"
mkdir -p job_outputs

D=`date "+%Y%m%d"`
echo "*** Submission Preview ***"
echo "* Date:    ${D}"
echo "* BAM dir: ${bam_dir}"
echo "* Suffix:  ${suffix}"
echo "* MAPQ:    ${mapq}"
echo "* Out dir: ${out_dir}"
echo "* Files found: ${n_bams}"
echo ""
for bam in "${bam_files[@]}"; do
    base=$(basename "$bam" .bam)
    echo "  ${bam}  ->  ${out_dir}/${base}.primary.mapq${mapq}.bam"
done
echo ""
echo "To submit, run:"
echo "  qsub -t 1-${n_bams} $0 --bam_dir ${bam_dir} --mapq ${mapq} --out_dir ${out_dir} --suffix ${suffix}"
