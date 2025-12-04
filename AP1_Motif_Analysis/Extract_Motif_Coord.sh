#!/bin/bash -l

#$ -cwd
#$ -j y
#$ -o job_outputs/
#$ -pe smp 2
#$ -R y
#$ -binding linear:2
#$ -l h_vmem=4G
#$ -l h_rt=24:59:00

reuse -q Anaconda3
reuse -q BEDTools
reuse -q MEME

while [[ $# -gt 0 ]]; do
        case "$1" in
		--ref)
			shift
			ref="$1"
			shift
			;;
		--features)
			shift
			features="$1"
			shift
			;;
		--motif)
			shift
			motif="$1"
			shift
			;;
		--outdir)
			shift
			outdir="$1"
			shift
			;;
		*)
			echo "Unknown option: $1"
			exit 1
			;;
	esac
done

# Make directory for intermediate files
mkdir ${outdir}/intermediate_files

# Generate fasta file of input features
bedtools getfasta -fi ${ref} -bed ${features} -fo ${outdir}/intermediate_files/features.fasta

# Scan for motifs
fimo --max-strand --oc ${outdir}/intermediate_files ${motif} ${outdir}/intermediate_files/features.fasta

# Convert fimo to BED
python /seq/epiprod02/dfridman/Bernstein_lab/scripts/FIMO_to_BED.py --FIMO_path ${outdir}/intermediate_files/fimo.tsv --out ${outdir}/intermediate_files/fimo_motif_match.bed

# Sort output
sort -k1,1 -k2,2n ${outdir}/intermediate_files/fimo_motif_match.bed > ${outdir}/intermediate_files/fimo_motif_match.sorted.bed

# Generate joint motif and feature bed file
# bedtools intersect -a ${outdir}/intermediate_files/fimo_motif_match.sorted.bed -b ${features} -wa -wb > ${outdir}/fimo_motif_overlapping_features.sorted.bed

# Generate non-redundant set of motifs overlapping features
bedtools merge -i ${outdir}/intermediate_files/fimo_motif_match.sorted.bed -c 4,5,6 -o distinct,max,distinct > ${outdir}/intermediate_files/fimo_motif_match.non-redundant.sorted.bed

bedtools intersect -a ${outdir}/intermediate_files/fimo_motif_match.non-redundant.sorted.bed -b ${features} -wa -wb > ${outdir}/fimo_motif_overlapping_features.non-redundant.sorted.bed

# Generate Final Motif Count Output File
bedtools intersect -a ${features} -b ${outdir}/intermediate_files/fimo_motif_match.non-redundant.sorted.bed -c > ${outdir}/fimo_motif_overlapping_features.non-redundant.COUNTS.Final.sorted.bed


