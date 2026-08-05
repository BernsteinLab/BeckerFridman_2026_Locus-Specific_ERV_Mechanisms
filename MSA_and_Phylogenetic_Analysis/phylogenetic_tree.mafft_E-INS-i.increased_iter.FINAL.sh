#!/bin/bash -l

#$ -cwd
#$ -j y
#$ -o job_outputs/
#$ -pe smp 4
#$ -R y
#$ -binding linear:4
#$ -l h_vmem=8G
#$ -l h_rt=24:59:00

reuse -q Anaconda3
reuse -q GCC-5.2
reuse -q BEDTools

source "$(dirname "$0")/config.sh"

mkdir ${OUTDIR}

# bedtools getfasta -fi ${REF} -bed ${FEATURES} -fo ${OUTDIR}/intermediate_files/features.fasta

# ${MAFFT} --thread 4 --auto ${FEATURE_FASTA} > ${OUTDIR}/features.mafft.fasta
# ${MAFFT} --thread 4 --maxiterate 1000 --localpair ${FEATURE_FASTA} > ${OUTDIR}/features.mafft.fasta
${MAFFT} --thread 4 --ep 0 --genafpair --maxiterate 1000 ${FEATURE_FASTA} > ${OUTDIR}/features.mafft.E-INS-i.fasta

sed -i 's/:/_/g' ${OUTDIR}/features.mafft.E-INS-i.fasta
sed -i 's/)/_/g' ${OUTDIR}/features.mafft.E-INS-i.fasta
sed -i 's/(/_/g' ${OUTDIR}/features.mafft.E-INS-i.fasta
sed -i 's/;/_/g' ${OUTDIR}/features.mafft.E-INS-i.fasta
sed -i 's/,/_/g' ${OUTDIR}/features.mafft.E-INS-i.fasta
sed -i 's/#/_/g' ${OUTDIR}/features.mafft.E-INS-i.fasta
sed -i 's/+/_/g' ${OUTDIR}/features.mafft.E-INS-i.fasta

${PRANK} -d=${OUTDIR}/features.mafft.E-INS-i.fasta -o=${OUTDIR}/features.mafft_prank_F1 -showanc -support -njtree -uselogs -F -showevents

${TRIMAL} -in ${OUTDIR}/features.mafft_prank_F1.best.fas -out ${OUTDIR}/features.mafft_prank_F1.best.trimal.fa -gt .01 -fasta

${IQTREE} -s ${OUTDIR}/features.mafft_prank_F1.best.trimal.fa -nt AUTO -pre ${OUTDIR}/features.mafft_prank_F1.best.trimal_iqtree_input -nm 2500 -m MFP -bb 6000 -asr -ntmax 100 -minsup .95

