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

software_dir=/seq/epiprod02/dfridman/Bernstein_lab/software/
# features=/seq/epiprod02/dfridman/Bernstein_lab/RepeatMasker/hg38/HERVH_Proviruses_with_5_prime_LTR7all.LTR_Coordinate_w_ERV_Provirus_Name.bed
# ref=/seq/epiprod02/jingyi/sharedata/genome/hg38/fasta/hg38.chrXYM.fa
# feature_fasta=/seq/epiprod02/dfridman/Bernstein_lab/RepeatMasker/hg38/HERVH_5pLTR_sequences.FilteredForLTR7_Y_B_C.MainChromosomes.NanoporeCorrected.HCT116.A63.Clair3.CustomHomozygous.IncludingIndels.StrandSpecificSeq.fasta
feature_fasta=/seq/epiprod02/Justin/genomes/nanopore_corrected/HCT116_A63/5pLTRs/HERVH_LTR7BCY_5pLTR_sequences.V2annotations.MainChromosomes.NanoporeCorrected.HCT116.A63.Clair3.CustomHomozygous.IncludingIndels.StrandSpecificSeq.fasta
outdir=/seq/epiprod02/dfridman/Bernstein_lab/RepeatMasker/hg38/HERVH_LTR7all_phylogenetic_tree/FINAL_HERVH_5pLTR_phylogenetic_tree_mafft_E-INS-i_iqtree_iter_2500

mkdir ${outdir}

# bedtools getfasta -fi ${ref} -bed ${features} -fo ${outdir}/intermediate_files/features.fasta

# ${software_dir}/mafft-7.525-with-extensions/bin/mafft --thread 4 --auto ${feature_fasta} > ${outdir}/features.mafft.fasta
# ${software_dir}/mafft-7.525-with-extensions/bin/mafft --thread 4 --maxiterate 1000 --localpair ${feature_fasta} > ${outdir}/features.mafft.fasta
${software_dir}/mafft-7.525-with-extensions/bin/mafft --thread 4 --ep 0 --genafpair --maxiterate 1000 ${feature_fasta} > ${outdir}/features.mafft.E-INS-i.fasta

sed -i 's/:/_/g' ${outdir}/features.mafft.E-INS-i.fasta
sed -i 's/)/_/g' ${outdir}/features.mafft.E-INS-i.fasta
sed -i 's/(/_/g' ${outdir}/features.mafft.E-INS-i.fasta
sed -i 's/;/_/g' ${outdir}/features.mafft.E-INS-i.fasta
sed -i 's/,/_/g' ${outdir}/features.mafft.E-INS-i.fasta
sed -i 's/#/_/g' ${outdir}/features.mafft.E-INS-i.fasta
sed -i 's/+/_/g' ${outdir}/features.mafft.E-INS-i.fasta

${software_dir}/prank/bin/prank -d=${outdir}/features.mafft.E-INS-i.fasta -o=${outdir}/features.mafft_prank_F1 -showanc -support -njtree -uselogs -F -showevents

${software_dir}/trimal-1.5.0/source/trimal -in ${outdir}/features.mafft_prank_F1.best.fas -out ${outdir}/features.mafft_prank_F1.best.trimal.fa -gt .01 -fasta

${software_dir}/iqtree-2.4.0-Linux-intel/bin/iqtree2 -s ${outdir}/features.mafft_prank_F1.best.trimal.fa -nt AUTO -pre ${outdir}/features.mafft_prank_F1.best.trimal_iqtree_input -nm 2500 -m MFP -bb 6000 -asr -ntmax 100 -minsup .95

