#!/bin/bash

# target=/seq/epiprod02/dfridman/Bernstein_lab/RepeatMasker/hg38/HERVH_5pLTR_sequences.FilteredForLTR7_Y_B_C.MainChromosomes.NanoporeCorrected.HCT116.A63.Clair3.CustomHomozygous.IncludingIndels.StrandSpecificSeq.fasta
target=/seq/epiprod02/Justin/genomes/nanopore_corrected/HCT116_A63/5pLTRs/HERVH_LTR7BCY_5pLTR_sequences.V2annotations.MainChromosomes.NanoporeCorrected.HCT116.A63.Clair3.CustomHomozygous.IncludingIndels.StrandSpecificSeq.fasta
# target=/seq/epiprod02/dfridman/Bernstein_lab/RepeatMasker/hg38/HERVH_LTR7all_phylogenetic_tree/hg38.RepeatMasker.Solo.LTR7.filt.fasta
query=/seq/epiprod02/dfridman/Bernstein_lab/RepeatMasker/hg38/HERVH_LTR7all_phylogenetic_tree/insertion_sequence.44bp.fa
# outdir=/seq/epiprod02/dfridman/Bernstein_lab/RepeatMasker/hg38/HERVH_LTR7all_phylogenetic_tree/Final_HERVH_Classification_w_475/
outdir=/seq/epiprod02/dfridman/Bernstein_lab/RepeatMasker/hg38/HERVH_LTR7all_phylogenetic_tree/Solo_LTR7_44bp_search/

mkdir ${outdir}/44bp_segment_identification

makeblastdb -in ${target} -dbtype nucl -out target_db
blastn -query ${query} -db target_db \
	-task blastn-short \
	-word_size 4 \
	-outfmt 6 \
	-evalue 100 \
	-perc_identity 95 \
	-qcov_hsp_perc 82 \
	-dust no \
	-soft_masking false \
	-max_hsps 1 \
	-out ${outdir}/44bp_segment_identification/LTR7_w_insertion.44bp.BLAST_match.txt

awk -v OFS='\t' '{ print $2 }' ${outdir}/44bp_segment_identification/LTR7_w_insertion.44bp.BLAST_match.txt > ${outdir}/44bp_segment_identification/LTR7_w_insertion.44bp.BLAST_match.seq_ID.txt

{
    # ----- header -----
    printf 'DATASET_COLORSTRIP\n'          
    printf 'SEPARATOR\tTAB\n'              
    printf 'DATASET_LABEL\tHERVH_44bp_segment\n'
    printf 'COLOR\t#0000FF\n'
    printf 'DATA\n'                        
    
    # ----- body -----
    awk -v OFS='\t' '{ id=$2; gsub(/[#()+]/,"_",id); print id, "#0000FF" }' \
    	${outdir}/44bp_segment_identification/LTR7_w_insertion.44bp.BLAST_match.txt 
} > ${outdir}/44bp_segment_identification/LTR7_w_insertion.44bp.BLAST_match.tree_branch_name.txt


