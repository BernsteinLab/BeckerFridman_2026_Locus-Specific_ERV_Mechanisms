#!/bin/bash

source "$(dirname "$0")/config.sh"

mkdir ${OUTDIR}/44bp_segment_identification

makeblastdb -in ${TARGET} -dbtype nucl -out target_db
blastn -query ${QUERY} -db target_db \
	-task blastn-short \
	-word_size 4 \
	-outfmt 6 \
	-evalue 100 \
	-perc_identity 95 \
	-qcov_hsp_perc 82 \
	-dust no \
	-soft_masking false \
	-max_hsps 1 \
	-out ${OUTDIR}/44bp_segment_identification/LTR7_w_insertion.44bp.BLAST_match.txt

awk -v OFS='\t' '{ print $2 }' ${OUTDIR}/44bp_segment_identification/LTR7_w_insertion.44bp.BLAST_match.txt > ${OUTDIR}/44bp_segment_identification/LTR7_w_insertion.44bp.BLAST_match.seq_ID.txt

{
    # ----- header -----
    printf 'DATASET_COLORSTRIP\n'          
    printf 'SEPARATOR\tTAB\n'              
    printf 'DATASET_LABEL\tHERVH_44bp_segment\n'
    printf 'COLOR\t#0000FF\n'
    printf 'DATA\n'                        
    
    # ----- body -----
    awk -v OFS='\t' '{ id=$2; gsub(/[#()+]/,"_",id); print id, "#0000FF" }' \
    	${OUTDIR}/44bp_segment_identification/LTR7_w_insertion.44bp.BLAST_match.txt 
} > ${OUTDIR}/44bp_segment_identification/LTR7_w_insertion.44bp.BLAST_match.tree_branch_name.txt


