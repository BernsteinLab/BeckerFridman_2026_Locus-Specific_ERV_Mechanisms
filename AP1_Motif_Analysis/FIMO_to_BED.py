#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Nov 21 2023 13:37:44 2023

@author: dfridman
"""

import argparse
import pysam
import pandas as pd
import numpy as np

def TSV_reader(fimo_tsv):
    tsv = pd.read_csv(fimo_tsv, sep='\t', skipfooter=3)
    return tsv

def FIMO_to_BED(fimo_DF):
    # Provirus Coordinate
    chrom = fimo_DF['sequence_name'].str.split(':').str[0]
    start = fimo_DF['sequence_name'].str.split(':').str[1].str.split('-').str[0]
    end = fimo_DF['sequence_name'].str.split(':').str[1].str.split('-').str[1].str.split('(').str[0]
    # Motif Coordinate
    motif_start = start.astype(int) + (fimo_DF['start']-1)
    motif_end = start.astype(int) + fimo_DF['stop']
    # Make bed dataframe
    motif_bed = pd.DataFrame({'chr': chrom, 'start': motif_start, 'end': motif_end, 
                         'name': fimo_DF['motif_alt_id'], 'score': fimo_DF['p-value'], 'strand': fimo_DF['strand']})
    return motif_bed
    
def main():
    """
    INPUTS:
        - FIMO.tsv file
        - number of rows in file (to filter out #comment rows)
        
    OUTPUTS:
        - BED file with motif coordinates
    """
    parser = argparse.ArgumentParser()
    parser.add_argument('--FIMO_path',
                        help='FIMO.tsv file containing matched motif annotations')
    parser.add_argument('--out', help='output file path')
    args = parser.parse_args()
    
    fFIMO = args.FIMO_path
    fout = args.out 

    # Load FIMO file
    fimo_DF = TSV_reader(fFIMO)
    # Convert to BED format
    motif_bed = FIMO_to_BED(fimo_DF)
    # save BED file
    motif_bed.to_csv(fout, header=None, index=False, sep='\t')
    
if __name__ == '__main__':
    main()
