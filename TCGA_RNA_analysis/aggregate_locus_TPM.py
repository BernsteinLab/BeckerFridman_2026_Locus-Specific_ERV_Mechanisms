import numpy as np
import pandas as pd
import argparse
import os

def load_input_data(counts, loci):
    counts_df = pd.read_csv(counts, sep='\t', index_col=0)
    loci_df = pd.read_csv(loci, sep='\t', header=None, 
                          names=['chrom', 'start', 'end', 
                                 'locus_id', 'score', 'strand'])
    return counts_df, loci_df

def aggregate_stats(counts_df, loci_df):
    locus_length = loci_df['end'] - loci_df['start']
    aggregate_len = locus_length.sum()
    aggregate_counts = counts_df.loc[loci_df['locus_id']].sum(axis=0)
    total_counts = counts_df.sum(axis=0)
    return aggregate_len, aggregate_counts, total_counts

def aggregate_TPM(aggregate_counts, aggregate_len, total_counts):
    # Calculate lengths in kilobases
    lengths_kb = aggregate_len / 1000
    # Calculate RPK
    rpk = aggregate_counts/lengths_kb
    # Calculate scaling factor
    scaling_factors = total_counts / 1e6
    # Calculate TPM
    TPM = rpk/scaling_factors
    return TPM

def main():
    parser = argparse.ArgumentParser(description='Process TCGA RNA expression data.')
    parser.add_argument('--Counts', type=str, required=True, help='Input file path containing locus x sample counts.')
    parser.add_argument('--Loci', type=str, required=False, help='Input directory containing locus annotations in BED format.')
    parser.add_argument('--out_dir', type=str, required=True, help='Output directory to save processed data.')
    parser.add_argument('--out_prefix', type=str, help='Output file prefix.')
    args = parser.parse_args()

    input_counts = args.Counts
    Locus_bed = args.Loci
    output_dir = args.out_dir
    output_prefix = args.out_prefix
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    # Load TCGA RNA count data
    counts_data, Loci = load_input_data(input_counts, Locus_bed)
    # Get normalization stats
    aggregate_length, aggregate_counts, total_counts = aggregate_stats(counts_data, Loci)
    # Aggregate counts and compute TPM
    locus_aggregate_tpm = aggregate_TPM(aggregate_counts, aggregate_length, total_counts)
    # Save the aggregated TPM data
    out_path = output_dir + '/' + output_prefix + '_aggregate_TPM.txt'
    locus_aggregate_tpm.to_csv(out_path, sep='\t', header=False)

if __name__ == '__main__':
    main()