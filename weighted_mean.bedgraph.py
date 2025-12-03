#!/usr/bin/env python
# coding: utf-8

import numpy as np
import pandas as pd
import argparse
import os

# Load bed file intersected with signal bedgraph
def data_loader(path):
    df_feature_signal = pd.read_csv(path, sep='\t', header=None, 
                                 names=["region_chrom", "region_start", "region_end", "name", "score", "strand",
                                        "sig_chrom", "sig_start", "sig_end", "signal_value", "overlap_length"])
    return df_feature_signal

# Compute weighted mean of begraph signal over features in bed file
def weighted_mean(df):
    weighted_mean_df = df.groupby("name").apply(
        lambda g: (g["signal_value"]*g["overlap_length"]).sum() / g["overlap_length"].sum()
    ).reset_index(name="weighted_signal")
    return weighted_mean_df

def main():
    parser = argparse.ArgumentParser(description='Compute Weighted Mean of Bedgraph Signal')
    parser.add_argument('--intersected_bed', help='Path to the file intersecting genomic features with bedgraph signal')
    parser.add_argument('--out', help='output path')
    args = parser.parse_args()
    # Compute weighted mean
    signal_df = data_loader(args.intersected_bed)
    weighted_mean_df = weighted_mean(signal_df)
    # Save output file
    weighted_mean_df.to_csv(args.out, sep='\t', header=None, index=False)

if __name__ == "__main__":
    main()

