#!/usr/bin/env python
# coding: utf-8

import numpy as np
import pandas as pd
import argparse
import os

def file_ID_to_sample_name(col_names, gdc_sample_sheet_metadata):
    # summary = pd.read_csv(feature_counts_summary_path, sep='\t')
    file_IDs = list(col_names.str.split('/').str[-1].str.split('.').str[0])
    file_to_sample = pd.read_csv(gdc_sample_sheet_metadata, sep='\t')
    file_to_sample_IDs = list(file_to_sample['File Name'].str.split('.').str[0])
    idx = [file_to_sample_IDs.index(ID) for ID in file_IDs]
    sample_IDs = list(file_to_sample.loc[idx,'Sample ID'])
    return sample_IDs

def featureCounts_data_loader(featureCounts_path, summary_path, sample_names=None, gdc_sample_sheet_path=None):
    summary = pd.read_csv(summary_path, sep='\t')
    n_samples = summary.shape[1]-1
    if sample_names == None:
        if gdc_sample_sheet_path == None:
            sample_names = [f'sample{i}' for i in range(1, n_samples+1)]
        else:
            summary = pd.read_csv(summary_path, sep='\t')
            col_names = summary.columns[1:]
            sample_names = file_ID_to_sample_name(col_names, gdc_sample_sheet_path)
    else:
        sample_names = pd.read_csv(sample_names, header=None)
        sample_names = list(sample_names.to_numpy().squeeze())
    col_names = ['Geneid', 'chr','start','end','strand', 'Length']
    col_names = col_names + sample_names
    expression_counts = pd.read_csv(featureCounts_path, 
                                       sep='\t', skiprows=[0,1], 
                                       header=None)
    expression_counts.columns = col_names
    # read_depth = summary.iloc[:,1:].to_numpy().sum(axis=0)
    read_depth = summary[summary['Status'] == 'Assigned'].iloc[:,1:].to_numpy().sum(axis=0)
    return [expression_counts, read_depth]

def merge_cntTable(directory, sample_names=None, gdc_sample_sheet_path=None):
    merged_cntTable = pd.DataFrame()
    i = 0
    for filename in os.listdir(directory):
        if filename.endswith(".cntTable"):
            # Read the current file into a DataFrame
            filepath = os.path.join(directory, filename)
            if i == 0:
                merged_cntTable = pd.read_csv(filepath, sep='\t')
            else:
                if i%50 == 0:
                    print(i)
                df = pd.read_csv(filepath, sep='\t')
                merged_cntTable = merged_cntTable.merge(df, on='gene/TE')
            i+=1
    merged_cntTable['gene/TE'] = merged_cntTable['gene/TE'].str.split(':').str[0]
    if sample_names == None:
        if gdc_sample_sheet_path == None:
            sample_names = [f'sample{i}' for i in range(1, n_samples+1)]
        else:
            col_names = merged_cntTable.columns[1:]
            sample_names = file_ID_to_sample_name(col_names, gdc_sample_sheet_path)
    else:
        sample_names = pd.read_csv(sample_names, header=None)
        sample_names = list(sample_names.to_numpy().squeeze())
    sample_names = 'gene/TE' + sample_names
    merged_cntTable.columns = sample_names
    # merged_cntTable = merged_cntTable.set_index('gene/TE')
    return merged_cntTable

def data_loader(method, Counts, Counts_Summary=None, name_type=None, name_path=None):
    if method == 'featureCounts':
        if name_type=='gdc_sample_sheet':
            [expression_counts, read_depth] = featureCounts_data_loader(Counts, Counts_Summary, 
                                                                        gdc_sample_sheet_path=name_path)
        elif name_type=='name_list':
            [expression_counts, read_depth] = featureCounts_data_loader(Counts, Counts_Summary, 
                                                                        sample_names=name_path) 
        else:
            [expression_counts, read_depth] = featureCounts_data_loader(Counts, Counts_Summary)
    elif method == 'TElocal':
        if name_type=='gdc_sample_sheet':
            expression_counts = merge_cntTable(Counts, 
                                               gdc_sample_sheet_path=name_path)
            read_depth = None
        elif name_type=='name_list':
            expression_counts = merge_cntTable(Counts, 
                                               sample_names=name_path)
            read_depth = None
        else:
            expression_counts = merge_cntTable(Counts) 
            read_depth = None
    return [expression_counts, read_depth]

def FPKM(featureCounts, Depth):
    Len_by_Read = np.array(featureCounts['Length'])[:,np.newaxis] * Depth
    FPKM = 1e9*featureCounts.iloc[:,6:]/Len_by_Read
    FPKM.insert(0,'Geneid',featureCounts[['Geneid']])
    FPKM = FPKM.set_index('Geneid')
    return FPKM

def TElocal_FPKM(cntTable, annotation):
    length = annotation.set_index('name').loc[cntTable['gene/TE']]['length']
    FPM = cntTable.iloc[:,1:]/cntTable.iloc[:,1:].sum(axis=0).to_numpy()[np.newaxis,:]*1e6
    FPKM = FPM/length.to_numpy()[:,np.newaxis]*1e3
    return FPKM 

def TCGA_locus_filtering(TCGA_FPKM, Control_FPKM, FPKM_fold_change=2, 
                         top_n_samples=10, filter_pass_threshold=0.5, locus_annot=None):
    TCGA_sorted = pd.DataFrame(np.sort(TCGA_FPKM, axis=1)[:,::-1],
                               index=TCGA_FPKM.index, 
                               columns=TCGA_FPKM.columns)
    TCGA_top_n = TCGA_sorted.iloc[:,:top_n_samples]
    ### Use same samples for control as from top TCGA !!!
    TCGA_sort_idx = np.argsort(TCGA_FPKM, axis=1)[:,::-1]
    Control_sorted = pd.DataFrame(np.take_along_axis(Control_FPKM.values, TCGA_sort_idx, axis=1),
                                  index=Control_FPKM.index, 
                                   columns=Control_FPKM.columns)
    Control_top_n = Control_sorted.iloc[:,:top_n_samples]
    TCGA_filt = TCGA_FPKM[(TCGA_top_n > FPKM_fold_change*Control_top_n).sum(axis=1) >= top_n_samples*filter_pass_threshold]
    # Store filtered out loci !!!
    TCGA_excluded_loci = TCGA_FPKM[~((TCGA_top_n > FPKM_fold_change*Control_top_n).sum(axis=1) >= top_n_samples*filter_pass_threshold)]
    if locus_annot != None:
        TCGA_filt = TCGA_filt[TCGA_filt.index.isin(locus_annot)]
    return TCGA_filt

def main():
    parser = argparse.ArgumentParser(description='Process a featureCounts .txt file.')
    parser.add_argument('--featureCounts', help='Path to the .txt file containing featureCounts RNA-seq read counts')
    parser.add_argument('--TElocal', help='Path to directory containing TElocal RNA-seq cntTables')
    parser.add_argument('--annotation', help='Path to bed file with gene/TE annotations') 
    parser.add_argument('--sample_sheet_path', help='path to the gdc sample sheet for converting file IDs to sample IDs')
    parser.add_argument('--sample_names_path', help='path to .txt file containing list of sample IDs')
    parser.add_argument('--filter', help='Filter loci to remove loci with 5\' upstream expression', action='store_true')
    parser.add_argument('--control_5_prime', help='path to control sequence if using --filter')
    parser.add_argument('--control_3_prime', help='path to control sequence if using --filter') 
    parser.add_argument('--out_dir', required=True, help='Output directory')
    parser.add_argument('--out_prefix', required=True, help='Output name prefix')

    args = parser.parse_args()
    # Store path to either featureCounts or TElocal 
    if args.featureCounts:
        Counts = args.featureCounts
        Counts_Summary = Counts + '.summary'
        method = 'featureCounts'
    elif args.TElocal:
        Counts = args.TElocal
        Counts_Summary=None
        method = 'TElocal'
        annotation = pd.read_csv(args.annotation, sep='\t', header=None, 
                                 names=['chr','start','end','name','length','strand'])
    else:
        print('Error: Must provide either featureCounts and TElocal path')
    
    # load data
    if args.sample_sheet_path:
        [expression_counts, read_depth] = data_loader(method, Counts, Counts_Summary, 
                                                      name_type='gdc_sample_sheet', name_path=args.sample_sheet_path)
    elif args.sample_names_path:
        [expression_counts, read_depth] = data_loader(method, Counts, Counts_Summary, 
                                                      name_type='sample_list', name_path=args.sample_names_path)
    else:
        [expression_counts, read_depth] = data_loader(method, Counts, Counts_Summary)

    # Compute FPKM
    if method == 'featureCounts':
        TCGA_FPKM = FPKM(expression_counts, read_depth)
    elif method == 'TElocal':
        TCGA_FPKM = TElocal_FPKM(expression_counts, annotation)

    # Filter loci 
    ### For now, can only filter on featureCounts data!!!
    if args.filter:
        Control_Counts_5_prime = args.control_5_prime
        Control_Counts_5_prime_Summary = Control_Counts_5_prime + '.summary'
        # Control_Counts_3_prime = args.control_3_prime
        # Control_Counts_3_prime_Summary = Control_Counts_3_prime + '.summary' 
        if args.sample_sheet_path:
            [control_expression_5_prime_counts, control_5_prime_read_depth] = featureCounts_data_loader(Control_Counts_5_prime, Control_Counts_5_prime_Summary, 
                                                                                        gdc_sample_sheet_path=args.sample_sheet_path)
            # [control_expression_3_prime_counts, control_3_prime_read_depth] = featureCounts_data_loader(Control_3_prime_Counts, Control_3_prime_Counts_Summary, 
            #                                                                             gdc_sample_sheet_path=args.sample_sheet_path)
        elif args.sample_names_path:
            [control_expression_5_prime_counts, control_5_prime_read_depth] = featureCounts_data_loader(Control_Counts_5_prime, Control_Counts_5_prime_Summary, 
                                                                                                        sample_names=args.sample_names_path)
            # [control_expression_3_prime_counts, control_3_prime_read_depth] = featureCounts_data_loader(Control_3_prime_Counts, Control_3_prime_Counts_Summary, 
            #                                                                                             sample_names=args.sample_names_path)
        else:
            [control_expression_5_prime_counts, control_5_prime_read_depth] = featureCounts_data_loader(Control_Counts_5_prime, Control_Counts_5_prime_Summary)
            # [control_expression_3_prime_counts, control_3_prime_read_depth] = featureCounts_data_loader(Control_3_prime_Counts, Control_3_prime_Counts_Summary)
        Control_5_prime_FPKM = FPKM(control_expression_5_prime_counts, control_5_prime_read_depth)
        # Control_3_prime_FPKM = FPKM(control_3_prime_expression_counts, control_3_prime_read_depth)

        TCGA_5_prime_FPKM = TCGA_locus_filtering(TCGA_FPKM, Control_5_prime_FPKM)
        TCGA_FPKM = TCGA_5_prime_FPKM
        # TCGA_3_prime_FPKM = TCGA_locus_filtering(TCGA_FPKM, Control_3_prime_FPKM)
        # TCGA_FPKM = TCGA_5_prime_FPKM.loc[TCGA_5_prime_FPKM.index.isin(TCGA_3_prime_FPKM.index)]
    
    if args.filter:
        FPKM_out_path = args.out_dir + args.out_prefix + '_locus_filtered_FPKM.txt'
    else:
        FPKM_out_path = args.out_dir + args.out_prefix + '_FPKM.txt'
    Counts_out_path = args.out_dir + args.out_prefix + '_Counts.txt'
    TCGA_FPKM.to_csv(FPKM_out_path, sep='\t')
    expression_counts.to_csv(Counts_out_path, sep='\t')

if __name__ == "__main__":
    main()