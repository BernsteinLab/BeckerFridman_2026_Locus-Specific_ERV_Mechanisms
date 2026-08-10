import numpy as np
import pandas as pd
import scipy.stats as st
from scipy.stats import rankdata
from statsmodels.stats.multitest import multipletests
import argparse
import os

def sample_matching(tumor_infiltrate, TPM):
    ### Filter samples to match between gene expression and tumor infiltrate datasets
    TPM.columns = TPM.columns.str.split('_').str[0]
    sample_ID_filt = [sample_ID[:-1] for sample_ID in TPM.columns]
    TPM.columns = sample_ID_filt
    # Average duplicate samples
    TPM = TPM.T.groupby(TPM.columns).mean().T
    # Match samples between datasets
    tumor_infiltrate_sample_filt = tumor_infiltrate.loc[tumor_infiltrate.index.isin(TPM.columns)]
    TPM_sample_filt = TPM.loc[:,tumor_infiltrate_sample_filt.index]
    return tumor_infiltrate_sample_filt, TPM_sample_filt

def locus_filtering(TPM):
    # Remove rows with na
    TPM = TPM.loc[TPM.isna().sum(axis=1) == 0]
    # Remove low expression loci
    Exp_threshold = TPM.sum(axis=1).quantile(0.05)
    TPM = TPM.loc[TPM.sum(axis=1) > Exp_threshold]
    # Remove low variance loci
    variance_threshold = TPM.var(axis=1).quantile(0.10)
    TPM_locus_filt = TPM.loc[TPM.var(axis=1) > variance_threshold]
    return TPM_locus_filt

def compute_correlation(immune_scores, expression_data, corr='Pearson'):
    # Convert DataFrames to numpy arrays for efficient computation
    genes_matrix = expression_data.values
    immune_matrix = immune_scores.T.values
    if corr=='Spearman':
        # Rank each column in both matrices
        genes_matrix = np.apply_along_axis(rankdata, 1, genes_matrix)
        immune_matrix = np.apply_along_axis(rankdata, 1, immune_matrix)
    # Center and standardize each variable (gene and immune cell type)
    genes_matrix = (genes_matrix - genes_matrix.mean(axis=1, keepdims=True)) / genes_matrix.std(axis=1, keepdims=True)
    immune_matrix = (immune_matrix - immune_matrix.mean(axis=1, keepdims=True)) / immune_matrix.std(axis=1, keepdims=True)
    
    # Compute the correlation matrix using matrix multiplication
    correlation_matrix = genes_matrix @ immune_matrix.T / genes_matrix.shape[1]
    # Convert to DataFrame
    correlation_matrix_df = pd.DataFrame(correlation_matrix, index=expression_data.index, columns=immune_scores.columns)
    
    # Compute p-values for each correlation coefficient
    n_samples = genes_matrix.shape[1]
    t_stat = correlation_matrix * np.sqrt((n_samples - 2) / (1 - correlation_matrix ** 2))
    p_value_matrix = 2 * (1 - st.t.cdf(np.abs(t_stat), df=n_samples - 2))
    # Convert to DataFrame
    p_value_matrix_df = pd.DataFrame(p_value_matrix, index=expression_data.index, columns=immune_scores.columns)
    return correlation_matrix_df, p_value_matrix_df

def FDR_correction(p_value_df):
    # Flatten matrix to a 1D array of p-values
    p_values = p_value_df.values.flatten()

    # Apply FDR correction (Benjamini-Hochberg)
    adjusted_p_values = multipletests(p_values, method='fdr_bh')[1]

    # Reshape back to original matrix form
    adjusted_p_value_matrix = adjusted_p_values.reshape(p_value_df.shape)
    adjusted_p_value_matrix_df = pd.DataFrame(adjusted_p_value_matrix, index=p_value_df.index, columns=p_value_df.columns)
    return adjusted_p_value_matrix_df

def main():
    parser = argparse.ArgumentParser(description='Locus x Immune Infiltration Correlation Matrix Generation')
    parser.add_argument('--TPM', type=str, required=True, help='Path to the expression (TPM) file')
    parser.add_argument('--Immune_Scores', type=str, required=True, help='Path to the immune scores file')
    parser.add_argument('--method', type=str, default='Pearson', choices=['Pearson', 'Spearman'], help='Correlation method to use')
    parser.add_argument('--out_dir', type=str, required=True, help='Output directory for the correlation matrix')
    parser.add_argument('--out_prefix', type=str, required=True, help='Output file prefix')
    args = parser.parse_args()

    expression_path = args.TPM
    immune_scores_path = args.Immune_Scores
    corr_method = args.method
    output_dir = args.out_dir
    output_prefix = args.out_prefix 

    if not os.path.exists(output_dir):
        os.makedirs(output_dir)
        
    corr_mat_dir = output_dir + '/correlation_matrices'
    pval_dir = output_dir + '/adjusted_pvalue_matrices'
    if not os.path.exists(corr_mat_dir):
        os.makedirs(corr_mat_dir)
    if not os.path.exists(pval_dir):
        os.makedirs(pval_dir)

    # Load expression and immune scores data
    expression_data = pd.read_csv(expression_path, sep='\t', index_col=0)
    immune_scores = pd.read_csv(immune_scores_path, index_col=0)

    # Align samples between expression data and immune scores
    immune_scores_filt, expression_data_filt = sample_matching(immune_scores, expression_data)
    # Filter loci based on expression and variance
    expression_data_filt = locus_filtering(expression_data_filt)
    # Compute correlation matrix and p-values
    corr_matrix, p_value_matrix = compute_correlation(immune_scores_filt, expression_data_filt, corr=corr_method)
    # Apply FDR correction to p-values
    adj_p_value_matrix = FDR_correction(p_value_matrix)
    # Save results
    corr_out_path = corr_mat_dir + '/' + output_prefix + '_correlation_matrix.txt'
    adjpval_out_path = pval_dir + '/' + output_prefix + '_adjusted_pvalue_matrix.txt'
    corr_matrix.to_csv(corr_out_path, sep='\t')
    adj_p_value_matrix.to_csv(adjpval_out_path, sep='\t')
    print(f'{output_prefix} correlation and adjusted p-value matrices saved!')

if __name__ == '__main__':
    main()