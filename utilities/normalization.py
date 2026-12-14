"""
Utility functions for normalizing abundance matrix.
"""
import numpy as np
import pandas as pd

def filter_rare_taxa(mtx_df, min_prevalence=0.05):
    """Remove taxa present in less than given minimum prevalance fraction of samples."""

    mtx_df_filterd = mtx_df.copy()

    # filter out rare taxa to reduce dimensionality and remove noise
    total_samples = mtx_df_filterd.shape[0]
    taxon_counts = (mtx_df_filterd > 0).sum(axis=0)
    percentages = taxon_counts / total_samples

    filtered_taxa = percentages[percentages >= min_prevalence].index
    filtered_mtx_df = mtx_df_filterd[filtered_taxa]

    return filtered_mtx_df

def rclr_normalize(filtered_mtx_df):
    """Apply robust centered log-ration normalization to handle compositionality and uneven sequencing depths. 
    Essentially calculating log of ratio of a taxon's count compared to sample's average taxon.
    This allows comparison across samples with different sequencing depths since each taxon is viewed relative to its own sample's baseline rather than as raw counts.
    """

    mtx_df_filtered_copy = filtered_mtx_df.copy()

    # geometric mean is product of elements raised to power of 1/n
    # log geometric mean is sum of elements divided by n or average
    matrix = mtx_df_filtered_copy.to_numpy()

    # take log of nonzero values and ignore zeroes
    log_matrix = np.zeros_like(matrix)
    np.log(matrix, out=log_matrix, where=(matrix > 0))

    # counts of nonzero entries by rows
    num_nonzero_values = (matrix > 0).sum(axis=1)

    # sum of log entries by rows
    sum_logs = log_matrix.sum(axis=1)

    # calculate mean of logs by sample rows and convert to 2d matrix
    geo_means = np.true_divide(sum_logs, num_nonzero_values)[:, np.newaxis]

    # transformation calculates ln(x/g(x)) or ln(x) - ln(g(x))
    rclr_matrix = np.where(matrix > 0, log_matrix - geo_means, 0)

    # convert back to dataframe
    rclr_df = pd.DataFrame(rclr_matrix, index=mtx_df_filtered_copy.index, columns = mtx_df_filtered_copy.columns)

    return rclr_matrix, rclr_df