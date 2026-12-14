"""
Utility functions for preprocessing datasets and ensuring data quality.
"""

import pyreadr
import numpy as np

def load_data(data_dir="data/"):
    """Parse .rda files and load into dataframes."""

    # T2D16S_mtx.rda
    parsed_mtx = pyreadr.read_r("../data/T2D16S_mtx.rda")
    mtx_df = parsed_mtx['T2D16S_mtx']

    # transpose so that file ids are rows and columns are Greengene ids (unique identifiers for 16S rRNA genes)
    mtx_df = mtx_df.T

    # T2D16S_mtx.rda
    parsed_samp = pyreadr.read_r("../data/T2D16S_samp.rda")
    samp_df = parsed_samp['T2D16S_samp']

    # T2D16S_tax.rda
    parsed_tax = pyreadr.read_r("../data/T2D16S_tax.rda")
    tax_df = parsed_tax['T2D16S_tax']

    return mtx_df, samp_df, tax_df

def format_taxonomy(tax_df):
    """Remove brackets and format null fields with Unclassified label."""

    # update NaN or null values in tax_df with Unclassified XG
    # where X is lowest known rank for microbe and G is the Greengene id 
    tax_df_formatted = tax_df.copy()

    # back fill ranks in reverse order (Species, Genus, ... , Kingdom)
    ranks_asc = list(tax_df_formatted.columns)
    ranks_asc.reverse()

    # create lowest known rank column with new labels (ex. Unclassified_Firmicutes_198059)
    tax_df_formatted['Lowest Known Rank'] = tax_df_formatted[ranks_asc].bfill(axis=1)['Species']
    tax_df_formatted['Lowest Known Rank'] = "Unclassified_" + tax_df_formatted['Lowest Known Rank'] + "_" + tax_df_formatted.index

    # fill NaN or null values using new labels
    for rank in ranks_asc:
        tax_df_formatted[rank] = tax_df_formatted[rank].fillna(tax_df_formatted['Lowest Known Rank'])

    # drop lowest known rank column
    tax_df_formatted = tax_df_formatted.drop(columns=['Lowest Known Rank'])

    # verify no NaN or null values
    assert(not tax_df_formatted.isnull().any().any())

    return tax_df_formatted

def clean_samples(samp_df, mtx_df):
    """Drop unknown genders, duplicate sample IDs, unnecessary columns, and sync mtx_df indices."""
    mtx_df_cleaned = mtx_df.copy()
    samp_df_cleaned = samp_df.copy()

    # drop duplicate sample id values likely due to sequencing same sample multiple times (keep only 1 sample id)
    samp_df_cleaned = samp_df_cleaned.drop_duplicates(['sample_id'], keep='first')

    # update mtx_df
    updated_indices = samp_df_cleaned.index
    mtx_df_cleaned = mtx_df_cleaned.loc[updated_indices]

    # check for none in sample or subject ids
    assert(samp_df_cleaned['sample_id'].isnull().any() == np.False_)
    assert(samp_df_cleaned['subject_id'].isnull().any() == np.False_)

    # feature selection (justification for removing visit number)
    samp_df_cleaned = samp_df_cleaned[['sample_id', 'subject_id', 'subject_gender', 'subject_race', 'sample_body_site']]

    return samp_df_cleaned, mtx_df_cleaned

def filter_by_body_site(samp_df, mtx_df, site="feces"):
    """Filter samples by body site: nasal cavity or feces."""
    mtx_df_filtered= mtx_df.copy()
    samp_df_filtered = samp_df.copy()
    keep = samp_df_filtered[samp_df_filtered['sample_body_site'] == site].index
    return samp_df_filtered.loc[keep], mtx_df_filtered.loc[keep]