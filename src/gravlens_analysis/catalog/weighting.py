import numpy as np
import pandas as pd

def compute_weights(parameter, range_val, df_cut, df_uncut):
    """
    Computes weights for a given parameter based on the ratio of distributions in uncut vs cut catalogs.

    Args:
        parameter (str): The parameter name to compute weights for.
        range_val (tuple): The range (min, max) for the histogram.
        df_cut (pd.DataFrame): The dataframe with cuts (down-selected).
        df_uncut (pd.DataFrame): The original dataframe (uncut).

    Returns:
        pd.DataFrame: A dataframe containing 'IDENT', parameter, and calculated weights.
    """
    # Ensure inputs are pandas DataFrames
    if not isinstance(df_cut, pd.DataFrame):
        df_cut = df_cut.to_pandas()
    if not isinstance(df_uncut, pd.DataFrame):
        df_uncut = df_uncut.to_pandas()

    # Compute histograms
    hist_cut, bin_edges = np.histogram(df_cut[parameter], bins=100, range=range_val, density=True)
    hist_uncut, _ = np.histogram(df_uncut[parameter], bins=bin_edges)

    # Compute weights
    weights = np.zeros_like(hist_cut)
    mask = hist_cut > 0
    weights[mask] = hist_uncut[mask] / hist_cut[mask]
    weights_norm = weights / np.sum(weights)

    # Determine which bin each galaxy belongs to
    bins = np.digitize(df_cut[parameter], bin_edges)

    # Initialize the weights column
    df_cut[f'{parameter}_weights'] = 0.0

    # Assign the weights to the galaxies
    for i in range(len(bin_edges) - 1):
        # Select the galaxies in the current bin
        bin_indices = bins == i + 1

        # Assign the weight to the galaxies in the current bin
        if bin_indices.any():
            df_cut.loc[bin_indices, f'{parameter}_weights'] = weights_norm[i]

    # Return the relevant columns
    return df_cut[['IDENT', parameter, f'{parameter}_weights']].copy()

def compute_weights_capped(parameter, range_val, df_cut, df_uncut, percentile=95):
    """
    Computes capped weights for a given parameter. Weights are capped at the specified percentile.

    Args:
        parameter (str): The parameter name.
        range_val (tuple): The range (min, max) for the histogram.
        df_cut (pd.DataFrame): The dataframe with cuts.
        df_uncut (pd.DataFrame): The original dataframe.
        percentile (float): The percentile to cap weights at. Defaults to 95.

    Returns:
        pd.DataFrame: A dataframe containing 'IDENT', parameter, and calculated weights.
    """
    # Ensure inputs are pandas DataFrames
    if not isinstance(df_cut, pd.DataFrame):
        df_cut = df_cut.to_pandas()
    if not isinstance(df_uncut, pd.DataFrame):
        df_uncut = df_uncut.to_pandas()

    # Compute histograms
    hist_cut, bin_edges = np.histogram(df_cut[parameter], bins=100, range=range_val, density=True)
    hist_uncut, _ = np.histogram(df_uncut[parameter], bins=bin_edges)

    # Compute weights
    weights = np.zeros_like(hist_cut)
    mask = hist_cut > 0
    weights[mask] = hist_uncut[mask] / hist_cut[mask]
    
    # Calculate the percentile of the weights
    cap_value = np.percentile(weights, percentile)

    # Cap the weights
    weights_capped = np.minimum(weights, cap_value)

    # Normalize the weights
    weights_norm = weights_capped / np.sum(weights_capped)

    # Determine which bin each galaxy belongs to
    bins = np.digitize(df_cut[parameter], bin_edges)

    # Initialize the weights column
    df_cut[f'{parameter}_weights'] = 0.0

    # Assign the weights to the galaxies
    for i in range(len(bin_edges) - 1):
        # Select the galaxies in the current bin
        bin_indices = bins == i + 1

        # Assign the weight to the galaxies in the current bin
        if bin_indices.any():
            df_cut.loc[bin_indices, f'{parameter}_weights'] = weights_norm[i]

    # Return the relevant columns
    return df_cut[['IDENT', parameter, f'{parameter}_weights']].copy()

def merge_weight_dataframes(weight_dfs, on='IDENT', how='outer'):
    """
    Merges a list of weight dataframes.

    Args:
        weight_dfs (list): List of pandas DataFrames to merge.
        on (str): Column to merge on. Defaults to 'IDENT'.
        how (str): Merge type. Defaults to 'outer'.

    Returns:
        pd.DataFrame: The merged dataframe.
    """
    if not weight_dfs:
        return pd.DataFrame()
    
    merged_df = weight_dfs[0]
    for df in weight_dfs[1:]:
        merged_df = merged_df.merge(df, on=on, how=how)
    
    return merged_df
