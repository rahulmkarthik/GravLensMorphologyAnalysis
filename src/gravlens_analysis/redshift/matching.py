"""
Redshift matching and manipulation utilities.

This module provides functions for matching catalogs based on redshift and
performing redshift-related calculations.
"""

import numpy as np
import pandas as pd
from astropy.table import Table
import logging
from typing import Optional, Tuple, Union

logger = logging.getLogger(__name__)


def match_by_redshift(
    catalog1,
    catalog2,
    z_col1='photoz',
    z_col2='photoz',
    tolerance=0.05,
    return_indices=False
):
    """
    Match two catalogs based on similar redshifts.
    
    Parameters
    ----------
    catalog1 : pd.DataFrame or Table
        First catalog
    catalog2 : pd.DataFrame or Table
        Second catalog
    z_col1 : str, default='photoz'
        Redshift column in catalog1
    z_col2 : str, default='photoz'
        Redshift column in catalog2
    tolerance : float, default=0.05
        Redshift tolerance for matching
    return_indices : bool, default=False
        If True, return matched indices instead of merged catalog
    
    Returns
    -------
    pd.DataFrame or tuple
        Merged catalog or (indices1, indices2) if return_indices=True
    """
    # Convert to DataFrames if needed
    if isinstance(catalog1, Table):
        df1 = catalog1.to_pandas()
    else:
        df1 = catalog1
    
    if isinstance(catalog2, Table):
        df2 = catalog2.to_pandas()
    else:
        df2 = catalog2
    
    matches_idx1 = []
    matches_idx2 = []
    
    for i, z1 in enumerate(df1[z_col1]):
        if np.isnan(z1):
            continue
        
        # Find matches in catalog2
        z_diff = np.abs(df2[z_col2] - z1)
        match_mask = z_diff <= tolerance
        
        if np.any(match_mask):
            # Get closest match
            match_idx = np.argmin(z_diff[match_mask].values)
            actual_idx = df2[match_mask].index[match_idx]
            
            matches_idx1.append(i)
            matches_idx2.append(actual_idx)
    
    logger.info(f"Found {len(matches_idx1)} redshift matches")
    
    if return_indices:
        return matches_idx1, matches_idx2
    
    # Create merged catalog
    matched_cat1 = df1.iloc[matches_idx1].reset_index(drop=True)
    matched_cat2 = df2.iloc[matches_idx2].reset_index(drop=True)
    
    # Add suffixes to avoid column conflicts
    merged = pd.concat([
        matched_cat1.add_suffix('_1'),
        matched_cat2.add_suffix('_2')
    ], axis=1)
    
    return merged


def calculate_absolute_magnitude(
    catalog,
    apparent_mag_col='MAG',
    redshift_col='photoz',
    output_col='MAGabs',
    H0=70.0,
    Om0=0.3
):
    """
    Calculate absolute magnitudes from apparent magnitudes and redshifts.
    
    Uses simple distance modulus calculation.
    
    Parameters
    ----------
    catalog : pd.DataFrame or Table
        Input catalog
    apparent_mag_col : str, default='MAG'
        Apparent magnitude column
    redshift_col : str, default='photoz'
        Redshift column
    output_col : str, default='MAGabs'
        Output column name for absolute magnitudes
    H0 : float, default=70.0
        Hubble constant in km/s/Mpc
    Om0 : float, default=0.3
        Matter density parameter
    
    Returns
    -------
    pd.DataFrame or Table
        Catalog with added absolute magnitude column
    """
    from astropy.cosmology import FlatLambdaCDM
    
    # Create cosmology
    cosmo = FlatLambdaCDM(H0=H0, Om0=Om0)
    
    # Convert to DataFrame if needed
    if isinstance(catalog, Table):
        df = catalog.to_pandas()
        was_table = True
    else:
        df = catalog.copy()
        was_table = False
    
    # Calculate luminosity distance
    z = df[redshift_col].values
    valid_mask = (~np.isnan(z)) & (z > 0)
    
    abs_mag = np.full(len(df), np.nan)
    
    if np.any(valid_mask):
        d_L = cosmo.luminosity_distance(z[valid_mask]).value  # in Mpc
        dist_mod = 5 * np.log10(d_L * 1e6 / 10)  # distance modulus
        abs_mag[valid_mask] = df[apparent_mag_col].values[valid_mask] - dist_mod
    
    df[output_col] = abs_mag
    
    logger.info(f"Calculated absolute magnitudes for {np.sum(valid_mask)} sources")
    
    if was_table:
        return Table.from_pandas(df)
    return df


def bin_by_redshift(
    catalog,
    z_column='photoz',
    n_bins=5,
    z_min=None,
    z_max=None
):
    """
    Bin catalog by redshift.
    
    Parameters
    ----------
    catalog : pd.DataFrame or Table
        Input catalog
    z_column : str, default='photoz'
        Redshift column
    n_bins : int, default=5
        Number of bins
    z_min : float, optional
        Minimum redshift (uses data min if None)
    z_max : float, optional
        Maximum redshift (uses data max if None)
    
    Returns
    -------
    dict
        Dictionary mapping bin labels to sub-catalogs
    """
    if isinstance(catalog, Table):
        df = catalog.to_pandas()
        was_table = True
    else:
        df = catalog
        was_table = False
    
    # Get redshift range
    z_data = df[z_column].dropna()
    
    if z_min is None:
        z_min = z_data.min()
    if z_max is None:
        z_max = z_data.max()
    
    # Create bins
    bins = np.linspace(z_min, z_max, n_bins + 1)
    df['z_bin'] = pd.cut(df[z_column], bins=bins, include_lowest=True)
    
    # Group by bins
    binned = {}
    for bin_label in df['z_bin'].unique():
        if pd.isna(bin_label):
            continue
        
        bin_data = df[df['z_bin'] == bin_label].drop(columns=['z_bin'])
        
        if was_table:
            binned[str(bin_label)] = Table.from_pandas(bin_data)
        else:
            binned[str(bin_label)] = bin_data
        
        logger.info(f"Bin {bin_label}: {len(bin_data)} sources")
    
    return binned
