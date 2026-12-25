"""
Sample downselection utilities for creating training/validation sets.

This module provides functions for selecting subsamples of galaxies based on
various criteria for machine learning and analysis tasks.
"""

import numpy as np
import pandas as pd
from astropy.table import Table
import logging
from typing import Optional, Union, List, Dict

logger = logging.getLogger(__name__)


def apply_magnitude_cuts(
    catalog,
    mag_column='MAG',
    mag_min=None,
    mag_max=None
):
    """
    Apply magnitude cuts to select galaxies.
    
    Parameters
    ----------
    catalog : pd.DataFrame or Table
        Input catalog
    mag_column : str, default='MAG'
        Name of magnitude column
    mag_min : float, optional
        Minimum magnitude (brightest)
    mag_max : float, optional
        Maximum magnitude (faintest)
    
    Returns
    -------
    pd.DataFrame or Table
        Filtered catalog
    """
    mask = np.ones(len(catalog), dtype=bool)
    
    if mag_min is not None:
        mask &= catalog[mag_column] >= mag_min
    
    if mag_max is not None:
        mask &= catalog[mag_column] <= mag_max
    
    n_selected = np.sum(mask)
    logger.info(f"Selected {n_selected}/{len(catalog)} sources with magnitude cuts")
    
    if isinstance(catalog, pd.DataFrame):
        return catalog[mask].copy()
    else:
        return catalog[mask]


def apply_redshift_cuts(
    catalog,
    z_column='photoz',
    z_min=None,
    z_max=None
):
    """
    Apply redshift cuts to select galaxies.
    
    Parameters
    ----------
    catalog : pd.DataFrame or Table
        Input catalog
    z_column : str, default='photoz'
        Name of redshift column
    z_min : float, optional
        Minimum redshift
    z_max : float, optional
        Maximum redshift
    
    Returns
    -------
    pd.DataFrame or Table
        Filtered catalog
    """
    mask = np.ones(len(catalog), dtype=bool)
    
    if z_min is not None:
        mask &= catalog[z_column] >= z_min
    
    if z_max is not None:
        mask &= catalog[z_column] <= z_max
    
    n_selected = np.sum(mask)
    logger.info(f"Selected {n_selected}/{len(catalog)} sources with redshift cuts")
    
    if isinstance(catalog, pd.DataFrame):
        return catalog[mask].copy()
    else:
        return catalog[mask]


def select_by_morphology(
    catalog,
    morph_param='AUTOCLASS',
    allowed_classes=None
):
    """
    Select galaxies by morphological classification.
    
    Parameters
    ----------
    catalog : pd.DataFrame or Table
        Input catalog
    morph_param : str, default='AUTOCLASS'
        Name of morphology parameter column
    allowed_classes : list, optional
        List of allowed morphology classes
    
    Returns
    -------
    pd.DataFrame or Table
        Filtered catalog
    """
    if allowed_classes is None:
        return catalog
    
    mask = catalog[morph_param].isin(allowed_classes)
    n_selected = np.sum(mask)
    
    logger.info(
        f"Selected {n_selected}/{len(catalog)} sources with "
        f"morphology classes {allowed_classes}"
    )
    
    if isinstance(catalog, pd.DataFrame):
        return catalog[mask].copy()
    else:
        return catalog[mask]


def random_subsample(
    catalog,
    n_samples=None,
    fraction=None,
    random_state=None
):
    """
    Create a random subsample of galaxies.
    
    Parameters
    ----------
    catalog : pd.DataFrame or Table
        Input catalog
    n_samples : int, optional
        Number of samples to select
    fraction : float, optional
        Fraction of catalog to select (0-1)
    random_state : int, optional
        Random seed for reproducibility
    
    Returns
    -------
    pd.DataFrame or Table
        Subsampled catalog
    """
    if n_samples is None and fraction is None:
        raise ValueError("Must specify either n_samples or fraction")
    
    if fraction is not None:
        n_samples = int(len(catalog) * fraction)
    
    n_samples = min(n_samples, len(catalog))
    
    rng = np.random.RandomState(random_state)
    indices = rng.choice(len(catalog), size=n_samples, replace=False)
    
    logger.info(f"Selected random subsample of {n_samples}/{len(catalog)} sources")
    
    if isinstance(catalog, pd.DataFrame):
        return catalog.iloc[indices].copy()
    else:
        return catalog[indices]


def stratified_sample(
    catalog,
    strat_column,
    n_per_bin=None,
    bins=None,
    random_state=None
):
    """
    Create a stratified sample ensuring representation across bins.
    
    Parameters
    ----------
    catalog : pd.DataFrame or Table
        Input catalog
    strat_column : str
        Column name to stratify on
    n_per_bin : int, optional
        Number of samples per bin
    bins : array-like, optional
        Bin edges for stratification
    random_state : int, optional
        Random seed
    
    Returns
    -------
    pd.DataFrame or Table
        Stratified sample
    """
    if isinstance(catalog, Table):
        df = catalog.to_pandas()
        was_table = True
    else:
        df = catalog
        was_table = False
    
    # Create bins
    if bins is None:
        # Use quartiles by default
        bins = df[strat_column].quantile([0, 0.25, 0.5, 0.75, 1.0]).values
    
    df['_bin'] = pd.cut(df[strat_column], bins=bins, include_lowest=True)
    
    # Sample from each bin
    sampled = []
    for bin_val in df['_bin'].unique():
        if pd.isna(bin_val):
            continue
        
        bin_data = df[df['_bin'] == bin_val]
        
        if n_per_bin is None:
            n_select = len(bin_data)
        else:
            n_select = min(n_per_bin, len(bin_data))
        
        if n_select > 0:
            sampled.append(bin_data.sample(n=n_select, random_state=random_state))
    
    result = pd.concat(sampled, ignore_index=True).drop(columns=['_bin'])
    
    logger.info(f"Created stratified sample with {len(result)} sources")
    
    if was_table:
        return Table.from_pandas(result)
    return result


def apply_quality_cuts(
    catalog,
    quality_params=None
):
    """
    Apply multiple quality cuts to catalog.
    
    Parameters
    ----------
    catalog : pd.DataFrame or Table
        Input catalog
    quality_params : dict, optional
        Dictionary mapping column names to (min, max) tuples
        Example: {'RPETRO': (10, 200), 'GINI': (0, 1)}
    
    Returns
    -------
    pd.DataFrame or Table
        Filtered catalog
    """
    if quality_params is None:
        return catalog
    
    mask = np.ones(len(catalog), dtype=bool)
    
    for col, (min_val, max_val) in quality_params.items():
        if col not in catalog.columns:
            logger.warning(f"Column {col} not found, skipping")
            continue
        
        if min_val is not None:
            mask &= catalog[col] >= min_val
        
        if max_val is not None:
            mask &= catalog[col] <= max_val
    
    n_selected = np.sum(mask)
    logger.info(f"Selected {n_selected}/{len(catalog)} sources with quality cuts")
    
    if isinstance(catalog, pd.DataFrame):
        return catalog[mask].copy()
    else:
        return catalog[mask]

# Alias for backward compatibility and notebook usage
quality_cuts = apply_quality_cuts


def split_train_val(
    catalog,
    val_fraction=0.2,
    random_state=None
):
    """
    Split catalog into training and validation sets.
    
    Parameters
    ----------
    catalog : pd.DataFrame or Table
        Input catalog
    val_fraction : float, default=0.2
        Fraction of data to use for validation
    random_state : int, optional
        Random seed
        
    Returns
    -------
    tuple
        (train_catalog, val_catalog)
    """
    n_total = len(catalog)
    n_val = int(n_total * val_fraction)
    
    rng = np.random.RandomState(random_state)
    indices = rng.permutation(n_total)
    
    val_indices = indices[:n_val]
    train_indices = indices[n_val:]
    
    if isinstance(catalog, pd.DataFrame):
        return catalog.iloc[train_indices].copy(), catalog.iloc[val_indices].copy()
    else:
        return catalog[train_indices], catalog[val_indices]
