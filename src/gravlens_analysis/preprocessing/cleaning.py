"""
Data cleaning utilities.
"""

import numpy as np
import pandas as pd
from astropy.table import Table
import logging

logger = logging.getLogger(__name__)

def remove_nans(table):
    """
    Remove columns containing NaN values from an astropy Table.
    
    Parameters
    ----------
    table : astropy.table.Table
        Input table
        
    Returns
    -------
    astropy.table.Table
        Table with NaN-containing float columns removed
    """
    if isinstance(table, pd.DataFrame):
        return table.dropna(axis=1)
        
    has_nan = np.zeros(len(table.columns), dtype=bool)
    for i, col in enumerate(table.columns):
        if table[col].info.dtype.kind == 'f':
            has_nan[i] = np.any(np.isnan(table[col]))
            
    # Get names of columns to keep
    keep_cols = [col for i, col in enumerate(table.colnames) if not has_nan[i]]
    
    n_removed = len(table.colnames) - len(keep_cols)
    if n_removed > 0:
        logger.info(f"Removed {n_removed} columns containing NaNs")
        
    return table[keep_cols]
