"""
Catalog reading and preprocessing utilities for COSMOS2020 data.

This module provides functions to read COSMOS2020 catalogs (Farmer and Classic versions),
apply quality flags, and create filter dictionaries for photometric processing.
"""

import numpy as np
from astropy.table import QTable, Table
from astropy.io import fits
import logging
from typing import Dict, List, Tuple, Optional

logger = logging.getLogger(__name__)


def create_filter_dictionary() -> Dict[str, Tuple]:
    """
    Create a dictionary containing filter information for COSMOS2020 catalog.
    
    Returns
    -------
    dict
        Dictionary with filter names as keys containing:
        - wavelength (Angstroms)
        - FWHM (Angstroms)
        - MW extinction coefficient (AlambdaDivEBV)
        - photometric offsets for [Farmer+LeP, Classic+LeP, Farmer+EAZY, Classic+EAZY]
    
    References
    ----------
    Filter info from Table 1 and photometric offsets from Table 3 in Weaver et al. (2021)
    """
    filt_name = ['GALEX_FUV', 'GALEX_NUV','CFHT_u','CFHT_ustar','HSC_g', 'HSC_r', 'HSC_i', 
                 'HSC_z', 'HSC_y', 'UVISTA_Y', 'UVISTA_J', 'UVISTA_H', 'UVISTA_Ks', 
                 'SC_IB427', 'SC_IB464', 'SC_IA484', 'SC_IB505', 'SC_IA527', 'SC_IB574', 
                 'SC_IA624', 'SC_IA679', 'SC_IB709', 'SC_IA738', 'SC_IA767', 'SC_IB827', 
                 'SC_NB711', 'SC_NB816', 'UVISTA_NB118', 'SC_B', 'SC_gp', 'SC_V', 'SC_rp', 
                 'SC_ip','SC_zp', 'SC_zpp', 'IRAC_CH1', 'IRAC_CH2', 'IRAC_CH3','IRAC_CH4']
    
    filt_lambda = [0.1526,0.2307,0.3709,0.3858,0.4847,0.6219,0.7699,0.8894,0.9761,1.0216,
                   1.2525,1.6466,2.1557,0.4266,0.4635,0.4851,0.5064,0.5261,0.5766,0.6232,
                   0.6780,0.7073,0.7361,0.7694,0.8243,0.7121,0.8150,1.1909,0.4488,0.4804,
                   0.5487,0.6305,0.7693,0.8978,0.9063,3.5686,4.5067,5.7788,7.9958]
    
    filt_fwhm = [0.0224,0.07909,0.05181,0.05976,0.1383,0.1547,0.1471,0.0766,0.0786,0.0923,
                 0.1718,0.2905,0.3074,0.02073,0.02182,0.02292,0.0231,0.02429,0.02729,
                 0.03004,0.03363,0.03163,0.03235,0.03648,0.0343,0.0072,0.01198,0.01122,
                 0.0892,0.1265,0.0954,0.1376,0.1497,0.0847,0.1335,0.7443,1.0119,1.4082,2.8796]
    
    AlambdaDivEBV = [8.31,8.742,4.807,4.674,3.69,2.715,2.0,1.515,1.298,1.213,0.874,0.565,
                     0.365,4.261,3.844,3.622,3.425,3.265,2.938,2.694,2.431,2.29,2.151,1.997,
                     1.748,2.268,1.787,0.946,4.041,3.738,3.128,2.673,2.003,1.436,1.466,
                     0.163,0.112,0.075,0.045]
    
    # Photometric offsets for different catalog and SED fitting versions
    zpoff1 = [0.000,-0.352,-0.077,-0.023,0.073,0.101,0.038,0.036,0.086,0.054,0.017,-0.045,
              0.000,-0.104,-0.044,-0.021,-0.018,- 0.045,-0.084,0.005,0.166,-0.023,-0.034,
              -0.032,-0.069,-0.010,-0.064,0.000,0.000,0.000,0.000,0.000,0.000,0.000,0.000,
              -0.212,-0.219,0.000,0.000]  # Farmer+LePhare
    
    zpoff2 = [0.000,-0.029,-0.006,0.053,0.128,0.127,0.094,0.084,0.100,0.049,0.025,-0.044,
              0.000,-0.013,-0.008,0.022,0.025,0.033,-0.032,0.031,0.208,-0.009,0.003,-0.015,
              -0.001,0.023,-0.021,-0.017,-0.075,0.000,0.123,0.035,0.051,0.000,0.095,-0.087,
              -0.111,0.000,0.000]  # Classic+LePhare
    
    zpoff3 = [0.000,0.000,-0.196,-0.054,0.006,0.090,0.043,0.071,0.118,0.078,0.047,-0.034,
              0.000,-0.199,-0.129,-0.084,-0.073,-0.087,-0.124,0.004,0.154,-0.022,-0.030,
              -0.013,-0.057,0.000,0.000,0.000,0.000,0.000,0.000,0.000,0.000,0.000,0.000,
              -0.102,-0.044,0.000,0.000]  # Farmer+EAZY
    
    zpoff4 = [0.000,0.000,0.000,-0.021,0.055,0.124,0.121,0.121,0.145,0.085,0.057,-0.036,
              0.000,-0.133,-0.098,-0.046,-0.037,-0.038,-0.062,0.038,0.214,0.024,0.022,0.01,
              0.022,0.000,0.000,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.00,0.021,0.025,0.000,
              0.000]  # Classic+EAZY
    
    # Convert wavelengths from microns to Angstroms
    filt_dict = {
        filt_name[i]: (
            filt_lambda[i] * 1e4,  # wavelength in Angstroms
            filt_fwhm[i] * 1e4,     # FWHM in Angstroms
            AlambdaDivEBV[i],       # MW extinction coefficient
            [zpoff1[i], zpoff2[i], zpoff3[i], zpoff4[i]]  # photometric offsets
        )
        for i in range(len(filt_name))
    }
    
    return filt_dict


def read_cosmos_farmer(
    catalog_path: str,
    apply_flags: bool = True,
    flag_type: str = 'COMBINED'
) -> QTable:
    """
    Read COSMOS2020 Farmer catalog from FITS file.
    
    Parameters
    ----------
    catalog_path : str
        Path to the COSMOS2020 Farmer FITS file
    apply_flags : bool, default=True
        Whether to apply quality flags
    flag_type : str, default='COMBINED'
        Type of flag to apply: 'HSC', 'SUPCAM', 'UVISTA', 'UDEEP', or 'COMBINED'
    
    Returns
    -------
    astropy.table.QTable
        Catalog table with photometric data
        
    Notes
    -----
    The Farmer catalog includes sources with total (Kron-like) photometry
    """
    logger.info(f"Reading COSMOS2020 Farmer catalog from {catalog_path}")
    
    cat = QTable.read(catalog_path, format='fits', hdu=1)
    logger.info(f"Parent sample includes {len(cat)} sources")
    
    if apply_flags:
        flag_column = f'FLAG_{flag_type}'
        if flag_column in cat.colnames:
            cat = cat[cat[flag_column] == 0]
            logger.info(f"Restricted to {len(cat)} sources using {flag_column}")
        else:
            logger.warning(f"Flag column {flag_column} not found in catalog")
    
    return cat


def read_cosmos_classic(
    catalog_path: str,
    apply_flags: bool = True,
    flag_type: str = 'COMBINED'
) -> Table:
    """
    Read COSMOS2020 Classic catalog from FITS file.
    
    Parameters
    ----------
    catalog_path : str
        Path to the COSMOS2020 Classic FITS file
    apply_flags : bool, default=True
        Whether to apply quality flags
    flag_type : str, default='COMBINED'
        Type of flag to apply: 'HSC', 'SUPCAM', 'UVISTA', 'UDEEP', or 'COMBINED'
    
    Returns
    -------
    astropy.table.Table
        Catalog table with photometric data
        
    Notes
    -----
    The Classic catalog uses aperture photometry
    """
    logger.info(f"Reading COSMOS2020 Classic catalog from {catalog_path}")
    
    cat = Table.read(catalog_path, format='fits', hdu=1)
    logger.info(f"Parent sample includes {len(cat)} sources")
    
    if apply_flags:
        flag_column = f'FLAG_{flag_type}'
        if flag_column in cat.colnames:
            cat = cat[cat[flag_column] == 0]
            logger.info(f"Restricted to {len(cat)} sources using {flag_column}")
        else:
            logger.warning(f"Flag column {flag_column} not found in catalog")
    
    return cat


def apply_quality_flags(
    catalog: Table,
    flag_type: str = 'COMBINED',
    flag_value: int = 0
) -> Table:
    """
    Apply quality flags to a COSMOS2020 catalog.
    
    Parameters
    ----------
    catalog : astropy.table.Table
        Input catalog
    flag_type : str, default='COMBINED'
        Type of flag: 'HSC', 'SUPCAM', 'UVISTA', 'UDEEP', or 'COMBINED'
    flag_value : int, default=0
        Flag value to keep (0 = good quality)
    
    Returns
    -------
    astropy.table.Table
        Filtered catalog with only flagged sources
    """
    flag_column = f'FLAG_{flag_type}'
    
    if flag_column not in catalog.colnames:
        logger.warning(f"Flag column {flag_column} not found. Returning unfiltered catalog.")
        return catalog
    
    n_before = len(catalog)
    filtered_cat = catalog[catalog[flag_column] == flag_value]
    n_after = len(filtered_cat)
    
    logger.info(f"Applied {flag_column}=={flag_value}: {n_before} → {n_after} sources")
    
    return filtered_cat


def remove_nan_rows(table: Table) -> Table:
    """
    Remove rows containing NaN values in float columns from a table.
    
    Parameters
    ----------
    table : astropy.table.Table
        Input table
    
    Returns
    -------
    astropy.table.Table
        Table with NaN rows removed
    """
    has_nan = np.zeros(len(table), dtype=bool)
    
    for col in table.columns.values():
        if col.info.dtype.kind == 'f':  # Float columns only
            has_nan |= np.isnan(col)
    
    table_no_nan = table[~has_nan]
    
    n_removed = np.sum(has_nan)
    if n_removed > 0:
        logger.info(f"Removed {n_removed} rows containing NaN values")
    
    return table_no_nan
