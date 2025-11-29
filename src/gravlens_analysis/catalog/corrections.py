"""
Photometric correction utilities for COSMOS2020 catalogs.

This module provides functions to apply various photometric corrections including:
- Milky Way extinction correction
- Aperture-to-total flux conversion
- Photometric offset corrections

These corrections are described in Weaver et al. (2021).
"""

import numpy as np
from astropy.table import Table
from typing import Dict, List, Optional, Tuple
import logging

logger = logging.getLogger(__name__)


def mw_extinction_correction(
    catalog: Table,
    filter_dict: Dict[str, Tuple],
    ebv_column: str = 'EBV_MW',
    flux_column: str = '_FLUX',
    fluxerr_column: str = '_FLUXERR',
    only_filters: Optional[List[str]] = None,
    skip_filters: Optional[List[str]] = None,
    verbose: bool = False,
    inplace: bool = True
) -> Optional[Table]:
    """
    Apply Milky Way extinction correction to photometric data.
    
    This function corrects for foreground extinction from the Milky Way using
    the Schlegel dust maps and filter-specific extinction coefficients.
    
    Parameters
    ----------
    catalog : astropy.table.Table
        COSMOS2020 catalog table
    filter_dict : dict
        Dictionary with filter information (from create_filter_dictionary)
    ebv_column : str, default='EBV_MW'
        Name of column containing E(B-V) from Milky Way
    flux_column : str, default='_FLUX'
        Suffix of flux columns (e.g., '_FLUX', '_MAG')
    fluxerr_column : str, default='_FLUXERR'
        Suffix of flux error columns
    only_filters : list of str, optional
        Process only these filters (filter names as in filter_dict)
    skip_filters : list of str, optional
        Skip these filters
    verbose : bool, default=False
        Print verbose output
    inplace : bool, default=True
        If True, modify catalog in place. If False, return a copy.
    
    Returns
    -------
    astropy.table.Table or None
        Modified catalog if inplace=False, otherwise None
        
    Notes
    -----
    - For flux data: flux_corrected = flux * 10^(0.4 * A_lambda)
    - For mag data: mag_corrected = mag - A_lambda
    - A_lambda = (A_lambda/E(B-V)) * E(B-V)
    """
    # Determine if working with flux or magnitude
    is_flux = 'FLUX' in flux_column
    
    # Work on copy if needed
    if not inplace:
        catalog = catalog.copy()
    
    # Determine which filters to process
    filters_to_process = filter_dict.keys()
    if only_filters:
        filters_to_process = [f for f in only_filters if f in filter_dict]
    
    # Apply correction for each filter
    for filt in filters_to_process:
        if skip_filters and filt in skip_filters:
            if verbose:
                logger.info(f"Skipping filter {filt}")
            continue
        
        col_name = f"{filt}{flux_column}"
        
        if col_name not in catalog.colnames:
            logger.warning(f"Column {col_name} not found, skipping")
            continue
        
        # Get extinction coefficient for this filter
        extinction_coeff = filter_dict[filt][2]  # AlambdaDivEBV
        
        # Calculate A_lambda = (A_lambda/E(B-V)) * E(B-V)
        a_lambda = extinction_coeff * catalog[ebv_column]
        
        if verbose:
            logger.info(f"Applying MW extinction correction to {col_name}, "
                       f"coefficient={extinction_coeff:.3f}")
        
        # Apply correction
        if is_flux:
            # For flux: multiply by 10^(0.4*A_lambda)
            correction_factor = np.power(10.0, 0.4 * a_lambda)
            catalog[col_name] *= correction_factor
            
            # Also correct error bars
            err_col = f"{filt}{fluxerr_column}"
            if err_col in catalog.colnames:
                catalog[err_col] *= correction_factor
        else:
            # For magnitudes: subtract A_lambda
            catalog[col_name] -= a_lambda
    
    if not inplace:
        return catalog


def aperture_to_total_flux(
    catalog: Table,
    filter_dict: Dict[str, Tuple],
    flux_column: str = '_FLUX',
    fluxerr_column: str = '_FLUXERR',
    scale_column: str = '',
    output_column: Optional[str] = None,
    only_filters: Optional[List[str]] = None,
    skip_filters: Optional[List[str]] = None,
    verbose: bool = False,
    inplace: bool = True
) -> Optional[Table]:
    """
    Convert aperture photometry to total (Kron-like) photometry.
    
    This correction is only applicable to aperture photometry from the Classic
    catalog, not to AUTO or Farmer photometry.
    
    Parameters
    ----------
    catalog : astropy.table.Table
        COSMOS2020 catalog table
    filter_dict : dict
        Dictionary with filter information
    flux_column : str, default='_FLUX'
        Suffix of input flux columns
    fluxerr_column : str, default='_FLUXERR'
        Suffix of flux error columns
    scale_column : str
        Name of column containing aperture-to-total correction
        (e.g., 'total_off2' for FLUX_APER2)
    output_column : str, optional
        If provided, save rescaled photometry to new columns with this suffix
        Otherwise, overwrite input columns
    only_filters : list of str, optional
        Process only these filters
    skip_filters : list of str, optional
        Skip these filters
    verbose : bool, default=False
        Print verbose output
    inplace : bool, default=True
        If True, modify catalog in place. If False, return a copy.
    
    Returns
    -------
    astropy.table.Table or None
        Modified catalog if inplace=False, otherwise None
        
    Notes
    -----
    - For flux: flux_total = flux_aper * 10^(-0.4 * offset)
    - For mag: mag_total = mag_aper + offset
    """
    is_flux = 'FLUX' in flux_column
    
    if not inplace:
        catalog = catalog.copy()
    
    filters_to_process = filter_dict.keys()
    if only_filters:
        filters_to_process = [f for f in only_filters if f in filter_dict]
    
    for filt in filters_to_process:
        if skip_filters and filt in skip_filters:
            if verbose:
                logger.info(f"Skipping filter {filt}")
            continue
        
        in_col = f"{filt}{flux_column}"
        
        if in_col not in catalog.colnames:
            continue
        
        if verbose:
            if is_flux:
                logger.info(f"Rescaling {in_col} to total flux")
            else:
                logger.info(f"Rescaling {in_col} to total mag")
        
        # Apply correction
        if is_flux:
            # flux_total = flux_aper * 10^(-0.4*offset)
            rescale_factor = np.power(10.0, -0.4 * catalog[scale_column])
            
            if output_column:
                catalog[f"{filt}{output_column}"] = catalog[in_col] * rescale_factor
                catalog[f"{filt}{output_column}ERR"] = catalog[f"{filt}{fluxerr_column}"] * rescale_factor
            else:
                catalog[in_col] *= rescale_factor
                catalog[f"{filt}{fluxerr_column}"] *= rescale_factor
        else:
            # mag_total = mag_aper + offset
            if output_column:
                catalog[f"{filt}{output_column}"] = catalog[in_col] + catalog[scale_column]
            else:
                catalog[in_col] += catalog[scale_column]
    
    if not inplace:
        return catalog


def photometric_offset_correction(
    catalog: Table,
    filter_dict: Dict[str, Tuple],
    catalog_version: str = 'Farmer',
    fit_version: str = 'lp',
    flux_column: str = '_FLUX',
    only_filters: Optional[List[str]] = None,
    skip_filters: Optional[List[str]] = None,
    verbose: bool = False,
    inplace: bool = True
) -> Optional[Table]:
    """
    Apply photometric offset corrections to account for systematic biases.
    
    These offsets are determined by comparing photometric redshifts with
    spectroscopic redshifts and are version-specific.
    
    Parameters
    ----------
    catalog : astropy.table.Table
        COSMOS2020 catalog table
    filter_dict : dict
        Dictionary with filter information containing offset arrays
    catalog_version : str, default='Farmer'
        Catalog version: 'Farmer' or 'Classic'
    fit_version : str, default='lp'
        SED fitting code: 'lp' (LePhare) or 'ez' (EAZY)
    flux_column : str, default='_FLUX'
        Suffix of flux columns
    only_filters : list of str, optional
        Process only these filters
    skip_filters : list of str, optional
        Skip these filters
    verbose : bool, default=False
        Print verbose output
    inplace : bool, default=True
        If True, modify catalog in place. If False, return a copy.
    
    Returns
    -------
    astropy.table.Table or None
        Modified catalog if inplace=False, otherwise None
        
    Notes
    -----
    Offset versions:
    - version 0: Farmer + LePhare
    - version 1: Farmer + EAZY
    - version 2: Classic + LePhare  
    - version 3: Classic + EAZY
    
    For flux: flux_corrected = flux * 10^(-0.4*offset)
    For mag: mag_corrected = mag + offset
    """
    is_flux = 'FLUX' in flux_column
    
    if not inplace:
        catalog = catalog.copy()
    
    # Determine which offset version to use
    version_mapping = {
        ('Farmer', 'lp'): 0,
        ('Farmer', 'ez'): 1,
        ('Classic', 'lp'): 2,
        ('Classic', 'ez'): 3
    }
    
    version_key = (catalog_version, fit_version)
    if version_key not in version_mapping:
        raise ValueError(f"Invalid catalog/fit version combination: {version_key}")
    
    version_idx = version_mapping[version_key]
    
    filters_to_process = filter_dict.keys()
    if only_filters:
        filters_to_process = [f for f in only_filters if f in filter_dict]
    
    for filt in filters_to_process:
        if skip_filters and filt in skip_filters:
            if verbose:
                logger.info(f"Skipping filter {filt}")
            continue
        
        col_name = f"{filt}{flux_column}"
        
        if col_name not in catalog.colnames:
            continue
        
        # Get offset for this filter and version
        offset = filter_dict[filt][3][version_idx]
        
        if offset == 0.0:
            continue  # No correction needed
        
        if verbose:
            logger.info(f"Applying photometric offset to {col_name}: {offset:.4f}")
        
        # Apply correction
        if is_flux:
            catalog[col_name] *= np.power(10.0, -0.4 * offset)
        else:
            catalog[col_name] += offset
    
    if not inplace:
        return catalog


def apply_all_corrections(
    catalog: Table,
    filter_dict: Dict[str, Tuple],
    catalog_version: str = 'Farmer',
    fit_version: str = 'ez',
    flux_column: str = '_FLUX',
    fluxerr_column: str = '_FLUXERR',
    only_filters: Optional[List[str]] = None,
    apply_mw: bool = True,
    apply_aperture: bool = False,
    aperture_scale_column: Optional[str] = None,
    apply_offset: bool = True,
    verbose: bool = False
) -> Table:
    """
    Apply all photometric corrections in the correct order.
    
    Order of corrections:
    1. Milky Way extinction correction
    2. Aperture-to-total flux conversion (if applicable)
    3. Photometric offset correction
    
    Parameters
    ----------
    catalog : astropy.table.Table
        Input catalog table
    filter_dict : dict
        Filter information dictionary
    catalog_version : str, default='Farmer'
        'Farmer' or 'Classic'
    fit_version : str, default='ez'
        'lp' or 'ez'
    flux_column : str, default='_FLUX'
        Flux column suffix
    fluxerr_column : str, default='_FLUXERR'
        Flux error column suffix
    only_filters : list of str, optional
        Process only these filters
    apply_mw : bool, default=True
        Apply MW extinction correction
    apply_aperture : bool, default=False
        Apply aperture-to-total correction
    aperture_scale_column : str, optional
        Column name for aperture correction (required if apply_aperture=True)
    apply_offset : bool, default=True
        Apply photometric offset correction
    verbose : bool, default=False
        Print verbose output
    
    Returns
    -------
    astropy.table.Table
        Corrected catalog (copy of input)
    """
    corrected_catalog = catalog.copy()
    
    # Define filters to skip for certain corrections
    irac_galex = ['IRAC_CH1', 'IRAC_CH2', 'IRAC_CH3', 'IRAC_CH4', 
                  'GALEX_FUV', 'GALEX_NUV']
    
    # 1. MW extinction correction
    if apply_mw:
        logger.info("Applying Milky Way extinction correction...")
        
        # For Classic aperture photometry, handle IRAC/GALEX separately
        if catalog_version == 'Classic' and flux_column not in ['_FLUX', '_MAG']:
            # Main filters
            mw_extinction_correction(
                corrected_catalog, filter_dict,
                flux_column=flux_column,
                fluxerr_column=fluxerr_column,
                only_filters=only_filters,
                skip_filters=irac_galex,
                verbose=verbose,
                inplace=True
            )
            # IRAC and GALEX with standard columns
            mw_extinction_correction(
                corrected_catalog, filter_dict,
                flux_column='_FLUX',
                fluxerr_column='_FLUXERR',
                only_filters=irac_galex,
                verbose=verbose,
                inplace=True
            )
        else:
            mw_extinction_correction(
                corrected_catalog, filter_dict,
                flux_column=flux_column,
                fluxerr_column=fluxerr_column,
                only_filters=only_filters,
                verbose=verbose,
                inplace=True
            )
    
    # 2. Aperture-to-total correction (only for aperture photometry)
    if apply_aperture:
        if aperture_scale_column is None:
            raise ValueError("aperture_scale_column required when apply_aperture=True")
        
        logger.info("Applying aperture-to-total flux correction...")
        aperture_to_total_flux(
            corrected_catalog, filter_dict,
            flux_column=flux_column,
            fluxerr_column=fluxerr_column,
            scale_column=aperture_scale_column,
            output_column='_FLUX',  # Convert to standard column name
            only_filters=only_filters,
            skip_filters=irac_galex,
            verbose=verbose,
            inplace=True
        )
    
    # 3. Photometric offset correction
    if apply_offset:
        logger.info("Applying photometric offset correction...")
        photometric_offset_correction(
            corrected_catalog, filter_dict,
            catalog_version=catalog_version,
            fit_version=fit_version,
            flux_column=flux_column,
            only_filters=only_filters,
            verbose=verbose,
            inplace=True
        )
    
    return corrected_catalog
