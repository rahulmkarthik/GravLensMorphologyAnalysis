"""
Catalog merging and spatial matching utilities.

This module provides functions to merge astronomical catalogs based on spatial
coordinates using tolerance matching with astropy SkyCoord.
"""

import numpy as np
from astropy.table import Table, join
from astropy.coordinates import SkyCoord
from astropy import units as u
from typing import Tuple, Optional, List
import logging

logger = logging.getLogger(__name__)


def merge_catalogs(
    large_catalog: Table,
    small_catalog: Table,
    lc_ra_column: str = 'RA',
    lc_dec_column: str = 'DEC',
    sc_ra_column: str = 'RA',
    sc_dec_column: str = 'DEC',
    max_separation: Optional[u.Quantity] = None
) -> Tuple[Table, np.ndarray, u.Quantity]:
    """
    Merge two catalogs based on spatial coordinate matching.
    
    This function uses SkyCoord matching to find counterparts between catalogs.
    For duplicate matches, it keeps only the closest match.
    
    Parameters
    ----------
    large_catalog : astropy.table.Table
        Larger catalog to match against
    small_catalog : astropy.table.Table
        Smaller catalog to match
    lc_ra_column : str, default='RA'
        RA column name in large_catalog (should have units of degrees)
    lc_dec_column : str, default='DEC'
        DEC column name in large_catalog (should have units of degrees)
    sc_ra_column : str, default='RA'
        RA column name in small_catalog (should have units of degrees)
    sc_dec_column : str, default='DEC'
        DEC column name in small_catalog (should have units of degrees)
    max_separation : astropy.units.Quantity, optional
        Maximum separation for a valid match (e.g., 1*u.arcsec)
        If None, all matches are kept regardless of distance
    
    Returns
    -------
    merged_catalog : astropy.table.Table
        Merged catalog with columns from both input catalogs
    idx : numpy.ndarray
        Indices of matches from large_catalog
    d2d : astropy.units.Quantity
        2D on-sky separations for the matches
        
    Notes
    -----
    - Uses match_to_catalog_sky which finds the nearest neighbor
    - Handles duplicate matches by keeping only the closest one
    - RA and DEC columns should have appropriate units (degrees)
    
    Examples
    --------
    >>> merged, idx, sep = merge_catalogs(
    ...     large_cat, small_cat,
    ...     max_separation=1*u.arcsec
    ... )
    """
    # Create SkyCoord objects for both catalogs
    # Ensure columns have degree units
    if not hasattr(large_catalog[lc_ra_column], 'unit'):
        lc_coords = SkyCoord(
            ra=large_catalog[lc_ra_column] * u.deg,
            dec=large_catalog[lc_dec_column] * u.deg
        )
    else:
        lc_coords = SkyCoord(
            ra=large_catalog[lc_ra_column],
            dec=large_catalog[lc_dec_column]
        )
    
    if not hasattr(small_catalog[sc_ra_column], 'unit'):
        sc_coords = SkyCoord(
            ra=small_catalog[sc_ra_column] * u.deg,
            dec=small_catalog[sc_dec_column] * u.deg
        )
    else:
        sc_coords = SkyCoord(
            ra=small_catalog[sc_ra_column],
            dec=small_catalog[sc_dec_column]
        )
    
    logger.info(f"Matching {len(small_catalog)} sources to {len(large_catalog)} sources")
    
    # Match small catalog to large catalog
    idx, d2d, d3d = sc_coords.match_to_catalog_sky(lc_coords)
    
    # Filter by maximum separation if specified
    if max_separation is not None:
        sep_mask = d2d < max_separation
        n_matches = np.sum(sep_mask)
        logger.info(f"Found {n_matches}/{len(small_catalog)} matches within {max_separation}")
    else:
        sep_mask = np.ones(len(small_catalog), dtype=bool)
        n_matches = len(small_catalog)
    
    # Handle duplicate matches (multiple sources in small_catalog matching same large_catalog source)
    # Keep only the closest match for each large_catalog source
    min_distances = {}
    for i, (lc_idx, distance) in enumerate(zip(idx, d2d)):
        if not sep_mask[i]:
            continue
        if lc_idx not in min_distances:
            min_distances[lc_idx] = (i, distance)
        else:
            # Keep the closer match
            if distance < min_distances[lc_idx][1]:
                min_distances[lc_idx] = (i, distance)
    
    # Create mask for sources to keep (closest matches only)
    keep_mask = np.zeros(len(small_catalog), dtype=bool)
    for sc_idx, _ in min_distances.values():
        keep_mask[sc_idx] = True
    
    n_duplicates = n_matches - np.sum(keep_mask)
    if n_duplicates > 0:
        logger.info(f"Removed {n_duplicates} duplicate matches, keeping closest")
    
    # Get the filtered indices and separations
    filtered_sc = small_catalog[keep_mask]
    filtered_idx = idx[keep_mask]
    filtered_d2d = d2d[keep_mask]
    
    # Get corresponding rows from large catalog
    matched_lc = large_catalog[filtered_idx]
    
    # Merge the catalogs
    # Use table join with custom keys to handle potential column name conflicts
    # First, add temporary index columns
    matched_lc['_merge_idx_lc'] = filtered_idx
    filtered_sc['_merge_idx_sc'] = np.arange(len(filtered_sc))
    
    # Perform the merge (horizontal stack)
    # Note: If columns have same names, astropy will add suffixes automatically
    from astropy.table import hstack
    merged = hstack([matched_lc, filtered_sc], join_type='exact')
    
    # Remove temporary index columns
    merged.remove_columns(['_merge_idx_lc', '_merge_idx_sc'])
    
    logger.info(f"Final merged catalog has {len(merged)} sources")
    
    return merged, filtered_idx, filtered_d2d


def tolerance_match(
    catalog1: Table,
    catalog2: Table,
    tolerance: u.Quantity = 0.5 * u.arcsec,
    ra1: str = 'RA',
    dec1: str = 'DEC',
    ra2: str = 'RA',
    dec2: str = 'DEC',
    join_type: str = 'inner'
) -> Table:
    """
    Perform tolerance-based spatial matching between two catalogs.
    
    This is a convenience wrapper around merge_catalogs with different
    default behavior for the join type.
    
    Parameters
    ----------
    catalog1 : astropy.table.Table
        First catalog
    catalog2 : astropy.table.Table
        Second catalog
    tolerance : astropy.units.Quantity, default=0.5*u.arcsec
        Maximum separation for a valid match
    ra1, dec1 : str
        RA and DEC column names in catalog1
    ra2, dec2 : str
        RA and DEC column names in catalog2
    join_type : str, default='inner'
        Type of join: 'inner' (only matches), 'left' (all from cat1),
        'right' (all from cat2), 'outer' (all from both)
        Note: Currently only 'inner' is implemented
    
    Returns
    -------
    astropy.table.Table
        Matched catalog
    """
    if join_type != 'inner':
        logger.warning(f"join_type='{join_type}' not fully implemented, using 'inner'")
    
    merged, idx, sep = merge_catalogs(
        catalog1, catalog2,
        lc_ra_column=ra1,
        lc_dec_column=dec1,
        sc_ra_column=ra2,
        sc_dec_column=dec2,
        max_separation=tolerance
    )
    
    # Add separation column
    merged['_separation'] = sep
    
    return merged


def validate_merge(
    merged_catalog: Table,
    expected_min_matches: Optional[int] = None,
    check_duplicates: bool = True,
    id_columns: Optional[List[str]] = None
) -> dict:
    """
    Validate the quality of a catalog merge.
    
    Parameters
    ----------
    merged_catalog : astropy.table.Table
        Merged catalog to validate
    expected_min_matches : int, optional
        Minimum expected number of matches
    check_duplicates : bool, default=True
        Check for duplicate IDs
    id_columns : list of str, optional
        ID column names to check for duplicates
        
    Returns
    -------
    dict
        Validation results with keys:
        - 'n_sources': number of sources
        - 'has_duplicates': bool
        - 'duplicate_ids': list of duplicate IDs if found
        - 'passes_validation': overall pass/fail
    """
    results = {
        'n_sources': len(merged_catalog),
        'has_duplicates': False,
        'duplicate_ids': [],
        'passes_validation': True
    }
    
    # Check minimum matches
    if expected_min_matches is not None:
        if len(merged_catalog) < expected_min_matches:
            logger.warning(
                f"Merged catalog has {len(merged_catalog)} sources, "
                f"expected at least {expected_min_matches}"
            )
            results['passes_validation'] = False
    
    # Check for duplicates
    if check_duplicates and id_columns:
        for id_col in id_columns:
            if id_col not in merged_catalog.colnames:
                logger.warning(f"ID column '{id_col}' not found in merged catalog")
                continue
            
            ids = merged_catalog[id_col]
            unique_ids, counts = np.unique(ids, return_counts=True)
            duplicates = unique_ids[counts > 1]
            
            if len(duplicates) > 0:
                results['has_duplicates'] = True
                results['duplicate_ids'].extend(duplicates.tolist())
                logger.warning(
                    f"Found {len(duplicates)} duplicate IDs in column '{id_col}'"
                )
                results['passes_validation'] = False
    
    if results['passes_validation']:
        logger.info("Merge validation passed")
    else:
        logger.warning("Merge validation failed - check results")
    
    return results


def match_by_id(
    catalog1: Table,
    catalog2: Table,
    id1: str = 'ID',
    id2: str = 'ID',
    join_type: str = 'inner'
) -> Table:
    """
    Merge two catalogs by matching ID columns.
    
    This is simpler than spatial matching and should be used when
    catalogs share a common ID system.
    
    Parameters
    ----------
    catalog1 : astropy.table.Table
        First catalog
    catalog2 : astropy.table.Table
        Second catalog
    id1 : str, default='ID'
        ID column name in catalog1
    id2 : str, default='ID'
        ID column name in catalog2  
    join_type : str, default='inner'
        Join type: 'inner', 'left', 'right', or 'outer'
    
    Returns
    -------
    astropy.table.Table
        Merged catalog
    """
    logger.info(
        f"Joining catalogs on {id1}={id2} with join_type='{join_type}'"
    )
    
    # Rename columns if they have the same name to avoid conflicts
    keys = {id1: id2} if id1 != id2 else None
    
    merged = join(
        catalog1, catalog2,
        keys=id1 if id1 == id2 else None,
        keys_left=id1 if keys else None,
        keys_right=id2 if keys else None,
        join_type=join_type
    )
    
    logger.info(f"Merged catalog has {len(merged)} sources")
    
    return merged
