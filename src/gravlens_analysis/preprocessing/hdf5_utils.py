"""
HDF5 file utilities for working with galaxy catalogs and images.

This module provides functions for reading and writing HDF5 files containing
galaxy catalogs and image data.
"""

import h5py
import pandas as pd
import numpy as np
from astropy.table import Table
import logging
from typing import Dict, List, Optional, Tuple

logger = logging.getLogger(__name__)


def list_hdf5_contents(hdf5_file):
    """
    List all groups and datasets in an HDF5 file.
    
    Parameters
    ----------
    hdf5_file : str
        Path to HDF5 file
    
    Returns
    -------
    dict
        Dictionary with 'groups' and 'datasets' lists
    """
    groups = []
    datasets = []
    
    def collect_items(name, obj):
        if isinstance(obj, h5py.Group):
            groups.append(name)
        elif isinstance(obj, h5py.Dataset):
            datasets.append(name)
    
    try:
        with h5py.File(hdf5_file, 'r') as f:
            f.visititems(collect_items)
        
        logger.info(f"Found {len(groups)} groups and {len(datasets)} datasets")
        return {'groups': groups, 'datasets': datasets}
    
    except Exception as e:
        logger.error(f"Error reading HDF5 file {hdf5_file}: {e}")
        return {'groups': [], 'datasets': []}


def read_catalog_from_hdf5(hdf5_file, key='catalog'):
    """
    Read a catalog from an HDF5 file.
    
    Parameters
    ----------
    hdf5_file : str
        Path to HDF5 file
    key : str, default='catalog'
        Key/group name in HDF5 file
    
    Returns
    -------
    pd.DataFrame
        Catalog as pandas DataFrame
    """
    try:
        df = pd.read_hdf(hdf5_file, key=key)
        logger.info(f"Read catalog with {len(df)} rows from {hdf5_file}")
        return df
    except Exception as e:
        logger.error(f"Error reading catalog from {hdf5_file}: {e}")
        raise

# Alias for backward compatibility
load_from_hdf5 = read_catalog_from_hdf5


def write_catalog_to_hdf5(catalog, hdf5_file, key='catalog', mode='w'):
    """
    Write a catalog to an HDF5 file.
    
    Parameters
    ----------
    catalog : pd.DataFrame or astropy.table.Table
        Catalog to write
    hdf5_file : str
        Output HDF5 file path
    key : str, default='catalog'
        Key/group name in HDF5 file
    mode : str, default='w'
        File mode ('w' for write, 'a' for append)
    """
    # Convert to DataFrame if needed
    if isinstance(catalog, Table):
        df = catalog.to_pandas()
    else:
        df = catalog
    
    try:
        # Convert object columns (potentially containing bytes) to strings
        for column in df.select_dtypes(include=[object]):
            df[column] = df[column].apply(
                lambda x: x.decode('utf-8') if isinstance(x, bytes) else x
            )
        
        df.to_hdf(hdf5_file, key=key, mode=mode, format='table')
        logger.info(f"Wrote catalog with {len(df)} rows to {hdf5_file}")
    
    except Exception as e:
        logger.error(f"Error writing catalog to {hdf5_file}: {e}")
        raise


def read_images_from_hdf5(
    hdf5_file, 
    image_group='galaxy_images',
    n_images=None,
    start_idx=0
):
    """
    Read galaxy images from an HDF5 file.
    
    Parameters
    ----------
    hdf5_file : str
        Path to HDF5 file
    image_group : str, default='galaxy_images'
        Group name containing images
    n_images : int, optional
        Number of images to read (None = all)
    start_idx : int, default=0
        Starting index for reading images
    
    Returns
    -------
    list
        List of numpy arrays containing images
    """
    images = []
    
    try:
        with h5py.File(hdf5_file, 'r') as f:
            if image_group not in f:
                logger.error(f"Group {image_group} not found in {hdf5_file}")
                return images
            
            group = f[image_group]
            keys = sorted(group.keys())
            
            if n_images is None:
                n_images = len(keys) - start_idx
            
            end_idx = min(start_idx + n_images, len(keys))
            
            for i in range(start_idx, end_idx):
                key = keys[i]
                images.append(np.array(group[key]))
            
            logger.info(f"Read {len(images)} images from {hdf5_file}")
    
    except Exception as e:
        logger.error(f"Error reading images from {hdf5_file}: {e}")
        raise
    
    return images


def write_images_to_hdf5(
    images,
    hdf5_file,
    image_group='galaxy_images',
    mode='w'
):
    """
    Write galaxy images to an HDF5 file.
    
    Parameters
    ----------
    images : list or dict
        List or dict of numpy arrays containing images
    hdf5_file : str
        Output HDF5 file path
    image_group : str, default='galaxy_images'
        Group name for storing images
    mode : str, default='w'
        File mode ('w' for write, 'a' for append)
    """
    try:
        with h5py.File(hdf5_file, mode) as f:
            if image_group in f:
                del f[image_group]
            
            group = f.create_group(image_group)
            
            if isinstance(images, dict):
                for key, img in images.items():
                    group.create_dataset(str(key), data=img)
            else:
                for i, img in enumerate(images):
                    group.create_dataset(f'galaxy_image_{i}', data=img)
            
            logger.info(f"Wrote {len(images)} images to {hdf5_file}")
    
    except Exception as e:
        logger.error(f"Error writing images to {hdf5_file}: {e}")
        raise


def create_combined_hdf5(
    catalog,
    images_dict,
    output_file,
    catalog_key='catalog',
    image_groups=None
):
    """
    Create an HDF5 file containing both catalog and images.
    
    Parameters
    ----------
    catalog : pd.DataFrame or Table
        Catalog data
    images_dict : dict
        Dictionary mapping group names to image lists/dicts
    output_file : str
        Output HDF5 file path
    catalog_key : str, default='catalog'
        Key for catalog data
    image_groups : list, optional
        List of image group names (uses images_dict keys if None)
    """
    # Write catalog
    write_catalog_to_hdf5(catalog, output_file, key=catalog_key, mode='w')
    
    # Write image groups
    if image_groups is None:
        image_groups = images_dict.keys()
    
    for group_name in image_groups:
        if group_name in images_dict:
            write_images_to_hdf5(
                images_dict[group_name],
                output_file,
                image_group=group_name,
                mode='a'
            )
    
    logger.info(f"Created combined HDF5 file: {output_file}")

# Alias for backward compatibility
convert_to_hdf5 = create_combined_hdf5
