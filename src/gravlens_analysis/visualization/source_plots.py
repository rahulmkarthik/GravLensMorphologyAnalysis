"""
Visualization utilities for galaxy morphology and sample analysis.

This module provides helper functions for creating common plots and visualizations
used in galaxy morphology analysis.
"""

import numpy as np
import matplotlib.pyplot as plt
import logging
from typing import Optional, Tuple, List

logger = logging.getLogger(__name__)


def plot_morphology_distribution(
    catalog,
    param_columns=['GINI', 'M20', 'CONCPETRO', 'ASYMMETRY'],
    bins=50,
    figsize=(12, 10),
    save_path=None
):
    """
    Plot distributions of morphology parameters.
    
    Parameters
    ----------
    catalog : pd.DataFrame or Table
        Catalog with morphology parameters
    param_columns : list
        List of morphology parameter column names
    bins : int, default=50
        Number of bins for histograms
    figsize : tuple, default=(12, 10)
        Figure size
    save_path : str, optional
        Path to save figure
    
    Returns
    -------
    tuple
        (fig, axes) matplotlib objects
    """
    n_params = len(param_columns)
    n_cols = 2
    n_rows = (n_params + 1) // 2
    
    fig, axes = plt.subplots(n_rows, n_cols, figsize=figsize)
    axes = axes.flatten()
    
    for i, param in enumerate(param_columns):
        if param in catalog.columns:
            axes[i].hist(catalog[param].dropna(), bins=bins, alpha=0.7)
            axes[i].set_xlabel(param)
            axes[i].set_ylabel('Count')
            axes[i].set_title(f'{param} Distribution')
        else:
            logger.warning(f"Column {param} not found")
    
    # Hide unused subplots
    for i in range(n_params, len(axes)):
        axes[i].set_visible(False)
    
    plt.tight_layout()
    
    if save_path:
        plt.savefig(save_path, dpi=150, bbox_inches='tight')
        logger.info(f"Saved plot to {save_path}")
    
    return fig, axes


def plot_comparison_histograms(
    catalog,
    column_pairs,
    bins=100,
    alpha=0.5,
    figsize=(10, 5),
    save_path=None
):
    """
    Plot comparison histograms for pairs of columns.
    
    Parameters
    ----------
    catalog : pd.DataFrame
        Catalog with data
    column_pairs : list of tuples
        List of (col1, col2) pairs to compare
    bins : int, default=100
        Number of bins
    alpha : float, default=0.5
        Transparency
    figsize : tuple, default=(10, 5)
        Figure size for each comparison
    save_path : str, optional
        Base path for saving (will append _0, _1, etc.)
    
    Returns
    -------
    list
        List of (fig, ax) tuples
    """
    plots = []
    
    for idx, (col1, col2) in enumerate(column_pairs):
        fig, ax = plt.subplots(figsize=figsize)
        
        if col1 in catalog.columns and col2 in catalog.columns:
            ax.hist(catalog[col1].dropna(), bins=bins, alpha=alpha, label=col1)
            ax.hist(catalog[col2].dropna(), bins=bins, alpha=alpha, label=col2)
            ax.set_xlabel('Value')
            ax.set_ylabel('Frequency')
            ax.set_title(f'Comparison of {col1} and {col2}')
            ax.legend(loc='upper right')
            
            if save_path:
                path = f"{save_path}_{idx}.png"
                plt.savefig(path, dpi=150, bbox_inches='tight')
                logger.info(f"Saved comparison plot to {path}")
        else:
            logger.warning(f"Columns {col1} or {col2} not found")
        
        plots.append((fig, ax))
    
    return plots


def plot_image_grid(
    images,
    titles=None,
    n_cols=5,
    figsize_per_img=(3, 3),
    cmap='viridis',
    save_path=None
):
    """
    Plot a grid of galaxy images.
    
    Parameters
    ----------
    images : list of np.ndarray
        List of 2D image arrays
    titles : list of str, optional
        Titles for each image
    n_cols : int, default=5
        Number of columns in grid
    figsize_per_img : tuple, default=(3, 3)
        Size of each subplot
    cmap : str, default='viridis'
        Colormap for images
    save_path : str, optional
        Path to save figure
    
    Returns
    -------
    tuple
        (fig, axes) matplotlib objects
    """
    n_images = len(images)
    n_rows = (n_images + n_cols - 1) // n_cols
    
    figsize = (n_cols * figsize_per_img[0], n_rows * figsize_per_img[1])
    fig, axes = plt.subplots(n_rows, n_cols, figsize=figsize)
    
    if n_images == 1:
        axes = np.array([axes])
    axes = axes.flatten()
    
    for i, img in enumerate(images):
        axes[i].imshow(img, cmap=cmap, origin='lower')
        axes[i].axis('off')
        
        if titles and i < len(titles):
            axes[i].set_title(titles[i], fontsize=10)
    
    # Hide unused subplots
    for i in range(n_images, len(axes)):
        axes[i].set_visible(False)
    
    plt.tight_layout()
    
    if save_path:
        plt.savefig(save_path, dpi=150, bbox_inches='tight')
        logger.info(f"Saved image grid to {save_path}")
    
    return fig, axes


def plot_scatter_with_density(
    catalog,
    x_column,
    y_column,
    figsize=(8, 8),
    bins=50,
    cmap='Blues',
    save_path=None
):
    """
    Create a 2D histogram/density plot.
    
    Parameters
    ----------
    catalog : pd.DataFrame
        Catalog with data
    x_column : str
        Column for x-axis
    y_column : str
        Column for y-axis
    figsize : tuple, default=(8, 8)
        Figure size
    bins : int, default=50
        Number of bins for 2D histogram
    cmap : str, default='Blues'
        Colormap
    save_path : str, optional
        Path to save figure
    
    Returns
    -------
    tuple
        (fig, ax) matplotlib objects
    """
    fig, ax = plt.subplots(figsize=figsize)
    
    # Remove NaN values
    mask = (~catalog[x_column].isna()) & (~catalog[y_column].isna())
    data = catalog[mask]
    
    h = ax.hist2d(
        data[x_column], data[y_column],
        bins=bins, cmap=cmap
    )
    
    ax.set_xlabel(x_column)
    ax.set_ylabel(y_column)
    ax.set_title(f'{y_column} vs {x_column}')
    
    plt.colorbar(h[3], ax=ax, label='Count')
    
    if save_path:
        plt.savefig(save_path, dpi=150, bbox_inches='tight')
        logger.info(f"Saved density plot to {save_path}")
    
    return fig, ax
