"""
Visualization utilities for corner plots.
"""

import corner
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
import numpy as np
import logging

logger = logging.getLogger(__name__)

# Default kwargs for corner plots
CORNER_KWARGS = dict(
    smooth=0.9,
    label_kwargs=dict(fontsize=16),
    title_kwargs=dict(fontsize=16),
    quantiles=[0.16, 0.84],
    title_quantiles=[0.16, 0.5, 0.84],
    levels=(1 - np.exp(-0.5), 1 - np.exp(-2), 1 - np.exp(-9 / 2.)),
    plot_density=False,
    plot_datapoints=False,
    fill_contours=True,
    show_titles=True,
    max_n_ticks=3,
)

def get_normalisation_weight(len_current_samples, len_of_longest_samples):
    """Calculate normalization weight for overlaid plots."""
    return np.ones(len_current_samples) * (len_of_longest_samples / len_current_samples)

def create_corner_plot(samples, labels=None, title_kwargs=None, **kwargs):
    """
    Create a single corner plot.
    
    Parameters
    ----------
    samples : array-like
        Samples to plot
    labels : list, optional
        Parameter labels
    title_kwargs : dict, optional
        Keyword arguments for titles
    **kwargs
        Additional arguments passed to corner.corner
        
    Returns
    -------
    matplotlib.figure.Figure
    """
    plot_kwargs = CORNER_KWARGS.copy()
    if title_kwargs:
        plot_kwargs['title_kwargs'].update(title_kwargs)
    plot_kwargs.update(kwargs)
    
    if labels is not None:
        plot_kwargs['labels'] = labels
        
    return corner.corner(samples, **plot_kwargs)

def overlaid_corner(samples_list, sample_labels):
    """
    Plots multiple corners on top of each other.
    
    Parameters
    ----------
    samples_list : list of array-like
        List of samples to plot
    sample_labels : list of str
        Labels for each sample set
        
    Returns
    -------
    matplotlib.figure.Figure
    """
    # get some constants
    n = len(samples_list)
    _, ndim = samples_list[0].shape
    max_len = max([len(s) for s in samples_list])
    
    # Use matplotlib colormaps correctly for newer versions
    try:
        cmap = plt.colormaps['gist_rainbow']
    except AttributeError:
        # Fallback for older matplotlib
        cmap = plt.cm.get_cmap('gist_rainbow')
        
    colors = [cmap(i/n) for i in range(n)]

    plot_range = []
    for dim in range(ndim):
        plot_range.append(
            [
                min([min(samples_list[i].T[dim]) for i in range(n)]),
                max([max(samples_list[i].T[dim]) for i in range(n)]),
            ]
        )

    plot_kwargs = CORNER_KWARGS.copy()
    plot_kwargs.update(range=plot_range)

    fig = corner.corner(
        samples_list[0],
        color=colors[0],
        **plot_kwargs
    )

    for idx in range(1, n):
        fig = corner.corner(
            samples_list[idx],
            fig=fig,
            weights=get_normalisation_weight(len(samples_list[idx]), max_len),
            color=colors[idx],
            **plot_kwargs
        )

    # Add legend
    legend_handles = []
    for idx in range(n):
        line = mlines.Line2D([], [], color=colors[idx], label=sample_labels[idx])
        legend_handles.append(line)
        
    plt.legend(
        handles=legend_handles,
        bbox_to_anchor=(0., 1.0, 1., .0),
        loc=4,
        fontsize=15
    )
    
    return fig
