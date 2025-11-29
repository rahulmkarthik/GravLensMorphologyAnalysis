import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

def plot_parameter_evolution(catalog, parameters, redshift_bins, ranges=None, colors=None, figsize=(10, 6)):
    """
    Plots the evolution of morphological parameters with redshift.

    Args:
        catalog (pandas.DataFrame or astropy.table.Table): The galaxy catalog.
        parameters (list): List of parameter names to plot.
        redshift_bins (list of tuples): List of (z_min, z_max) tuples for redshift bins.
        ranges (list of tuples, optional): List of (min, max) ranges for each parameter. 
                                           If None, defaults will be used or determined from data.
        colors (list, optional): List of colors for each redshift bin. Defaults to ['red', 'green', 'blue'].
        figsize (tuple, optional): Figure size. Defaults to (10, 6).
    """
    if not isinstance(catalog, pd.DataFrame):
        try:
            catalog = catalog.to_pandas()
        except AttributeError:
            pass # Assume it's already a dataframe or dict-like

    if colors is None:
        colors = ['red', 'green', 'blue']
        # Extend colors if more bins than default colors
        if len(redshift_bins) > len(colors):
            import matplotlib.cm as cm
            colors = cm.rainbow(np.linspace(0, 1, len(redshift_bins)))

    if ranges is None:
        ranges = [None] * len(parameters)

    for i, parameter in enumerate(parameters):
        fig, ax = plt.subplots(figsize=figsize)
        
        param_range = ranges[i]

        for j, (z_min, z_max) in enumerate(redshift_bins):
            # Select galaxies in the current redshift bin
            mask = (catalog['photoz'] > z_min) & (catalog['photoz'] <= z_max)
            bin_galaxies = catalog[mask]

            # Filter by parameter range if provided
            if param_range:
                mask_param = (bin_galaxies[parameter] >= param_range[0]) & (bin_galaxies[parameter] <= param_range[1])
                bin_galaxies = bin_galaxies[mask_param]

            # Define the label for the plot
            label = f'z>{z_min}' if z_max >= 5 else f'{z_min}<z<={z_max}'

            # Plot the histogram
            data_to_plot = bin_galaxies[parameter].dropna()
            if len(data_to_plot) > 0:
                ax.hist(data_to_plot, bins=50, histtype='step', color=colors[j % len(colors)], label=label, density=True)
            else:
                print(f"Warning: No data for parameter {parameter} in redshift bin {z_min}<z<={z_max}")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

def plot_parameter_evolution(catalog, parameters, redshift_bins, ranges=None, colors=None, figsize=(10, 6)):
    """
    Plots the evolution of morphological parameters with redshift.

    Args:
        catalog (pandas.DataFrame or astropy.table.Table): The galaxy catalog.
        parameters (list): List of parameter names to plot.
        redshift_bins (list of tuples): List of (z_min, z_max) tuples for redshift bins.
        ranges (list of tuples, optional): List of (min, max) ranges for each parameter. 
                                           If None, defaults will be used or determined from data.
        colors (list, optional): List of colors for each redshift bin. Defaults to ['red', 'green', 'blue'].
        figsize (tuple, optional): Figure size. Defaults to (10, 6).
    """
    if not isinstance(catalog, pd.DataFrame):
        try:
            catalog = catalog.to_pandas()
        except AttributeError:
            pass # Assume it's already a dataframe or dict-like

    if colors is None:
        colors = ['red', 'green', 'blue']
        # Extend colors if more bins than default colors
        if len(redshift_bins) > len(colors):
            import matplotlib.cm as cm
            colors = cm.rainbow(np.linspace(0, 1, len(redshift_bins)))

    if ranges is None:
        ranges = [None] * len(parameters)

    for i, parameter in enumerate(parameters):
        fig, ax = plt.subplots(figsize=figsize)
        
        param_range = ranges[i]

        for j, (z_min, z_max) in enumerate(redshift_bins):
            # Select galaxies in the current redshift bin
            mask = (catalog['photoz'] > z_min) & (catalog['photoz'] <= z_max)
            bin_galaxies = catalog[mask]

            # Filter by parameter range if provided
            if param_range:
                mask_param = (bin_galaxies[parameter] >= param_range[0]) & (bin_galaxies[parameter] <= param_range[1])
                bin_galaxies = bin_galaxies[mask_param]

            # Define the label for the plot
            label = f'z>{z_min}' if z_max >= 5 else f'{z_min}<z<={z_max}'

            # Plot the histogram
            data_to_plot = bin_galaxies[parameter].dropna()
            if len(data_to_plot) > 0:
                ax.hist(data_to_plot, bins=50, histtype='step', color=colors[j % len(colors)], label=label, density=True)
            else:
                print(f"Warning: No data for parameter {parameter} in redshift bin {z_min}<z<={z_max}")

        ax.set_title(f'{parameter} Redshift Evolution', fontsize=14)
        ax.set_xlabel(parameter, fontsize=12)
        ax.set_ylabel('Density', fontsize=12)
        ax.legend(fontsize=10)
        ax.tick_params(axis='both', which='major', labelsize=10)
        
        plt.tight_layout()
        plt.show()

def plot_parameter_distributions(
    df_cuts,
    df_original,
    df_weights,
    parameters,
    parameter_titles,
    ranges,
    num_rows=2,
    num_columns=4,
    figsize_scale=(12, 8)
):
    """
    Plots distributions of parameters for down-selected, original, and reweighted samples.

    Args:
        df_cuts (pd.DataFrame): The down-selected catalog dataframe.
        df_original (pd.DataFrame): The original catalog dataframe.
        df_weights (pd.DataFrame): The dataframe containing weights.
        parameters (list): List of parameter names to plot.
        parameter_titles (list): List of titles for the parameters.
        ranges (list): List of ranges (min, max) for each parameter.
        num_rows (int): Number of rows in the subplot grid.
        num_columns (int): Number of columns in the subplot grid.
        figsize_scale (tuple): Scaling factor for figure size (width_scale, height_scale).
    """
    # Adjust layout spacing and font sizes
    fig, axs = plt.subplots(num_rows, num_columns, figsize=(figsize_scale[0] * num_columns, figsize_scale[1] * num_rows))

    # Flatten the axs array for easy indexing
    axs = axs.flatten()

    # Font size adjustments
    title_fontsize = 16
    axis_label_fontsize = 14
    tick_label_fontsize = 12

    for i in range(min(len(parameters), len(axs))):
        parameter = parameters[i]
        parameter_title = parameter_titles[i]
        parameter_range = ranges[i]
        
        ax = axs[i]

        # Plot distributions
        # Down selected sample
        if parameter in df_cuts.columns:
            ax.hist(df_cuts[parameter], bins=100, color='skyblue', alpha=1, label=f'Down selected sample {parameter_title}', range=parameter_range, density=True)
        
        # Real galaxy image sample
        if parameter in df_original.columns:
            ax.hist(df_original[parameter], bins=100, color='limegreen', alpha=0.7, label=f'Real galaxy image sample {parameter_title}', range=parameter_range, density=True)
        
        # Reweighted
        weight_col = f'{parameter}_weights'
        if parameter in df_cuts.columns and weight_col in df_weights.columns:
             # Ensure indices align or merge if necessary, assuming df_weights is aligned with df_cuts or has same index
             # In the notebook, df_weights seems to be merged on IDENT, so we might need to handle alignment if passed separately.
             # However, assuming the user passes aligned dataframes or handles merging before.
             # If df_weights has the same index as df_cuts:
             try:
                weights = df_weights[weight_col]
                ax.hist(df_cuts[parameter], bins=100, weights=weights, color='orange', alpha=0.5, label=f'Reweighted {parameter_title}', range=parameter_range, density=True)
             except Exception as e:
                 print(f"Could not plot weights for {parameter}: {e}")

        ax.legend()
        ax.set_title(f'{parameter_title} distribution', fontsize=title_fontsize)
        ax.set_xlabel(parameter_title, fontsize=axis_label_fontsize)
        ax.set_ylabel('Density', fontsize=axis_label_fontsize)
        ax.tick_params(axis='both', which='major', labelsize=tick_label_fontsize)

    # Adjust layout to prevent overlap and enhance readability, with increased spacing
    plt.subplots_adjust(hspace=0.5, wspace=0.4)
    plt.tight_layout()
    plt.show()
