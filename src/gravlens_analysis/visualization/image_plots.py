import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import colors, cm
from astropy.io import fits

def plot_extreme_galaxies(
    df,
    parameters,
    rootpath,
    n=15,
    columns=None,
    output_dir_base=None
):
    """
    Plots images of galaxies with the highest and lowest values for specified parameters.

    Args:
        df (pd.DataFrame): The catalog dataframe.
        parameters (list): List of parameters to analyze (e.g., ['GINI', 'M20']).
        rootpath (str): Root path to the galaxy images.
        n (int): Number of galaxies to plot for each extreme (highest/lowest).
        columns (list): Columns to display in the text box on the image.
        output_dir_base (str): Base directory to save the images. If None, saves in rootpath/Filtered_galaxy_images.
    """
    if columns is None:
        columns = ['IDENT', 'RA_1', 'DEC_1', 'RPETROreal', 'RHALFreal', 'GINI', 'M20', 'Axial Ratio', 'CONCPETRO', 'MAG', 'MAGabs', 'zphot']
    
    if output_dir_base is None:
        output_dir_base = os.path.join(rootpath, 'Filtered_galaxy_images')

    for parameter in parameters:
        # Filter out galaxies with Infinity or NaN values in the current parameter
        filt1_galaxies = df.replace([np.inf, -np.inf], np.nan).dropna(subset=[parameter])
        filtered_galaxies = filt1_galaxies

        # Get the n highest and lowest galaxies for the current parameter
        highest_galaxies = filtered_galaxies.sort_values(parameter, ascending=False).head(n)
        lowest_galaxies = filtered_galaxies.sort_values(parameter, ascending=True).head(n)

        # Loop over the highest and lowest galaxies
        for galaxies, label in [(highest_galaxies, 'highest'), (lowest_galaxies, 'lowest')]:
            # Create the output directory if it doesn't exist
            output_dir = os.path.join(output_dir_base, parameter, f'{label}_{parameter}_galaxies_Logscale')
            os.makedirs(output_dir, exist_ok=True)

            # Loop over the galaxies
            for i, galaxy in galaxies.iterrows():
                try:
                    # Extract the relevant column data and the galaxy filename and HDU extension
                    # Handle potential missing columns gracefully
                    present_columns = [col for col in columns if col in galaxy.index]
                    column_data = galaxy[present_columns]
                    
                    gal_filename_bytes = galaxy['GAL_FILENAME']
                    if isinstance(gal_filename_bytes, bytes):
                        gal_filename_str = gal_filename_bytes.decode('utf-8')
                    else:
                        gal_filename_str = str(gal_filename_bytes)
                        
                    gal_filename = os.path.join(rootpath, gal_filename_str)
                    gal_hdu = galaxy['GAL_HDU']

                    # Get the image file data
                    image_file_data = fits.getdata(gal_filename, ext=gal_hdu)

                    # Plot the image
                    # Calculate normalization safely
                    mean_val = np.nanmean(image_file_data)
                    std_val = np.nanstd(image_file_data)
                    max_val = np.nanmax(image_file_data)
                    
                    vmin = mean_val + 0.5 * std_val
                    if vmin <= 0: vmin = 1e-5 # LogNorm requires positive vmin
                    
                    norm = colors.LogNorm(vmin=vmin, vmax=max_val, clip=True)
                    
                    plt.figure()
                    plt.imshow(image_file_data, norm=norm, cmap=cm.gray)

                    # Add a text box with the relevant column data
                    text_str = '\n'.join(f'{col}: {val:.4f}' if isinstance(val, float) else f'{col}: {val}' for col, val in column_data.items())
                    plt.text(0.95, 0.95, text_str, transform=plt.gca().transAxes, fontsize=8, verticalalignment='top', horizontalalignment='right', color='gold')

                    # Save the plot
                    plt.savefig(os.path.join(output_dir, f'galaxy_{galaxy["IDENT"]}_LogScale.png'))
                    plt.close()
                except Exception as e:
                    print(f"Error plotting galaxy {galaxy.get('IDENT', 'unknown')}: {e}")
                    plt.close()
