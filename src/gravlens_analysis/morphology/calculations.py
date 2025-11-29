"""
Morphology parameter calculations from galaxy images.

This module provides functions to calculate non-parametric morphology parameters
from galaxy images, including:
- Abraham concentration (C)
- Gini coefficient
- M20 (second-order moment of the brightest 20% of galaxy's flux)
- Asymmetry index
- Smoothness/Clumpiness

These parameters are commonly used to classify galaxy morphology and star formation activity.
"""

import numpy as np
from scipy.ndimage import uniform_filter
import logging

logger = logging.getLogger(__name__)


def calculate_flux_center(image):
    """
    Calculate the flux-weighted centroid of the image.
    
    Parameters
    ----------
    image : np.ndarray
        The input 2D image array.
    
    Returns
    -------
    tuple
        The (x_center, y_center) coordinates of the flux center.
    """
    y, x = np.indices(image.shape)
    total_flux = np.sum(image)
    
    if total_flux == 0:
        # Return center of image if no flux
        return image.shape[1] / 2, image.shape[0] / 2
    
    x_center = np.sum(x * image) / total_flux
    y_center = np.sum(y * image) / total_flux
    
    return x_center, y_center


def create_aperture_mask(image, r_petro):
    """
    Create a circular aperture mask of radius 1.5 * r_petro around the flux center.
    
    Parameters
    ----------
    image : np.ndarray
        The input image
    r_petro : float
        The Petrosian radius
    
    Returns
    -------
    np.ndarray
        The masked image
    """
    # Calculate the flux center
    x_center, y_center = calculate_flux_center(image)
    
    # Calculate the radius for the aperture
    radius = 1.5 * r_petro
    
    # Get the dimensions of the image
    y, x = np.indices(image.shape)
    
    # Create a circular mask
    mask = (x - x_center)**2 + (y - y_center)**2 <= radius**2
    
    # Apply the mask to the image
    masked_image = np.zeros_like(image)
    masked_image[mask] = image[mask]
    
    return masked_image


def calculate_concentration_abraham(image, r_petro):
    """
    Calculate the Abraham concentration index (C_abr) using the masked image.
    
    This is defined as the ratio of flux within 0.3*r_petro to total flux
    within 1.5*r_petro (the aperture mask).
    
    Parameters
    ----------
    image : np.ndarray
        The input image
    r_petro : float
        The Petrosian radius
    
    Returns
    -------
    float
        The Abraham concentration index
    """
    masked_image = create_aperture_mask(image, r_petro)
    total_flux = np.sum(masked_image)
    
    if total_flux == 0:
        return 0.0
    
    # Create inner aperture mask
    r30 = 0.3 * r_petro
    y, x = np.ogrid[:masked_image.shape[0], :masked_image.shape[1]]
    x_center, y_center = calculate_flux_center(masked_image)
    r = np.sqrt((x - x_center)**2 + (y - y_center)**2)
    mask = r <= r30
    
    flux_30 = np.sum(masked_image[mask])
    
    return flux_30 / total_flux


def calculate_gini(image, r_petro):
    """
    Calculate the Gini coefficient using the masked image.
    
    The Gini coefficient measures the inequality of the flux distribution,
    ranging from 0 (uniform) to 1 (concentrated in a single pixel).
    
    Parameters
    ----------
    image : np.ndarray
        The input image
    r_petro : float
        The Petrosian radius
    
    Returns
    -------
    float
        The Gini coefficient
    """
    masked_image = create_aperture_mask(image, r_petro)
    
    # Flatten the masked image and sort the pixel values
    pixels = masked_image.flatten()
    pixels = pixels[pixels > 0]  # Remove zero values
    
    if len(pixels) == 0:
        return 0.0
    
    pixels.sort()
    
    # Calculate the Gini coefficient
    n = len(pixels)
    index = np.arange(1, n + 1)
    gini_coefficient = (2 * np.sum(index * pixels) / (n * np.sum(pixels))) - (n + 1) / n
    
    return gini_coefficient


def calculate_m20(image, r_petro):
    """
    Calculate the M20 parameter using the masked image.
    
    M20 is the normalized second-order moment of the brightest 20% of 
    the galaxy's flux, measured relative to the flux-weighted center.
    
    Parameters
    ----------
    image : np.ndarray
        The input image
    r_petro : float
        The Petrosian radius
    
    Returns
    -------
    float
        The M20 parameter (log10 of ratio)
    """
    masked_image = create_aperture_mask(image, r_petro)
    total_flux = np.sum(masked_image)
    
    if total_flux == 0:
        return -np.inf
    
    y, x = np.indices(masked_image.shape)
    x_center, y_center = calculate_flux_center(masked_image)
    
    # Calculate second moment
    r = np.sqrt((x - x_center)**2 + (y - y_center)**2)
    second_moment = r**2 * masked_image
    
    # Sort pixels by second moment (descending)
    sorted_pixels = np.argsort(second_moment.flatten())[::-1]
    cumulative_flux = np.cumsum(masked_image.flatten()[sorted_pixels])
    
    # Find pixels that make up 20% of total flux
    pixels_20 = sorted_pixels[cumulative_flux <= 0.2 * total_flux]
    
    m20 = np.sum(second_moment.flatten()[pixels_20])
    m_tot = np.sum(second_moment)
    
    if m_tot == 0:
        return -np.inf
    
    return np.log10(m20 / m_tot)


def calculate_asymmetry(image, r_petro):
    """
    Calculate the asymmetry index using the masked image.
    
    Asymmetry is calculated by rotating the image 180° about the center
    and measuring the residual compared to the original.
    
    Parameters
    ----------
    image : np.ndarray
        The input image
    r_petro : float
        The Petrosian radius
    
    Returns
    -------
    float
        The asymmetry index
    """
    masked_image = create_aperture_mask(image, r_petro)
    
    # Calculate the flux-weighted centroid
    x_center, y_center = calculate_flux_center(masked_image)
    
    # Shift the image to center it around the flux-center
    x_shift = int(np.round(x_center - masked_image.shape[1] // 2))
    y_shift = int(np.round(y_center - masked_image.shape[0] // 2))
    shifted_image = np.roll(masked_image, shift=-x_shift, axis=1)
    shifted_image = np.roll(shifted_image, shift=-y_shift, axis=0)
    
    # Rotate the shifted image by 180 degrees
    rotated = np.rot90(shifted_image, 2)
    
    # Calculate the asymmetry index
    total_flux = np.sum(np.abs(shifted_image))
    
    if total_flux == 0:
        return 0.0
    
    asymmetry = np.sum(np.abs(shifted_image - rotated)) / (2 * total_flux)
    
    return asymmetry


def smooth_image(image, boxcar_width):
    """
    Smooth the image using a uniform filter with the specified boxcar width.
    
    Parameters
    ----------
    image : np.ndarray
        Input image
    boxcar_width : int
        Width of the boxcar filter
    
    Returns
    -------
    np.ndarray
        Smoothed image
    """
    return uniform_filter(image, size=boxcar_width)


def calculate_smoothness(original, background, smoothed_original, smoothed_background):
    """
    Calculate the smoothness (or clumpiness) index.
    
    Parameters
    ----------
    original : np.ndarray
        Original image
    background : np.ndarray
        Background/noise image
    smoothed_original : np.ndarray
        Smoothed original image
    smoothed_background : np.ndarray
        Smoothed background image
    
    Returns
    -------
    float
        The smoothness index
    """
    numerator_original = np.sum(np.abs(original - smoothed_original) / 2)
    numerator_background = np.sum(np.abs(background - smoothed_background) / 2)
    denominator = np.sum(original)
    
    if denominator == 0:
        return 0.0
    
    smoothness = (numerator_original / denominator) - (numerator_background / denominator)
    
    return smoothness


def calculate_clumpiness(image, noise_image, r_petro):
    """
    Calculate the smoothness (or clumpiness) index using the masked image.
    
    Clumpiness measures the patchiness of the star formation in a galaxy.
    
    Parameters
    ----------
    image : np.ndarray
        The input galaxy image
    noise_image : np.ndarray
        The background/noise image
    r_petro : float
        The Petrosian radius
    
    Returns
    -------
    float
        The clumpiness/smoothness index
    """
    masked_image = create_aperture_mask(image, r_petro)
    masked_noise_image = create_aperture_mask(noise_image, r_petro)
    
    # Calculate the boxcar width
    boxcar_width = int(0.25 * r_petro)
    
    if boxcar_width < 1:
        boxcar_width = 1
    
    # Smooth the images
    smoothed_image = smooth_image(masked_image, boxcar_width)
    smoothed_noise_image = smooth_image(masked_noise_image, boxcar_width)
    
    # Calculate the smoothness metric
    smoothness = calculate_smoothness(
        masked_image, masked_noise_image, 
        smoothed_image, smoothed_noise_image
    )
    
    return smoothness


def calculate_morph_parameters_from_image(
    galaxy_image, 
    r_petro, 
    noise_image=None,
    calculate_smooth=False
):
    """
    Calculate all morphology parameters for a single galaxy image.
    
    Parameters
    ----------
    galaxy_image : np.ndarray
        The galaxy image
    r_petro : float
        The Petrosian radius in pixels
    noise_image : np.ndarray, optional
        Background/noise image for calculating clumpiness
    calculate_smooth : bool, default=False
        Whether to calculate the smoothness parameter
    
    Returns
    -------
    dict
        Dictionary containing all calculated parameters:
        - cabr: Abraham concentration
        - gini: Gini coefficient
        - m20: M20 parameter
        - asym: Asymmetry index
        - smooth: Smoothness/clumpiness (if calculate_smooth=True)
    """
    results = {}
    
    try:
        results['cabr'] = calculate_concentration_abraham(galaxy_image, r_petro)
        results['gini'] = calculate_gini(galaxy_image, r_petro)
        results['m20'] = calculate_m20(galaxy_image, r_petro)
        results['asym'] = calculate_asymmetry(galaxy_image, r_petro)
        
        if calculate_smooth and noise_image is not None:
            results['smooth'] = calculate_clumpiness(galaxy_image, noise_image, r_petro)
    
    except Exception as e:
        logger.error(f"Error calculating morphology parameters: {e}")
        # Return NaN values on error
        results = {
            'cabr': np.nan,
            'gini': np.nan,
            'm20': np.nan,
            'asym': np.nan
        }
        if calculate_smooth:
            results['smooth'] = np.nan
    
    return results
