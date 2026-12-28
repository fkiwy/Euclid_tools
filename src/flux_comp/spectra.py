"""Wavelength alignment and spectral transformations."""

import numpy as np
from scipy.optimize import curve_fit


def determine_overlapping_wavelength_range(ref_wavelength, wavelength):
    """
    Determine the overlapping wavelength range between two arrays of wavelengths.

    Parameters:
    ref_wavelength (array-like): Array containing the wavelengths of the reference spectrum.
    wavelength (array-like): Array containing the wavelengths of another spectrum.

    Returns:
    tuple: A tuple containing the minimum and maximum wavelengths within the overlapping range.
    """
    ref_min_wave, ref_max_wave = np.nanmin(ref_wavelength), np.nanmax(ref_wavelength)
    tpl_min_wave, tpl_max_wave = np.nanmin(wavelength), np.nanmax(wavelength)
    min_wave = max(ref_min_wave, tpl_min_wave)
    max_wave = min(ref_max_wave, tpl_max_wave)
    return min_wave, max_wave


def align_flux(wavelength, flux):
    """
    Normalizes the flux of a spectrum based on a fitting model.

    This function aligns the flux of a spectrum by normalizing it to a model fit.
    The model is fit to the spectrum using a Gaussian-like function to estimate
    the scaling factor, which is then used to normalize the flux.

    The fitting process assumes that the spectrum can be approximated by a
    Gaussian-like profile and uses the `curve_fit` function from `scipy.optimize`
    to perform the fit. The scaling factor for the flux is determined from the
    amplitude of the fit.

    Parameters
    ----------
    wavelength : array-like
        The array of wavelength values (e.g., in nanometers or angstroms) corresponding
        to the flux data.

    flux : array-like
        The array of flux values that correspond to the wavelength array. These could
        represent spectral intensities, observed fluxes, or other similar quantities.

    Returns
    -------
    normalized_flux : numpy.ndarray
        The flux values normalized by the scaling factor obtained from the model fit.
        The result is a spectrum where the peak flux is normalized to 1.

    Notes
    -----
    - The initial guess for the fitting model is based on the maximum flux and
      the center of the spectrum. The width of the model is assumed to be a
      quarter of the total wavelength range.
    - The function uses the `curve_fit` method from `scipy.optimize` to fit the model.
    - The `curve_model` function used for fitting should be defined externally and
      should represent the functional form of the spectral peak (e.g., a Gaussian).
    """

    # Initial guesses for the parameters based on the data
    initial_guess = [np.max(flux), wavelength[np.argmax(flux)], (np.max(wavelength) - np.min(wavelength)) / 4]

    # Fit the model to each spectrum
    popt, _ = curve_fit(curve_model, wavelength, flux, p0=initial_guess)

    # Determine scaling factors based on model fits
    scaling_factor = popt[0]

    # Normalize the spectra
    normalized_flux = flux / scaling_factor

    return normalized_flux


def curve_model(wavelength, a, b, c):
    """
    Gaussian model function for fitting spectral data.

    This function models a Gaussian curve, which is commonly used to represent
    spectral peaks, absorption lines, or emission lines in astronomy and physics.

    The model is given by the equation:
    f(lambda) = a * exp(-(lambda - b)^2 / (2 * c^2))
    where:
    - a is the amplitude (peak value),
    - b is the center of the peak (mean of the Gaussian),
    - c is the standard deviation, which controls the width of the peak.

    Parameters
    ----------
    wavelength : array-like
        The independent variable, typically the wavelength values (e.g., in nanometers or angstroms).

    a : float
        The amplitude of the Gaussian function, representing the height of the peak.

    b : float
        The mean or center of the Gaussian, representing the position of the peak in the wavelength domain.

    c : float
        The standard deviation (width) of the Gaussian, which determines the spread of the peak.

    Returns
    -------
    numpy.ndarray
        The computed values of the Gaussian function for each wavelength, representing the model's output.

    Notes
    -----
    - This model is typically used to fit spectral peaks or profiles in data.
    - The Gaussian function is symmetric around the center b, and the width of the peak is determined by c.
    - This function can be used in fitting routines like `curve_fit` from `scipy.optimize` to estimate the parameters a, b, and c from data.
    """
    return a * np.exp(-((wavelength - b) ** 2) / (2 * c ** 2))


def merge(parts):
    """
    Merge a list of wavelength and flux parts into a single spectrum.

    This function takes a list of parts, where each part is a tuple containing
    wavelength and flux arrays. It concatenates these arrays to create a single
    spectrum.

    Parameters:
    parts (list): A list of tuples, each containing a wavelength array and a flux array.

    Returns:
    tuple: A tuple containing two numpy arrays: the merged wavelengths and merged fluxes.
    """
    wavelengths = []
    fluxes = []
    for part in parts:
        wavelength, flux = part
        wavelengths.append(wavelength)
        fluxes.append(flux)
    return np.concatenate(wavelengths), np.concatenate(fluxes)


def trim(wavelength, flux, min_wave, max_wave):
    """
    Trim a spectrum to a specified wavelength range.

    This function takes a wavelength array, a flux array, and minimum and maximum
    wavelength values. It trims the input spectrum to the specified wavelength range.

    Parameters:
    wavelength (numpy.ndarray): Array of wavelength values for the spectrum.
    flux (numpy.ndarray): Array of flux values corresponding to the wavelength array.
    min_wave (float): The minimum wavelength value for the trimmed range.
    max_wave (float): The maximum wavelength value for the trimmed range.

    Returns:
    tuple: A tuple containing two numpy arrays: the trimmed wavelength and flux arrays.
    """
    index_1 = np.nanargmin(np.abs(wavelength - min_wave))
    index_2 = np.nanargmin(np.abs(wavelength - max_wave))
    index_min = min(index_1, index_2)
    index_max = max(index_1, index_2)
    wave_slice = wavelength[index_min: index_max + 1]
    flux_slice = flux[index_min: index_max + 1]
    return wave_slice, flux_slice


def smooth(flux, window_size):
    """
    Smooth a given flux array using a moving average.

    This function applies a moving average smoothing to the input flux array
    using a specified window size.

    Parameters:
    flux (numpy.ndarray): The input flux array to be smoothed.
    window_size (int): The size of the moving average window.

    Returns:
    numpy.ndarray: A smoothed flux array of the same length as the input.
    """
    return np.convolve(flux, np.ones(window_size) / window_size, mode="same")


def normalize(ref_wavelength, ref_flux, wavelength, flux, uncertainty):
    """
    Normalize the flux and uncertainty of a spectrum to match a reference spectrum within an overlapping wavelength range.

    The normalization is performed by scaling the flux and uncertainty of the input spectrum (`flux`, `uncertainty`) to match
    the flux level of the reference spectrum (`ref_flux`) within the overlapping wavelength range.

    Parameters:
    ref_wavelength (array-like): Array containing the wavelengths of the reference spectrum.
    ref_flux (array-like): Array containing the flux values of the reference spectrum.
    wavelength (array-like): Array containing the wavelengths of the spectrum to be normalized.
    flux (array-like): Array containing the flux values of the spectrum to be normalized.
    uncertainty (array-like): Array containing the uncertainties (errors) associated with the flux values of the spectrum to be normalized.

    Returns:
    tuple: A tuple containing the normalized flux values and uncertainties.
    """
    min_wave, max_wave = determine_overlapping_wavelength_range(wavelength, ref_wavelength)
    this_wave, this_flux = trim(wavelength, flux, min_wave, max_wave)
    other_wave, other_flux = trim(ref_wavelength, ref_flux, min_wave, max_wave)
    interp_flux = np.interp(other_wave, this_wave, this_flux)
    ratio = abs(np.nanmean(other_flux) / np.nanmean(interp_flux))
    flux *= ratio
    uncertainty *= ratio
    return flux, uncertainty


def normalize_at_wavelength(wavelength, flux, value):
    """
    Normalize a spectrum by dividing it by the intensity at a specified wavelength.

    This function normalizes a given spectrum by dividing it by the intensity at the
    specified 'value' wavelength. It performs linear interpolation between the closest
    lower and upper wavelengths to obtain the intensity at the desired wavelength.

    Parameters:
    wavelength (numpy.ndarray): Array of wavelength values for the spectrum.
    flux (numpy.ndarray): Array of flux values corresponding to the wavelength array.
    value (float): The wavelength at which to normalize the spectrum.

    Returns:
    numpy.ndarray: A normalized flux array, where each flux value is divided by
    the intensity at the specified 'value' wavelength.
    """
    # Find indices of closest lower and upper wavelengths
    lower_idx = np.searchsorted(wavelength, value, side="right") - 1
    upper_idx = lower_idx + 1

    # Calculate interpolation weights
    lambda_lower = wavelength[lower_idx]
    lambda_upper = wavelength[upper_idx]
    weight_upper = (value - lambda_lower) / (lambda_upper - lambda_lower)
    weight_lower = 1 - weight_upper

    # Interpolate intensities to get the intensity at the desired wavelength
    interpolated_flux = weight_lower * flux[lower_idx] + weight_upper * flux[upper_idx]

    # Normalize the spectrum
    return flux / interpolated_flux


def shift(ref_wavelength, ref_flux, wavelength, flux):
    """
    Shift the flux values of a spectrum to align with a reference spectrum.

    This function aligns the flux values of an input spectrum with a reference spectrum
    by calculating the mean difference between the reference flux and the interpolated
    flux values of the input spectrum. It then shifts the input spectrum by adding this
    mean difference to its flux values.

    Parameters:
    ref_wavelength (numpy.ndarray): Array of wavelength values for the reference spectrum.
    ref_flux (numpy.ndarray): Array of flux values corresponding to the reference wavelength array.
    wavelength (numpy.ndarray): Array of wavelength values for the input spectrum to be shifted.
    flux (numpy.ndarray): Array of flux values corresponding to the input wavelength array.

    Returns:
    numpy.ndarray: A shifted flux array, aligned with the reference spectrum.
    """
    int_flux = np.interp(ref_wavelength, wavelength, flux)
    mean_distance = np.nanmean(ref_flux - int_flux)
    return flux + mean_distance


def estimate_continuum(wavelength, flux, degree=3):
    """
    Estimate the continuum of a flux using polynomial fitting.

    Parameters:
        wavelength (array-like): Array of wavelengths.
        flux (array-like): Array of spectral intensities.
        degree (int): Degree of the polynomial to fit.

    Returns:
        array-like: Array of continuum values.
    """
    # Fit a polynomial to the flux
    poly_coefficients = np.polyfit(wavelength, flux, degree)
    continuum = np.polyval(poly_coefficients, wavelength)

    return continuum
