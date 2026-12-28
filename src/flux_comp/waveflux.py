"""Spectrum and photometry data model."""

import json
import tempfile
from os.path import join

import astropy.units as u
import numpy as np
from astropy.table import Table
from astropy.units import Quantity
from astroquery.vsa import Vsa

from .conversions import magnitude_to_flux, parallax_to_distance, scale_to_distance
from .filters import retrieve_filter_info_by_name
from .photometry import _PhotometryMixin
from .spectra import (
    align_flux,
    estimate_continuum,
    merge,
    normalize,
    normalize_at_wavelength,
    shift,
    smooth,
    trim,
)


class WaveFlux(_PhotometryMixin):
    """Store and transform a single spectrum or set of photometric measurements."""

    VSA_BASE_URL = "http://vsa.roe.ac.uk:8080/vdfs/"

    def __init__(self, label="", wavelength=None, flux=None, uncertainty=None, spectrum=None, model_params=None):
        """
        Initialize a WaveFlux instance with spectral data.

        Parameters:
        - label (str, optional): A label or identifier for the spectrum. Default is an empty string.
        - wavelength (Quantity, optional): The wavelength values in any valid astropy wavelength unit.
        - flux (Quantity, optional): The flux values in any valid astropy flux unit.
        - uncertainty (Quantity, optional): The uncertainty (error) in flux values in the same unit as flux.
        - spectrum (Spectrum1D, optional): An astropy Spectrum1D instance representing the spectrum.

        Note:
        - If wavelength and flux are provided, the method creates a WaveFlux instance (with associated uncertainty, if provided).
        - If a spectrum is provided, the method extracts wavelength, flux, and uncertainty from the spectrum and creates a WaveFlux instance.
        - If no data is provided, an empty WaveFlux instance is created. This instance then can be used to add photometry to create an SED.
        - Units are converted as needed to ensure consistent representation.

        Example:
        ```
        # Initialize a WaveFlux instance with wavelength and flux data
        wave_flux = WaveFlux(label='Spectrum A', wavelength=wavelength, flux=flux, uncertainty=uncertainty)

        # Initialize a WaveFlux instance from a Spectrum1D instance
        wave_flux = WaveFlux(label='Spectrum B', spectrum=spectrum)

        # Initialize an empty WaveFlux instance
        wave_flux = WaveFlux(label='Photometry')
        ```
        """
        self.filter_service_url = "http://svo2.cab.inta-csic.es/theory/fps3/fps.php"
        self.label = label
        self.used_bands = []
        self.used_photometry = {}
        self.filter_info = {}
        self.reference = False
        self.photometry = False
        self.normalized = False
        self.connect_markers = True
        self.statistic = np.nan
        self.model_params = model_params

        # Override deprecated VSA access URLs
        Vsa.LOGIN_URL = self.VSA_BASE_URL + "DBLogin"
        Vsa.IMAGE_URL = self.VSA_BASE_URL + "GetImage"
        Vsa.ARCHIVE_URL = self.VSA_BASE_URL + "ImageList"
        Vsa.REGION_URL = self.VSA_BASE_URL + "WSASQL"

        if wavelength is not None and flux is not None:
            # Check if input data is of type astropy.units.Quantity
            if not isinstance(wavelength, Quantity):
                raise Exception("Wavelength must be of type astropy.units.Quantity")
            if not isinstance(flux, Quantity):
                raise Exception("Flux must be of type astropy.units.Quantity")
            if uncertainty is not None and not isinstance(uncertainty, Quantity):
                raise Exception("Uncertainty must be of type astropy.units.Quantity")

            # Convert flux and uncertainty to Jansky
            flux = flux.to(u.Jy, equivalencies=u.spectral_density(wavelength))
            if uncertainty is None:
                uncertainty = np.empty(len(flux))
                uncertainty[:] = np.nan
            else:
                uncertainty = uncertainty.to(u.Jy, equivalencies=u.spectral_density(wavelength))

            # Convert wavelength to micron
            wavelength = wavelength.to(u.um, equivalencies=u.spectral())

            self.create_table(wavelength, flux, uncertainty)
        elif spectrum:
            wavelength = spectrum.spectral_axis

            # Convert flux and uncertainty to Jansky
            flux = spectrum.flux.to(u.Jy, equivalencies=u.spectral_density(wavelength))
            uncertainty = spectrum.uncertainty
            if uncertainty is None:
                uncertainty = np.empty(len(flux)) * u.Jy
                uncertainty[:] = np.nan
            else:
                uncertainty = uncertainty.array * u.Jy
                uncertainty = uncertainty.to(u.Jy, equivalencies=u.spectral_density(wavelength))

            # Convert wavelength to micron
            wavelength = wavelength.to(u.um, equivalencies=u.spectral())

            self.create_table(wavelength, flux, uncertainty)
        else:
            self.data = Table(names=["Wavelength", "Flux", "Uncertainty"], dtype=["f", "f", "f"])
            self.photometry = True

    def add(self, filter_id, magnitude, error=np.nan, band=None):
        """
        Add photometric data to the WaveFlux instance.

        Parameters:
        - filter_id (str): Identifier or name of the filter or photometric band suffixed with the magnitude system ('/AB' or '/Vega').
        - magnitude (float): Magnitude value for the given filter or band.
        - error (float, optional): Magnitude measurement error. Default is NaN.
        - band (str, optional): Identifier for the band corresponding to the filter, if applicable.

        Note:
        - The method calculates flux and its uncertainty based on the provided magnitude and error.
        - If the filter information is available in the internal cache, it uses cached values.
        - If not cached, the method retrieves filter information from an external source and caches it.
        - The wavelength and zeropoint for the filter are used to calculate flux.
        - The calculated flux and its upper and lower bounds are added to the WaveFlux instance.

        Example:
        ```
        # Add photometric data for the Gaia BP filter
        wave_flux.add('GAIA/GAIA3.Gbp/Vega', 12.0, 0.001, 'Gaia BP')
        ```
        """
        if np.isnan(magnitude):
            # print(f"{filter_id} magnitude is NaN and has been skipped")
            return

        file_path = join(tempfile.gettempdir(), "filter_info.json")
        if not self.filter_info:
            try:
                self.filter_info = json.load(open(file_path, "r"))
            except:
                pass

        if filter_id in self.filter_info:
            zeropoint, wavelength = self.filter_info[filter_id]
        else:
            zeropoint, wavelength = retrieve_filter_info_by_name(filter_id)
            self.filter_info[filter_id] = (zeropoint, wavelength)
            try:
                json.dump(self.filter_info, open(file_path, "w"))
            except:
                pass

        wavelength *= u.um
        flux = magnitude_to_flux(zeropoint, magnitude)
        uncertainty = flux - magnitude_to_flux(zeropoint, magnitude + error)

        self.data.add_row([wavelength, flux, uncertainty])

        self.used_photometry[band] = [magnitude, error]

        if band:
            self.used_bands.append(band)

    def create_table(self, wavelength, flux, uncertainty):
        columns = [wavelength, flux, uncertainty]
        self.data = Table(columns, names=["Wavelength", "Flux", "Uncertainty"], dtype=["f", "f", "f"])

    def signal_to_noise(self):
        """
        Calculate the signal-to-noise ratio (SNR) for the flux data in the WaveFlux instance.

        This method computes the SNR by dividing the mean flux by the mean uncertainty.
        It returns the SNR value, which is a measure of the quality of the spectral data.

        Returns:
        float: The calculated signal-to-noise ratio (SNR).
        """
        flux = self.data["Flux"]
        uncertainty = self.data["Uncertainty"]
        if np.isnan(flux).all() or np.isnan(uncertainty).all():
            return np.nan
        return np.nanmean(abs(flux)) / np.nanmean(abs(uncertainty))

    def mask_zeros(self, mask_first_n_values=0, mask_last_n_values=0):
        """
        Mask the zero values in the flux and uncertainty data within the WaveFlux instance.

        This method masks the zero values in the flux and uncertainty data within the current
        WaveFlux instance. It updates the instance with the masked data, replacing zero values
        with NaN.

        Parameters:
        mask_first_n_values (int): Optionally, this can be used to mask the first N values in the flux and uncertainty arrays.
        mask_last_n_values (int): Optionally, this can be used to mask the last N values in the flux and uncertainty arrays.

        Returns:
        tuple: A tuple containing the total count of flux values and the count of valid (non-NaN) flux values.
        """
        wavelength = self.data["Wavelength"]
        flux = self.data["Flux"]
        uncertainty = self.data["Uncertainty"]

        # Identify zero values
        mask = flux == 0 | np.isfinite(flux)

        # If mask_first_n_values or mask_last_n_values are specified, mask the first and last N values
        if mask_first_n_values > 0:
            mask[:mask_first_n_values] = True
        if mask_last_n_values > 0:
            mask[-mask_last_n_values:] = True

        total_count = flux.size

        # Replace zero values with NaN
        wavelength[mask] = np.nan
        flux[mask] = np.nan
        uncertainty[mask] = np.nan

        valid_count = np.sum(~np.isnan(flux))

        self.create_table(wavelength, flux, uncertainty)

        return total_count, valid_count

    def split(self, wave_ranges):
        """
        Split a WaveFlux instance into multiple parts based on specified wavelength ranges.

        This method splits the WaveFlux instance into multiple parts, each corresponding to
        a specified wavelength range defined by a list of (min_wave, max_wave) tuples. It uses
        the 'trim' method of the WaveFlux instance to extract each part.

        Parameters:
        wave_ranges (list): A list of (min_wave, max_wave) tuples, defining the wavelength
            ranges for splitting the WaveFlux instance.

        Returns:
        list: A list of spectrum parts, each represented as a tuple of wavelength and flux arrays.
        """
        parts = []
        for wave_range in wave_ranges:
            min_wave, max_wave = wave_range
            parts.append(self.trim(min_wave, max_wave))
        return parts

    def align_flux(self):
        """
        Aligns the flux of a spectrum by normalizing it to a model fit.

        This method normalizes the flux of a spectrum using a Gaussian-like model.
        It fits the model to the spectrum to estimate a scaling factor, which is
        then used to normalize the flux values.

        The fitting process assumes that the spectrum can be approximated by a
        Gaussian-like profile and uses the `curve_fit` function from `scipy.optimize`
        to perform the fit. The scaling factor is determined from the amplitude of
        the fit.

        Parameters:
        -----------
        None

        Returns:
        --------
        None
            The method modifies the `Flux` column of the `data` attribute in place,
            normalizing it based on the calculated scaling factor.
        """
        wavelength = np.array(self.data["Wavelength"])
        flux = np.array(self.data["Flux"])
        self.data["Flux"] = align_flux(wavelength, flux)

    def merge(self, others):
        """
        Merge multiple WaveFlux instances into a single instance.

        This method merges the current WaveFlux instance with a list of other WaveFlux
        instances to create a single merged instance. It combines the wavelength and flux
        data of all instances and creates a new WaveFlux instance with the merged data.

        Parameters:
        others (list): A list of WaveFlux instances to be merged with the current instance.

        Returns:
        None
        """
        parts = []
        parts.append((self.data["Wavelength"], self.data["Flux"]))
        for other in others:
            parts.append((other.data["Wavelength"], other.data["Flux"]))
        wavelength, flux = merge(parts)
        parts = []
        parts.append((self.data["Wavelength"], self.data["Uncertainty"]))
        for other in others:
            parts.append((other.data["Wavelength"], other.data["Uncertainty"]))
        _, uncertainty = merge(parts)
        self.create_table(wavelength, flux, uncertainty)

    def trim(self, min_wave=None, max_wave=None):
        """
        Trim the data within the WaveFlux instance to a specified wavelength range.

        This method trims the wavelength and flux data within the current WaveFlux instance
        to a specified wavelength range defined by 'min_wave' and 'max_wave'. It also trims
        the lower and upper uncertainty data accordingly and updates the WaveFlux instance
        with the trimmed data.

        Parameters:
        min_wave (float): The minimum wavelength value of the trimming range.
        max_wave (float): The maximum wavelength value of the trimming range.

        Returns:
        None
        """
        wavelength = self.data["Wavelength"]
        if min_wave is None:
            min_wave = np.nanmin(wavelength)
        if max_wave is None:
            max_wave = np.nanmax(wavelength)
        trimmed_wave, trimmed_flux = trim(wavelength, self.data["Flux"], min_wave, max_wave)
        _, trimmed_unc = trim(wavelength, self.data["Uncertainty"], min_wave, max_wave)
        self.create_table(trimmed_wave, trimmed_flux, trimmed_unc)

    def smooth(self, width):
        """
        Smooth the flux and uncertainty data within the WaveFlux instance.

        This method applies a smoothing operation to the flux and uncertainty data within
        the current WaveFlux instance using a specified 'width'. It updates the instance
        with the smoothed data.

        Parameters:
        width (float): The width of the smoothing window.

        Returns:
        None
        """
        wavelength = self.data["Wavelength"].quantity
        flux = smooth(self.data["Flux"].quantity, width)
        uncertainty = smooth(self.data["Uncertainty"].quantity, width)
        self.create_table(wavelength, flux, uncertainty)

    def normalize(self, reference):
        """
        Normalize the flux and uncertainty data within the WaveFlux instance.

        This method normalizes the flux and uncertainty data within the current WaveFlux instance
        based on a reference WaveFlux instance. The method updates the instance with the normalized data.

        Parameters:
        reference (WaveFlux instance): A reference WaveFlux instance to normalize against.

        Returns:
        None
        """
        ref_wavelength = reference.data["Wavelength"]
        ref_flux = reference.data["Flux"]
        wavelength = self.data["Wavelength"]
        flux = self.data["Flux"]
        uncertainty = self.data["Uncertainty"]
        flux, uncertainty = normalize(ref_wavelength, ref_flux, wavelength, flux, uncertainty)
        self.create_table(wavelength, flux, uncertainty)

    def normalize_at_wavelength(self, value):
        """
        Normalize the flux at a specific wavelength value within the WaveFlux instance.

        This method normalizes the flux and uncertainty data within the current WaveFlux instance
        by dividing it by the flux value at the specified wavelength value ('value'). It updates
        the instance with the normalized data.

        Parameters:
        value (float): The wavelength value at which the flux normalization is performed.

        Returns:
        None
        """
        self.normalized = True
        wavelength = self.data["Wavelength"]
        flux = normalize_at_wavelength(wavelength, self.data["Flux"], value)
        ratio = np.nanmean(flux) / np.nanmean(self.data["Flux"])
        uncertainty = ratio * self.data["Uncertainty"]
        self.create_table(wavelength, flux, uncertainty)

    def subtract_continuum(self, degree=3):
        """
        Subtract the continuum from the spectrum.

        Parameters:
            wavelengths (array-like): Array of wavelengths.
            spectrum (array-like): Array of spectral intensities.
            continuum (array-like): Array of continuum values.

        Returns:
            array-like: Resulting spectrum after subtracting the continuum.
        """
        wavelength = self.data["Wavelength"]
        flux = self.data["Flux"]
        uncertainty = self.data["Uncertainty"]
        continuum = estimate_continuum(wavelength, flux, degree)
        self.create_table(wavelength, flux - continuum, uncertainty)

    def shift(self, reference):
        """
        Shift the flux of the WaveFlux instance to match a reference WaveFlux instance.

        This method shifts the flux data within the current WaveFlux instance to match the
        flux of a reference WaveFlux instance. It updates the instance with the shifted data.

        Parameters:
        reference (WaveFlux instance): A reference WaveFlux instance whose flux will be used
            for shifting.

        Returns:
        None
        """
        data = reference.data
        wavelength = self.data["Wavelength"]
        flux = self.data["Flux"]
        uncertainty = self.data["Uncertainty"]
        scaled_flux = shift(data["Wavelength"], data["Flux"], wavelength, flux)
        self.create_table(wavelength, scaled_flux, uncertainty)

    def scale_to_distance(self, value, error, new_distance=10, parallax=True):
        """
        Scale the flux values of the current WaveFlux instance to a new distance.

        This method scales the flux values and associated uncertainties of the current WaveFlux instance to a new distance
        using the inverse square law, taking into account the original flux, its error, the original distance, its error,
        and the desired new distance. It updates the instance with the scaled data.

        Parameters:
        -----------
        distance : float
            The original distance in parsecs at which flux measurements were taken.
        distance_error : float
            The error associated with the original distance measurements (parsecs).
        new_distance : float, optional
            The desired new distance in parsecs to which flux measurements should be scaled.
            Default is 10 parsecs.

        Returns:
        --------
        None
        """
        if parallax:
            distance, distance_error = parallax_to_distance(value, error)
        else:
            distance, distance_error = value, error

        wavelength = self.data["Wavelength"]
        flux = self.data["Flux"]
        flux_error = self.data["Uncertainty"]
        flux, uncertainty = scale_to_distance(flux, flux_error, distance, distance_error, new_distance)
        self.create_table(wavelength, flux, uncertainty)
