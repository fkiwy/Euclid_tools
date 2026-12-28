"""Flux, magnitude, coordinate and distance conversions."""

import math

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord


def create_obj_name(ra_deg, dec_deg):
    coord = SkyCoord(ra=ra_deg, dec=dec_deg, unit="deg", frame="icrs")
    ra_str = coord.ra.to_string(unit="hour", sep="", precision=2, pad=True)[:4]
    dec_str = coord.dec.to_string(unit="deg", sep="", precision=2, alwayssign=True, pad=True)[:5]
    return f"J{ra_str}{dec_str}"


def flux_to_flux_lambda(wavelength, flux, density_unit):
    """
    Convert flux to flux per unit wavelength at a given wavelength.

    This function converts a flux with arbitrary units to flux density per unit wavelength
    using the provided wavelength. Both the input wavelength and flux can be in any valid
    astropy units.

    Parameters:
    wavelength (astropy.units.quantity.Quantity): The wavelength at which the flux is measured,
        specified in astropy-compatible units.
    flux (astropy.units.quantity.Quantity): The flux with arbitrary astropy-compatible units.

    Returns:
    astropy.units.quantity.Quantity: The flux density per unit wavelength in erg/s/cm^2/Ångstrom.
    """
    return flux.to(u.erg / u.s / u.cm ** 2 / density_unit, equivalencies=u.spectral_density(wavelength))


def magnitude_to_flux_lambda(zeropoint, wavelength, magnitude, density_unit=u.AA):
    """
    Convert magnitude to flux per unit wavelength at a given wavelength.

    This function converts a magnitude to flux density per unit wavelength in erg/s/cm^2/Ångstrom
    using the provided zero point magnitude and wavelength.

    Parameters:
    zeropoint (float): The zero point magnitude for the filter.
    wavelength (astropy.units.quantity.Quantity): The wavelength at which the magnitude is measured,
        specified in astropy-compatible units.
    magnitude (float): The magnitude to be converted to flux per unit wavelength.

    Returns:
    astropy.units.quantity.Quantity: The flux density per unit wavelength in erg/s/cm^2/Ångstrom.
    """
    flux = magnitude_to_flux(zeropoint, magnitude)
    return flux_to_flux_lambda(wavelength, flux, density_unit)


def magnitude_to_flux(zeropoint, magnitude):
    """
    Convert magnitude to flux using the zero point and wavelength.

    This function converts a magnitude to flux in units of Jansky (Jy) using the
    provided zero point and wavelength.

    Parameters:
    zeropoint (float): The zero point magnitude for the filter.
    magnitude (float): The magnitude to be converted to flux.

    Returns:
    astropy.units.quantity.Quantity: The flux in Jansky (Jy) as an Astropy Quantity.
    """
    return 10 ** (-0.4 * magnitude) * zeropoint * u.Jy


def scale_to_distance(flux, flux_error, distance, distance_error, new_distance=10):
    """
    Scale flux values of a spectrum to a new distance.

    This function scales input flux values to a new distance using the inverse square law,
    taking into account the original flux, its error, the original distance, its error, and the
    desired new distance.

    Parameters:
    -----------
    flux : float or array-like
        Original flux measurements.

    flux_error : float or array-like
        Error associated with the original flux measurements.

    distance : float or array-like
        Original distance in parsecs at which flux measurements were taken.

    distance_error : float or array-like
        Error associated with the original distance measurements (parsecs).

    new_distance : float, optional
        Desired new distance in parsecs to which flux measurements should be scaled.
        Default is 10 parsecs.

    Returns:
    --------
    scaled_flux : float or array-like
        Scaled flux measurements at the new distance.

    scaled_flux_error : float or array-like
        Error associated with the scaled flux measurements at the new distance.
    """
    scaled_flux = flux * (distance / new_distance) ** 2
    scaled_flux_error = np.sqrt(((distance / new_distance) ** 2 * flux_error) ** 2 + (2 * (1 / new_distance) ** 2 * flux * distance * distance_error) ** 2)
    return scaled_flux, scaled_flux_error


def calculate_separation(target_ra, target_dec, catalog_ra, catalog_dec):
    """
    Calculate the angular separation between a target position and catalog positions.

    This function computes the angular separation, in arcseconds, between a target
    position defined by its right ascension (RA) and declination (Dec) and a set
    of catalog positions defined by their RA and Dec coordinates.

    Parameters:
    target_ra (float): The right ascension (RA) of the target position in degrees.
    target_dec (float): The declination (Dec) of the target position in degrees.
    catalog_ra (numpy.ndarray): Array of RA coordinates for the catalog positions in degrees.
    catalog_dec (numpy.ndarray): Array of Dec coordinates for the catalog positions in degrees.

    Returns:
    numpy.ndarray: An array of angular separations in arcseconds between the target
    position and each catalog position.
    """
    target_coords = SkyCoord([target_ra * u.deg], [target_dec * u.deg])
    catalog_coords = SkyCoord(catalog_ra, catalog_dec, unit="deg")
    return target_coords.separation(catalog_coords).arcsec


def parallax_to_distance(plx, e_plx):
    """
    Converts parallax to distance and calculates the corresponding uncertainty in distance.

    This function computes the distance (in parsecs) from the parallax (in milliarcseconds)
    using the formula:
    d = 1000 / p
    where d is the distance in parsecs and p is the parallax in milliarcseconds.
    It also computes the uncertainty in distance using error propagation:
    e_d = sqrt((1000 / p^2 * e_p)^2)
    where e_p is the uncertainty in the parallax.

    Parameters
    ----------
    plx : float
        The parallax in milliarcseconds (mas).

    e_plx : float
        The uncertainty in the parallax (in milliarcseconds).

    Returns
    -------
    dist : float
        The calculated distance in parsecs.

    e_dist : float
        The calculated uncertainty in the distance (in parsecs).

    Notes
    -----
    - The input parallax `plx` should be given in milliarcseconds (mas), and the output
      distance `dist` will be in parsecs.
    - The uncertainty in distance `e_dist` is computed using standard error propagation
      based on the parallax uncertainty `e_plx`.
    """
    dist = 1000 / plx
    e_dist = math.sqrt(pow((1000 / plx ** 2) * e_plx, 2))
    return dist, e_dist
