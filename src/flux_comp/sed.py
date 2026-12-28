"""Spectral energy distribution collection and unit conversion."""

import warnings

import astropy.units as u

from .conversions import flux_to_flux_lambda
from .fitting import _FittingMixin
from .metrics import _MetricsMixin
from .plotting import _PlottingMixin
from .uncertainty import _UncertaintyMixin


class SED(_FittingMixin, _MetricsMixin, _UncertaintyMixin, _PlottingMixin):
    """Collect spectra, fit templates and plot results."""

    def __init__(self, target_name=None):
        warnings.simplefilter("ignore", category=Warning)
        self.target_name = target_name
        self.flux_unit = u.Jy
        self.data = []
        self.results = []
        self._diagnostics = None

    def add(self, waveflux):
        waveflux.data.sort("Wavelength")
        self.data.append(waveflux)

    def to_flux_lambda(self, density_unit=u.AA, normalize_at_wavelength=None, subtract_continuum=None):
        for waveflux in self.data:
            data = waveflux.data
            wavelength = data["Wavelength"].value * u.um
            data["Flux"] = flux_to_flux_lambda(wavelength, data["Flux"].value * u.Jy, density_unit)
            data["Uncertainty"] = flux_to_flux_lambda(wavelength, data["Uncertainty"].value * u.Jy, density_unit)
            if normalize_at_wavelength:
                waveflux.normalize_at_wavelength(normalize_at_wavelength)
            if subtract_continuum:
                waveflux.subtract_continuum(subtract_continuum)
            self.flux_unit = u.erg / u.s / u.cm ** 2 / density_unit

    def get_reference(self):
        return self.data[0]

    def get_best_match(self):
        return self.data[1]
