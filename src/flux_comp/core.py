"""Compatibility imports for the original flux_comp.core API.

New implementations live in the individual modules listed below.
"""

from .conversions import (
    calculate_separation,
    create_obj_name,
    flux_to_flux_lambda,
    magnitude_to_flux,
    magnitude_to_flux_lambda,
    parallax_to_distance,
    scale_to_distance,
)
from .features import Features
from .filters import (
    FilterID,
    SVO_URL,
    retrieve_filter_info_by_facility,
    retrieve_filter_info_by_instrument,
    retrieve_filter_info_by_name,
)
from .results import (
    DistributionSummary,
    FitResult,
    FitSummary,
    MonteCarloResult,
)
from .sed import SED
from .spectra import (
    align_flux,
    curve_model,
    determine_overlapping_wavelength_range,
    estimate_continuum,
    merge,
    normalize,
    normalize_at_wavelength,
    shift,
    smooth,
    trim,
)
from .templates import TemplateProvider
from .waveflux import WaveFlux

__all__ = [
    "DistributionSummary",
    "Features",
    "FilterID",
    "FitResult",
    "FitSummary",
    "MonteCarloResult",
    "SED",
    "SVO_URL",
    "TemplateProvider",
    "WaveFlux",
    "align_flux",
    "calculate_separation",
    "create_obj_name",
    "curve_model",
    "determine_overlapping_wavelength_range",
    "estimate_continuum",
    "flux_to_flux_lambda",
    "magnitude_to_flux",
    "magnitude_to_flux_lambda",
    "merge",
    "normalize",
    "normalize_at_wavelength",
    "parallax_to_distance",
    "retrieve_filter_info_by_facility",
    "retrieve_filter_info_by_instrument",
    "retrieve_filter_info_by_name",
    "scale_to_distance",
    "shift",
    "smooth",
    "trim",
]
