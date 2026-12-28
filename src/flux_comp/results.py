"""Structured fit and simulation results."""

from dataclasses import dataclass, field

import numpy as np

from .waveflux import WaveFlux


@dataclass(frozen=True)
class FitSummary:
    """Scalar diagnostics for one template and band selection at fit time."""

    label: str
    statistic: float
    scale_factor: float
    offset: float
    degrees_of_freedom: int
    wavelength_range: tuple[float, float]
    omitted_bands: tuple[str, ...]


@dataclass(frozen=True, eq=False)
class FitResult:
    """Best fit with observed minus fitted flux on the scored wavelength grid."""

    best_match: "WaveFlux"
    metric: str
    ranking: tuple[FitSummary, ...]
    wavelengths: np.ndarray = field(repr=False)
    residuals: np.ndarray = field(repr=False)


    @property
    def statistic(self) -> float:
        return self.ranking[0].statistic

    @property
    def scale_factor(self) -> float:
        return self.ranking[0].scale_factor

    @property
    def offset(self) -> float:
        return self.ranking[0].offset

    @property
    def degrees_of_freedom(self) -> int:
        return self.ranking[0].degrees_of_freedom

    @property
    def wavelength_range(self) -> tuple[float, float]:
        return self.ranking[0].wavelength_range

    @property
    def omitted_bands(self) -> tuple[str, ...]:
        return self.ranking[0].omitted_bands


@dataclass(frozen=True)
class DistributionSummary:
    """Population moments and central percentile interval across successful fits."""

    mean: float
    std: float
    median: float
    lower: float
    upper: float


@dataclass(frozen=True)
class MonteCarloResult:
    """Selection frequencies are grouped by label and conditional on success."""

    template: "WaveFlux | None"
    successful_iterations: int
    failed_iterations: int
    confidence_level: float
    template_frequencies: dict[str, float]
    parameters: dict[str, DistributionSummary]
    statistic: DistributionSummary | None
