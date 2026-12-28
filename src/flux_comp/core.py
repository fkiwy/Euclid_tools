import inspect
import itertools
import json
import math
import multiprocessing
import os
import re
import subprocess
import sys
import tempfile
import warnings
from collections import Counter
from copy import copy, deepcopy
from functools import partial
from dataclasses import dataclass, field
from io import BytesIO
from os.path import isfile, join

import astropy.units as u
import flux_comp.uhs as uhs
import matplotlib.pyplot as plt
import numpy as np
import requests
from astropy.coordinates import SkyCoord
from astropy.io import ascii, fits
from astropy.io.votable import parse, parse_single_table
from astropy.table import Table
from astropy.units import Quantity
from astroquery.sdss import SDSS
from astroquery.ukidss import Ukidss
from astroquery.vizier import Vizier
from astroquery.vsa import Vsa
from scipy.interpolate import PchipInterpolator
from scipy.optimize import curve_fit

def _matplotlib_array(values):
    """Copy numeric plotting values/masks without Astropy Column subclasses.

    Matplotlib's polygon stacking can produce malformed MaskedColumn objects.
    Values are already in the SED display units; this changes only the container.
    """
    return np.ma.array(np.asarray(values), mask=np.ma.getmaskarray(values),
                       copy=True, subok=False)


SVO_URL = "http://svo2.cab.inta-csic.es/theory/fps3/fps.php"

from enum import Enum


class FilterID(Enum):
    # Gaia DR3
    GAIA_BP = "GAIA/GAIA3.Gbp/Vega"
    GAIA_G = "GAIA/GAIA3.G/Vega"
    GAIA_RP = "GAIA/GAIA3.Grp/Vega"

    # Pan-STARRS PS1
    PS1_G = "PAN-STARRS/PS1.g/AB"
    PS1_R = "PAN-STARRS/PS1.r/AB"
    PS1_I = "PAN-STARRS/PS1.i/AB"
    PS1_Z = "PAN-STARRS/PS1.z/AB"
    PS1_Y = "PAN-STARRS/PS1.y/AB"

    # CTIO DECam
    DECAM_G = "CTIO/DECam.g/AB"
    DECAM_R = "CTIO/DECam.r/AB"
    DECAM_I = "CTIO/DECam.i/AB"
    DECAM_Z = "CTIO/DECam.z/AB"
    DECAM_Y = "CTIO/DECam.y/AB"

    # Sloan SDSS
    SDSS_U = "SLOAN/SDSS.u/AB"
    SDSS_G = "SLOAN/SDSS.g/AB"
    SDSS_R = "SLOAN/SDSS.r/AB"
    SDSS_I = "SLOAN/SDSS.i/AB"
    SDSS_Z = "SLOAN/SDSS.z/AB"

    # 2MASS
    TWOMASS_J = "2MASS/2MASS.J/Vega"
    TWOMASS_H = "2MASS/2MASS.H/Vega"
    TWOMASS_K = "2MASS/2MASS.Ks/Vega"

    # UKIRT UKIDSS
    UKIRT_Y = "UKIRT/UKIDSS.Y/Vega"
    UKIRT_J = "UKIRT/UKIDSS.J/Vega"
    UKIRT_H = "UKIRT/UKIDSS.H/Vega"
    UKIRT_K = "UKIRT/UKIDSS.K/Vega"

    # Paranal VISTA
    VISTA_Y = "Paranal/VISTA.Y/Vega"
    VISTA_J = "Paranal/VISTA.J/Vega"
    VISTA_H = "Paranal/VISTA.H/Vega"
    VISTA_K = "Paranal/VISTA.Ks/Vega"

    # WISE
    W1 = "WISE/WISE.W1/Vega"
    W2 = "WISE/WISE.W2/Vega"
    W3 = "WISE/WISE.W3/Vega"
    W4 = "WISE/WISE.W4/Vega"


def _sorted_spectrum(source):
    """Keep inputs read-only and avoid a table sort on already ordered spectra."""
    obj = copy(source)
    data = source.data
    obj.create_table(data["Wavelength"], data["Flux"], data["Uncertainty"])
    wave = _values(obj.data["Wavelength"])
    if not np.all(wave[:-1] <= wave[1:]):
        obj.data.sort("Wavelength")
    return obj


def _references(source, omit):
    if not source.photometry or omit <= 0:
        yield _sorted_spectrum(source)
        return
    bands = source.used_bands
    photometry = list(source.used_photometry.items())
    for count in range(1, min(omit + 1, len(bands))):
        for indices in itertools.combinations(range(len(bands)), len(bands) - count):
            subset = copy(source)
            subset.data = source.data[list(indices)]
            subset.used_bands = [bands[i] for i in indices]
            subset.used_photometry = dict(photometry[i] for i in indices)
            yield _sorted_spectrum(subset)


class _PreparedTemplate:
    """One sorted template, optionally interpolated once for a fixed simulation grid."""

    def __init__(self, source, grid=None):
        self.source = _sorted_spectrum(source)
        data = self.source.data
        wave = _values(data["Wavelength"])
        self.finite = np.isfinite(wave)
        self.wave = wave[self.finite]
        self.flux = _values(data["Flux"])[self.finite]
        self.cached = None
        if grid is not None:
            self.cached = self.align(grid)

    def align(self, grid):
        if self.cached is not None:
            return self.cached
        if not self.wave.size:
            return None
        overlap = np.isfinite(grid) & (grid >= self.wave[0]) & (grid <= self.wave[-1])
        if not overlap.any():
            return None
        points = grid[overlap]
        if np.array_equal(points, self.wave) and np.all(np.diff(points) > 0):
            return overlap, self.flux
        return overlap, np.interp(points, self.wave, self.flux)

    def fitted(self, scale, offset, bounds, normalize):
        template = copy(self.source)
        data = self.source.data
        if bounds is not None:
            lo = self.wave.searchsorted(bounds[0], side="right") - 1
            hi = self.wave.searchsorted(bounds[1]) + 1
            data = data[self.finite][lo:hi]
        template.data = data.copy()
        if normalize:
            template.data["Flux"] = scale * data["Flux"].astype(float) + offset
            template.data["Uncertainty"] = abs(scale) * data["Uncertainty"].astype(float)
        return template


def _values(column):
    if type(column) is np.ndarray:
        return np.asarray(column, dtype=float)
    return np.ma.asarray(column, dtype=float).filled(np.nan)


def _validate_errors(uncertainty_floor, fallback_fraction):
    if not np.isfinite(uncertainty_floor) or uncertainty_floor < 0:
        raise ValueError("uncertainty_floor must be finite and nonnegative")
    if fallback_fraction is not None and (not np.isfinite(fallback_fraction) or fallback_fraction <= 0):
        raise ValueError("fallback_fraction must be positive and finite or None")


def _effective_errors(observed, errors, valid, floor, fallback):
    if valid.any() and np.isnan(errors).all() and fallback is not None:
        errors = np.full_like(observed, fallback * np.median(np.abs(observed[valid])))
    return np.where(errors >= 0, np.maximum(errors, floor), np.nan)


def _samples(observed, errors, model, metric, weighted, floor, fallback):
    """Use identical samples for fitting and scoring, without changing input columns."""
    observed, errors, model = map(_values, (observed, errors, model))
    valid = np.isfinite(observed) & np.isfinite(model)
    if weighted or metric in ("reduced-chi2", "student-t", "mahalanobis-distance"):
        errors = _effective_errors(observed, errors, valid, floor, fallback)
        valid &= np.isfinite(errors) & (errors > 0)
    return observed[valid], errors[valid], model[valid], valid


def _fit_scale(y, sigma, x, method, fit_offset):
    """Fit one model, or a stack for scale-only weighted fitting."""
    if method == "legacy":
        if x.mean() == 0:
            return None
        scale = abs(y.mean() / x.mean())
        return scale, np.mean(y - scale * x)

    # Relative weights avoid overflow for very small absolute flux errors.
    weights = (sigma.min() / sigma) ** 2
    x0 = np.average(x, weights=weights) if fit_offset else 0.0
    y0 = np.average(y, weights=weights) if fit_offset else 0.0
    if fit_offset and np.ptp(x) == 0:
        return None
    denominator = np.sum(weights * (x - x0) ** 2, axis=-1)
    if np.any(denominator == 0):
        return None
    scale = np.sum(weights * (x - x0) * (y - y0), axis=-1) / denominator
    return scale, y0 - scale * x0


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


def _distribution(values, confidence):
    tail = (1 - confidence) / 2
    lower, median, upper = np.quantile(values, [tail, 0.5, 1 - tail])
    return DistributionSummary(np.mean(values), np.std(values), median, lower, upper)


def _dense_models(reference, templates, options):
    """Batch complete weighted chi-square grids with bounded temporary storage."""
    if (options["metric"] != "reduced-chi2" or options["normalization"] != "weighted"
            or not options["normalize"] or options["fit_offset"] or len(templates) < 2):
        return None
    data = reference.data
    if (len(data) < 2 or len(data) * len(templates) > 1_000_000
            or not np.all(np.diff(_values(data["Wavelength"])) > 0)
            or not np.isfinite(_values(data["Flux"])).all()):
        return None
    if any(t.cached is None or not t.cached[0].all()
           or not np.isfinite(t.cached[1]).all() for t in templates):
        return None
    return np.stack([t.cached[1] for t in templates])


def _simulate(seeds, reference, templates, options):
    """Use a separate SED and random stream for each draw, independent of scheduling."""
    sample = deepcopy(reference)
    flux = _values(sample.data["Flux"])
    errors = _values(sample.data["Uncertainty"])
    models = _dense_models(reference, templates, options)
    # Match the float32 conversion performed by WaveFlux.create_table.
    sigma = errors.astype(np.float32).astype(float)
    if not np.all(np.isfinite(sigma) & (sigma > 0)):
        models = None
    matches = []
    for seed in seeds:
        sample.data["Flux"] = np.random.default_rng(seed).normal(flux, errors)
        sed = SED()
        candidates = templates
        if models is not None:
            y = _values(sample.data["Flux"]).astype(np.float32).astype(float)
            fit = _fit_scale(y, sigma, models, "weighted", False)
            if fit is not None:
                scores = sed._score(y, sigma, models * fit[0][:, None], "reduced-chi2", 1)
                if np.isfinite(scores).all():
                    candidates = [templates[np.argmin(scores)]]
        matches.append(sed.compare(sample, candidates, retain_results=False, **options))
    return matches


def _mean_template(matches):
    """Align heterogeneous template grids without extrapolating beyond coverage."""
    grids = [_values(m.data["Wavelength"]) for m in matches]
    fluxes = [_values(m.data["Flux"]) for m in matches]
    grid = grids[0]
    if any(not np.array_equal(grid, other) for other in grids[1:]):
        grid = np.unique(np.concatenate(grids))
        grid = grid[np.isfinite(grid)]
        fluxes = [np.interp(grid, w[np.isfinite(w)], f[np.isfinite(w)],
                            left=np.nan, right=np.nan) for w, f in zip(grids, fluxes)]
    stack = np.ma.masked_invalid(np.stack(fluxes))
    template = matches[0]
    template.create_table(grid, stack.mean(axis=0).filled(np.nan),
                          stack.std(axis=0).filled(np.nan))
    if any(m.label != template.label for m in matches):
        template.label = "Monte Carlo mean"
    return template


@dataclass
class _FitDiagnostics:
    wavelength: np.ndarray
    residual: np.ndarray
    sigma: np.ndarray
    valid: np.ndarray
    metric: str
    summary: FitSummary

    def draw(self, main, panel, highlight):
        wave = self.wavelength
        if highlight and len(wave) > 1:
            edges = np.r_[wave[0], (wave[1:] + wave[:-1]) / 2, wave[-1]]
            boundaries = np.flatnonzero(np.diff(np.r_[False, ~self.valid, False]))
            for start, stop in boundaries.reshape(-1, 2):
                for axis in (main, panel):
                    axis.axvspan(edges[start], edges[stop], color="#8998a8",
                                 alpha=0.19, lw=0, zorder=-2)
        usable = np.isfinite(self.sigma) & (self.sigma > 0)
        if usable.any():
            values = self.residual[usable] / self.sigma[usable]
            panel.axhspan(-1, 1, color="#dcefeb", lw=0, zorder=-1)
            panel.set_ylabel("Residual (σ)")
        else:
            usable = np.ones_like(self.residual, dtype=bool)
            values = self.residual
            panel.set_ylabel("Residual (fit units)")
        panel.axhline(0, color="#527084", lw=0.8)
        panel.scatter(wave[self.valid][usable], values, s=8, color="#116b73", linewidths=0)
        limit = max(abs(v) for v in panel.get_ylim())
        panel.set_ylim(-limit, limit)
        row = self.summary
        name = r"$\chi^2_\nu$" if self.metric == "reduced-chi2" else self.metric
        text = (f"{row.label}    ·    {name} = {row.statistic:.3g}    ·    "
                f"dof = {row.degrees_of_freedom}    ·    scale = {row.scale_factor:.4g}"
                f"    ·    offset = {row.offset:.3g}")
        panel.set_title(text, loc="left", fontsize=9, color="#345568", pad=8)


_PLOT_STYLE = {
    "font.family": "DejaVu Sans", "font.size": 10, "text.usetex": False,
    "mathtext.fontset": "dejavusans", "axes.formatter.use_mathtext": True,
    "axes.spines.top": False, "axes.spines.right": False, "axes.axisbelow": True,
    "axes.edgecolor": "#a7b6c3", "axes.labelcolor": "#223e53",
    "xtick.color": "#41596c", "ytick.color": "#41596c",
    "legend.edgecolor": "#dae2e8", "legend.framealpha": 0.94,
}


class SED:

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

    def compare_with_uncertainties(
            self, reference, templates, number_of_bands_to_omit=0, trim_wave=False,
            verbose=True, multi_processing=True, iterations=100, parameter_keys=None, *,
            random_state=None, n_jobs=None, confidence_level=0.68, metric="reduced-chi2",
            normalize=True, normalization="legacy", fit_offset=False,
            uncertainty_floor=0.0, fallback_fraction=0.2, return_result=False
    ) -> "WaveFlux | MonteCarloResult | None":
        """Fit independent Gaussian perturbations of the reference.

        Supply an integer random_state for reproducible draws. A positive n_jobs
        sets the worker count, -1 or None uses available CPUs. multi_processing=False
        always runs serially. Fitting options follow compare(). Missing errors use
        the original reference median when all are missing. Otherwise invalid
        samples are excluded from every draw.

        The default returns a WaveFlux with mean flux and population scatter,
        or None if no fits succeeded. Set return_result=True for a MonteCarloResult
        including failed draw counts, label frequencies, and central intervals at
        confidence_level for the score and numeric model parameters in parameter_keys.
        """
        for name, value in (("iterations", iterations), ("n_jobs", n_jobs)):
            if name == "n_jobs" and value is None:
                continue
            if isinstance(value, bool) or not isinstance(value, (int, np.integer)) or (
                    value < 1 and not (name == "n_jobs" and value == -1)):
                raise ValueError(f"Invalid {name}: {value}")
        if not 0 < confidence_level < 1:
            raise ValueError("confidence_level must be between zero and one")
        _validate_errors(uncertainty_floor, fallback_fraction)
        options = dict(number_of_bands_to_omit=number_of_bands_to_omit, trim_wave=trim_wave,
                       metric=metric, normalize=normalize, normalization=normalization,
                       fit_offset=fit_offset, uncertainty_floor=uncertainty_floor,
                       fallback_fraction=None)
        baseline = deepcopy(reference)
        flux = _values(reference.data["Flux"])
        errors = _values(reference.data["Uncertainty"])
        valid = np.isfinite(flux) & np.isfinite(_values(reference.data["Wavelength"]))
        errors = _effective_errors(flux, errors, valid, uncertainty_floor, fallback_fraction)
        valid &= np.isfinite(errors) & (errors > 0)
        baseline.data["Uncertainty"] = np.where(valid, errors, np.nan)
        baseline.data["Flux"] = np.where(valid, flux, np.nan)

        workers = (os.cpu_count() or 1) if n_jobs in (None, -1) else int(n_jobs)
        workers = min(workers, iterations) if multi_processing else 1
        seeds = np.random.default_rng(random_state).integers(0, 2**63, size=iterations, dtype=np.uint64)
        # Only cache alignments when all draws use one grid. Band subsets vary.
        grid = None
        if not (baseline.photometry and number_of_bands_to_omit > 0):
            grid = _values(_sorted_spectrum(baseline).data["Wavelength"])
        templates = [_PreparedTemplate(t, grid) for t in templates]
        simulate = partial(_simulate, reference=baseline, templates=templates, options=options)
        self.data = []
        self.results = []
        self._diagnostics = None
        if not valid.any() or not templates:
            draws = []
        elif workers == 1:
            draws = simulate(seeds)
        else:
            with multiprocessing.Pool(workers) as pool:
                batches = pool.map(simulate, np.array_split(seeds, workers), chunksize=1)
                draws = itertools.chain.from_iterable(batches)

        matches = [draw for draw in draws if draw is not None]
        count = len(matches)
        frequencies = {label: n / count for label, n in Counter(m.label for m in matches).items()}
        parameters = {}
        template = statistic = None
        if verbose:
            print(f"{count}/{iterations} successful fits ({iterations - count} failed)")
        if matches:
            statistic = _distribution([m.statistic for m in matches], confidence_level)
            means = {}
            for key in parameter_keys or ():
                values = [(m.model_params or {}).get(key) for m in matches]
                if not np.all(np.isfinite(np.asarray(values, dtype=float))):
                    raise ValueError(f"Missing or non-finite model parameter: {key}")
                summary = _distribution(np.asarray(values, dtype=float), confidence_level)
                parameters[key] = summary
                means[key] = summary.mean
                means[key + "_err"] = summary.std
                if verbose:
                    print(f"{key} = {summary.mean} ± {summary.std}")
            template = _mean_template(matches)
            template.model_params = means
            template.statistic = statistic.mean
            observed = deepcopy(reference)
            observed.reference = True
            self.add(observed)
            self.add(template)
        if return_result:
            return MonteCarloResult(template, count, iterations - count, confidence_level,
                                    frequencies, parameters, statistic)
        return template

    def call_compare_method(self, reference, templates, number_of_bands_to_omit, trim_wave):
        self.data = []
        return self.compare(reference, templates, number_of_bands_to_omit=number_of_bands_to_omit, trim_wave=trim_wave)

    def compare(self, reference, templates, number_of_matches=1, number_of_bands_to_omit=0, metric="reduced-chi2", trim_wave=False, verbose=False, plot=False, print_observed_photometry=False, print_template_photometry=False,
                add_stat_to_template_label=False, normalize=True, *, normalization="legacy",
                fit_offset=False, uncertainty_floor=0.0, fallback_fraction=0.2,
                return_result=False, retain_results=True) -> "WaveFlux | FitResult | None":
        """
        Compares the flux data of a reference object (WaveFlux) with a list of template objects (WaveFlux)
        using a specified comparison metric. The method computes a statistic (e.g., reduced-chi2, delta, or chi2)
        to quantify the similarity between the reference and each template. It provides options to omit certain bands,
        normalize flux values, trim wavelength ranges, and display or print relevant information.

        Parameters:
        -----------
        reference : WaveFlux
            The reference object (WaveFlux) containing observed flux data to be compared with the templates.

        templates : list of WaveFlux
            A list of template objects (WaveFlux) to be compared with the reference.

        number_of_matches : int, optional, default=1
            The number of best matches to return based on the computed statistic.

        number_of_bands_to_omit : int, optional, default=0
            The number of photometric bands to omit during the comparison (applies if reference has photometric data).

        metric : str, optional, default="reduced-chi2"
            The metric to use for comparison. Options include:
            - "reduced-chi2" : Computes the reduced chi-squared statistic, which is a measure of the goodness-of-fit
              between the reference and template flux, accounting for uncertainties.
            - "cosine-similarity" : Measures the cosine of the angle between the reference and template flux vectors.
              This value ranges from -1 (completely opposite) to 1 (completely aligned). A value of 0 indicates orthogonality.
            - "mahalanobis-distance" : Computes the Mahalanobis distance, which takes into account the correlation of
              the data and normalizes for the variance in the reference flux uncertainties.
            - "euclidean-distance" : Measures the straight-line (Euclidean) distance between the reference and template flux
              vectors, considering them as points in a multi-dimensional space.
            - "mean-absolute-error" : Computes the mean of the absolute differences between the reference and template flux values.
            - "root-mean-squared-error" : Computes the mean of the squared differences between the reference and template flux values.

        trim_wave : bool, optional, default=False
            If True, trims the reference and template flux data to the overlapping wavelength range.

        verbose : bool, optional, default=False
            If True, prints detailed information about the comparison process.

        plot : bool, optional, default=False
            If True, generates a plot of the comparison results.

        print_observed_photometry : bool, optional, default=False
            If True, prints the photometric data of the reference object.

        print_template_photometry : bool, optional, default=False
            If True, prints the photometric data of the template objects.

        add_stat_to_template_label : bool, optional, default=False
            If True, appends the comparison statistic to the label of each template.

        normalize : bool, optional, default=True
            If False, score the unmodified template.
        normalization : {"legacy", "weighted"}
            Use the traditional mean ratio and mean residual shift, or fit a
            least-squares scale using inverse reference variance.
        fit_offset : bool
            Fit a free intercept alongside the weighted scale.
        uncertainty_floor : float
            Minimum nonnegative reference error in flux units. Zero errors
            are excluded unless the floor is positive.
        fallback_fraction : float or None
            When all errors are missing, use this fraction of the median
            absolute observed flux. None disables the fallback.
        return_result : bool
            Return a FitResult with the winning diagnostics and all valid
            candidates in score order. The default returns the winning template.
        retain_results : bool
            Set False to store only number_of_matches full pairs in self.results.
            The structured ranking still includes every valid candidate.

        Returns:
        --------
        best_match : WaveFlux or FitResult or None
            The template with the best match to the reference based on the comparison metric. If no match is found,
            returns None.

        Notes:
        ------
        - The method creates copies of both the reference and template data to ensure the original objects remain unmodified.
        - The statistic is computed based on the specified metric, and the results are sorted to find the best matches.
        - The comparison includes an option to omit bands, normalize flux, trim the wavelength range, and print relevant information.
        """
        self.results = []
        self._diagnostics = None
        if normalization not in ("legacy", "weighted"):
            raise ValueError("normalization must be 'legacy' or 'weighted'")
        weighted = normalize and normalization == "weighted"
        if fit_offset and not weighted:
            raise ValueError("fit_offset requires weighted normalization")
        _validate_errors(uncertainty_floor, fallback_fraction)
        # The legacy shift is determined by the same means as its scale.
        n_params = int(normalize) + int(fit_offset)
        if verbose:
            print("Comparing observed flux with templates ...")

        if len(reference.data["Flux"]) == 0:
            print("Flux array is empty. Nothing to compare with.")
            return None

        original_bands = tuple(reference.used_bands)
        references = _references(reference, number_of_bands_to_omit)
        prepared = [t if isinstance(t, _PreparedTemplate) else _PreparedTemplate(t)
                    for t in templates]
        results = []
        summaries = []
        descending = metric == "cosine-similarity"
        best_score = None
        for reference0 in references:
            omitted = tuple(b for b in original_bands if b not in reference0.used_bands)
            reference0.reference = True
            rw = _values(reference0.data["Wavelength"])
            observed = _values(reference0.data["Flux"])
            errors = _values(reference0.data["Uncertainty"])
            for candidate in prepared:
                aligned = candidate.align(rw)
                if aligned is None:
                    continue
                overlap, model = aligned
                y, sigma, x, valid = _samples(
                    observed[overlap], errors[overlap], model, metric, weighted,
                    uncertainty_floor, fallback_fraction)
                if not y.size:
                    continue
                scale, offset = 1.0, 0.0
                if normalize:
                    fit = _fit_scale(y, sigma, x, normalization, fit_offset)
                    if fit is None:
                        continue
                    scale, offset = fit
                    x = scale * x + offset

                statistic = self._score(y, sigma, x, metric, n_params)
                if not np.isfinite(statistic):
                    continue
                # Delay table copies until the retained candidates are known.
                bounds = None
                if trim_wave:
                    points = rw[overlap]
                    bounds = (points[0], points[-1])
                results.append((statistic, reference0, candidate, scale, offset, bounds))
                if not retain_results and 0 < number_of_matches < len(results):
                    results.sort(key=lambda row: row[0], reverse=descending)
                    results.pop()
                # Keep the first winner on ties, matching the stable ranking.
                winner = best_score is None or (statistic > best_score if descending else statistic < best_score)
                if return_result or winner:
                    wavelengths = rw[overlap][valid]
                    summary = FitSummary(
                        label=candidate.source.label, statistic=float(statistic),
                        scale_factor=float(scale), offset=float(offset),
                        degrees_of_freedom=len(y) - n_params,
                        wavelength_range=(float(wavelengths[0]), float(wavelengths[-1])),
                        omitted_bands=omitted)
                    if return_result:
                        summaries.append(summary)
                    if winner:
                        best_score = statistic
                        best_wavelengths = wavelengths
                        best_residuals = y - x
                        self._diagnostics = _FitDiagnostics(
                            rw[overlap], best_residuals.copy(), sigma, valid, metric, summary)

                if verbose:
                    print(f"Compared {reference0.label} with {candidate.source.label}, statistic = {statistic:e}")

        results.sort(key=lambda x: x[0], reverse=descending)
        for statistic, source, candidate, scale, offset, bounds in results:
            reference = copy(source)
            if bounds is None:
                reference.data = source.data.copy()
            else:
                wave = _values(source.data["Wavelength"])
                reference.data = source.data[(wave >= bounds[0]) & (wave <= bounds[1])]
            template = candidate.fitted(scale, offset, bounds, normalize)
            self.results.append([statistic, reference, template])
        best_match = None
        number_of_results = 0
        for result in self.results:
            statistic = result[0]
            if number_of_results == 0:
                reference = result[1]
                self.add(reference)
                best_match = result[2]
                if print_observed_photometry:
                    print("Observed photometry:")
                    [print(f'{key}: {value[0]:.3f}{"" if np.isnan(value[1]) else f" ± {value[1]:.3f}"} mag') for key, value in reference.used_photometry.items()]
            template = result[2]
            template.statistic = statistic
            if add_stat_to_template_label:
                if metric == "reduced-chi2":
                    stat_symbol = r"$\chi_{\nu}^{2}$"
                    stat_value = "{:.3f}".format(statistic)
                elif metric == "student-t":
                    stat_symbol = r"$t$"
                    stat_value = "{:.3f}".format(statistic)
                elif metric == "cosine-similarity":
                    stat_symbol = r"$\cos(\theta)$"
                    stat_value = "{:.3f}".format(statistic)
                elif metric == "mahalanobis-distance":
                    stat_symbol = r"$d_{M}$"
                    stat_value = "{:.3f}".format(statistic)
                elif metric == "euclidean-distance":
                    stat_symbol = r"$d_{E}$"
                    stat_value = self.as_si(statistic, 3)
                elif metric == "mean-absolute-error":
                    stat_symbol = r"$\overline{\text{MAE}}$"
                    stat_value = self.as_si(statistic, 3)
                elif metric == "root-mean-squared-error":
                    stat_symbol = r"$\overline{\text{RMSE}}$"
                    stat_value = self.as_si(statistic, 3)
                else:
                    raise Exception(f"No such metric: {metric}")

                template.label = f"{template.label}\n{stat_symbol} = {stat_value}"
            self.add(template)
            if verbose:
                print(f"Best match : {template.label}, statistic = {statistic:e}")
            if print_template_photometry:
                print("Template photometry:")
                [print(f'{key}: {value[0]:.3f}{"" if np.isnan(value[1]) else f" ± {value[1]:.3f}"} mag') for key, value in template.used_photometry.items()]
            number_of_results += 1
            if number_of_results == number_of_matches:
                break

        if plot and best_match is not None:
            self.plot()

        if return_result and best_match is not None:
            summaries.sort(key=lambda row: row.statistic, reverse=descending)
            return FitResult(best_match, metric, tuple(summaries), best_wavelengths, best_residuals)
        return best_match

    def as_si(self, x, ndp):
        s = "{x:0.{ndp:d}e}".format(x=x, ndp=ndp)
        m, e = s.split("e")
        return r"{m:s}$\times 10^{{{e:d}}}$".format(m=m, e=int(e))

    def compare_fluxes(self, ref_flux, ref_uncertainty, tpl_flux, metric, *, n_params=1,
                       uncertainty_floor=0.0, fallback_fraction=0.2):
        """Score aligned arrays. The default assumes one fitted scale parameter."""
        _validate_errors(uncertainty_floor, fallback_fraction)
        if not isinstance(n_params, (int, np.integer)) or n_params < 0:
            raise ValueError("n_params must be a nonnegative integer")
        samples = _samples(ref_flux, ref_uncertainty, tpl_flux, metric, False,
                           uncertainty_floor, fallback_fraction)
        return self._score(*samples[:3], metric, n_params)

    def _score(self, ref_flux, ref_uncertainty, tpl_flux, metric, n_params):
        dof = len(ref_flux) - n_params
        if not len(ref_flux) or (metric in ("reduced-chi2", "student-t") and dof <= 0):
            return np.nan
        if metric == "reduced-chi2":
            return np.sum(((ref_flux - tpl_flux) / ref_uncertainty) ** 2, axis=-1) / dof

        elif metric == "student-t":
            effective = np.hypot(ref_uncertainty, 0.02 * ref_flux)
            residual = (ref_flux - tpl_flux) / effective
            return np.sum(6 * np.log1p(residual ** 2 / 5)) / dof

        # Cosine Similarity metric
        elif metric == "cosine-similarity":
            return self.cosine_similarity(ref_flux, tpl_flux)

        # Mahalanobis Distance metric
        elif metric == "mahalanobis-distance":
            return np.linalg.norm((ref_flux - tpl_flux) / ref_uncertainty)

        # Euclidean Distance metric
        elif metric == "euclidean-distance":
            return np.sqrt(np.sum((ref_flux - tpl_flux) ** 2))

        # Mean Absolute Error metric
        elif metric == "mean-absolute-error":
            return np.nanmean(np.abs(ref_flux - tpl_flux))

        # Root Mean Squared Error metric (normalize by range)
        elif metric == "root-mean-squared-error":
            rmse = np.sqrt(np.nanmean((ref_flux - tpl_flux) ** 2))
            span = np.ptp(ref_flux)
            if span == 0:
                return 0.0 if rmse == 0 else np.nan
            return rmse / span

        # If an unsupported metric is provided, raise an error
        else:
            raise Exception(f"No such metric: {metric}")

    def cosine_similarity(self, ref_flux, tpl_flux):
        # Compute the cosine similarity, accounting for potential zero vectors
        norm_ref = np.linalg.norm(ref_flux)
        norm_tpl = np.linalg.norm(tpl_flux)

        if norm_ref == 0 or norm_tpl == 0:
            return 0  # If either vector is zero, return similarity of 0

        return np.dot(ref_flux, tpl_flux) / (norm_ref * norm_tpl)

    def calculate_combinations(self, data, number_of_bands_to_omit):
        all_combinations = []
        number_of_bands = len(data)
        for i in range(1, number_of_bands_to_omit + 1, 1):
            for combination in itertools.combinations(range(number_of_bands), number_of_bands - i):
                combined_data = np.asanyarray(data)[list(combination)]
                all_combinations.append(combined_data)
        return all_combinations

    @plt.rc_context(_PLOT_STYLE)
    def plot(self, spec_uncertainty=False, phot_uncertainty=False, show_grid=False, xscale="linear", yscale="linear", figure_size=None, margins=(0.02, 0.02), line_width=1.0, open_plot=True, plot_format="png",
             output_dir=tempfile.gettempdir(), offset=0, colors=None, label_bands=False, legend_below_plot=False, legend_beside_plot=False, legend_anchor=None, flat_legend=False, legend_no_border=False,
             spectral_features=None, feature_color="black", legend_location="best", reference_on_top=True, x_limits=None, y_limits=None, label_aside_curve=False, label_position="left", additional_legend_text=None,
             plot_spline=False, detect_gaps=True, *, show_residuals=False, highlight_masked=True):
        """
        Plots the spectral energy distribution (SED) of the waveflux data, with various customization options
        for visualizing fluxes, uncertainties, and annotations such as bands, spectral features, and legends.
        The plot can include multiple curves corresponding to different waveflux data, each with options for
        error bars, scaling, and various plot adjustments.

        Parameters:
        -----------
        spec_uncertainty : bool, optional, default=False
            If True, includes the spectral uncertainty (error bars) in the plot.

        phot_uncertainty : bool, optional, default=False
            If True, includes the photometric uncertainty (error bars) in the plot.

        show_grid : bool, optional, default=False
            If True, displays gridlines on the plot.

        xscale : str, optional, default="linear"
            The scale for the x-axis. Options are "linear" and "log".

        yscale : str, optional, default="linear"
            The scale for the y-axis. Options are "linear" and "log".

        figure_size : tuple of float, optional, default=None
            The size of the figure (width, height) in inches.

        margins : tuple of float, optional, default=(0.02, 0.02)
            The margins around the plot as a fraction of the axis range.

        line_width : float, optional, default=1.0
            The line width for the plotted curves.

        open_plot : bool, optional, default=True
            If True, the plot will be opened after being saved.

        plot_format : str, optional, default="png"
            The format of the saved plot file. Common options are "png", "jpg", or "pdf".

        output_dir : str, optional, default="tempfile.gettempdir()"
            Directory where the plot will be saved (default: system temp directory).

        offset : float, optional, default=0
            The vertical offset between the curves in the plot.

        colors : list of str or None, optional, default=None
            A list of specific colors to use for the curves.

        label_bands : bool, optional, default=False
            If True, labels the photometric bands used by the reference or template.

        legend_below_plot : bool, optional, default=False
            If True, the legend will be placed below the plot.

        legend_beside_plot : bool, optional, default=False
            If True, the legend will be placed beside the plot.

        legend_anchor : tuple of float, optional, default=None
            The anchor point for the legend's placement.

        flat_legend : bool, optional, default=False
            If True, places the legend items in a single row without wrapping.

        legend_no_border : bool, optional, default=False
            If True, removes the border from the legend.

        spectral_features : list of dict, optional, default=None
            A list of spectral feature dictionaries to annotate on the plot. Each dictionary should include:
            - "label": The label for the feature (str)
            - "type": The type of feature ("band" for range or "line" for single wavelength)
            - "wavelengths": List of wavelengths defining the feature (for "band" type, a range of wavelengths; for "line" type, individual wavelengths)
            - "offset": The vertical offset for the feature label.

        feature_color : str, optional, default="black"
            The color of the spectral feature annotations.

        legend_location : str, optional, default="best"
            The location of the legend on the plot. Options include "best", "upper right", "lower left", etc.

        reference_on_top : bool, optional, default=True
            If True, the reference curve is placed on top of other curves in the plot.

        x_limits : tuple of float, optional, default=None
            The x-axis limits as (xmin, xmax).

        y_limits : tuple of float, optional, default=None
            The y-axis limits as (ymin, ymax).

        label_aside_curve : bool, optional, default=False
            If True, labels the curves at the side of the plot (left or right).

        label_position : str, optional, default="left"
            The position of the curve labels when `label_aside_curve` is True. Options are "left", "right", or "both".

        additional_legend_text : tuple of (int, str), optional, default=None
            Adds additional text to the legend at the specified index.

        plot_spline: bool, optional, default=True
            If True, overplots the flux data points with a spline for visual guidance.

        detect_gaps : bool, optional, default=True
            Enable automatic detection of gaps in the spectrum based on wavelength differences.
            Gaps are identified where the difference between adjacent wavelengths exceeds a statistical threshold,
            and the plot will break the line at those points.

        show_residuals : bool
            Show the winning fit residuals in reference sigma units after compare().
            Without usable errors, show raw residuals in the original fitting units.
        highlight_masked : bool
            Shade samples excluded within the fit overlap on both panels.

        Returns:
        --------
        None

        Notes:
        ------
        - This method generates a plot for the spectral energy distribution (SED) from the waveflux data, optionally
          including uncertainties, labels, and spectral feature annotations.
        - The plot is saved to a file, and if `open_plot` is True, it is opened for viewing.
        - The plotting behavior can be customized with various optional parameters for axes scaling, figure size,
          color schemes, and more.
        - Spectral features can be annotated by providing a list of feature dictionaries. Each feature can be a band
          (range of wavelengths) or a line (individual wavelength).
        """
        number_of_waveflux = len(self.data)
        if show_residuals and self._diagnostics is None:
            raise ValueError("Run a successful SED.compare() before plotting residuals")
        if show_residuals:
            fig, (main, panel) = plt.subplots(
                2, 1, sharex=True, figsize=figure_size or (9, 6),
                gridspec_kw={"height_ratios": [3, 1], "hspace": 0.32})
            plt.sca(main)
        else:
            fig, main = plt.subplots(figsize=figure_size or (8, 4.6))
        if colors is None:
            palette = ["#174b75", "#d65b26", "#138579", "#835799", "#ba8430",
                       "#557eac", "#a53d63", "#677f43"]
            colors = [palette[i % len(palette)] for i in range(number_of_waveflux)]
        uncertainty_label = "±1σ"
        i = 0
        normalized = False
        for color, waveflux in zip(colors, self.data):
            is_reference = waveflux.reference
            normalized = waveflux.normalized
            label = waveflux.label
            data = waveflux.data.copy()
            if len(data) == 0:
                continue
            i += 1
            delta = offset * i
            zorder = 2 if (reference_on_top == is_reference) else 1
            data.sort("Wavelength")
            wavelength = data["Wavelength"]
            flux = data["Flux"]
            uncertainty = data["Uncertainty"]
            if is_reference or number_of_waveflux == 1:
                ref_wavelength = wavelength
                ref_flux = flux
            if waveflux.photometry:
                used_bands = waveflux.used_bands
                if is_reference and label_bands and used_bands:
                    if flat_legend:
                        label = label + ": " if len(label) > 0 else ""
                        label += ", ".join(used_bands)
                    else:
                        label = label + ":\n" if len(label) > 0 else ""
                        for i, used_band in enumerate(used_bands):
                            sep = ",\n" if i % 3 == 0 else ", "
                            sep = "" if i == 0 else sep
                            label += sep + used_band

                if plot_spline:
                    width = 0
                else:
                    width = line_width if waveflux.connect_markers else 0

                from matplotlib.colors import to_rgba
                if phot_uncertainty:
                    plt.errorbar(wavelength, flux + delta, marker='o', ms=3, lw=width, color=to_rgba(color, alpha=0.4),
                                 markeredgewidth=0.8, markeredgecolor=color, markerfacecolor="white", label=label, zorder=zorder,
                                 elinewidth=0.8, capsize=0, yerr=uncertainty)
                else:
                    plt.errorbar(wavelength, flux + delta, marker='o', ms=3, lw=width, color=to_rgba(color, alpha=0.4),
                                 markeredgewidth=0.8, markeredgecolor=color, markerfacecolor="white", label=label, zorder=zorder)

                if plot_spline and waveflux.connect_markers:
                    interp = PchipInterpolator(wavelength, flux)
                    wl_dense = np.linspace(wavelength.min(), wavelength.max(), 1000)
                    flux_dense = interp(wl_dense)
                    plt.plot(wl_dense, flux_dense + delta, lw=line_width, color=color, alpha=0.5, zorder=0)
            else:
                if detect_gaps and len(wavelength) > 2:
                    spacing = np.diff(_values(wavelength))
                    threshold = np.nanmean(spacing) + 2 * np.nanstd(spacing)
                    gaps = np.flatnonzero(spacing > threshold) + 1
                    if gaps.size:
                        # Break the curve without discarding either endpoint.
                        flux = np.insert(_values(flux), gaps, np.nan)
                        uncertainty = np.insert(_values(uncertainty), gaps, np.nan)
                        wavelength = np.insert(_values(wavelength), gaps, np.nan)

                if (plot_spline and len(wavelength) > 1 and np.all(np.diff(wavelength) > 0)
                        and np.isfinite(_values(flux)).all()
                        and (not spec_uncertainty or np.isfinite(_values(uncertainty)).all())):
                    interp = PchipInterpolator(wavelength, flux)
                    if spec_uncertainty:
                        interp_unc = PchipInterpolator(wavelength, uncertainty)
                    wavelength = np.linspace(wavelength.min(), wavelength.max(), 1000)
                    flux = interp(wavelength)
                    if spec_uncertainty:
                        uncertainty = interp_unc(wavelength)

                plt.plot(wavelength, flux + delta, lw=line_width, color=color, label=label, zorder=zorder)
                if spec_uncertainty:
                    flux_lower_bound = flux - uncertainty
                    flux_upper_bound = flux + uncertainty
                    plt.fill_between(_matplotlib_array(wavelength),
                                     _matplotlib_array(flux_lower_bound + delta),
                                     _matplotlib_array(flux_upper_bound + delta),
                                     color=color, alpha=0.16, lw=0, label=uncertainty_label)
                    uncertainty_label = "_nolegend_"
            if label_aside_curve:
                if label_position == "left" or label_position == "both":
                    plt.text(wavelength[0], (flux + delta)[0], waveflux.label, fontsize=7, color=color, ha="right", va="bottom")
                if label_position == "right" or label_position == "both":
                    plt.text(wavelength[-1], (flux + delta)[-1], waveflux.label, fontsize=7, color=color, ha="left", va="bottom")

        plt.xscale(xscale)
        plt.yscale(yscale)

        if show_grid:
            main.grid(color="#dce5eb", linewidth=0.6)
            if show_residuals:
                panel.grid(color="#dce5eb", linewidth=0.6)

        plt.margins(x=margins[0], y=margins[1])

        xlabel_axis = panel if show_residuals else main
        xlabel_axis.set_xlabel("Wavelength (µm)", labelpad=7)
        if normalized:
            plt.ylabel("Normalized Flux")
        else:
            plt.ylabel(f"Flux [{self.flux_unit:latex_inline}]")

        if x_limits:
            xmin, xmax = x_limits
            if xmin:
                plt.xlim(left=xmin)
            if xmax:
                plt.xlim(right=xmax)

        if y_limits:
            ymin, ymax = y_limits
            if ymin:
                plt.ylim(bottom=ymin)
            if ymax:
                plt.ylim(top=ymax)

        legend_fontsize = 9

        if not label_aside_curve:
            if additional_legend_text:
                handles, labels = plt.gca().get_legend_handles_labels()
                index = additional_legend_text[0]
                labels.insert(index, additional_legend_text[1])
                handles.insert(index, plt.Line2D([0], [0], color="None"))
            else:
                handles, labels = None, None
            if legend_below_plot:
                anchor = legend_anchor if legend_anchor else (0.5, -0.95 if show_residuals else -0.24)
                if handles and labels:
                    legend = plt.legend(handles, labels, bbox_to_anchor=anchor, loc="center", fontsize=legend_fontsize)
                else:
                    legend = plt.legend(bbox_to_anchor=anchor, loc="center", fontsize=legend_fontsize)
                legend.get_frame().set_facecolor("none")
                legend.get_frame().set_linewidth(0)
            elif legend_beside_plot:
                anchor = legend_anchor if legend_anchor else (1.1, 0.5)
                if handles and labels:
                    legend = plt.legend(handles, labels, bbox_to_anchor=anchor, loc="center", fontsize=legend_fontsize)
                else:
                    legend = plt.legend(bbox_to_anchor=anchor, loc="center", fontsize=legend_fontsize)
                legend.get_frame().set_facecolor("none")
                legend.get_frame().set_linewidth(0)
            else:
                if handles and labels:
                    legend = plt.legend(handles, labels, loc=legend_location, fontsize=legend_fontsize)
                else:
                    legend = plt.legend(loc=legend_location, fontsize=legend_fontsize)
                if legend_no_border:
                    legend.get_frame().set_facecolor("none")
                    legend.get_frame().set_linewidth(0)
                else:
                    legend.get_frame().set_facecolor("white")
                    legend.get_frame().set_boxstyle("Square")
                    legend.get_frame().set_linewidth(0.5)

        if self.target_name:
            main.set_title(self.target_name, fontsize=14, fontweight="bold", color="#16364e", pad=15)

        # Plot spectral features
        if spectral_features:
            # Check if feature range overlaps spectrum wavelength range
            features_matching_range = []
            min_wave, max_wave = np.nanmin(ref_wavelength), np.nanmax(ref_wavelength)
            for feature in spectral_features:
                min_wave_feature, max_wave_feature = (feature["wavelengths"][0], feature["wavelengths"][-1])
                if min_wave_feature > max_wave or max_wave_feature < min_wave:
                    continue
                if min_wave_feature < min_wave and max_wave_feature > min_wave:
                    if feature["type"] == "band":
                        feature["wavelengths"][0] = min_wave
                    else:
                        feature["wavelengths"] = [w for w in feature["wavelengths"] if w >= min_wave]
                if max_wave_feature > max_wave and min_wave_feature < max_wave:
                    if feature["type"] == "band":
                        feature["wavelengths"][-1] = max_wave
                    else:
                        feature["wavelengths"] = [w for w in feature["wavelengths"] if w <= max_wave]
                features_matching_range.append(feature)

            # Find the highest flux value within each feature's wavelength range
            feature_flux_values = []
            for feature in features_matching_range:
                min_wave_feature, max_wave_feature = (feature["wavelengths"][0], feature["wavelengths"][-1])
                indices = np.nonzero((ref_wavelength >= min_wave_feature) & (ref_wavelength <= max_wave_feature))
                if len(indices[0]) == 0:
                    indices = self.find_nearest(ref_wavelength, (min_wave_feature + max_wave_feature) / 2)
                max_flux_value = np.nanmax(ref_flux[indices])
                feature_flux_values.append(max_flux_value)

            mean_flux = np.nanmean(ref_flux)
            exp = self.get_exponent(mean_flux)
            flux_offset = 10 ** exp
            for index, item in enumerate(feature_flux_values[1:], 1):
                prev_item = feature_flux_values[index - 1]
                delta = abs(prev_item - item)
                if delta < flux_offset / 2:
                    feature_flux_values[index] = item + flux_offset

            # Plot lines for spectral features at the highest flux values
            y_offset = 10 ** exp
            for i, feature in enumerate(features_matching_range):
                feature_label, feature_type, wavelengths = (feature["label"], feature["type"], feature["wavelengths"])
                offset = feature["offset"] if "offset" in feature else 1
                max_flux_value = feature_flux_values[i]
                if feature_type == "band":
                    min_wave, max_wave = (feature["wavelengths"][0], feature["wavelengths"][-1])
                    y = max_flux_value + y_offset * offset
                    plt.hlines(xmin=min_wave, xmax=max_wave, y=y, lw=0.5, color=feature_color, linestyle="-")
                    plt.text((min_wave + max_wave) / 2, y, f"{feature_label}", fontsize=7, color=feature_color, ha="center", va="bottom")
                else:
                    for wavelength in wavelengths:
                        line_offset = y_offset / 5
                        line_length = y_offset / 2
                        ymin = max_flux_value + line_offset * offset
                        plt.vlines(x=wavelength, ymin=ymin, ymax=ymin + line_length, lw=0.5, color=feature_color, linestyle="-")
                    plt.text(np.nanmean(wavelengths), ymin + line_length, f"{feature_label}", fontsize=7, color=feature_color, ha="center", va="bottom")

        if show_residuals:
            self._diagnostics.draw(main, panel, highlight_masked)

        # Save and open the plot
        target_name = self.target_name if self.target_name else "SED"
        target_name = target_name.replace(" ", "_")
        filename = join(output_dir, target_name + "." + plot_format)
        plt.savefig(filename, dpi=300, bbox_inches="tight", format=plot_format)
        plt.close(fig)

        # Show plot
        if open_plot:
            self.start_file(filename)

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

    def find_nearest(self, array, value):
        array = np.asarray(array)
        return (np.abs(array - value)).argmin()

    def get_exponent(self, number):
        base10 = math.log10(abs(number))
        return math.floor(base10)

    def start_file(self, filename):
        if sys.platform == "win32":
            os.startfile(filename)
        else:
            opener = "open" if sys.platform == "darwin" else "evince"
            subprocess.call([opener, filename])


class WaveFlux:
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

    def add_featured_photometry(self, ra, dec, radius=5):
        """
        Add photometric data from various surveys to the WaveFlux instance.

        This method attempts to add photometric data from multiple surveys,
        including Pan-STARRS, NSC, DES, 2MASS, UKIDSS, VHS, and AllWISE, to the
        WaveFlux instance based on the specified celestial coordinates.

        Parameters:
        - ra (float): The right ascension (RA) coordinate in degrees.
        - dec (float): The declination (Dec) coordinate in degrees.
        - radius (float, optional): The search radius in arcseconds. Default is 5.

        Note:
        - Photometric data is added if available for each survey, and the method
          attempts to add data from one survey if another does not provide results.

        Example:
        ```
        wave_flux = WaveFlux()
        wave_flux.add_featured_photometry(120.0, 45.0, radius=10)
        ```
        """
        if not self.add_panstarrs_photometry(ra, dec, radius):
            if not self.add_nsc_photometry(ra, dec, radius):
                self.add_des_photometry(ra, dec, radius)

        if not self.add_2mass_photometry(ra, dec, radius):
            if not self.add_ukidss_photometry(ra, dec, radius):
                self.add_vhs_photometry(ra, dec, radius)

        self.add_allwise_photometry(ra, dec, radius)

    def add_gaia_photometry(self, ra, dec, radius=5, omit_bands=[]):
        """
        Add Gaia photometry to the WaveFlux instance based on the specified coordinates.

        This method queries the Gaia DR3 catalog for photometric data (BP, G, RP) based on the
        given celestial coordinates (RA, Dec) and a specified search radius. If the query returns
        valid photometric data, it adds the Gaia photometry to the WaveFlux instance. The method
        returns True if Gaia photometry was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).

        Returns:
        bool: True if Gaia photometry was added successfully, False otherwise.
        """

        def _has_value(x) -> bool:
            """True if x is a real, unmasked, non-NaN scalar."""
            if np.ma.is_masked(x):
                return False
            try:
                return np.isfinite(x)
            except TypeError:
                # If x isn't numeric, treat as missing
                return False

        coords = SkyCoord(ra, dec, unit=u.deg)
        radius *= u.arcsec
        v = Vizier(columns=["+_r", "Source", "BPmag", "e_BPmag", "Gmag", "e_Gmag", "RPmag", "e_RPmag"])
        tables = v.query_region(coords, radius=radius, catalog="I/355/gaiadr3")
        if tables:
            table = tables[0]
            row = table[0]
            bp = row["BPmag"]
            g = row["Gmag"]
            rp = row["RPmag"]
            e_bp = row["e_BPmag"]
            e_g = row["e_Gmag"]
            e_rp = row["e_RPmag"]
            len1 = len(self.data)
            if _has_value(e_bp) and ("BP" not in omit_bands):
                self.add(FilterID.GAIA_BP.value, bp, e_bp, "Gaia BP")
            if _has_value(e_g) and ("G" not in omit_bands):
                self.add(FilterID.GAIA_G.value, g, e_g, "Gaia G")
            if _has_value(e_rp) and ("RP" not in omit_bands):
                self.add(FilterID.GAIA_RP.value, rp, e_rp, "Gaia RP")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False

    def add_panstarrs_photometry(self, ra, dec, radius=5, omit_bands=[]):
        """
        Add Pan-STARRS photometry to the WaveFlux instance based on the specified coordinates.

        This method queries the Pan-STARRS DR2 catalog for photometric data (g, r, i, z, y) based
        on the given celestial coordinates (RA, Dec) and a specified search radius. If the query
        returns valid photometric data, it adds the Pan-STARRS photometry to the WaveFlux instance
        for the specified bands. The method returns True if Pan-STARRS photometry was successfully
        added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve
            ('grizy' for all bands, or a subset of them, e.g., 'gr' for g and r bands).

        Returns:
        bool: True if Pan-STARRS photometry was added successfully, False otherwise.
        """
        if dec < -30:
            return
        radius *= u.arcsec
        query_url = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv"
        payload = {"ra": ra, "dec": dec, "radius": radius.to(u.deg).value, "nStackDetections.gte": 1}
        response = requests.get(query_url, params=payload, timeout=300)

        try:
            table = ascii.read(response.text, format="csv")
        except:
            return False

        if len(table) > 0:
            table.sort("distance")
            row = table[0]
            g = row["gMeanPSFMag"]
            r = row["rMeanPSFMag"]
            i = row["iMeanPSFMag"]
            z = row["zMeanPSFMag"]
            y = row["yMeanPSFMag"]
            e_g = row["gMeanPSFMagErr"]
            e_r = row["rMeanPSFMagErr"]
            e_i = row["iMeanPSFMagErr"]
            e_z = row["zMeanPSFMagErr"]
            e_y = row["yMeanPSFMagErr"]
            len1 = len(self.data)
            if e_g > -999 and "g" not in omit_bands:
                self.add(FilterID.PS1_G.value, g, e_g, "PS1 g")
            if e_r > -999 and "r" not in omit_bands:
                self.add(FilterID.PS1_R.value, r, e_r, "PS1 r")
            if e_i > -999 and "i" not in omit_bands:
                self.add(FilterID.PS1_I.value, i, e_i, "PS1 i")
            if e_z > -999 and "z" not in omit_bands:
                self.add(FilterID.PS1_Z.value, z, e_z, "PS1 z")
            if e_y > -999 and "y" not in omit_bands:
                self.add(FilterID.PS1_Y.value, y, e_y, "PS1 y")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False

    def add_nsc_photometry(self, ra, dec, radius=5, omit_bands=[]):
        """
        Add NOIRLab Source Catalog (NSC) photometry to the WaveFlux instance based on the specified coordinates.

        This method queries the NOIRLab Source Catalog (NSC) DR2 for photometric data (g, r, i, z, y) based on
        the given celestial coordinates (RA, Dec) and a specified search radius. If the query returns valid
        photometric data, it adds the NSC photometry to the WaveFlux instance for the specified bands. The
        method returns True if NSC photometry was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve ('grizy' for
            all bands, or a subset of them, e.g., 'gr' for g and r bands).

        Returns:
        bool: True if NSC photometry was added successfully, False otherwise.
        """
        radius *= u.arcsec
        query_url = "https://datalab.noirlab.edu/tap/sync"
        adql = f"""
            SELECT id, ra, dec, gmag, rmag, imag, zmag, ymag, gerr, rerr, ierr, zerr, yerr
            FROM   nsc_dr2.object
            WHERE  't'=q3c_radial_query(ra, dec, {ra}, {dec}, {radius.to(u.deg).value})
            """
        payload = {"request": "doQuery", "lang": "ADQL", "format": "csv", "query": adql}
        response = requests.get(query_url, params=payload, timeout=300)
        table = ascii.read(response.text, format="csv")
        if table and len(table) > 0:
            table.add_column(calculate_separation(ra, dec, table["ra"], table["dec"]), name="distance")
            table.sort("distance")
            row = table[0]
            g = row["gmag"]
            r = row["rmag"]
            i = row["imag"]
            z = row["zmag"]
            y = row["ymag"]
            e_g = row["gerr"]
            e_r = row["rerr"]
            e_i = row["ierr"]
            e_z = row["zerr"]
            e_y = row["yerr"]
            len1 = len(self.data)
            if e_g < 9.9 and "g" not in omit_bands:
                self.add(FilterID.DECAM_G.value, g, e_g, "NSC g")
            if e_r < 9.9 and "r" not in omit_bands:
                self.add(FilterID.DECAM_R.value, r, e_r, "NSC r")
            if e_i < 9.9 and "i" not in omit_bands:
                self.add(FilterID.DECAM_I.value, i, e_i, "NSC i")
            if e_z < 9.9 and "z" not in omit_bands:
                self.add(FilterID.DECAM_Z.value, z, e_z, "NSC z")
            if e_y < 9.9 and "y" not in omit_bands:
                self.add(FilterID.DECAM_Y.value, y, e_y, "NSC y")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False

    def add_des_photometry(self, ra, dec, radius=5, omit_bands=[], dereddened=False):
        """
        Add Dark Energy Survey (DES) photometry to the WaveFlux instance based on the specified coordinates.

        This method queries the Dark Energy Survey (DES) DR2 catalog for photometric data (g, r, i, z, Y) based
        on the given celestial coordinates (RA, Dec) and a specified search radius. If the query returns
        valid photometric data, it adds the DES photometry to the WaveFlux instance for the specified bands.
        The method returns True if DES photometry was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve ('grizy' for
            all bands, or a subset of them, e.g., 'gr' for g and r bands).

        Returns:
        bool: True if DES photometry was added successfully, False otherwise.
        """
        coords = SkyCoord(ra, dec, unit=u.deg)
        radius *= u.arcsec
        v = Vizier(columns=["+_r", "DES", "gmag", "e_gmag", "rmag", "e_rmag", "imag", "e_imag", "zmag", "e_zmag", "Ymag", "e_Ymag", "gFlag", "rFlag", "iFlag", "zFlag", "yFlag", "gmag0", "rmag0", "imag0", "zmag0", "Ymag0"])
        tables = v.query_region(coords, radius=radius, catalog="II/371/des_dr2")
        if tables:
            table = tables[0]
            row = table[0]
            g = row["gmag0"] if dereddened else row["gmag"]
            r = row["rmag0"] if dereddened else row["rmag"]
            i = row["imag0"] if dereddened else row["imag"]
            z = row["zmag0"] if dereddened else row["zmag"]
            y = row["Ymag0"] if dereddened else row["Ymag"]
            e_g = row["e_gmag"]
            e_r = row["e_rmag"]
            e_i = row["e_imag"]
            e_z = row["e_zmag"]
            e_y = row["e_Ymag"]
            len1 = len(self.data)
            if row["gFlag"] <= 3 and "g" not in omit_bands:
                self.add(FilterID.DECAM_G.value, g, e_g, "DES g")
            if row["rFlag"] <= 3 and "r" not in omit_bands:
                self.add(FilterID.DECAM_R.value, r, e_r, "DES r")
            if row["iFlag"] <= 3 and "i" not in omit_bands:
                self.add(FilterID.DECAM_I.value, i, e_i, "DES i")
            if row["zFlag"] <= 3 and "z" not in omit_bands:
                self.add(FilterID.DECAM_Z.value, z, e_z, "DES z")
            if row["yFlag"] <= 3 and "y" not in omit_bands:
                self.add(FilterID.DECAM_Y.value, y, e_y, "DES Y")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False

    def add_sdss_photometry(self, ra, dec, radius=5, omit_bands=[]):
        """
        Add Sloan Digital Sky Survey (SDSS) photometry to the WaveFlux instance based on the specified coordinates.

        This method queries the Sloan Digital Sky Survey (SDSS) DR17 for photometric data (u, g, r, i, z) based
        on the given celestial coordinates (RA, Dec) and a specified search radius. If the query returns
        valid photometric data, it adds the SDSS photometry to the WaveFlux instance for the specified bands.
        The method returns True if SDSS photometry was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve ('ugriz' for
            all bands, or a subset of them, e.g., 'ug' for u and g bands).

        Returns:
        bool: True if SDSS photometry was added successfully, False otherwise.
        """
        coords = SkyCoord(ra, dec, unit=u.deg)
        radius *= u.arcsec
        table = SDSS.query_region(coords, radius=radius, data_release=17, fields=["ra", "dec", "u", "g", "r", "i", "z", "Err_u", "Err_g", "Err_r", "Err_i", "Err_z"])
        if table and len(table) > 0:
            table.add_column(calculate_separation(ra, dec, table["ra"], table["dec"]), name="distance")
            table.sort("distance")
            row = table[0]
            U = row["u"]
            g = row["g"]
            r = row["r"]
            i = row["i"]
            z = row["z"]
            e_u = row["Err_u"]
            e_g = row["Err_g"]
            e_r = row["Err_r"]
            e_i = row["Err_i"]
            e_z = row["Err_z"]
            len1 = len(self.data)
            if "u" not in omit_bands:
                self.add(FilterID.SDSS_U.value, U, e_u, "SDSS u")
            if "g" not in omit_bands:
                self.add(FilterID.SDSS_G.value, g, e_g, "SDSS g")
            if "r" not in omit_bands:
                self.add(FilterID.SDSS_R.value, r, e_r, "SDSS r")
            if "i" not in omit_bands:
                self.add(FilterID.SDSS_I.value, i, e_i, "SDSS i")
            if "z" not in omit_bands:
                self.add(FilterID.SDSS_Z.value, z, e_z, "SDSS z")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False

    def add_2mass_photometry(self, ra, dec, radius=5, omit_bands=[]):
        """
        Add Two Micron All-Sky Survey (2MASS) photometry to the WaveFlux instance based on the specified coordinates.

        This method queries the Two Micron All-Sky Survey (2MASS) catalog for photometric data (J, H, K) based
        on the given celestial coordinates (RA, Dec) and a specified search radius. If the query returns
        valid photometric data, it adds the 2MASS photometry to the WaveFlux instance for the specified bands.
        The method returns True if 2MASS photometry was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve ('JHK' for
            all bands, or a subset of them, e.g., 'JK' for J and K bands).

        Returns:
        bool: True if 2MASS photometry was added successfully, False otherwise.
        """
        coords = SkyCoord(ra, dec, unit=u.deg)
        radius *= u.arcsec
        v = Vizier(columns=["+_r", "2MASS", "Jmag", "e_Jmag", "Hmag", "e_Hmag", "Kmag", "e_Kmag"])
        tables = v.query_region(coords, radius=radius, catalog="II/246/out")
        if tables:
            table = tables[0].filled(np.nan)
            row = table[0]
            j = row["Jmag"]
            h = row["Hmag"]
            k = row["Kmag"]
            e_j = row["e_Jmag"]
            e_h = row["e_Hmag"]
            e_k = row["e_Kmag"]
            len1 = len(self.data)
            if ~np.isnan(e_j) and "J" not in omit_bands:
                self.add(FilterID.TWOMASS_J.value, j, e_j, "2MASS J")
            if ~np.isnan(e_h) and "H" not in omit_bands:
                self.add(FilterID.TWOMASS_H.value, h, e_h, "2MASS H")
            if ~np.isnan(e_k) and "K" not in omit_bands:
                self.add(FilterID.TWOMASS_K.value, k, e_k, "2MASS Ks")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False

    def add_ukidss_photometry(self, ra, dec, radius=5, omit_bands=[], programme_id="LAS", dereddened=False):
        """
        Add United Kingdom Infrared Telescope (UKIRT) Infrared Deep Sky Survey (UKIDSS) photometry to the WaveFlux instance
        based on the specified coordinates.

        This method queries the UKIDSS DR11 catalog for infrared photometric data (Y, J, H, K) based on the given celestial
        coordinates (RA, Dec) and a specified search radius. If the query returns valid photometric data, it adds the
        UKIDSS photometry to the WaveFlux instance for the specified bands. The method returns True if UKIDSS photometry
        was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve ('JHK' for all bands, or
            a subset of them, e.g., 'JK' for J and K bands).
        programme_id (str, optional): Must be one of the following: 'LAS', 'GPS', 'GCS', 'DXS', 'UDS'

        Returns:
        bool: True if UKIDSS photometry was added successfully, False otherwise.
        """
        if dec < -5:
            return
        coords = SkyCoord(ra, dec, unit=u.deg)
        radius *= u.arcsec
        table = Ukidss.query_region(coords, radius=radius, database="UKIDSSDR11PLUS", programme_id=programme_id)
        if table:
            table.sort("distance")
            row = table[0]
            y = row["yAperMag3"] - row["aY"] if dereddened else row["yAperMag3"]
            j = row["jAperMag3"] - row["aJ"] if dereddened else row["jAperMag3"]
            h = row["hAperMag3"] - row["aH"] if dereddened else row["hAperMag3"]
            k = row["kAperMag3"] - row["aK"] if dereddened else row["kAperMag3"]
            e_y = row["yAperMag3Err"]
            e_j = row["jAperMag3Err"]
            e_h = row["hAperMag3Err"]
            e_k = row["kAperMag3Err"]
            len1 = len(self.data)
            if e_y > -999 and "Y" not in omit_bands:
                self.add(FilterID.UKIRT_Y.value, y, e_y, "UKIDSS Y")
            if e_j > -999 and "J" not in omit_bands:
                self.add(FilterID.UKIRT_J.value, j, e_j, "UKIDSS J")
            if e_h > -999 and "H" not in omit_bands:
                self.add(FilterID.UKIRT_H.value, h, e_h, "UKIDSS H")
            if e_k > -999 and "K" not in omit_bands:
                self.add(FilterID.UKIRT_K.value, k, e_k, "UKIDSS K")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False

    def add_uhs_photometry(self, ra, dec, radius=5, omit_bands=[], dereddened=False):
        """
        Add United Kingdom Infrared Telescope (UKIRT) Hemisphere Survey (UHS) photometry to the WaveFlux instance
        based on the specified coordinates.

        This method queries the UHS DR3 catalog for infrared photometric data (J, H, K) based on the given celestial
        coordinates (RA, Dec) and a specified search radius. If the query returns valid photometric data, it adds the
        UKIDSS photometry to the WaveFlux instance for the specified bands. The method returns True if UHS photometry
        was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve ('JHK' for all bands, or
            a subset of them, e.g., 'J' for J band).

        Returns:
        bool: True if UHS photometry was added successfully, False otherwise.
        """
        if dec < -5:
            return
        table = uhs.query_region(ra, dec, radius=radius, database="UHSDR3")
        if table:
            row = table[0]
            j = row["JAPERMAG3"] - row["AJ"] if dereddened else row["JAPERMAG3"]
            h = row["HAPERMAG3"] - row["AH"] if dereddened else row["HAPERMAG3"]
            k = row["KAPERMAG3"] - row["AK"] if dereddened else row["KAPERMAG3"]
            e_j = row["JAPERMAG3ERR"]
            e_h = row["HAPERMAG3ERR"]
            e_k = row["KAPERMAG3ERR"]
            len1 = len(self.data)
            if e_j > -999 and "J" not in omit_bands:
                self.add(FilterID.UKIRT_J.value, j, e_j, "UHS J")
            if e_h > -999 and "H" not in omit_bands:
                self.add(FilterID.UKIRT_H.value, h, e_h, "UHS H")
            if e_k > -999 and "K" not in omit_bands:
                self.add(FilterID.UKIRT_K.value, k, e_k, "UHS K")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False

    def add_vhs_photometry(self, ra, dec, radius=5, omit_bands=[], dereddened=False):
        """
        Add VISTA Hemisphere Survey (VHS) photometry to the WaveFlux instance based on the specified coordinates.

        This method queries the VHS DR7 catalog for infrared photometric data (Y, J, H, Ks) based on the given celestial
        coordinates (RA, Dec) and a specified search radius. If the query returns valid photometric data, it adds
        the VHS photometry to the WaveFlux instance for the specified bands. The method returns True if VHS
        photometry was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve ('JHK' for all bands,
            or a subset of them, e.g., 'JK' for J and Ks bands).

        Returns:
        bool: True if VHS photometry was added successfully, False otherwise.
        """
        if dec > 5:
            return
        coords = SkyCoord(ra, dec, unit=u.deg)
        radius *= u.arcsec
        Vsa.TIMEOUT = 3000
        table = Vsa.query_region(coords, radius=radius, database="VHSDR7", programme_id="VHS")
        if table:
            table.sort("distance")
            row = table[0]
            y = row["yAperMag3"] - row["aY"] if dereddened else row["yAperMag3"]
            j = row["jAperMag3"] - row["aJ"] if dereddened else row["jAperMag3"]
            h = row["hAperMag3"] - row["aH"] if dereddened else row["hAperMag3"]
            k = row["ksAperMag3"] - row["aKs"] if dereddened else row["ksAperMag3"]
            e_y = row["yAperMag3Err"]
            e_j = row["jAperMag3Err"]
            e_h = row["hAperMag3Err"]
            e_k = row["ksAperMag3Err"]
            len1 = len(self.data)
            if e_y > -999 and "Y" not in omit_bands:
                self.add(FilterID.VISTA_Y.value, y, e_y, "VHS Y")
            if e_j > -999 and "J" not in omit_bands:
                self.add(FilterID.VISTA_J.value, j, e_j, "VHS J")
            if e_h > -999 and "H" not in omit_bands:
                self.add(FilterID.VISTA_H.value, h, e_h, "VHS H")
            if e_k > -999 and "K" not in omit_bands:
                self.add(FilterID.VISTA_K.value, k, e_k, "VHS Ks")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False

    def add_viking_photometry(self, ra, dec, radius=5, omit_bands=[], dereddened=False):
        """
        Add VISTA Kilo-Degree Infrared Galaxy Survey (VIKING) photometry to the WaveFlux instance based on the specified coordinates.

        This method queries the VIKING catalog for infrared photometric data (Y, J, H, Ks) based on the given celestial
        coordinates (RA, Dec) and a specified search radius. If the query returns valid photometric data, it adds
        the VIKING photometry to the WaveFlux instance for the specified bands. The method returns True if VIKING
        photometry was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve ('JHK' for all bands,
            or a subset of them, e.g., 'JK' for J and Ks bands).

        Returns:
        bool: True if VIKING photometry was added successfully, False otherwise.
        """
        if dec > 5:
            return
        coords = SkyCoord(ra, dec, unit=u.deg)
        radius *= u.arcsec
        Vsa.TIMEOUT = 3000
        table = Vsa.query_region(coords, radius=radius, database="VIKINGDR5", programme_id="VIKING")
        if table:
            table.sort("distance")
            row = table[0]
            y = row["yAperMag3"] - row["aY"] if dereddened else row["yAperMag3"]
            j = row["jAperMag3"] - row["aJ"] if dereddened else row["jAperMag3"]
            h = row["hAperMag3"] - row["aH"] if dereddened else row["hAperMag3"]
            k = row["ksAperMag3"] - row["aKs"] if dereddened else row["ksAperMag3"]
            e_y = row["yAperMag3Err"]
            e_j = row["jAperMag3Err"]
            e_h = row["hAperMag3Err"]
            e_k = row["ksAperMag3Err"]
            len1 = len(self.data)
            if e_y > -999 and "Y" not in omit_bands:
                self.add(FilterID.VISTA_Y.value, y, e_y, "VIKING Y")
            if e_j > -999 and "J" not in omit_bands:
                self.add(FilterID.VISTA_J.value, j, e_j, "VIKING J")
            if e_h > -999 and "H" not in omit_bands:
                self.add(FilterID.VISTA_H.value, h, e_h, "VIKING H")
            if e_k > -999 and "K" not in omit_bands:
                self.add(FilterID.VISTA_K.value, k, e_k, "VIKING Ks")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False

    def add_vvv_photometry(self, ra, dec, radius=5, omit_bands=[], dereddened=False):
        """
        Add VISTA Variables in the Via Lactea Survey (VVV) photometry to the WaveFlux instance based on the specified coordinates.

        This method queries the VVV catalog for infrared photometric data (Y, J, H, Ks) based on the given celestial
        coordinates (RA, Dec) and a specified search radius. If the query returns valid photometric data, it adds
        the VVV photometry to the WaveFlux instance for the specified bands. The method returns True if VVV
        photometry was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve ('JHK' for all bands,
            or a subset of them, e.g., 'JK' for J and Ks bands).

        Returns:
        bool: True if VVV photometry was added successfully, False otherwise.
        """
        if dec > 5:
            return
        coords = SkyCoord(ra, dec, unit=u.deg)
        radius *= u.arcsec
        Vsa.TIMEOUT = 3000
        table = Vsa.query_region(coords, radius=radius, database="VVVDR5", programme_id="VVV")
        if table:
            table.sort("distance")
            row = table[0]
            y = row["yAperMag3"] - row["aY"] if dereddened else row["yAperMag3"]
            j = row["jAperMag3"] - row["aJ"] if dereddened else row["jAperMag3"]
            h = row["hAperMag3"] - row["aH"] if dereddened else row["hAperMag3"]
            k = row["ksAperMag3"] - row["aKs"] if dereddened else row["ksAperMag3"]
            e_y = row["yAperMag3Err"]
            e_j = row["jAperMag3Err"]
            e_h = row["hAperMag3Err"]
            e_k = row["ksAperMag3Err"]
            len1 = len(self.data)
            if e_y > -999 and "Y" not in omit_bands:
                self.add(FilterID.VISTA_Y.value, y, e_y, "VVV Y")
            if e_j > -999 and "J" not in omit_bands:
                self.add(FilterID.VISTA_J.value, j, e_j, "VVV J")
            if e_h > -999 and "H" not in omit_bands:
                self.add(FilterID.VISTA_H.value, h, e_h, "VVV H")
            if e_k > -999 and "K" not in omit_bands:
                self.add(FilterID.VISTA_K.value, k, e_k, "VVV Ks")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False

    def add_allwise_photometry(self, ra, dec, radius=5, omit_bands=[]):
        """
        Add AllWISE photometry to the WaveFlux instance based on the specified coordinates.

        This method queries the AllWISE catalog for photometric data (W1, W2, W3) based on the given celestial
        coordinates (RA, Dec) and a specified search radius. If the query returns valid photometric data, it adds
        the AllWISE photometry to the WaveFlux instance for the specified bands. The method returns True if AllWISE
        photometry was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve ('W1W2W3' for all bands,
            or a subset of them, e.g., 'W1W2' for W1 and W2 bands).

        Returns:
        bool: True if AllWISE photometry was added successfully, False otherwise.
        """
        coords = SkyCoord(ra, dec, unit=u.deg)
        radius *= u.arcsec
        v = Vizier(columns=["+_r", "AllWISE", "W1mag", "e_W1mag", "W2mag", "e_W2mag", "W3mag", "e_W3mag", "W4mag", "e_W4mag", "Jmag", "e_Jmag", "Hmag", "e_Hmag", "Kmag", "e_Kmag"])
        tables = v.query_region(coords, radius=radius, catalog="II/328/allwise")
        if tables:
            table = tables[0].filled(np.nan)
            row = table[0]
            w1 = row["W1mag"]
            w2 = row["W2mag"]
            w3 = row["W3mag"]
            w4 = row["W4mag"]
            e_w1 = row["e_W1mag"]
            e_w2 = row["e_W2mag"]
            e_w3 = row["e_W3mag"]
            e_w4 = row["e_W4mag"]
            len1 = len(self.data)
            if ~np.isnan(e_w1) and "W1" not in omit_bands:
                self.add(FilterID.W1.value, w1, e_w1, "W1")
            if ~np.isnan(e_w2) and "W2" not in omit_bands:
                self.add(FilterID.W2.value, w2, e_w2, "W2")
            if ~np.isnan(e_w3) and "W3" not in omit_bands:
                self.add(FilterID.W3.value, w3, e_w3, "W3")
            if ~np.isnan(e_w4) and "W4" not in omit_bands:
                self.add(FilterID.W4.value, w4, e_w4, "W4")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False

    def add_catwise_photometry(self, ra, dec, radius=5, omit_bands=[]):
        """
        Add CatWISE photometry to the WaveFlux instance based on the specified coordinates.

        This method queries the CatWISE catalog for photometric data (W1, W2) based on the given celestial
        coordinates (RA, Dec) and a specified search radius. If the query returns valid photometric data, it adds
        the CatWISE photometry to the WaveFlux instance for the specified bands. The method returns True if CatWISE
        photometry was successfully added, and False otherwise.

        Parameters:
        ra (float): The right ascension (RA) coordinate in degrees.
        dec (float): The declination (Dec) coordinate in degrees.
        radius (float, optional): The search radius in arcseconds (default is 5 arcseconds).
        bands (str, optional): A string containing the desired photometric bands to retrieve ('W1W2' for both bands,
            or a subset of them, e.g., 'W1' for W1 band).

        Returns:
        bool: True if CatWISE photometry was added successfully, False otherwise.
        """
        coords = SkyCoord(ra, dec, unit=u.deg)
        radius *= u.arcsec
        v = Vizier(columns=["+_r", "Name", "W1mproPM", "e_W1mproPM", "W2mproPM", "e_W2mproPM"])
        tables = v.query_region(coords, radius=radius, catalog="II/365/catwise")
        if tables:
            table = tables[0].filled(np.nan)
            row = table[0]
            w1 = row["W1mproPM"]
            w2 = row["W2mproPM"]
            e_w1 = row["e_W1mproPM"]
            e_w2 = row["e_W2mproPM"]
            len1 = len(self.data)
            if ~np.isnan(e_w1) and "W1" not in omit_bands:
                self.add(FilterID.W1.value, w1, e_w1, "CW1")
            if ~np.isnan(e_w2) and "W2" not in omit_bands:
                self.add(FilterID.W2.value, w2, e_w2, "CW2")
            len2 = len(self.data)
            if len2 > len1:
                return True
        return False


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


def retrieve_filter_info_by_facility(facility_name):
    """
    Retrieve filter information for a specific facility from the SVO Filter Profile Service.

    This function sends a request to the SVO Filter Profile Service to retrieve filter
    information for a specific astronomical facility or telescope. It parses the response
    and returns the filter information as a table.

    Parameters:
    facility_name (str): The name of the facility or telescope for which filter information is requested.

    Returns:
    astropy.table.Table: A table containing filter information for the specified facility.
    """
    params = {"Facility": facility_name}
    response = requests.get(SVO_URL, params=params, timeout=300)
    votable = parse_single_table(BytesIO(response.content))

    return Table(votable.array)


def retrieve_filter_info_by_instrument(instrument_name):
    """
    Retrieve filter information for a specific instrument from the SVO Filter Profile Service.

    This function sends a request to the SVO Filter Profile Service to retrieve filter
    information for a specific instrument. It parses the response and returns the filter
    information as a table.

    Parameters:
    instrument_name (str): The name of the instrument for which filter information is requested.

    Returns:
    astropy.table.Table: A table containing filter information for the specified instrument.
    """
    params = {"Instrument": instrument_name}
    response = requests.get(SVO_URL, params=params, timeout=300)
    votable = parse_single_table(BytesIO(response.content))

    return Table(votable.array)


def retrieve_filter_info_by_name(filter_id):
    """
    Retrieve filter information by its identifier from the SVO Filter Profile Service.

    This function sends a request to the SVO Filter Profile Service to retrieve
    information about a filter based on its identifier ('PhotCalID'). It parses
    the response and extracts the zero point and effective wavelength of the filter.

    Parameters:
    filter_id (str): The identifier of the filter to retrieve information for.

    Returns:
    tuple: A tuple containing two values:
        - zero_point (float): The zero point magnitude of the filter.
        - wavelength (float): The effective wavelength of the filter in microns.
    """
    params = {"PhotCalID": filter_id, "VERB": 0}
    response = requests.get(SVO_URL, params=params, timeout=300)
    votable = parse(BytesIO(response.content))

    zero_point = np.nan
    wavelength = np.nan
    for param in votable.iter_fields_and_params():
        if param.name == "ZeroPoint":
            zero_point = param.value
        if param.name == "WavelengthEff":
            wavelength = param.value

    return zero_point, wavelength / 10000  # micron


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


class TemplateProvider:

    def __init__(self):
        self.module_path = os.path.dirname(inspect.getfile(inspect.currentframe()))

    def get_Kesseli_2017_templates(self, wave_range=None, spt=None, smooth_window=None, print_template_info=True):
        print("Loading Kesseli+2017 templates ...")
        template_dir = join(self.module_path, "templates/Kesseli+2017/")
        template_paths = [template_dir + f for f in os.listdir(template_dir) if f.endswith(".fits") and isfile(join(template_dir, f))]
        templates = []
        for template_path in template_paths:
            template_info = self.extract_Kesseli_2017_template_info(template_path)
            if spt and not template_info.startswith(spt):
                continue
            if print_template_info:
                print(template_info)
            template = fits.open(template_path)
            data = template[1].data
            wavelength = (10 ** data["LogLam"]) * u.AA
            flux = data["Flux"] * u.erg / u.s / u.cm ** 2 / u.AA
            uncertainty = data["PropErr"] * u.erg / u.s / u.cm ** 2 / u.AA
            wf = WaveFlux(template_info, wavelength, flux, uncertainty)
            if wave_range:
                wf.trim(wave_range[0], wave_range[1])
            if smooth_window:
                wf.smooth(smooth_window)
            templates.append(wf)
        return templates

    def extract_Kesseli_2017_template_info(self, file_name):
        pattern = re.compile(r".+?([A-Z]\d+)_([-+]?\d+\.\d+)?_?(\w+)?\.fits")
        match = pattern.match(file_name)
        if match:
            spectral_type = match.group(1)
            metallicity = match.group(2)
            class_info = match.group(3)
            if metallicity:
                return f"{spectral_type}, [Fe/H]={metallicity}, {class_info}"
            else:
                return f"{spectral_type}, {class_info}"
        else:
            pattern_short = re.compile(r".+?([A-Z]\d+)\.fits")
            match = pattern_short.match(file_name)
            if match:
                spectral_type = match.group(1)
                return spectral_type
            else:
                return ""

    def get_Theissen_2022_templates(self, wave_range=None, spt=None, smooth_window=None, print_template_info=True):
        print("Loading Theissen+2022 templates ...")
        template_dir = join(self.module_path, "templates/Theissen+2022/")
        template_paths = [template_dir + f for f in os.listdir(template_dir) if f.endswith(".fits") and isfile(join(template_dir, f))]
        templates = []
        for template_path in template_paths:
            template_info = self.extract_Theissen_2022_template_info(template_path)
            if spt and not template_info.startswith(spt):
                continue
            if print_template_info:
                print(template_info)
            # Apply identical native-pixel boundaries to the wavelength,
            # flux and uncertainty of each order before concatenation. Do not
            # use an already-trimmed wavelength array to slice native errors.
            segments = []
            with fits.open(template_path) as template:
                data = template[0].data
                for order, lower, upper in ((3, 1.00, 1.15), (2, 1.15, 1.33),
                                            (1, 1.43, 1.80), (0, 1.93, 2.40)):
                    native_wave, native_flux, native_unc = data[order, :3]
                    wave, flux = trim(native_wave, native_flux, lower, upper)
                    _, uncertainty = trim(native_wave, native_unc, lower, upper)
                    segments.append(np.stack((wave, flux, uncertainty)))
            wavelength, flux, uncertainty = np.concatenate(segments, axis=1)
            wavelength = wavelength * u.um
            flux = flux * u.Jy
            uncertainty = uncertainty * u.Jy
            wf = WaveFlux(template_info, wavelength, flux, uncertainty, model_params={"spt": template_info})
            if wave_range:
                wf.trim(wave_range[0], wave_range[1])
            if smooth_window:
                wf.smooth(smooth_window)
            templates.append(wf)
        return templates

    def extract_Theissen_2022_template_info(self, file_name):
        pattern = re.compile(r".+?([A-Z]\d+).+?\.fits")
        match = pattern.match(file_name)
        if match:
            spectral_type = match.group(1)
            return f"{spectral_type}"
        else:
            return ""

    def get_Burgasser_2017_templates(self, wave_range=None, spt=None, smooth_window=None, print_template_info=True):
        print("Loading Burgasser+2017 templates ...")
        template_dir = join(self.module_path, "templates/Burgasser+2017/")
        template_paths = [template_dir + f for f in os.listdir(template_dir) if f.endswith(".fits") and isfile(join(template_dir, f))]
        templates = []
        for template_path in template_paths:
            template_info = self.extract_Burgasser_2017_template_info(template_path)
            if spt and not template_info.startswith(spt):
                continue
            if print_template_info:
                print(template_info)
            template = fits.open(template_path)
            data = template[0].data
            wavelength = data[0] * u.um
            flux = data[1] * u.Jy
            uncertainty = data[2] * u.Jy
            wf = WaveFlux(template_info, wavelength, flux, uncertainty, model_params={"spt": template_info})
            if wave_range:
                wf.trim(wave_range[0], wave_range[1])
            if smooth_window:
                wf.smooth(smooth_window)
            templates.append(wf)
        return templates

    def extract_Burgasser_2017_template_info(self, file_name):
        pattern = re.compile(r".+?([A-Z]\d+).+?\.fits")
        match = pattern.match(file_name)
        if match:
            spectral_type = match.group(1)
            return f"{spectral_type}"
        else:
            return ""


class Features:

    def __init__(self):
        self.features = [{"id": "h2o", "label": "H$_2$O", "type": "band", "wavelengths": [0.925, 0.95]}, {"id": "h2o", "label": "H$_2$O", "type": "band", "wavelengths": [1.08, 1.2]},
                         {"id": "h2o", "label": "H$_2$O", "type": "band", "wavelengths": [1.325, 1.55]}, {"id": "h2o", "label": "H$_2$O", "type": "band", "wavelengths": [1.72, 2.14]},
                         {"id": "ch4", "label": "CH$_4$", "type": "band", "wavelengths": [1.1, 1.24]}, {"id": "ch4", "label": "CH$_4$", "type": "band", "wavelengths": [1.28, 1.44]},
                         {"id": "ch4", "label": "CH$_4$", "type": "band", "wavelengths": [1.6, 1.76]}, {"id": "ch4", "label": "CH$_4$", "type": "band", "wavelengths": [2.2, 2.35]},
                         {"id": "co", "label": "CO", "type": "band", "wavelengths": [2.29, 2.39]}, {"id": "tio", "label": "TiO", "type": "band", "wavelengths": [0.6569, 0.6852]},
                         {"id": "tio", "label": "TiO", "type": "band", "wavelengths": [0.705, 0.727]}, {"id": "tio", "label": "TiO", "type": "band", "wavelengths": [0.76, 0.8]},
                         {"id": "tio", "label": "TiO", "type": "band", "wavelengths": [0.825, 0.831]}, {"id": "tio", "label": "TiO", "type": "band", "wavelengths": [0.845, 0.86]},
                         {"id": "vo", "label": "VO", "type": "band", "wavelengths": [1.04, 1.08]}, {"id": "young vo", "label": "VO", "type": "band", "wavelengths": [1.17, 1.2]},
                         {"id": "cah", "label": "CaH", "type": "band", "wavelengths": [0.6346, 0.639]}, {"id": "cah", "label": "CaH", "type": "band", "wavelengths": [0.675, 0.705]},
                         {"id": "crh", "label": "CrH", "type": "band", "wavelengths": [0.8611, 0.8681]}, {"id": "feh", "label": "FeH", "type": "band", "wavelengths": [0.8692, 0.875]},
                         {"id": "feh", "label": "FeH", "type": "band", "wavelengths": [0.98, 1.03]}, {"id": "feh", "label": "FeH", "type": "band", "wavelengths": [1.19, 1.25]},
                         {"id": "feh", "label": "FeH", "type": "band", "wavelengths": [1.57, 1.64]}, {"id": "h2", "label": "H$_2$", "type": "band", "wavelengths": [1.5, 2.4]},
                         {"id": "sb", "label": "*", "type": "band", "wavelengths": [1.6, 1.64]}, {"id": "h", "label": "H I", "type": "line", "wavelengths": [1.004, 1.005]},
                         {"id": "h", "label": "H I", "type": "line", "wavelengths": [1.093, 1.094]}, {"id": "h", "label": "H I", "type": "line", "wavelengths": [1.281, 1.282]},
                         {"id": "h", "label": "H I", "type": "line", "wavelengths": [1.944, 1.945]}, {"id": "h", "label": "H I", "type": "line", "wavelengths": [2.166, 2.166]},
                         {"id": "na", "label": "Na I", "type": "line", "wavelengths": [0.8186, 0.8195]}, {"id": "na", "label": "Na I", "type": "line", "wavelengths": [1.136, 1.137]},
                         {"id": "na", "label": "Na I", "type": "line", "wavelengths": [2.206, 2.209]}, {"id": "cs", "label": "Cs I", "type": "line", "wavelengths": [0.8521, 0.8521]},
                         {"id": "cs", "label": "Cs I", "type": "line", "wavelengths": [0.8943, 0.8943]}, {"id": "rb", "label": "Rb I", "type": "line", "wavelengths": [0.78, 0.78]},
                         {"id": "rb", "label": "Rb I", "type": "line", "wavelengths": [0.7948, 0.7948]}, {"id": "mg", "label": "Mg I", "type": "line", "wavelengths": [1.7113336, 1.7113336]},
                         {"id": "mg", "label": "Mg I", "type": "line", "wavelengths": [1.5745017, 1.577015]}, {"id": "mg", "label": "Mg I", "type": "line", "wavelengths": [1.4881595, 1.4881847, 1.5029098, 1.5044356]},
                         {"id": "mg", "label": "Mg I", "type": "line", "wavelengths": [1.1831422, 1.2086969]}, {"id": "ca", "label": "Ca I", "type": "line", "wavelengths": [0.6573, 0.6573]},
                         {"id": "ca", "label": "Ca I", "type": "line", "wavelengths": [2.26311, 2.265741]}, {"id": "ca", "label": "Ca I", "type": "line", "wavelengths": [1.978219, 1.985852, 1.986764]},
                         {"id": "ca", "label": "Ca I", "type": "line", "wavelengths": [1.931447, 1.94583, 1.951105]}, {"id": "caii", "label": "Ca II", "type": "line", "wavelengths": [1.184224, 1.195301]},
                         {"id": "caii", "label": "Ca II", "type": "line", "wavelengths": [0.985746, 0.993409]}, {"id": "al", "label": "Al I", "type": "line", "wavelengths": [1.672351, 1.675511]},
                         {"id": "al", "label": "Al I", "type": "line", "wavelengths": [1.3127006, 1.3154345]}, {"id": "fe", "label": "Fe I", "type": "line", "wavelengths": [1.5081407, 1.549457]},
                         {"id": "fe", "label": "Fe I", "type": "line", "wavelengths": [1.25604314, 1.28832892]},
                         {"id": "fe", "label": "Fe I", "type": "line", "wavelengths": [1.14254467, 1.15967616, 1.16107501, 1.16414462, 1.16931726, 1.18860965, 1.18873357, 1.19763233]},
                         {"id": "k", "label": "K I", "type": "line", "wavelengths": [0.7699, 0.7665]}, {"id": "k", "label": "K I", "type": "line", "wavelengths": [1.169, 1.177]},
                         {"id": "k", "label": "K I", "type": "line", "wavelengths": [1.244, 1.252]}]

    def get_all_features(self):
        return self.features

    def get_m_features(self):
        return self.select_features(["k", "na", "feh", "tio", "co", "h2o", "h2"])

    def get_l_features(self):
        return self.select_features(["k", "na", "feh", "tio", "co", "h2o", "h2"])

    def get_t_features(self):
        return self.select_features(["k", "ch4", "h2o", "h2"])

    def get_young_features(self):
        return self.select_features(["vo", "young vo"])

    def get_binary_features(self):
        return self.select_features(["sb"])

    def select_features(self, to_select):
        features = []
        for feature in self.features:
            if feature["id"] in to_select:
                features.append(feature)
        return features
