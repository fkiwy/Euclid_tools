"""Monte Carlo draws and uncertainty summaries."""

import itertools
import multiprocessing
import os
from collections import Counter
from copy import deepcopy
from functools import partial

import numpy as np

from .fitting import _PreparedTemplate, _fit_scale, _sorted_spectrum
from .metrics import _effective_errors, _validate_errors, _values
from .results import DistributionSummary, MonteCarloResult
from .waveflux import WaveFlux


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
    from .sed import SED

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


class _UncertaintyMixin:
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
