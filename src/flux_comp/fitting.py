"""Template alignment, normalization and ranking."""

import itertools
from copy import copy
import numpy as np

from .metrics import _samples, _validate_errors, _values
from .plotting import _FitDiagnostics
from .results import FitResult, FitSummary
from .waveflux import WaveFlux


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


class _FittingMixin:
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

    def calculate_combinations(self, data, number_of_bands_to_omit):
        all_combinations = []
        number_of_bands = len(data)
        for i in range(1, number_of_bands_to_omit + 1, 1):
            for combination in itertools.combinations(range(number_of_bands), number_of_bands - i):
                combined_data = np.asanyarray(data)[list(combination)]
                all_combinations.append(combined_data)
        return all_combinations
