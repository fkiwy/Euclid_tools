"""Validity masks, error policies and similarity metrics."""

import numpy as np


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


class _MetricsMixin:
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
