# Changelog

## Unreleased

These changes are available on `main` after v2.0.0. See the
[worked examples](README.md#examples) for fitting and plotting options.

### Added

- `SED.compare()` supports inverse-variance scaling with
  `normalization="weighted"` and an optional fitted offset. Legacy
  normalization remains the default.
- `return_result=True` provides a `FitResult` with the full ranking, fitted
  parameters, wavelength coverage, omitted bands and winning residuals.
- `SED.compare_with_uncertainties()` supports reproducible draws, configurable
  workers, metric selection and optional `MonteCarloResult` summaries with
  percentile intervals, template frequencies and failed-fit counts.
- `SED.plot(show_residuals=True)` displays fit diagnostics and highlights
  excluded samples. Updated all six Q1 spectrum and template comparison plots.

### Changed

- Split `flux_comp` into focused modules while preserving public
  `flux_comp.core` imports. Consolidated VHS, VIKING and VVV photometry queries.
- Reuse sorted templates and fixed-grid interpolations during simulations,
  batch eligible weighted fits and generate band subsets on demand.
  Set `retain_results=False` to limit retained spectrum pairs while keeping
  the structured ranking. Added `scripts/benchmark_flux.py`.
- Refreshed plot styling and isolated Matplotlib settings to each plot.

### Fixed

- Keep perfect matches, reject non-finite scores, restrict scoring to
  overlapping samples and account for fitted parameters in reduced scores.
  Uncertainty floors and missing-error fallback fractions are configurable.
  These corrections can change rankings and scores for existing analyses.
- Align Monte Carlo winners by wavelength before averaging and exclude
  failed fits from summaries.
- Preserve measured fluxes when drawing gaps in spectra.

## 2.0.0

This major release adds support for **Euclid DR1-Foundation** while retaining Q1
as the default for the singular retrieval API. It also brings the installed
Python package version into agreement with the intended GitHub release tag.

### Added

- Release-aware ESA and IRSA MER catalog access, including DR1 Wide and Deep
  Survey selections, and IRSA mode catalogs.
- Direct lookup by numeric MER object ID, including signed identifiers.
- Explicit DR1 spectrum/grism/product discovery and selection; native spectral
  units and bounded retrieval, including red- and blue-grism support where
  available through the selected archive.
- DR1 mosaic/tile selection and image cutouts with native WCS/calibration and
  product provenance; no silent cross-release fallback.
- Shared ESA/IRSA backend factory (`get_backend`) and common utilities.
- Q1 aperture photometry and DR1 profile AB photometry, with optional explicitly
  sourced user-supplied DR1 Vega conventions (no implicit coefficients).
- Public archive documentation, validation fixtures and reproduction scripts.
- Standard `src/` layout, compatible checkout loaders, `pyproject.toml` packaging,
  versioned citation metadata and automated regression/build checks. Use modern
  packaging licence-file metadata to preserve the separate code and template
  rights notices.

### Changed / migration from v1.0.0

- `euclid_tools.spectrum_plotter` was removed. Use `flux_comp.core.WaveFlux` and
  `SED.plot()` to produce spectral plots; `euclid_tools.image_plotter` still
  provides image visualization.
- Backend-specific `mask_bad_values` was replaced by
  `euclid_tools.shared.remove_bad_values`. Pass a mask predicate returning
  `True` for rows to discard. The result contains wavelength, flux and error;
  inspect release-specific flags before choosing a scientific mask.
- `get_backend("esa")` and `get_backend("irsa")` share a retrieval interface.
  `search_radius` and `radius` are aliases (when both provided they must agree).
  Existing direct archive-module calls remain available for supported methods.
- Select `release="dr1"` explicitly for singular DR1 retrieval and provide the
  intended survey or exact product when that distinction is material. Q1 remains
  the default; DR1 will never silently fall back to Q1. See
  [DR1 support and limitations](docs/DR1_FOUNDATION.md).
- Runnable ESA/IRSA examples now explicitly default to DR1 Deep Survey; the
  smaller README examples and comparison example retain the Q1 library default.
- Source distributions now include the documentation, example plots, validation
  scripts and test fixtures required for offline reproduction.

### Fixed

- Corrected Theissen+2022 NIRES template uncertainty alignment: the same
  original-order pixel boundaries are now used for wavelength, flux, and
  uncertainty. All 18 original FITS templates are covered by regression tests.
  The original data files, wavelength coverage, flux selections and Burgasser
  and Kesseli loaders are unchanged. Re-evaluate uncertainty-dependent analyses
  using the affected Theissen templates if comparing with older results.
- Return typed empty tables for ESA CSV metadata and ESA/IRSA spectrum discovery
  with older Astropy versions, including Astropy 6.1 on Python 3.10.
- Prior API, integer-mask, spectral-unit, masked plotting and signed-ID fixes
  made after v1.0.0 are included in this release.

### Scientific scope

The library does not establish DR1 calibration or quality-flag equivalence with
Q1, does not supply official DR1 Vega coefficients, and does not implement a
production candidate-selection or an automatic scientific quality-cut policy.
See [validation](docs/VALIDATION.md) and [template data notices](src/flux_comp/templates/NOTICE.txt).

## 1.0.0 — 2025-12-07

First public release, covering Euclid Q1 spectrum and image-cutout retrieval,
visualization and spectral comparison. See the
[GitHub release](https://github.com/fkiwy/Euclid_tools/releases/tag/v1.0.0) and
[Zenodo archive](https://doi.org/10.5281/zenodo.17846221).
