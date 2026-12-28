# Euclid Tools

[![astropy](https://img.shields.io/badge/powered%20by-AstroPy-orange.svg?style=flat)](https://www.astropy.org/)

Python tools for retrieving, visualizing, and comparing spectra and image cutouts
from **Euclid Q1 and DR1-Foundation**. The singular retrieval methods default
to Q1; select DR1 explicitly with `release="dr1"`. Query the MER catalog through ESA or
IRSA, plot NISP spectra and VIS/Y/J/H images, and compare spectra with bundled
template libraries.

**Version guide.** This README follows `main`. The [published v2.0.0 release](https://github.com/fkiwy/Euclid_tools/tree/v2.0.0)
supports Q1 and DR1-Foundation. Install `main` for weighted fitting, structured
results, expanded Monte Carlo options, residual plots and the new module layout.
See the [changelog](CHANGELOG.md#unreleased) for changes since v2.0.0.

## Contents

- [Installation](#installation)
- [Quick start](#quick-start)
- [Functionality overview](#functionality-overview)
- [API guide](#api-guide)
  - [Navigating flux_comp](#navigating-flux_comp)
- [Examples](#examples)
  - [Weighted template fitting](#weighted-template-fitting)
  - [Structured fitting results](#structured-fitting-results)
  - [Fitting large template libraries](#fitting-large-template-libraries)
  - [Plotting fit residuals](#plotting-fit-residuals)
  - [Monte Carlo uncertainty estimates](#monte-carlo-uncertainty-estimates)
- [Release and archive guides](#release-and-archive-guides)
- [Migration from v1.0.0](#migration-from-v100)
- [Development](#development)
- [Troubleshooting](#troubleshooting)
- [Citation](#citation)
- [Licence and third-party data](#licence-and-third-party-data)

## Installation

Requires **Python 3.10 or newer**. For the examples on this page, clone
`main`. To reproduce the published release, substitute `--branch v2.0.0`
for `--branch main` and follow the [v2.0.0 README](https://github.com/fkiwy/Euclid_tools/blob/v2.0.0/README.md).

```bash
git clone --branch main https://github.com/fkiwy/Euclid_tools.git
cd Euclid_tools
python -m venv .venv
```

Activate the virtual environment:

```bash
# Linux / macOS
source .venv/bin/activate

# Windows PowerShell
.venv\Scripts\Activate.ps1
```

Install the package, its dependencies, and bundled spectral templates:

```bash
python -m pip install .
```

Archive queries and data downloads require Internet access to the selected
archive. Local spectrum processing, plotting, and bundled template loading can
be used without an archive connection.

## Quick start

Search around a sky position, with coordinates in **degrees** and the search
radius in **arcseconds**:

```python
from euclid_tools.backends import get_backend

backend = get_backend("esa")  # Use "irsa" to query IRSA instead.
objects = backend.retrieve_objects(
    ra=266.4850113, dec=64.9936424, search_radius=5
)
if objects is not None and len(objects) > 0:
    print(objects)
    object_id = str(objects[0]["object_id"])
    spectrum = backend.retrieve_spectrum(object_id)
    if spectrum is not None:
        print(spectrum)
else:
    print("No objects found in this search region.")
```

Both backends expose the same core methods. `radius` and `search_radius` are
aliases: supply either one; if both are provided, their values must agree.
Both cone-search helpers accept an explicit catalog row `limit`; their
archive/client defaults differ. Transport-specific options also differ. ESA is the recommended starting backend; response times depend on the
archive and request.

## Functionality overview

This toolkit provides the following core functionality:

- **Object Search and Data Retrieval**
    - Search for Euclid sources near specified sky coordinates.
    - Retrieve source data from the Euclid MER catalog.

The helpers derive magnitudes from catalog fluxes in microJy. Q1 includes
profile and aperture AB/Vega outputs. DR1 includes VIS PSF and Y/J/H template-fit
AB magnitudes by default; optional Vega columns require an explicit,
source-recorded convention. No official DR1 Vega coefficients or DR1 aperture
calibration are inferred. See [release support](docs/DR1_FOUNDATION.md).

- **Spectrum Retrieval and Visualization**
    - Retrieve NISP spectra (slitless grism) for individual sources.
    - Plot flux and uncertainty versus wavelength.

- **Image Cutout Retrieval**
    - Retrieve available VIS, Y, J and H cutouts around requested sky coordinates.
    - Plot single- and multi-band image views (with customizable RGB assignments).

- **Spectral Comparison**
    - Mask unreliable flux or error values.
    - Match Euclid spectra to template libraries (e.g., Burgasser+2017, Theissen+2022).
    - Automatically evaluate fits using reduced χ² or other metrics.
    - Fit a scale and optional offset with inverse-variance weights.
    - Inspect ranked templates, residuals and uncertainty bands.
    - Estimate parameter intervals and selection frequencies with seeded Monte Carlo draws.
    - Reuse interpolated templates across draws and optionally retain only the top fitted spectra.

## API guide

### Repository layout

Implementation code lives in `src/`, tests in `tests/`, and package metadata and
dependencies in `pyproject.toml`. The root-level `euclid_tools/` and `flux_comp/`
directories are compatibility loaders for users importing directly from a clone;
they are not included in installed distributions. Both public package names
remain available; see [migration notes](#migration-from-v100) for API changes.

The toolset consists of several scripts and modules:

- **`compare_spectrum_example.py`**: Example script to compare a spectrum with template SEDs.
- **`esa_tools_example.py`**: Example script for retrieving and plotting data from the ESA archive.
- **`irsa_tools_example.py`**: Example script for retrieving and plotting data from the IRSA archive.
- **`src/euclid_tools/esa_tools.py`**: Contains functions for interacting with the ESA archive.
- **`src/euclid_tools/irsa_tools.py`**: Contains functions for interacting with the IRSA archive.
- **`src/euclid_tools/image_plotter.py`**: Functions for plotting image cutouts.
- **`src/euclid_tools/backends.py`**: Backend factory and adapters (`get_backend`)
- **`src/euclid_tools/shared.py`**: Shared utility functions used across the toolset.
- **`src/flux_comp/core.py`** preserves the public imports for spectral analysis.

### Navigating flux_comp

Existing code can keep using `from flux_comp.core import SED, WaveFlux`.
The same classes are available directly from `flux_comp.sed` and
`flux_comp.waveflux`. The table shows where to find each implementation
under `src/flux_comp/`.

| Modules | Responsibility |
| --- | --- |
| `sed.py`, `waveflux.py` | Collections and individual spectra or photometric measurements |
| `fitting.py`, `metrics.py` | Template preparation, fitting, ranking and scoring |
| `uncertainty.py`, `results.py` | Monte Carlo simulations and structured result types |
| `plotting.py`, `features.py` | Plots, residual diagnostics and spectral annotations |
| `photometry.py`, `filters.py`, `uhs.py` | Survey queries, filter metadata and UHS access |
| `spectra.py`, `conversions.py` | Spectral transformations and unit conversions |
| `templates.py` | Readers for the FITS libraries in `templates/` |

The public methods remain on `SED` and `WaveFlux`. Private mixins group
related methods by responsibility. Tests that patch internal helpers should
patch the module that uses the helper, such as `flux_comp.uncertainty`
for Monte Carlo sampling.

### Retrieve an object by ID

Both `esa_tools` and `irsa_tools`, as well as `get_backend("esa")` and
`get_backend("irsa")`, provide `retrieve_object_by_id(object_id)`:

```python
from euclid_tools import esa_tools

result = esa_tools.retrieve_object_by_id("123456789")
if result is not None:
    print(result[0])
```

Pass the numeric MER `object_id` as a string, optionally with a leading minus sign. The result is an Astropy Table
with the same catalog formatting and added magnitudes as `retrieve_objects()`,
without `separation`. A missing object returns `None`; an invalid ID raises
`ValueError`.

### 1. `retrieve_objects()`

Access via `get_backend('esa')` or `get_backend('irsa')` — backends implement this method.

This function allows users to retrieve catalog objects from the Euclid archive based on coordinates and a specified
search radius.

#### Parameters:

- `ra`: Right Ascension of the target object, in degrees.
- `dec`: Declination of the target object, in degrees.
- `search_radius` / `radius`: Positive finite radius in arcseconds; aliases must agree.
- `release`: `"q1"` (default) or `"dr1"`.
- `catalogue`: For DR1, `"wide_survey"` (default) or `"deep_survey"`; IRSA also supports mode catalogs. Omit for Q1.
- `limit`: Optional client row limit; defaults are archive-specific.
- `vega_calibration`: Optional explicit DR1 Vega convention; [required fields](docs/DR1_VEGA_CALIBRATION.md).

#### Returns:

- An Astropy Table containing objects within the search radius, or `None`
  when no objects are found.

For Q1, both ESA and IRSA include AB and Vega magnitudes and their propagated uncertainties. Existing PSF (VIS) and
template-fit (Y, J, H) columns retain names such as `VIS_AB_mag`, `VIS_AB_err`, `Y_Vega_mag`, and `Y_Vega_err`.
DR1 returns profile AB columns by default. Optional `vega_calibration` supplies
explicit reference fluxes, passbands and a Vega spectrum, with a recorded source;
see the [DR1 Vega contract and template](docs/DR1_VEGA_CALIBRATION.md). Official DR1
Vega coefficients are not bundled. Additional Q1 aperture measurements use these
input columns and output prefixes:

| Flux column | Flux uncertainty column | Output prefix |
| --- | --- | --- |
| `flux_vis_4fwhm_aper` | `fluxerr_vis_4fwhm_aper` | `VIS_4fwhm_aper` |
| `flux_y_2fwhm_aper` | `fluxerr_y_2fwhm_aper` | `Y_2fwhm_aper` |
| `flux_j_2fwhm_aper` | `fluxerr_j_2fwhm_aper` | `J_2fwhm_aper` |
| `flux_h_2fwhm_aper` | `fluxerr_h_2fwhm_aper` | `H_2fwhm_aper` |

Each prefix has four output columns: `<prefix>_AB_mag`, `<prefix>_AB_err`, `<prefix>_Vega_mag`, and
`<prefix>_Vega_err`. For example, the VIS aperture AB magnitude and uncertainty are `VIS_4fwhm_aper_AB_mag`
and `VIS_4fwhm_aper_AB_err`. All magnitude and uncertainty columns have units of `mag` and are rounded to
three decimal places.

### 2. `retrieve_spectrum()`

ESA/IRSA shared behavior, corrections and retained differences are documented in
the [backend parity audit](docs/BACKEND_PARITY.md).

Access via `get_backend('esa')` or `get_backend('irsa')` — backends implement this method.

This function retrieves the spectrum of a given object from the Euclid archive based on the object ID.

#### Parameters:

- `object_id`: Exact numeric MER identifier for the selected release; association multiplicity is handled explicitly.
- `release`: `"q1"` (default) or `"dr1"`.
- `grism`, `product`: DR1 red/blue or exact file/HDU selection. Use `discover_spectra` and `retrieve_spectra` when needed.
- `save_spectrum`: If True, saves the spectrum to a FITS file in the specified output directory.
- `output_dir`: Directory where the spectrum FITS file will be saved if `save_spectrum` is True.
- `object_name`: Name of the object to use for the output file name. If not provided, defaults to 'E{object_id}'.

#### Returns:

- An Astropy QTable containing the spectrum data, including wavelength, flux, error, mask, quality flags, and number of
  dither positions when supplied; `None` for no matching spectrum. Ambiguity and malformed products raise.

### 3. `remove_bad_values()`

Import this helper directly with `from euclid_tools.shared import remove_bad_values`.

This function removes rows flagged by your predicate on the `MASK` column,
and rows whose wavelength is not finite. It preserves the units of the retained data.

#### Parameters:

- `spectrum`: The input spectrum table containing columns WAVELENGTH, FLUX, ERROR, and MASK.
- `mask_func`: A function that takes the MASK column values and returns a boolean mask. Example:
  `lambda mask: (mask % 2 == 1) | (mask >= 64)`.

#### Returns:

- A new Astropy `QTable` containing only retained rows and the columns
  `WAVELENGTH`, `FLUX`, and `ERROR`. The `MASK` column is not retained.

The predicate must return `True` for rows to discard. The example predicate is
a choice of quality filter, not a universal recommendation for every analysis.

### 4. `retrieve_cutout()`

Access via `get_backend('esa')` or `get_backend('irsa')` — backends implement this method.

This function retrieves an image cutout for a given region around the target object and specified band (e.g., VIS, Y, J,
H).

#### Parameters:

- `ra`: Right Ascension of the target object, in degrees.
- `dec`: Declination of the target object, in degrees.
- `search_radius`: Radius (in arcseconds) to define the region of interest.
- `cutout_size`: Size (in arcseconds) of the cutout.
- `band`: `"VIS"`, `"Y"`, `"J"` or `"H"`.
- `release`: `"q1"` (default) or `"dr1"`.
- `tiling`, `selection`, `tile_id`, `product`: DR1 mosaic collection/class and exact tile/product selectors. See the archive guides below.

#### Returns:

- A FITS image HDU, or `None` for no matching image. DR1 ambiguity requires an explicit tile/product.

### 5. Plotting spectra (`SED.plot()`)

Create a `WaveFlux` from wavelength, flux and optional uncertainty quantities.
Use `sed.add(waveflux)` for a single spectrum or `sed.compare(...)` to add
the reference and its best matches. Call `sed.to_flux_lambda()` after fitting
to convert the stored spectra from Jy to flux per unit wavelength.

`sed.plot()` writes a PNG to the system temporary directory by default.
Set `plot_format="pdf"` for PDF, `output_dir="."` for the working directory
and `open_plot=False` for headless use. Use `spec_uncertainty=True` for
spectral uncertainty bands or `phot_uncertainty=True` for photometric error
bars. After a successful comparison, `show_residuals=True` adds a
[diagnostic panel](#plotting-fit-residuals) for the winning fit.

### 6. `plot_images()`

Import with `from euclid_tools.image_plotter import plot_images`; implementation is in `src/euclid_tools/image_plotter.py`.

This function generates plots for multiple images (cutouts) of the object in different bands (e.g., VIS, Y, J, H). The
images can be combined into RGB composites.

#### Parameters:

- `ra`: Right Ascension of the target object, in degrees.
- `dec`: Declination of the target object, in degrees.
- `images`: A list of dictionaries containing image data for each band.
- `img_size`: The size of the image cutout (in arcseconds).
- `image_contrast`: Contrast level to adjust the image brightness.
- `output_dir`: Directory where the plot will be saved.
- `open_plot`: Whether to open the plot file after saving.
- `plot_format`: The format of the plot (e.g., "pdf", "png").

#### Output:

- A saved plot of the RGB images.

### 7. Comparing spectra to templates (`SED.compare()`)

`sed.compare(spectrum, templates)` scores each template on the overlapping
wavelengths. The defaults are reduced chi-squared and legacy normalization.
Use `normalization="weighted"` for an inverse-variance fit or `normalize=False`
to compare absolute fluxes. The method minimizes the score except for cosine
similarity, where the highest value wins.

The default return is the best `WaveFlux`, or `None` if no fit is valid.
Set `number_of_matches` to control how many templates appear in the plot.
Use `return_result=True` for [ranked diagnostics](#structured-fitting-results)
or `compare_with_uncertainties()` to [repeat the fit with noise](#monte-carlo-uncertainty-estimates).

## Examples

Run `python esa_tools_example.py` or `python irsa_tools_example.py` after
installation. Both default to DR1 `deep_survey` at **58.1332495, -49.1830038**,
with **59.7913643, -47.6826163** as an alternative. Set `release="q1"` to keep
the coordinates and automatically select Q1's catalog. Set
`dr1_catalogue="wide_survey"` for DR1 wide products. The examples derive image
tiling and tile selection from the selected catalog. Their module docstrings
explain product selectors, units, plotting and limitations.

ESA's runnable example exports PNG and IRSA's exports PDF; both use Agg and the
system temporary directory unless plotting options are changed. Use separate
output directories to keep plots from different releases. DR1 defaults to AB
photometry and no quality-mask filtering is imposed by these retrieval examples.

The smaller snippets below deliberately illustrate the library's **Q1 default**.
The spectrum plots use ESA Q1 red-grism observations. Examples 1 and 3
use the first target below. Substitute the corresponding ID and name to
reproduce either of the other targets. The image cutouts are separate
illustrations. These plots do not establish Q1/DR1 calibration equivalence.

| Q1 MER object ID | Object name | Best Theissen+2022 match in Example 3 |
| --- | --- | --- |
| `-581332495491830038` | `J035231.98-491058.81` | T7 |
| `-597913643476826162` | `J035909.93-474057.42` | T5 |
| `2664850113649936423` | `J174556.40+645937.11` | T5 |

### Example 1: Retrieving and Plotting a Spectrum

Trim the noisy edges to approximately 1.21–1.89 µm and save a PNG with
the observed uncertainty band. The standalone plots use the unfiltered data.

```python
from euclid_tools.backends import get_backend
from flux_comp.core import SED, WaveFlux

object_id = "-581332495491830038"
name = "J035231.98-491058.81"
data = get_backend("esa").retrieve_spectrum(object_id, release="q1")
if data is None:
    raise RuntimeError("No spectrum is available for this object.")

wf = WaveFlux("Euclid Q1", data["WAVELENGTH"], data["FLUX"], data["ERROR"])
wf.trim(1.21, 1.89)
sed = SED(name)
sed.add(wf)
sed.to_flux_lambda()
sed.plot(spec_uncertainty=True, show_grid=True, line_width=0.85,
         legend_location="upper right", plot_format="png",
         open_plot=False, output_dir=".")
```

The example writes `J035231.98-491058.81.png`. The repository adds
`_spectrum` to the filename to distinguish it from the image cutouts.

![Spectrum1](example_plots/J035231.98-491058.81_spectrum.png)
![Spectrum2](example_plots/J035909.93-474057.42_spectrum.png)
![Spectrum3](example_plots/J174556.40+645937.11_spectrum.png)

### Example 2: Retrieving and Plotting Image Cutouts

This example shows how to retrieve image cutouts for a given object using different bands, and plot them using the
`plot_images` function. The full example code can be found in `esa_tools_example.py`.

```python
from euclid_tools.backends import get_backend
from euclid_tools.image_plotter import plot_images

# Define object coordinates and cutout size (arcsec)
# ra, dec = 58.1332495, -49.1830038
# ra, dec = 59.7913643, -47.6826163
ra, dec = 266.4850113, 64.9936424
cutout_size = 20  # arcsec

# Retrieve image cutouts for different bands via backend
backend = get_backend('esa')
search_radius = 5  # arcsec
vis_hdu = backend.retrieve_cutout(ra, dec, search_radius=search_radius, cutout_size=cutout_size, band="VIS")
y_hdu = backend.retrieve_cutout(ra, dec, search_radius=search_radius, cutout_size=cutout_size, band="Y")
j_hdu = backend.retrieve_cutout(ra, dec, search_radius=search_radius, cutout_size=cutout_size, band="J")
h_hdu = backend.retrieve_cutout(ra, dec, search_radius=search_radius, cutout_size=cutout_size, band="H")

# Prepare the images list for plotting
images = [
    {"hdu": vis_hdu, "band": "VIS", "rgb": "b"},
    {"hdu": y_hdu, "band": "Y", "rgb": "g"},
    {"hdu": j_hdu, "band": "J", "rgb": None},
    {"hdu": h_hdu, "band": "H", "rgb": "r"},
]

# Plot the images in a single figure
if any(image["hdu"] is None for image in images):
    raise RuntimeError("One or more requested cutouts are unavailable.")

plot_images(ra, dec, images, cutout_size, plot_format="pdf", open_plot=False, output_dir=".")
```

![Images1](example_plots/J035231.98-491058.81_images.png)
![Images2](example_plots/J035909.93-474057.42_images.png)
![Images3](example_plots/J174556.40+645937.11_images.png)

### Example 3: Compare Spectrum to Template Using `flux_comp`

Use the same Q1 target with the filter and template smoothing from
[compare_spectrum_example.py](compare_spectrum_example.py). This version
adds residuals and saves the figure without launching an external viewer.
The Q1 mask is illustrative. Check flag meanings before using it for science.

```python
from flux_comp.core import SED, WaveFlux, TemplateProvider
from euclid_tools.backends import get_backend
from euclid_tools.shared import remove_bad_values

object_id = "-581332495491830038"
name = "J035231.98-491058.81"
data = get_backend("esa").retrieve_spectrum(object_id, release="q1")

if data is None:
    raise RuntimeError("No spectrum is available for this object.")

# Illustrative Q1 filter: verify flag meanings for your release and analysis.
data = remove_bad_values(data, mask_func=lambda mask: (mask % 2 == 1) | (mask >= 64))

# Retrieve templates for comparison
template_name = "Theissen+2022"
provider = TemplateProvider()
templates = provider.get_Theissen_2022_templates(smooth_window=10)

spectrum = WaveFlux("Euclid Q1", data["WAVELENGTH"], data["FLUX"], data["ERROR"])
sed = SED(name + " vs. " + template_name)
best = sed.compare(spectrum, templates, trim_wave=True, metric="reduced-chi2")
if best is None:
    raise RuntimeError("No template produced a valid score.")

sed.to_flux_lambda()
sed.plot(reference_on_top=False, spec_uncertainty=True, show_residuals=True,
         show_grid=True, line_width=0.85, legend_location="upper right",
         plot_format="png", open_plot=False, output_dir=".")
```

The examples below reuse `spectrum` and `templates` from this block.
Use a fresh `SED` for each fit so earlier curves and unit conversions
do not carry over.

![Comparison1](example_plots/J035231.98-491058.81_vs._Theissen+2022.png)
![Comparison2](example_plots/J035909.93-474057.42_vs._Theissen+2022.png)
![Comparison3](example_plots/J174556.40+645937.11_vs._Theissen+2022.png)

#### Weighted template fitting

The example uses the default mean-ratio normalization and residual shift.
To minimize chi-squared using the observed uncertainties, replace the comparison
call with the following before converting flux units.

```python
best = sed.compare(spectrum, templates, trim_wave=True,
                   normalization="weighted", fit_offset=False)
```

The weighted fit allows a signed scale. Set `fit_offset=True` to fit an
additive background as well. Reduced chi-squared uses the number of valid
overlapping samples minus one for scale or two for scale and offset.
With `normalize=False`, the comparison uses all valid samples as degrees of freedom.

Weighted fits exclude missing, negative and infinite errors. A positive
`uncertainty_floor` in reference flux units raises smaller nonnegative errors,
including zero, to that value. If all errors in the overlap are missing,
the default substitutes 20% of the median absolute observed flux.
Set `fallback_fraction=None` to disable this assumption. If no template
has a valid score, `compare` returns `None`.

#### Structured fitting results

Pass `return_result=True` to receive a `FitResult` from `flux_comp.core`.
The default return value remains the winning `WaveFlux`. Both modes return
`None` if no candidate can be scored.

```python
result = SED().compare(spectrum, templates, normalization="weighted",
                       return_result=True)
if result is not None:
    print(result.best_match.label, result.statistic, result.degrees_of_freedom)
    print(result.scale_factor, result.offset, result.wavelength_range)
    for row in result.ranking[:5]:
        print(row.label, row.statistic, row.omitted_bands)
```

Each `FitSummary` in `ranking` describes one valid template and band selection,
best first, regardless of `number_of_matches`. The fitted model is
`scale_factor * template_flux + offset`. The winning `residuals` are observed
minus fitted flux, aligned with `wavelengths` on the valid reference samples.
Both arrays retain their values at fit time (normally Jy and microns for
a spectrum constructed from quantities). Later plot conversions can change
the shared `best_match` object. The `omitted_bands` tuple records deliberate
photometric omissions only.

#### Fitting large template libraries

By default, `sed.results` retains full reference and template spectra for every
valid fit. To keep only the best few pairs while ranking the entire library,
use the following options.

```python
sed = SED()
result = sed.compare(spectrum, templates, number_of_matches=3,
                     return_result=True, retain_results=False)
```

With a successful fit, `result.ranking` still contains every valid summary.
Band subsets are generated as needed. Monte Carlo runs automatically retain
only each draw's winner and reuse interpolated templates within the run
when the wavelength grid is fixed. Complete, modest-sized grids also support
batched weighted chi-squared fitting without a free offset. For small jobs,
`n_jobs=1` can be faster because it avoids starting worker processes.

Run `PYTHONPATH=src python scripts/benchmark_flux.py` from the repository root
to time one comparison and ten seeded draws with one and two workers.
The benchmark uses 40 synthetic templates with 1,024 samples each and
reports the median of three runs after a warm-up.

#### Plotting fit residuals

Use `number_of_matches` to overlay the top templates. The lower panel always
describes the winning template from the latest successful comparison.

```python
sed = SED("Spectrum comparison")
best = sed.compare(spectrum, templates, number_of_matches=2,
                   normalization="weighted", trim_wave=True)
if best is not None:
    sed.plot(show_residuals=True, spec_uncertainty=True, show_grid=True,
             output_dir=".", open_plot=False)
```

The lower panel shows observed minus fitted flux divided by the positive
reference errors used at fit time, including any applied floor or fallback.
The green band marks ±1σ. For unweighted comparisons with partial errors,
only points with usable errors appear there. If none are available, the
panel shows raw differences in the original fitting units. Display offsets
and subsequent flux conversions leave these diagnostics unchanged.

Gray shading marks excluded reference samples within the wavelength overlap.
Set `highlight_masked=False` to hide it. The upper uncertainty envelopes
use the plotted data's own uncertainties. A regular `sed.plot()` keeps
the single-panel layout. The residual panel requires a successful
`sed.compare()` and is unavailable for Monte Carlo averages.

#### Monte Carlo uncertainty estimates

Use a fixed integer seed to reproduce the same Gaussian draws across worker
counts. Run multiprocessing examples under a main guard on platforms that
start fresh Python processes.

```python
if __name__ == "__main__":
    result = SED().compare_with_uncertainties(
        spectrum, templates, iterations=100, random_state=42, n_jobs=2,
        metric="student-t", normalization="weighted",
        confidence_level=0.68, return_result=True,
    )
    print(result.successful_iterations, result.failed_iterations)
    print(result.template_frequencies)
    if result.statistic is not None:
        print(result.statistic.median, result.statistic.lower, result.statistic.upper)
```

Use `n_jobs=1` or `multi_processing=False` for serial execution.
The default and `n_jobs=-1` use up to one worker per CPU. All comparison
metrics and normalization settings are supported. Each sample uses the
reference errors independently. If all errors are missing, the fallback
uses the original reference before perturbation. Invalid errors exclude
those samples even for unweighted metrics.

The default return is the mean fitted `WaveFlux` with population standard
deviations, also available as `result.template` in a `MonteCarloResult`.
Different wavelength grids are combined on their union. Only templates
covering each wavelength contribute there, so sample counts can vary.
Draws without a valid match count as failures and are excluded from summaries.
If all draws fail, the mean template and score summary are `None`.

Frequencies group successful selections by template label. Use unique labels
to distinguish templates. Supply `parameter_keys=["temperature"]` if every
winning template has a numeric `model_params["temperature"]`. Each entry in
`result.parameters` and the score summary report mean, population standard
deviation (`std`), median, and central percentile bounds (`lower`, `upper`).
These describe variation under the assumed measurement noise.

## Release and archive guides

- [DR1-Foundation support and scientific limits](docs/DR1_FOUNDATION.md)
- [ESA catalog selection](docs/ESA_DR1_CATALOG.md) and [ESA spectra/images](docs/ESA_DR1_PRODUCTS.md)
- [IRSA catalogs](docs/IRSA_DR1_CATALOG.md), [spectra](docs/IRSA_DR1_SPECTRA.md) and [images](docs/IRSA_DR1_IMAGES.md)
- [Backend parity and retained differences](docs/BACKEND_PARITY.md)
- [Product provenance](docs/PRODUCT_PROVENANCE.md)
- [Explicit DR1 Vega convention](docs/DR1_VEGA_CALIBRATION.md)
- [Validation records and reproduction](docs/VALIDATION.md)

## Migration from v1.0.0

For the complete list of changes and scientific qualifications, see the
[Changelog](CHANGELOG.md). Two v1.0.0 interfaces were removed:

| v1.0.0 | v2.0.0 |
| --- | --- |
| `euclid_tools.spectrum_plotter.plot_spectrum()` | Build a `flux_comp.core.WaveFlux`, add it to an `SED`, and call `SED.plot()`. See [Example 1](#example-1-retrieving-and-plotting-a-spectrum). |
| `esa_tools.mask_bad_values()` / `irsa_tools.mask_bad_values()` | `euclid_tools.shared.remove_bad_values(spectrum, mask_func)`; provide a release-appropriate discard predicate. |

Q1 remains the default for singular retrieval methods; DR1 callers must select
`release="dr1"` and the appropriate catalog/grism/tile as required. The runnable
ESA and IRSA examples explicitly use DR1 Deep Survey by default. Existing
Theissen+2022 uncertainty-dependent comparisons should be re-evaluated if they
used an older loader: v2.0.0 fixes the selection of uncertainty values so that
wavelength, flux and uncertainty refer to the same original-order pixels.

## Development

Use the `main` checkout from [Installation](#installation).

From the repository root, with your virtual environment activated:

```bash
python -m pip install -e ".[dev]"
python -m pytest
python -m build
```

The editable installation uses your working source files directly. The tests
cover archive APIs with mocked responses, import compatibility, synthetic
fit recovery, masked samples, seeded serial and parallel simulations, and
plot rendering. They do not establish live archive availability.
The build creates a wheel and source distribution in `dist/`, including
the bundled templates.

Run `python scripts/benchmark_flux.py` after installing the checkout to
[benchmark fitting](#fitting-large-template-libraries). Compare the winner
and score as well as elapsed time on the same machine.

Existing imports such as `from euclid_tools.backends import get_backend`,
`from euclid_tools import esa_tools`, and `from flux_comp.core import SED` keep
working. Users running scripts from a repository checkout can continue doing so
with the compatibility loaders, provided dependencies are already installed.
The example scripts retain their original filenames and locations. New code
should use an installation (regular or editable); no `sys.path` changes are needed.

The root `setup.py` remains as a compatibility entry point for older tooling;
`pyproject.toml` is the single source of packaging metadata. Spectral templates
remain alongside `flux_comp` in wheels and source distributions.

## Troubleshooting

- **No catalog match or spectrum:** check for `None` before indexing a result.
  A catalog match does not guarantee an available spectrum or image cutout.
- **Archive connection failures:** check connectivity to ESA or IRSA and any
  proxy or firewall restrictions. An unavailable service is different from a
  successful query with no matching rows.
- **Plotting on a server or cloud workspace:** use `MPLBACKEND=Agg` and pass
  `open_plot=False` to plotting functions. Set `output_dir` explicitly; the
  default is the system temporary directory. The examples above save to the
  current directory. Missing Arial fonts may fall back to an installed font.
- **Import errors:** activate the environment used for installation and run
  `python -m pip check` to check dependency consistency.

## Citation

Please cite `Euclid_tools` using the version you actually used. Structured
software citation metadata is provided in [CITATION.cff](CITATION.cff).
For work using unreleased changes on `main`, also record the commit from
`git rev-parse HEAD`. Package metadata still reports 2.0.0.

- **v2.0.0:** [Zenodo archive, DOI 10.5281/zenodo.25598985](https://doi.org/10.5281/zenodo.25598985).
- **v1.0.0:** [Zenodo archive, DOI 10.5281/zenodo.17846221](https://doi.org/10.5281/zenodo.17846221).
- **All releases:** [GitHub releases](https://github.com/fkiwy/Euclid_tools/releases).

For the Euclid Q1 brown dwarf search that used the first release, see Kiwy et
al. (2026), [A Search for Late-type Brown Dwarfs in the Euclid Quick Data Release
1](https://doi.org/10.3847/1538-3881/ae2fb7), AJ, 171, 108.
When using the spectral template libraries, also cite their original sources.

## Licence and third-party data

The software code is distributed under the [MIT licence](LICENSE). The
bundled third-party spectra have distinct provenance and rights information;
see the [template data notices](src/flux_comp/templates/NOTICE.txt) and the
[SPLAT source references](src/flux_comp/templates/Burgasser+2017/SOURCE_REFERENCES.csv).
The data notice is included in installed distributions as well as the source
archive. Package metadata lists the software licence and the data notice
separately instead of asserting an aggregate licence for the entire archive.
The original FITS files are unchanged in v2.0.0.
