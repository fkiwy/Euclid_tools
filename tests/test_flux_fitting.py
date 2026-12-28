import numpy as np
import pytest

from flux_comp.core import FitResult, SED, WaveFlux


def spectrum(flux, errors=None, wave=None):
    obj = WaveFlux()
    obj.photometry = False
    obj.create_table(np.arange(len(flux)) if wave is None else wave, flux,
                     np.ones(len(flux)) if errors is None else errors)
    return obj


def test_exact_match_wins_and_inputs_are_unchanged():
    ref = spectrum([1, 2, 4])
    tpl = spectrum([1, 2, 4])
    tpl.label = "exact"
    best = SED().compare(ref, [spectrum([2, 3, 5]), tpl])
    assert best.label == "exact"
    assert best.statistic == 0
    assert not ref.reference
    np.testing.assert_array_equal(tpl.data["Flux"], [1, 2, 4])


def test_weighted_scale_and_uncertainty():
    ref = spectrum([2, 4, 12], [1, 1, 3])
    tpl = spectrum([1, 2, 3])
    best = SED().compare(ref, [tpl], normalization="weighted")
    scale = 14 / 6
    np.testing.assert_allclose(best.data["Flux"], np.arange(1, 4) * scale)
    np.testing.assert_allclose(best.data["Uncertainty"], scale)
    assert best.statistic == pytest.approx((5 * (2 - scale)**2 + (4 - scale)**2) / 2)
    np.testing.assert_array_equal(tpl.data["Flux"], [1, 2, 3])


def test_weighted_offset_and_dof():
    ref = spectrum([6, 5, 10])
    tpl = spectrum([1, 2, 3])
    best = SED().compare(ref, [tpl], normalization="weighted", fit_offset=True)
    np.testing.assert_allclose(best.data["Flux"], [5, 7, 9])
    assert best.statistic == pytest.approx(6)
    assert SED().compare(ref, [spectrum([1, 1, 1])], normalization="weighted",
                         fit_offset=True) is None


def test_overlap_and_interpolation():
    ref = spectrum([100, 2, 4, 6, 100])
    tpl = spectrum([0.5, 3.5], wave=[0.5, 3.5])
    sed = SED()
    best = sed.compare(ref, [spectrum([1], wave=[9]), tpl], trim_wave=True,
                       normalization="weighted")
    assert best.statistic == 0
    np.testing.assert_array_equal(sed.data[0].data["Wavelength"], [1, 2, 3])
    assert sed.compare(ref, [spectrum([1], wave=[9])]) is None
    assert sed.results == []


def test_shared_mask_for_fit_and_score():
    ref = spectrum(np.ma.array([2, 4, 99, 99, 99, 99], mask=[0, 0, 0, 0, 0, 1]),
                   [1, 1, np.nan, 0, -1, 1])
    best = SED().compare(ref, [spectrum([1]*6)], normalization="weighted")
    np.testing.assert_allclose(best.data["Flux"], 3)
    assert best.statistic == pytest.approx(2)


def test_errors_and_degrees_of_freedom():
    score = SED().compare_fluxes
    errors = np.array([np.nan, np.nan])
    args = ([2, 2], errors, [1, 1], "reduced-chi2")
    assert score(*args, fallback_fraction=0.5) == 2
    assert np.isnan(errors).all()
    assert np.isnan(score(*args, fallback_fraction=None))
    assert score([2, 2], [0, 1], [1, 1], "reduced-chi2", uncertainty_floor=0.5) == 5
    assert np.isnan(score([2], [1], [1], "student-t"))
    assert SED().compare(spectrum([2]), [spectrum([1])], normalize=False).statistic == 1
    assert np.isnan(score([1, 1], errors, [1, 2], "root-mean-squared-error"))


@pytest.mark.parametrize("options", [
    {"normalization": "unknown"}, {"fit_offset": True},
    {"uncertainty_floor": -1}, {"fallback_fraction": np.inf},
])
def test_invalid_options(options):
    with pytest.raises(ValueError):
        SED().compare(spectrum([1, 2]), [spectrum([1, 2])], **options)


def test_fit_result_reports_only_scored_samples():
    ref = spectrum([50, 6, 99, 5, 10, 50], [1, 1, 0, 1, 1, 1])
    tpl = spectrum([1, 1.5, 2, 3], wave=[1, 2, 3, 4])
    sed = SED()
    result = sed.compare(ref, [tpl], normalization="weighted", fit_offset=True,
                         trim_wave=True, return_result=True)
    assert isinstance(result, FitResult)
    assert result.best_match is sed.get_best_match()
    assert result.metric == "reduced-chi2"
    assert result.statistic == pytest.approx(6)
    assert result.scale_factor == pytest.approx(2)
    assert result.offset == pytest.approx(3)
    assert result.degrees_of_freedom == 1
    assert result.wavelength_range == (1, 4)
    np.testing.assert_array_equal(result.wavelengths, [1, 3, 4])
    np.testing.assert_allclose(result.residuals, [1, -2, 1])
    assert sed.compare(ref, [], return_result=True) is None


def test_fit_result_cosine_ranking_and_ties():
    sed = SED()
    templates = [spectrum([0, 1]), spectrum([2, 0]), spectrum([1, 0])]
    for tpl, label in zip(templates, ["other", "first", "second"]):
        tpl.label = label
    result = sed.compare(spectrum([1, 0]), templates, metric="cosine-similarity",
                         normalize=False, return_result=True)
    assert [row.label for row in result.ranking] == ["first", "second", "other"]
    assert [row.statistic for row in result.ranking] == [r[0] for r in sed.results]
    assert result.scale_factor == 1 and result.offset == 0
    assert result.degrees_of_freedom == 2
    np.testing.assert_array_equal(result.residuals, [-1, 0])


def test_fit_result_omitted_bands():
    ref = spectrum([1, 99, 3])
    ref.photometry = True
    ref.used_bands = ["J", "H", "K"]
    ref.used_photometry = {band: [10, 1] for band in ref.used_bands}
    result = SED().compare(ref, [spectrum([1, 2, 3])], number_of_bands_to_omit=1,
                           return_result=True)
    assert result.omitted_bands == ("H",)
    assert result.statistic == 0
    assert len(result.ranking) == 3
    np.testing.assert_array_equal(result.wavelengths, [0, 2])
