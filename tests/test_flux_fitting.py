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


def test_monte_carlo_reproducibility_and_intervals():
    ref = spectrum([2, 2, 2])
    a, b = spectrum([1, 1, 1]), spectrum([3, 3], wave=[0, 2])
    a.label, b.label = "A", "B"
    a.model_params, b.model_params = {"temp": 100}, {"temp": 200}
    options = dict(iterations=20, metric="student-t", normalize=False, verbose=False,
                   random_state=42, parameter_keys=["temp"], confidence_level=0.8,
                   return_result=True)
    serial = SED().compare_with_uncertainties(ref, [a, b], n_jobs=1, **options)
    parallel = SED().compare_with_uncertainties(ref, [a, b], n_jobs=2, **options)
    assert serial.parameters == parallel.parameters
    assert serial.statistic == parallel.statistic
    assert serial.template_frequencies == parallel.template_frequencies
    assert serial.successful_iterations == 20 and serial.failed_iterations == 0
    assert sum(serial.template_frequencies.values()) == pytest.approx(1)
    fraction = serial.template_frequencies["B"]
    assert 0 < fraction < 1
    summary = serial.parameters["temp"]
    assert summary.mean == pytest.approx(100 + 100 * fraction)
    assert (summary.lower, summary.upper) == (100, 200)
    assert summary.median in (100, 150, 200)
    np.testing.assert_allclose(serial.template.data["Flux"], 1 + 2 * fraction)
    np.testing.assert_array_equal(serial.template.data["Flux"], parallel.template.data["Flux"])
    np.testing.assert_array_equal(ref.data["Flux"], [2, 2, 2])
    assert not ref.reference


def test_monte_carlo_default_return_and_fallback(capsys):
    ref = spectrum([2, 4, 6], [np.nan] * 3)
    tpl = spectrum([1, 2, 3])
    sed = SED()
    options = dict(multi_processing=False, iterations=5, random_state=1,
                   normalization="weighted", verbose=False)
    mean = sed.compare_with_uncertainties(ref, [tpl], **options)
    assert isinstance(mean, WaveFlux)
    assert mean is sed.get_best_match()
    assert np.all(mean.data["Uncertainty"] > 0)
    assert np.isnan(ref.data["Uncertainty"]).all()
    failed = sed.compare_with_uncertainties(ref, [tpl], fallback_fraction=None,
                                            return_result=True, **options)
    assert failed.failed_iterations == 5
    assert failed.template is failed.statistic is None
    assert not failed.template_frequencies and not sed.data
    assert capsys.readouterr().out == ""


@pytest.mark.parametrize("options", [{"iterations": 0}, {"n_jobs": 0}, {"confidence_level": 1}])
def test_monte_carlo_validation(options):
    with pytest.raises(ValueError):
        SED().compare_with_uncertainties(spectrum([1]), [], **options)


def test_residual_plot_uses_fit_samples_and_preserves_style(tmp_path, monkeypatch):
    import matplotlib.pyplot as plt

    sed = SED("Fit")
    ref = spectrum([2, 4, 99, 8], [1, 2, 0, 4], wave=[1, 2, 3, 4])
    tpl = spectrum([1, 6, 8, 8], wave=[1, 2, 3, 4])
    sed.compare(ref, [tpl], normalize=False)
    sed.to_flux_lambda()
    previous = plt.rcParams["font.size"]
    captured = []
    save = plt.savefig

    def capture(*args, **kwargs):
        captured.extend(plt.gcf().axes)
        save(*args, **kwargs)

    monkeypatch.setattr(plt, "savefig", capture)
    sed.plot(show_residuals=True, show_grid=True, open_plot=False, output_dir=tmp_path)
    main, panel = captured
    np.testing.assert_allclose(panel.collections[-1].get_offsets(), [[1, 1], [2, -1], [4, 0]])
    assert panel.get_shared_x_axes().joined(main, panel)
    assert len(main.patches) == 1
    assert plt.rcParams["font.size"] == previous
    assert (tmp_path / "Fit.png").stat().st_size > 0
    sed.compare(ref, [])
    with pytest.raises(ValueError, match="compare"):
        sed.plot(show_residuals=True, open_plot=False, output_dir=tmp_path)


def test_plot_gap_preserves_spectrum(tmp_path):
    sed = SED()
    ref = spectrum(np.arange(10), wave=[1, 2, 3, 4, 5, 10, 11, 12, 13, 14])
    sed.add(ref)
    sed.plot(open_plot=False, output_dir=tmp_path, spec_uncertainty=True)
    np.testing.assert_array_equal(ref.data["Flux"], np.arange(10))


def test_compact_ranking_matches_full_with_band_subsets():
    ref = spectrum([3, 1, 2, 4], wave=[3, 1, 2, 4])
    ref.photometry = True
    ref.used_bands = list("abcd")
    ref.used_photometry = {band: [1, 1] for band in ref.used_bands}
    templates = [spectrum([4, 1, 2], wave=[4, 1, 2]), spectrum([2, 1], wave=[1, 4])]
    options = dict(number_of_matches=2, number_of_bands_to_omit=2, trim_wave=True,
                   return_result=True)
    full, compact = SED(), SED()
    expected = full.compare(ref, templates, **options)
    actual = compact.compare(ref, iter(templates), retain_results=False, **options)
    assert len(full.results) == len(actual.ranking) == 20
    assert len(compact.results) == 2
    assert actual.ranking == expected.ranking
    np.testing.assert_array_equal(actual.residuals, expected.residuals)
    np.testing.assert_array_equal(ref.data["Wavelength"], [3, 1, 2, 4])
    compact.results[0][1].data["Flux"][0] = 900
    assert compact.results[1][1].data["Flux"][0] != 900


def test_batched_monte_carlo_matches_scalar(monkeypatch):
    from flux_comp import uncertainty

    ref = spectrum([1, 2, 3], [0.1, 0.3, 0.2])
    templates = [spectrum([1, 3], wave=[0, 2]), spectrum([1, 2.2, 3])]
    for i, template in enumerate(templates):
        template.label = str(i)
    options = dict(iterations=12, n_jobs=1, random_state=22, normalization="weighted",
                   return_result=True, verbose=False, uncertainty_floor=0.15)
    actual = SED().compare_with_uncertainties(ref, templates, **options)
    monkeypatch.setattr(uncertainty, "_dense_models", lambda *args: None)
    expected = SED().compare_with_uncertainties(ref, templates, **options)
    assert actual.template_frequencies == expected.template_frequencies
    assert actual.statistic == expected.statistic
    np.testing.assert_array_equal(actual.template.data["Flux"], expected.template.data["Flux"])


def test_interpolation_reused_only_within_run(monkeypatch):
    ref = spectrum([1, 2, 3])
    tpl = spectrum([1, 3], wave=[0, 2])
    original = np.interp
    calls = []

    def track(*args, **kwargs):
        calls.append(1)
        return original(*args, **kwargs)

    monkeypatch.setattr(np, "interp", track)
    options = dict(n_jobs=1, iterations=4, random_state=1, verbose=False, normalize=False)
    first = SED().compare_with_uncertainties(ref, [tpl], **options)
    tpl.data["Flux"][0] = 20
    second = SED().compare_with_uncertainties(ref, [tpl], **options)
    assert len(calls) == 2
    assert first.statistic != second.statistic
