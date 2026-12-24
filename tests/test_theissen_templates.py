"""The NIRES wavelength, flux and uncertainty must share the same native pixels."""
from pathlib import Path

import astropy.units as u
from astropy.io import fits
import numpy as np
import pytest

from flux_comp.core import TemplateProvider


TEMPLATE_DIR = Path(TemplateProvider().module_path) / "templates" / "Theissen+2022"
TEMPLATES = sorted(TEMPLATE_DIR.glob("*.fits"))


def test_nires_template_inventory():
    assert len(TEMPLATES) == 18


@pytest.mark.parametrize("path", TEMPLATES, ids=lambda path: path.stem)
def test_nires_template_columns_select_identical_native_pixels(path):
    # Independently calculate the inclusive nearest-boundary indices, without
    # calling the library's trim helper. Compare each original FITS row.
    bounds = [(3, 1.00, 1.15), (2, 1.15, 1.33),
              (1, 1.43, 1.80), (0, 1.93, 2.40)]
    expected_segments = []
    with fits.open(path) as hdus:
        for order, lower, upper in bounds:
            native = hdus[0].data[order, :3]
            indices = sorted((np.nanargmin(abs(native[0] - lower)),
                              np.nanargmin(abs(native[0] - upper))))
            expected_segments.append(native[:, indices[0]:indices[1] + 1].copy())
    expected = np.concatenate(expected_segments, axis=1)

    subtype = path.name.split("_", 1)[0]
    templates = TemplateProvider().get_Theissen_2022_templates(
        spt=subtype, print_template_info=False,
    )
    assert len(templates) == 1
    table = templates[0].data
    for name, unit, reference in zip(
        ("Wavelength", "Flux", "Uncertainty"), (u.um, u.Jy, u.Jy), expected
    ):
        assert table[name].unit == unit
        np.testing.assert_array_equal(np.asarray(table[name]), reference)
