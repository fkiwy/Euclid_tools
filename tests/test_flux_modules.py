"""Public import paths and survey integration boundaries."""
import pickle

import pytest
from astropy.table import Table

from flux_comp import core, photometry
from flux_comp.features import Features
from flux_comp.filters import FilterID
from flux_comp.results import FitResult, MonteCarloResult
from flux_comp.sed import SED
from flux_comp.templates import TemplateProvider
from flux_comp.waveflux import WaveFlux


@pytest.mark.parametrize("cls", [SED, WaveFlux, Features, TemplateProvider, FitResult,
                                 MonteCarloResult, FilterID])
def test_legacy_class_identity(cls):
    assert getattr(core, cls.__name__) is cls
    legacy = f"cflux_comp.core\n{cls.__name__}\n.".encode()
    assert pickle.loads(legacy) is cls


@pytest.mark.parametrize("survey,database", [
    ("VHS", "VHSDR7"), ("VIKING", "VIKINGDR5"), ("VVV", "VVVDR5"),
])
def test_vista_nearest_source_and_band_rules(monkeypatch, survey, database):
    def query(coords, **options):
        assert options["programme_id"] == survey
        assert options["database"] == database
        assert options["radius"].to_value("arcsec") == 3
        data = {"distance": [2, 1]}
        for band in ("Y", "J", "H", "Ks"):
            key = band.lower() + "AperMag3"
            data[key] = [15., 12.]
            data[key + "Err"] = [0.2, -999 if band == "H" else 0.1]
            data["a" + band] = [1., 0.5]
        return Table(data)

    monkeypatch.setattr(photometry.Vsa, "query_region", query)
    obj = WaveFlux()
    calls = []

    def add(*args):
        calls.append(args)
        obj.data.add_row([1., 1., 1.])

    monkeypatch.setattr(obj, "add", add)
    method = getattr(obj, f"add_{survey.lower()}_photometry")
    assert method(10, -5, radius=3, omit_bands=["J"], dereddened=True)
    assert calls == [(FilterID.VISTA_Y.value, 11.5, 0.1, f"{survey} Y"),
                     (FilterID.VISTA_K.value, 11.5, 0.1, f"{survey} Ks")]
