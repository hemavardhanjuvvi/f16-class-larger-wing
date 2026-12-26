"""Do the published numbers agree with each other and with geometry?"""

import math
from pathlib import Path
import pytest
import yaml

D = yaml.safe_load((Path(__file__).parents[1] / "data/aircraft.yaml").read_text(encoding="utf8"))
B, W = D["baseline"], D["baseline"]["wing"]


def test_aspect_ratio():
    assert W["span_ft"] ** 2 / W["area_ft2"] == pytest.approx(W["aspect_ratio"], rel=1e-3)


def test_mac_from_planform():
    t = W["taper"]
    cr = 2 * W["area_ft2"] / (W["span_ft"] * (1 + t))
    assert 2 / 3 * cr * (1 + t + t * t) / (1 + t) == pytest.approx(W["mac_ft"], rel=2e-3)


def test_sweep_from_planform():
    t = W["taper"]
    tan_le = math.tan(math.radians(W["te_sweep_deg"])) + 4 / W["aspect_ratio"] * (1 - t) / (1 + t)
    assert math.degrees(math.atan(tan_le)) == pytest.approx(W["le_sweep_deg"], abs=0.1)


def test_model_table_scales_to_full_size():
    s = B["model_scale"]
    assert 1.3333 * s**2 == pytest.approx(W["area_ft2"], rel=1e-3)
    assert 24.000 / 12 * s == pytest.approx(W["span_ft"], rel=1e-3)
    assert 9.056 / 12 * s == pytest.approx(W["mac_ft"], rel=1e-3)


def test_htail_area_consistent():
    h = B["htail_model_scale"]
    assert (h["semispan_in"] / 12) ** 2 / h["aspect_ratio_each"] * 2 == pytest.approx(h["area_both_ft2"], rel=0.01)


def test_vtail_area_consistent():
    v = B["vtail_model_scale"]
    assert (v["exposed_span_in"] / 12) ** 2 / v["aspect_ratio"] == pytest.approx(v["area_ft2"], rel=0.01)


def test_inertia_physically_possible():
    m = B["mass"]
    assert m["ixx_slug_ft2"] + m["iyy_slug_ft2"] > m["izz_slug_ft2"]


def test_cranked_arrow_reference():
    c = D["cranked_arrow"]
    assert c["span_ft"] ** 2 / c["reference_area_ft2"] == pytest.approx(c["reference_aspect_ratio"], rel=5e-3)
    m = c["low_speed_model"]
    assert m["area_ft2"] / m["scale"] ** 2 == pytest.approx(c["reference_area_ft2"], rel=5e-3)
    assert m["span_ft"] / m["scale"] == pytest.approx(c["span_ft"], rel=5e-3)
