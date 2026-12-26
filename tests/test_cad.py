"""Checks on the CAD dimensions file, the exported solid and the saved rebuild trials. None of these needs SolidWorks.

If data/aircraft.yaml changes, run python -m cad.update (and --trials), then these again.
"""

import copy
import json

import numpy as np
import pytest

from cad import check, dimensions as d


@pytest.fixture(scope="module")
def y():
    return d.load()


@pytest.fixture(scope="module")
def vals(y):
    return d.evaluate(d.variables(y))


@pytest.fixture(scope="module")
def rows():
    return check.table()


def test_dimensions_file_is_up_to_date(y):
    want = "".join(f'"{n}"= {e}\n' for n, e in d.variables(y))
    assert d.FILE.read_text(encoding="utf-8-sig") == want


def test_wing_formulas_reproduce_nasa_values(y, vals):
    w = y["baseline"]["wing"]
    assert 2 * vals["wing_half_span"] / 12 == pytest.approx(w["span_ft"], abs=1e-6)
    assert vals["wing_mac"] / 12 == pytest.approx(w["mac_ft"], abs=0.005)
    # moment centre: 35% of the mean chord sits at the printed station, and the trailing edge is unswept
    assert vals["wing_root_le_z"] + vals["wing_root_chord"] == pytest.approx(
        vals["wing_tip_le_z"] + vals["wing_tip_chord"], abs=0.15
    )


def test_tail_chords_reproduce_nasa_area_and_mean_chord(y, vals):
    b, k = y["baseline"], y["baseline"]["model_scale"]
    v = b["vtail_model_scale"]
    r, t = vals["vtail_root_chord"] / k, vals["vtail_tip_chord"] / k
    assert (r + t) / 2 * v["exposed_span_in"] / 144 == pytest.approx(v["area_ft2"], rel=1e-3)
    assert 2 / 3 * (r * r + r * t + t * t) / (r + t) == pytest.approx(v["mac_in"], rel=1e-3)
    h = b["htail_model_scale"]
    r, t = vals["htail_root_chord"] / k, vals["htail_tip_chord"] / k
    clip = np.prod(y["outer_shape"]["htail_placement"]["corner_clip"]) / 2
    assert 2 * ((r + t) / 2 * h["semispan_in"] - clip) / 144 == pytest.approx(h["area_both_ft2"], rel=1e-3)
    assert 2 / 3 * (r * r + r * t + t * t) / (r + t) == pytest.approx(h["mac_in"], rel=0.02)


def test_airfoil_is_four_percent_thick():
    a = d.airfoil()
    i = int(np.argmin(a[:, 0]))
    up, lo = a[: i + 1][::-1], a[i:]
    x = np.linspace(0.05, 0.95, 50)
    t = np.interp(x, up[:, 0], up[:, 1]) - np.interp(x, lo[:, 0], lo[:, 1])
    assert t.max() == pytest.approx(0.04, abs=0.0005) and (t > 0).all()


def test_bad_definitions_are_refused(y, monkeypatch):
    q = copy.deepcopy(y)
    q["outer_shape"]["canopy"]["sections"] = []
    monkeypatch.setitem(d.BODIES, "canopy", "M")  # two bodies writing the same names
    with pytest.raises(ValueError, match="bad definition"):
        d.variables(y)


def test_exported_solid_is_closed_and_matches_solidworks(rows):
    s = rows[1]
    m = json.loads((d.ROOT / "cad/measured.json").read_text(encoding="utf8"))
    assert s["solids"] == 1 and s["open_edges"] == 0
    assert s["area_ft2"] == pytest.approx(m["area_ft2"], rel=0.004)
    assert s["mesh_volume_ft3"] == pytest.approx(m["volume_ft3"], rel=0.007)  # a coarse mesh reads slightly low
    assert not m["problems"] and not m["mismatches"] and m["bodies"] == 1


@pytest.mark.parametrize(
    "name,limit",
    [
        ("Overall length", 0.1),
        ("Wing span", 0.01),
        ("Wing area", 0.1),
        ("Wing mean chord", 0.1),
        ("Wing leading-edge sweep", 0.1),
        ("Wing taper", 0.2),
        ("Wing thickness/chord", 0.5),
        ("Inlet opening area", 1.0),
        ("Wetted area: fuselage", 5),
        ("Wetted area: wing", 5),
        ("Wetted area: horizontal tails", 5),
        ("Wetted area: vertical tail", 5),
        ("Wetted area: ventral fins", 5),
        ("Wetted area: total", 3),
    ],
)
def test_against_nasa(rows, name, limit):
    nasa, ours = next((a, b) for n, a, b, _ in rows[0] if n == name)
    assert abs(ours / nasa - 1) * 100 < limit


def test_rebuild_trials_were_clean_and_reversible():
    t = json.loads((d.ROOT / "cad/trials.json").read_text(encoding="utf8"))
    keys = ("volume_ft3", "area_ft2", "length_in", "span_in", "height_in")
    assert len(t) == 7 and all(r["bodies"] == 1 and not r["problems"] and not r["mismatches"] for r in t.values())
    a, z = t["baseline"], t["back to baseline"]
    assert [a[k] for k in keys] == [z[k] for k in keys]
    assert t["wing area +25%"]["span_in"] == pytest.approx(360 * 1.25**0.5, abs=0.01)
    for n, r in t.items():
        if "baseline" not in n:
            assert r["volume_ft3"] != a["volume_ft3"]
    m = json.loads((d.ROOT / "cad/measured.json").read_text(encoding="utf8"))
    # SolidWorks repeats a rebuild to about one part in a million, not to the last digit
    assert [m[k] for k in keys] == pytest.approx([a[k] for k in keys], rel=1e-5)
