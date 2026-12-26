"""Stage 5: limit air loads on the wing, against the balance equations, SU2's own forces and simple theory."""

import json
from dataclasses import replace
import numpy as np
import pytest
from cad import dimensions as d
from structures import loads as L

ROWS = json.loads((d.ROOT / "data/cfd_points.json").read_text())
BOTH = ("baseline", "larger")
sym = lambda n: [c for c in L.cases(n) if "Gust" not in c.name]


def named(n, text):
    return next(c for c in L.cases(n) if text in c.name and "full" in c.name)


@pytest.mark.parametrize("name", BOTH)
def test_facets_reproduce_su2_normal_force_and_moment(name):
    pf = L.PF[name]
    unused = ((0.3, 10), (0.6, 8), (1.6, 0))  # no load case reads these; left out to save time
    for r in (r for r in ROWS if r["aircraft"] == name and (r["mach"], r["alpha"]) not in unused):
        a = np.radians(r["alpha"])
        N, M, _ = L.body(name, r["mach"], r["alpha"])
        cn, ca = r["CL"] * np.cos(a) + r["CD"] * np.sin(a), r["CD"] * np.cos(a) - r["CL"] * np.sin(a)
        assert N == pytest.approx(cn * pf.sref, abs=0.3)
        assert M == pytest.approx(r["CMy"] * pf.sref * pf.cref - ca * pf.sref * (L.ZCG - 91 / 12), abs=8)


@pytest.mark.parametrize("name", BOTH)
def test_force_and_moment_balance(name):
    """Wing, body and tail at zero, plus the tail increment, recomputed here from the facets."""
    _, X, n, _, tail = L.skin(name)
    for c in L.cases(name):
        F = 2 * c.q_psf * L.cp(name, c.mach, c.alpha_deg)[:, None] * n
        add = c.tail_lb - F[tail, 2].sum()
        assert F[:, 2].sum() + add == pytest.approx(c.nz * c.weight_lb, rel=1e-5)
        M = ((X[:, 2] - L.ZCG) * F[:, 0] - (X[:, 0] - L.XCG) * F[:, 2]).sum() - add * L.tail_arm(name, c.mach)
        if "Gust" not in c.name:
            assert abs(M) < 1e-3 * c.nz**2 * c.weight_lb  # ft-lb: a centre-of-gravity error under 0.01 ft


@pytest.mark.parametrize("name", BOTH)
def test_flight_conditions_are_consistent(name):
    names = [c.name for c in L.cases(name)]
    assert len(set(names)) == len(names)
    for c in L.cases(name):
        assert (
            c.q_psf == pytest.approx(0.7 * L.atmosphere(c.alt_ft)[2] * c.mach**2, rel=1e-6)
            and c.q_psf <= L.QMAX * 1.0001
            and c.alt_ft >= -1
            and -3.5 < c.alpha_deg < 10.01
        )
        assert bool(c.note) or 0 <= c.alpha_deg <= 8


@pytest.mark.parametrize("name", BOTH)
def test_wing_facets_cover_the_planform_and_nothing_else(name):
    o = L.ordinates(name)
    _, X, n, wing, tail = L.skin(name)
    y = np.linspace(3, o["tip_y"], 200)
    on = wing & (X[:, 1] > 3)
    plan = np.trapezoid(o["te"](y) - o["le"](y), y)
    for side in (1, -1):
        assert side * np.clip(side * n[on, 2], 0, None).sum() == pytest.approx(side * plan, rel=0.01)
    assert X[on, 2].min() > 7.5 and X[on, 2].max() < 9.5 and not (wing & tail).any()
    assert 2 * np.clip(n[tail, 2], 0, None).sum() == pytest.approx(
        L.SPEC["baseline"]["htail_model_scale"]["area_both_ft2"] * 225, rel=0.03
    )


def test_loads_are_linear_in_pressure_and_between_angles():
    c = named("baseline", "Pull-up M0.9 sea level")
    y = [3.0, 8.0, 13.0]
    at = lambda **k: np.array(L.shear_moment_torsion(replace(c, **k), y))
    assert np.allclose(at(q_psf=2 * c.q_psf), 2 * at())
    assert np.allclose(at(alpha_deg=6), (at(alpha_deg=4) + at(alpha_deg=8)) / 2)
    assert np.allclose(at(alpha_deg=10), 2 * at(alpha_deg=8) - at(alpha_deg=6))


def test_shear_and_moment_curves_agree_with_each_other_and_with_the_facets():
    c = named("larger", "Pull-up M1.4 800")
    y = np.linspace(3, 16.7, 200)
    V, M, T = L.shear_moment_torsion(c, y)
    P, F = L.facets(c, 3.0)
    assert V[0] == pytest.approx(F[:, 2].sum())
    assert M[0] == pytest.approx(np.trapezoid(V, y), rel=0.01)
    assert abs(V[-1]) < 300
    s = L.ordinates("larger")["axis"]
    cos = 1 / np.hypot(1, s(1.0) - s(0.0))
    assert T[0] == pytest.approx(
        cos * (F[:, 2] * (s(P[:, 1]) - P[:, 0])).sum(), rel=0.03
    )  # strip formula, vertical forces only


@pytest.mark.parametrize("name", BOTH)
def test_flaperon_gives_the_nasa_rolling_moment(name):
    p = L.PF[name]
    for c in (c for c in L.cases(name) if c.roll):
        z = replace(c, flaperon_deg=0.0)
        (P, F), (_, F0) = L.facets(c, 3.0), L.facets(z, 3.0)
        roll = 2 * ((F - F0)[:, 2] * P[:, 1]).sum()
        assert roll == pytest.approx(
            L.roll_coefficient(name, c.mach, c.alpha_deg, c.q_psf, c.flaperon_deg) * c.q_psf * p.sref * p.span, rel=1e-6
        )
        assert np.sign(roll) == np.sign(c.flaperon_deg)
    assert L.roll_coefficient("baseline", 0.3, 5, 100, 20) == pytest.approx(0.052, abs=0.003)  # TP-1538, 20 deg
    s = (np.arange(200000) + 0.5) / 200000
    f = L.flap_shape(s, 0.9)
    assert (f * s).sum() / f.sum() == pytest.approx(
        0.432, abs=0.012
    )  # exact theory: lift at 43.2% chord. Capping the leading-edge peak moves it 0.9% aft


@pytest.mark.parametrize("name", BOTH)
def test_using_the_cfd_neutral_point_is_conservative_for_the_wing(name):
    s = L.extra_np(0.9)
    assert 0.8 < s < 1.1 and L.extra_np(1.4) == 0
    for c in sym(name):
        a = L.find_alpha(name, c.mach, c.nz * c.weight_lb / c.q_psf, L.extra_np(c.mach))
        assert abs(a) <= abs(c.alpha_deg) + 1e-6


def test_gust_matches_stage_3_and_does_not_govern():
    e = L.weight.build()
    for n, g3 in (("baseline", 1.92), ("larger", 2.25)):
        assert L.gust(n, float(e[n][0] + 1400 + e[n][1] / 2), 0).nz - 1 == pytest.approx(g3, rel=0.05)
        bend = lambda text: L.shear_moment_torsion(named(n, text), [3.0])[1][0]
        assert bend("Gust") < 0.4 * bend("Pull-up M0.9 sea level")


def test_vn_diagram():
    v = L.vn()
    assert v["n_max"].max() == 9 and v["n_min"].min() == -3 and 280 < v["corner_keas"] < 400
    for p in v["points"]:
        assert (
            np.interp(p["keas"], v["speed_keas"], v["n_min"]) - 1e-9
            <= p["nz"]
            <= np.interp(p["keas"], v["speed_keas"], v["n_max"]) + 1e-9
        )
