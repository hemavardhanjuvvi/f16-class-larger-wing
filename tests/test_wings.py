"""Stage 3: the lift, drag and scoring methods against exact theory and NASA tunnel data."""

import json
import numpy as np
import pytest
from scipy.special import ellipe
from wings import compare, drag, tp3355
from wings.aircraft import (
    PLANFORMS,
    _vlm,
    MEASURED,
    SUPERSONIC_REST,
    fleet,
    theory,
    xl_runs,
    zero_lift,
)
from wings.geometry import ROOT, SPEC, Planform, tan
from wings.lift import subsonic, supersonic
from wings.stability import measured_margin


def swept(aspect, sweep, chord=2.0):
    b = aspect * chord / 2
    return Planform(
        "w", 2 * b * chord, 2 * b, chord, 0, [(0, b, lambda y: y * tan(sweep), lambda y: y * tan(sweep) + chord)]
    )


def delta(sweep, semi=10.0):
    c = semi * tan(sweep)
    return Planform("d", semi * c, 2 * semi, c, 0, [(0, semi, lambda y: y * tan(sweep), lambda y: c + 0 * y)])


@pytest.mark.parametrize(
    "aspect,sweep,mach", [(6, 0, 0.1), (6, 0, 0.8), (4, 35, 0.1), (4, 35, 0.6), (4, 35, 0.85), (3, 45, 0.9)]
)
def test_subsonic_lift_slope_matches_textbook_formula_at_every_mach(aspect, sweep, mach):
    b2 = 1 - mach**2
    book = 2 * np.pi * aspect / (2 + np.sqrt(4 + aspect**2 * (b2 + tan(sweep) ** 2)))
    assert subsonic(swept(aspect, sweep), mach)[0] == pytest.approx(book, rel=0.07)


@pytest.mark.parametrize("sweep,mach", [(70, 1.6), (60, 1.6), (45, 1.2), (45, 2.0), (30, 2.0)])
def test_supersonic_lift_matches_exact_delta_wing(sweep, mach):
    beta = np.sqrt(mach**2 - 1)
    m = beta / tan(sweep)
    exact = 4 / beta if m >= 1 else 2 * np.pi / tan(sweep) / ellipe(1 - m * m)
    got, x = supersonic(delta(sweep), mach)
    assert got == pytest.approx(exact, rel=0.02)
    assert x / (10 * tan(sweep)) == pytest.approx(2 / 3, abs=0.005)


def test_lift_slope_within_10_percent_of_nasa_on_both_real_aircraft():
    for n in ("baseline", "cranked"):
        assert _vlm[n] == pytest.approx(MEASURED[n], rel=0.05)


def test_neutral_point_of_the_f16_matches_nasa():
    pf = PLANFORMS["baseline"]
    assert (theory("baseline", 0.1)[1] - pf.xref) / pf.cref * 100 == pytest.approx(measured_margin("baseline"), abs=1.0)


def test_supersonic_lift_error_is_the_same_for_two_different_wings():
    e = [
        [supersonic(PLANFORMS[n], M)[0] / 57.2958 / c for M, c in zip(tp3355.MACH, d["cla_per_deg"])]
        for n, d in (("baseline", tp3355.F16C), ("falcon21", tp3355.FALCON21))
    ]
    assert np.max(np.abs(np.array(e) / np.mean(e) - 1)) < 0.03


def test_wave_drag_formula_on_the_sears_haack_body():
    phi = np.linspace(0, np.pi, 101)[1:-1]
    L, V = 50.0, 700.0
    A = 16 * V / (3 * np.pi * L) * np.sin(phi) ** 3
    assert drag.fit_drag(phi, A, L, 8) == pytest.approx(128 * V**2 / (np.pi * L**4), rel=0.01)


def test_drag_calibrated_on_the_f16c_predicts_falcon_21():
    for M, cd in zip(tp3355.MACH, tp3355.FALCON21["cdmin"]):
        pf = PLANFORMS["falcon21"]
        assert drag.friction(pf, 2e6 / 15, M, False) + drag.wave(pf, M) + SUPERSONIC_REST == pytest.approx(
            cd * 630, rel=0.05
        )


def test_wetted_area_and_low_speed_drag_reproduce_nasa_baseline():
    assert sum(a for a, _ in drag.wetted(PLANFORMS["baseline"]).values()) == pytest.approx(1404, abs=2)
    assert zero_lift("baseline", 0.8, 30000) / 300 == pytest.approx(0.0195, abs=0.0001)


def test_tunnel_table_import():
    r = xl_runs()
    assert len(r[190]) == 15
    assert r[190][6].tolist() == [10.0, 0.3319, 0.0520, -0.0017, -0.0002, -0.0007]
    for run in (189, 191, 200, 205, 210):
        slope = np.diff(r[run][:, 1]) / np.diff(r[run][:, 0])
        assert len(r[run]) >= 14 and slope.min() > 0.01 and slope.max() < 0.09  # no misread digits


def test_planforms_keep_published_dimensions():
    a = SPEC["cranked_arrow"]
    y0, y1, le, te, _ = PLANFORMS["cranked"].wing
    assert y1 * 2 == a["span_ft"]
    assert te(y1) - le(np.array(y1)) == pytest.approx(5.40, abs=0.01)
    assert PLANFORMS["larger"].span == pytest.approx(33.54, abs=0.01)
    crank = le(np.array(a["crank_buttline_in"] / 12))
    assert crank == pytest.approx(36.56, abs=0.3)  # measured on NASA's model drawing, full scale


def test_more_suction_and_less_drag_always_help():
    from dataclasses import replace

    for a in fleet().values():
        for M in (0.6, 0.9):
            assert replace(a, suction_add=0.1).sustained_g(M, 30000) > a.sustained_g(M, 30000)
            assert replace(a, drag_k=0.9).sustained_g(M, 30000) > a.sustained_g(M, 30000)


def test_f16xl_against_published_flight_test():
    """NASA's F-16XL history: sustained turn rate 30% below the F-16 at Mach 0.9, 30,000 ft; instantaneous 14% above."""
    f = fleet()
    b, x = compare.measures(f["baseline"]), compare.measures(f["cranked"])
    p = SPEC["wing_study"]["published_checks"]
    assert x["sustained_turn_m0.9_30000"] / b["sustained_turn_m0.9_30000"] == pytest.approx(
        p["sustained_turn_m09_30k"], abs=0.06
    )
    assert x["instant_turn_m09_30k"] / b["instant_turn_m09_30k"] == pytest.approx(p["instantaneous_turn_30k"], abs=0.12)
    assert x["cruise_ld"] < b["cruise_ld"]


def test_scoring_rules():
    m = compare.measures(fleet()["baseline"])
    g = compare.group(compare.ratios(m, m))
    assert compare.score(g) == pytest.approx(100)
    a, b = dict.fromkeys(compare.GROUPS, 1.1), {**dict.fromkeys(compare.GROUPS, 1.0), "range": 1.5}
    t = compare.tie_weight(a, b)["range"]
    w = [(1 - t) / 5] * 6
    w[compare.GROUPS.index("range")] = t
    assert compare.score(a, w) == pytest.approx(compare.score(b, w))


def test_saved_results_are_current():
    q = json.loads((ROOT / "data/stage3_results.json").read_text())
    F = fleet()
    for n, a in F.items():
        for k, v in compare.measures(a).items():
            assert q["measures"][n][k] == pytest.approx(v, rel=1e-6)
