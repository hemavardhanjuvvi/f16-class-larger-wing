"""The CalculiX interface: small live solves and the saved exact-answer results."""

import json
import numpy as np
import pytest
from structures.ccx import SolverError, buckle, frequency, static
from structures.ccx_known import E, FILE, KNOWN, NU, at, box, line_load, plate

LIVE = KNOWN / "test"


def strip(nu=0.0):
    m = plate(20.0, 1.0, 10, 2, 0.2, nu=nu)
    m.fixed = [(at(m, x=0), (1, 2, 3, 4, 5, 6))]
    return m, line_load(m, at(m, x=20.0), 2, 1.0)


def test_strip_cases_and_combined_cases():
    m, f = strip()
    pull = line_load(m, at(m, x=20.0), 0, 100.0)
    r = static(m, [f, pull, 2 * f - pull], LIVE)
    tip = at(m, x=20.0)
    I = 0.2**3 / 12
    assert r["u"][0, tip, 2].mean() == pytest.approx(20**3 / 3 / E / I, rel=2e-3) and r["stats"]["cases_solved"] == 2
    x = m.nodes[m.quads[:, :4], 0].mean(1)
    np.testing.assert_allclose(r["sb"][0, :, 0], -(20 - x) * 0.1 / I, rtol=1e-3)
    np.testing.assert_allclose(r["s"][1, :, 0], 500, rtol=1e-3)
    np.testing.assert_allclose(r["u"][2], 2 * r["u"][0] - r["u"][1], atol=1e-6)
    np.testing.assert_allclose(r["vm_top"][2], np.abs(2 * r["sb"][0, :, 0] - 500), rtol=1e-3)
    np.testing.assert_allclose(r["axes"], np.broadcast_to(np.eye(3), (20, 3, 3)), atol=1e-9)


def test_box_stress_in_every_wall():
    m = box(60.0, 12.0, 5.0, 0.1, 0.08, 10, 2, 2, webs=3)
    m.fixed = [(at(m, x=0), (1, 2, 3))]
    f = sum(line_load(m, at(m, x=60.0, y=y), 2, 50.0) for y in (-6.0, 0.0, 6.0))
    r = static(m, [f], LIVE)
    X = m.nodes[m.quads[:, :4]].mean(1)
    I = 2 * 12 * 0.1 * 6.25 + 3 * 0.08 * 125 / 12
    k = np.abs(X[:, 0] - 33) < 0.1
    np.testing.assert_allclose(r["s"][0, k, 0], -750 * (60 - 33) * X[k, 2] / I, atol=0.02 * 750 * 27 * 2.5 / I)


def test_buckling_far_above_and_below_critical():
    m = plate(10.0, 10.0, 6, 6, 0.1)
    e = [at(m, x=0), at(m, x=10.0), at(m, y=0), at(m, y=10.0)]
    m.fixed = [(np.unique(np.concatenate(e)), (3,)), (at(m, x=0, y=0), (1, 2)), (at(m, x=10.0, y=0), (2,))]
    N = 4 * np.pi**2 * E * 1e-3 / 12 / (1 - NU**2) / 100
    lam, shape = buckle(m, line_load(m, e[0], 0, 5 * N) + line_load(m, e[1], 0, -5 * N), LIVE, 2)
    assert lam[0] == pytest.approx(0.2, rel=0.03) and np.abs(shape[0, :, 2]).max() == pytest.approx(1)


def test_failures_are_raised():
    m, f = strip()
    m.fixed = [(at(m, x=0), (1, 2, 9))]
    with pytest.raises(SolverError):
        static(m, [f], LIVE)


def test_frequency_with_tip_mass():
    m, _ = strip()
    mass = m.rho * 0.2 * 20
    hz, _ = frequency(m, LIVE, 1, line_load(m, at(m, x=20.0), 0, 1000 * mass)[:, 0])
    assert hz[0] == pytest.approx(np.sqrt(3 * E * 0.2**3 / 12 / 20**3 / (1000 * mass)) / 2 / np.pi, rel=5e-3)


def test_saved_exact_answers():
    c = json.loads(FILE.read_text())["cases"]
    errors = {k: v["error_percent"] for k, v in c.items() if "exact" in v}
    assert len(errors) >= 25
    assert not {k: e for k, e in errors.items() if abs(e) > 3}
    gaps = [v for k, v in c.items() if "stress gap" in k]
    assert len(gaps) == 2 and all(x < 1 for g in gaps for x in g.values())
