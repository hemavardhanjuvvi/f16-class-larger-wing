"""Stage 1 checks: NASA model values, trim, trajectories, tables against the printed report, and physics."""

import math
import sys
from pathlib import Path
import numpy as np
import pytest
import yaml
from f16sim.dynamics import FlatEarth, quat_to_dcm, simulate
from f16sim.models import (
    THRUST_LB,
    Controls,
    Mass,
    NescAero,
    NescEngine,
    Tp1538Aero,
    baseline_vehicle,
    lef_schedule,
    nasa_checkcase_vehicle,
)
from f16sim.trim import linearise, trim_flat

sys.path.insert(0, str(Path(__file__).parent / "data"))
import scan_transcription as scan

REF = yaml.safe_load((Path(__file__).parents[1] / "data/aircraft.yaml").read_text(encoding="utf8"))["trim_reference"]
ALT, V = REF["altitude_ft"], REF["true_airspeed_ft_s"]
D = np.load(Path(__file__).parents[1] / "data/tp1538_aero.npz")


# --- NASA check-case model -------------------------------------------------------------------------------------
@pytest.mark.parametrize("model", [NescAero, NescEngine])
def test_nasa_embedded_check_values(model):
    shots = list(model().m.check_shots())
    assert len(shots) in (144, 54)
    for shot, output, got, expected, tol in shots:
        assert abs(got - expected) <= max(tol, 1e-9), (shot, output, got, expected)


def test_trim_matches_nasa():
    """The plan asks for 2%. We hold 0.1%."""
    t = trim_flat(nasa_checkcase_vehicle(), ALT, V)
    assert t.ok
    assert t.alpha == pytest.approx(REF["pitch_deg"], rel=1e-3)
    assert t.controls.tail == pytest.approx(REF["htail_deg"], rel=1e-3)
    assert t.controls.throttle == pytest.approx(REF["throttle_pct"], rel=1e-3)


@pytest.mark.parametrize(
    "case,horizontal_ft,altitude_ft", [(11, 0.01, 0.01), (12, 0.02, 0.01), ("13p1", 0.2, 0.3), ("13p3", 1.5, 0.1)]
)
def test_trajectory_matches_nasa_sim5(case, horizontal_ft, altitude_ft):
    """Limits sit well inside the spread between NASA's own simulators (4 to 7.5 ft)."""
    from f16sim.nasa_cases import compare

    d = compare(case)[2][5]
    assert d["horizontal_ft"] < horizontal_ft and d["altitude_ft"] < altitude_ft


# --- project tables against the printed NASA TP-1538 -----------------------------------------------------------
@pytest.mark.parametrize("name,text,scale", [("Cz_lef", scan.CZ_LEF, 1e3), ("Cm_lef", scan.CM_LEF, 1e4)])
def test_full_table_matches_page(name, text, scale):
    page = np.array([[float(x) for x in r.split()] for r in text.splitlines()]) / scale
    assert np.allclose(page, D[name], atol=1e-6)


@pytest.mark.parametrize("name", [n for n in scan.ONE_D if n != "deltaCnda"])
def test_one_dimensional_table_matches_page(name):
    assert np.allclose(np.array(scan.ONE_D[name].split(), float), D[name], atol=1e-9)


def test_undeflected_aircraft_is_symmetric():
    """NASA's printed lateral tables are zero at zero sideslip; the digital source file was not."""
    a = Tp1538Aero()
    for alpha in np.arange(-10, 45, 2.5):
        for tail in (-20, -5, 0, 10):
            c = a.coefficients(500, alpha, 0, 0, 0, 0, Controls(tail=tail, lef=0))
            assert max(abs(c[1]), abs(c[3]), abs(c[5])) < 1e-12


def test_thrust_table_in_both_unit_systems():
    for k, v in THRUST_LB.items():
        assert np.allclose(np.array(v) * 4.448, np.array(scan.THRUST_N[k]).T, atol=1.0)


def test_control_signs():
    """Tail down pitches down; positive aileron and rudder follow TP-1538 (roll left, yaw left)."""
    a = Tp1538Aero()
    f = lambda **k: np.array(a.coefficients(500, 4, 0, 0, 0, 0, Controls(lef=0, **k)))
    z = f()
    assert (f(tail=5) - z)[4] < 0 and (f(aileron=10) - z)[3] < 0 and (f(rudder=10) - z)[5] < 0


def test_flap_schedule():
    assert (
        lef_schedule(5, 0) == pytest.approx(1.38 * 5 + 1.45) and lef_schedule(40, 0) == 25 and lef_schedule(-10, 0) == 0
    )


# --- physics ---------------------------------------------------------------------------------------------------
class NoLoads:
    mass = Mass(heng=160.0)

    def loads(self, *a):
        return np.zeros(3), np.zeros(3), 0.0


def test_free_tumble_conserves_energy_and_angular_momentum():
    m = FlatEarth(NoLoads())
    M = NoLoads.mass
    H = lambda x: quat_to_dcm(x[6:10]).T @ (M.inertia @ x[10:13] + [160.0, 0, 0])
    E = lambda x: 0.5 * M.mass * (x[3:6] @ x[3:6]) + M.mass * m.g * x[2]
    x = simulate(m, m.state(10000, 500, 0.1, w=(1.0, 0.3, 0.2)), Controls(), 20)[1]
    assert E(x[-1]) == pytest.approx(E(x[0]), rel=1e-8)
    assert np.linalg.norm(H(x[-1]) - H(x[0])) < 1e-8 * np.linalg.norm(H(x[0]))


def test_time_step_is_converged():
    v = baseline_vehicle(0.30)
    m = FlatEarth(v)
    t = trim_flat(v, 10000, 502)
    c = t.controls
    f = lambda s, x: Controls(
        c.throttle, c.tail + math.sin(math.pi * s), 2 * math.sin(math.pi * s), math.sin(math.pi * s)
    )
    a, b = (simulate(m, t.state, f, 5, dt=dt)[1][-1] for dt in (0.01, 0.005))
    assert np.linalg.norm(a[:3] - b[:3]) < 1e-3


@pytest.mark.parametrize("alt,speed", [(10000, 300), (10000, 502), (10000, 650), (30000, 600)])
def test_baseline_trims(alt, speed):
    t = trim_flat(baseline_vehicle(), alt, speed)
    assert t.ok and -25 < t.controls.tail < 25 and 0 < t.controls.throttle < 100


def test_baseline_is_relaxed_stability():
    """Stable with the CG forward (0.30c), unstable aft (0.38c)."""
    grows = lambda x: np.linalg.eigvals(
        linearise(baseline_vehicle(x), trim_flat(baseline_vehicle(x), 10000, 502), 10000)[0][:4, :4]
    ).real.max()
    assert grows(0.30) < 0 < grows(0.38)


def test_jsbsim_cross_check():
    """Different build of the data, so agreement is approximate. Drag is known to differ (see the report)."""
    from f16sim.jsbsim_check import sweep

    for _, j, o, c in sweep(speeds=(350, 502, 650)):
        assert (
            j["ok"]
            and abs(j["alpha"] - o["alpha"]) < 0.7
            and abs(j["tail"] - o["tail"]) < 1.3
            and abs(c["CL"] / j["CL"] - 1) < 0.08
        )
