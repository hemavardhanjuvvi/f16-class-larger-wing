"""Stage 6 plant: trim, linear model, NASA at low speed, wing-root loads against stage 5, signs, symmetry, speed."""

import json
import math
import time
from pathlib import Path
import numpy as np
import pytest
from autopilot.plant import ACT, G, Aircraft, Plant
from f16sim.models import Controls, Tp1538Aero

ROOT = Path(__file__).parents[1]
BOTH = ("baseline", "larger")
DT = 1 / 160
AC = {n: Aircraft(n) for n in BOTH}
P = {n: Plant(a) for n, a in AC.items()}


@pytest.mark.parametrize("name", BOTH)
def test_trim_envelope(name):
    """Level flight everywhere except Mach 0.3 at 40,000 ft (not enough lift). Short thrust shows as vdot, never as a hidden residual."""
    for alt in (0, 20000, 40000):
        for m in (0.3, 0.6, 0.9, 1.2, 1.6):
            t = P[name].trim(alt, m)
            assert t.ok == ((alt, m) != (40000, 0.3)), (alt, m, t.residual)
            if t.ok:
                assert t.outputs["nz"] == pytest.approx(
                    math.cos(math.radians(t.outputs["theta"]))
                    - t.vdot * math.sin(math.radians(t.outputs["alpha"])) / G,
                    abs=1e-4,
                ) and (t.thrust_ok or abs(t.vdot) > 1e-3)


@pytest.mark.parametrize("name", BOTH)
@pytest.mark.parametrize("alt,mach", [(0, 0.9), (0, 1.2), (10000, 0.9), (20000, 1.6)])
def test_nine_g(name, alt, mach):
    p = P[name]
    t = p.trim(alt, mach, 9.0)
    o = t.outputs
    V = o["V"]
    assert t.ok and o["nz"] == pytest.approx(9, abs=1e-4) and abs(o["ny"]) < 1e-4 and abs(o["gamma"]) < 1e-4
    turn = math.degrees(G * math.tan(math.radians(o["phi"])) / V)
    assert math.hypot(o["q"], o["r"]) == pytest.approx(turn, rel=0.03)
    up = p.trim(alt, mach, 9.0, mode="pullup")
    assert up.ok and up.outputs["phi"] == 0 and up.outputs["q"] == pytest.approx(math.degrees(8 * G / V), rel=0.03)
    assert p.trim(alt, mach, -1.0).outputs["nz"] == pytest.approx(-1, abs=1e-4)


def test_trim_stays_put():
    """A turn trim held open loop: nothing moves in the first half second, although the aircraft is unstable."""
    for n in BOTH:
        t = P[n].trim(20000, 0.8, 3.0)
        P[n].reset(t)
        for _ in range(80):
            o = P[n].step(t.cmd, (0, 0, 0), DT)
        assert (
            abs(o["nz"] - 3) < 0.01
            and abs(o["alpha"] - t.outputs["alpha"]) < 0.02
            and abs(o["hdot"]) < 0.5
            and abs(o["psi"] - t.outputs["psi"]) > 2
        )


def test_low_speed_is_nasa():
    """At Mach 0.2 the F-16 is TP-1538 itself. Drag differs by the 0.0004 between the tunnel's minimum and stage 3's friction build-up."""
    N, A = Tp1538Aero(), AC["baseline"]
    rng = np.random.default_rng(1)
    V = 220.0
    c0 = A.at_mach(0.2)[6] - A.geo["cd_zero"]
    for _ in range(60):
        a, b, h, da, dr, lef = rng.uniform((-18, -25, -24, -21, -30, 0), (44, 25, 24, 21, 30, 25))
        p, q, r = rng.uniform(-0.5, 0.5, 3)
        x = N.coefficients(V, a, b, p, q, r, Controls(tail=h, aileron=da, rudder=dr, lef=lef))
        A.at_mach(0.2)[7]
        y = A.coefficients(0.2, a, b, p * 15 / V, q * 5.66 / V, r * 15 / V, h, 0.0, da, dr, lef)
        assert np.allclose(np.array(x)[[1, 2, 3, 4, 5]], np.array(y)[[1, 2, 3, 4, 5]], atol=0.004)
        drag = -(x[0] + c0 / math.cos(math.radians(a)))
        flap = abs(y[0] + drag)
        assert flap < 0.03 and (abs(da) > 5 or flap < 0.012)
    for m, sm in ((0.2, -0.0426), (0.3, -0.0426)):
        assert AC["baseline"].static_margin(m) == pytest.approx(sm, abs=0.001)


def test_margins():
    """Low speed: larger wing between -3.9 and -5.1 % before its CG shift of 0.95 %. Mach 1.6: NASA's 59.8 % neutral point."""
    b, l = AC["baseline"], AC["larger"]
    shift = l.xcg - 0.35
    assert shift == pytest.approx(0.0095, abs=0.0002) and -0.051 < l.static_margin(0.3) + shift < -0.039
    assert b.static_margin(1.6) == pytest.approx(0.248, abs=0.005)
    assert b.static_margin(0.9) < 0 < b.static_margin(1.2)
    for n in BOTH:
        assert Aircraft(n, np_shift=0.02).static_margin(0.3) - AC[n].static_margin(0.3) == pytest.approx(
            0.02, abs=0.002
        ) and Aircraft(n, cg_shift=0.02).static_margin(0.9) - AC[n].static_margin(0.9) == pytest.approx(
            -0.02, abs=0.002
        )


@pytest.mark.parametrize("name", BOTH)
def test_root_bending_against_stage5(name):
    """All 24 load cases: same wing lift in, same limit bending at buttline 41.5 in out, flaperons included."""
    from structures import loads as L

    d = json.loads((ROOT / "data/stage5_loads.json").read_text(encoding="utf8"))
    A = AC[name]
    top = 0
    for c in d["cases"][name]:
        m, a, q, S = c["mach"], c["alpha_deg"], c["q_psf"], A.S
        u = d["curves"][name][c["name"]]
        M, T = (float(np.interp(41.5 / 12, d["curves"][name]["y_ft"], u[k])) for k in "MT")
        B, Tw = A.wing_root(m, L.body(name, m, a)[0] / S)
        if c["flaperon_deg"]:
            lef = min(max(1.38 * a - 9.05 * 0.7 * m * m + 1.45, 0), 25)
            C = [A.coefficients(m, a, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, s, 0.0, lef) for s in (0.0, c["flaperon_deg"])]
            B += C[1][6] - C[0][6]
            Tw += C[1][8] - C[0][8]
        assert q * B == pytest.approx(M, rel=0.03, abs=3000), c["name"]
        assert q * Tw == pytest.approx(T, abs=0.03 * 588000 / 5 + 3000), c["name"]
        top = max(top, q * B)
    assert top == pytest.approx(dict(baseline=434350, larger=588104)[name], rel=0.03)


def test_flown_nine_g_against_stage5():
    """The flown aircraft carries less on the wing than stage 5 said, because its tail load follows NASA's neutral point and not the CFD's; weight and inertia relief are put on the same basis here."""
    for n, M9, W in (("baseline", 410326, 23936), ("larger", 534529, 25130)):
        A = Aircraft(n, fuel=1.0)
        t = Plant(A).trim(0, 0.9, 9.0, mode="pullup")
        air = (t.outputs["bend_r"] + 9 * A.wing_weight * A.wing_arm) * W / A.weight
        assert 0.88 < air / M9 < 1.0


@pytest.mark.parametrize("name", BOTH)
def test_linear_matches_small_steps(name):
    """Surfaces nudged in the nonlinear model; the recorded surface positions drive the linear one."""
    p = P[name]
    for alt, mach, nz in ((10000, 0.6, 1.0), (20000, 0.9, 4.0), (30000, 1.4, 1.0)):
        t = p.trim(alt, mach, nz)
        M = p.linear(t)
        A, B, C, D = (M[k] for k in "ABCD")
        u0 = np.array([t.outputs[k] for k in ("tail", "flap", "aileron", "rudder", "power")] + [0, t.outputs["lef"]])
        y0 = np.array([t.outputs[k] for k in M["outputs"]])
        x = np.zeros(8)
        u1 = np.zeros(7)
        p.reset(t)
        big = {}
        assert np.abs((A @ x + B @ u1)).max() < 1e-9
        for i in range(120):
            c = dict(t.cmd)
            k = i * DT
            c["tail"] += 0.2 * (k < 0.2) - 0.2 * (0.2 < k < 0.4)
            c["aileron"] += 0.3 * (k < 0.2) - 0.3 * (0.2 < k < 0.4)
            c["rudder"] += 0.2 * (k < 0.3)
            c["flap"] = 0.4 * (k < 0.3)
            o = p.step(c, (0, 0, 0), DT)
            u = np.array([o[s] for s in ("tail", "flap", "aileron", "rudder", "power")] + [0, o["lef"]]) - u0
            um = (u + u1) / 2
            k1 = A @ x + B @ u1
            x = x + DT * (A @ (x + DT / 2 * k1) + B @ um)
            u1 = u
            y = C @ x + D @ u
            for k_, a, b in zip(M["outputs"], y, [o[k] for k in M["outputs"]] - y0):
                big.setdefault(k_, []).append((a, b))
        for k_ in ("alpha", "q", "nz", "p", "r", "beta", "bend_r", "bend_l", "nz_pilot"):
            e = np.array(big[k_])
            assert np.abs(e[:, 0] - e[:, 1]).max() < 0.08 * np.abs(e[:, 1]).max() + 1e-4, (alt, mach, k_)


@pytest.mark.parametrize("name", BOTH)
@pytest.mark.parametrize("mach", [0.3, 0.9, 1.4])
def test_signs(name, mach):
    p = P[name]
    t = p.trim(20000, mach)
    M = p.linear(t)
    B = lambda s, u: M["B"][M["states"].index(s), M["inputs"].index(u)]
    D = lambda y, u: M["D"][M["outputs"].index(y), M["inputs"].index(u)]
    A = lambda s, z: M["A"][M["states"].index(s), M["states"].index(z)]
    assert (
        B("q", "tail") < 0
        and D("nz", "tail") > 0
        and D("nz", "flap") > 0
        and D("bend_r", "flap") > 0
        and D("bend_l", "flap") > 0
        and B("p", "aileron") < 0
        and D("bend_r", "aileron") > 0 > D("bend_l", "aileron")
    )
    assert (
        B("r", "rudder") < 0
        and D("ny", "rudder") > 0
        and D("nz", "wg") > 0
        and D("alpha", "wg") > 0
        and D("bend_r", "wg") > 0
        and B("V", "throttle") > 0
        and A("p", "p") < 0
        and A("q", "q") < 0
        and A("r", "r") < 0
        and A("r", "beta") > 0
        and A("p", "beta") < 0
        and M["C"][M["outputs"].index("bend_r"), 6] > 0
    )


def test_symmetry():
    """Mirror-image flight, to the small left-right differences left in NASA's measured tables; and straight through a gust, but for the engine's gyroscopic moment."""
    for n in BOTH:
        a = AC[n].coefficients(0.7, 6.0, 3.0, 0.02, 0.003, 0.01, -3.0, 4.0, 5.0, 6.0, 5.0)
        b = AC[n].coefficients(0.7, 6.0, -3.0, -0.02, 0.003, -0.01, -3.0, 4.0, -5.0, -6.0, 5.0)
        for i, j, s in ((0, 0, 1), (1, 1, -1), (2, 2, 1), (3, 3, -1), (4, 4, 1), (5, 5, -1), (6, 7, 1), (8, 9, 1)):
            assert a[i] == pytest.approx(s * b[j], abs=0.01 * abs(a[i]) + 0.35 if i > 5 else 0.004)
        p = P[n]
        t = p.trim(10000, 0.7)
        p.reset(t)
        for _ in range(160):
            o = p.step(t.cmd, (0, 0, 10.0), DT)
        assert abs(o["phi"]) < 0.02 and o["bend_r"] == pytest.approx(o["bend_l"], rel=0.005)


def test_gust():
    """Sharp 30 ft/s gust at Mach 0.8: the first peak lies just under stage 5's quasi-steady value, after a delay; bending follows."""
    p = Plant(Aircraft(fuel=1.0))
    t = p.trim(1000, 0.8)
    p.reset(t)
    nz = [p.step(t.cmd, (0, 0, 30.0), DT) for _ in range(16)]
    assert t.outputs["alpha"] + 1.8 < nz[0]["alpha"] < t.outputs["alpha"] + 2.2
    g = [o["nz"] for o in nz]
    assert (
        g[0] < 0.5 * (1 + max(g)) + 0.1
        and 2.2 < max(g) < 3.0
        and max(o["bend_r"] for o in nz) > 1.8 * t.outputs["bend_r"]
    )


def test_actuators_and_limits():
    p = P["baseline"]
    t = p.trim(10000, 0.5)
    p.reset(t)
    o = p.step(dict(tail=-25, flap=0, aileron=60, rudder=30, throttle=100), (0, 0, 0), DT)
    u = t.outputs
    assert (
        o["tail"] - u["tail"] == pytest.approx(-ACT["tail"]["rate"] * DT)
        and o["rudder"] == pytest.approx(ACT["rudder"]["rate"] * DT)
        and o["aileron"] == pytest.approx(ACT["aileron"]["rate"] * DT)
    )
    for _ in range(60):
        o = p.step(dict(tail=u["tail"], flap=10, aileron=20, rudder=0, throttle=100), (0, 0, 0), DT)
    assert o["flap"] + o["aileron"] == pytest.approx(21.5, abs=0.3) and o["power"] > u["power"] + 3
    assert Plant.flap_limit(1200) == pytest.approx(10.75)


def test_speed():
    """At least 20 times real time when the PC is quiet; the test allows for a busy one."""
    p = P["larger"]
    t = p.trim(10000, 0.8)
    p.reset(t)
    s = time.perf_counter()
    for _ in range(480):
        p.step(t.cmd, (0, 0, 5.0), DT)
    assert 480 * DT / (time.perf_counter() - s) > 10
