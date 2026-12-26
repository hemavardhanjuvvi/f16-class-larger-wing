"""Stage 6: load relief. The gust estimate, limits, vane monitor, linear model and turn physics on their own, then the real plant and law in gusts."""

import math
import numpy as np
import pytest
from autopilot import relief as R
from f16sim.atmosphere import atmosphere

BOTH = ("baseline", "larger")
DT = 1 / 80


def out(V=900.0, mach=0.85, qbar=500.0, **k):
    return dict(dict(t=0.0, V=V, mach=mach, qbar=qbar, alpha=2.0, theta=2.0, phi=0.0, nz=1.0, q=0.0, aileron=0.0), **k)


@pytest.mark.parametrize("name", BOTH)
def test_table_matches_the_stage_4_pressures(name):
    np.testing.assert_allclose(R.derive(name, 0.9), R.TABLE[name][2], rtol=2e-3, atol=0.01)


def test_the_estimate_sees_gusts_and_not_the_aircraft_moving():
    """A 5 g pull flown by exact kinematics, then the same with a 40 ft/s gust on top."""
    peak = {}
    for wg in (0.0, 40.0):
        r = R.Relief("baseline", turn=0.0)
        th, al = math.radians(2.0), 2.0
        r.reset(out())
        g = []
        for i in range(160):
            t = i * DT
            nz = 1 + 4 * min(t / 0.6, 1)
            rate = R.DEG * R.G / 900 * (nz - math.cos(th))
            want = 2 + 1.5 * (nz - 1)
            adot = (want - al) / DT
            q = rate + adot
            al = want
            th += math.radians(q) * DT
            gust = wg / 900 * R.DEG * (0.5 - 0.5 * math.cos(2 * math.pi * (t - 0.8) / 0.4)) if 0.8 < t < 1.2 else 0.0
            r.step(
                out(alpha=al + gust, alpha_vane=al + gust - q * R.X_VANE / 900, theta=math.degrees(th), nz=nz, q=q),
                nz,
                DT,
            )
            g.append(r.gust)
        peak[wg] = max(np.abs(g))
    full = 40 / 900 * R.DEG
    assert peak[0.0] < 0.2 * full
    assert 0.8 * full < peak[40.0] < 1.25 * full


def test_roll_comes_first_and_limits_hold():
    for ail in (0.0, 12.0, 21.5):
        r = R.Relief("larger")
        r.reset(out())
        f = [r.step(out(alpha=9.0, aileron=ail), 9.0, DT)["flap"] for _ in range(60)]
        assert min(f) >= -min(R.SHARE * R.FLAP_MAX, R.FLAP_MAX - ail) - 1e-9
        assert np.abs(np.diff([0] + f)).max() <= R.RATE_SHARE * R.FLAP_RATE * DT + 1e-9
    r = R.Relief("larger")
    r.reset(out(qbar=1200.0))
    f = [r.step(out(qbar=1200.0, alpha=12.0), 1.0, DT)["flap"] for _ in range(60)]
    assert min(f) >= -R.SHARE * R.flap_limit(1200) - 1e-9


def test_small_gusts_are_ignored():
    r = R.Relief("baseline")
    r.reset(out())
    assert all(
        r.step(out(alpha=2 + 0.8 * R.FADE / 900 * R.DEG * min(i / 40, 1)), 1.0, DT)["flap"] == 0 for i in range(80)
    )


@pytest.mark.parametrize("name", BOTH)
def test_linear_model_matches_step(name):
    """Small steps of each input, fade-out off. Holds while neither travel nor rate saturates."""
    from scipy.signal import cont2discrete, dlsim

    alt, m, dt = 10000, 0.8, 1 / 2000
    rho, a = atmosphere(alt)[:2]
    V = m * a
    L = R.Relief(name).linear(alt, m)
    y0 = dict(V=V, mach=m, qbar=0.5 * rho * V * V, alpha=0.0, nz=1.0, q=0.0, aileron=0.0)
    for i, k in enumerate(("alpha", "nz", "q")):
        r = R.Relief(name, fade=0.0, turn=0.0)
        r.reset(y0)
        d = 0.01
        got = []
        for j in range(1600):
            u = d * math.sin(2 * math.pi * 2 * j * dt)
            o = dict(y0)
            o[k] += u
            o["alpha_vane"] = o["alpha"] - o["q"] * R.X_VANE / V
            c = r.step(o, 1.0, dt)
            got.append((c["flap"], c["tail"]))
        U = np.zeros((1600, 3))
        U[:, i] = d * np.sin(2 * np.pi * 2 * np.arange(1600) * dt)
        y = dlsim((*cont2discrete((L["A"], L["B"], L["C"], L["D"]), dt)[:4], dt), U)[1]
        got = np.array(got)
        assert np.abs(got - y).max() < 0.06 * np.abs(y).max()


@pytest.mark.parametrize("name", BOTH)
def test_uprigging_in_a_steady_turn_helps_only_a_little(name):
    for m, q in ((0.6, 500), (0.9, 1200), (0.9, 360), (1.4, 1000)):
        s = R.steady_turn(name, m, q, nz=7.0)
        assert -0.009 < s["dbending"] / s["bending"] < -0.001
        assert s["dalpha"] > 0 and s["ddrag_max"] > 0


# ---- vane monitor ----
def flown(fail=None, wg=0.0, n=160, H=350.0, V=900.0):
    """Relief on a vane that meets a gust, with a failure from 0.5 s."""
    r = R.Relief("larger")
    r.reset(out(alpha_vane=2.0))
    f, held = [], None
    shape = lambda t: wg / V * R.DEG * (0.5 - 0.5 * math.cos(math.pi * V * t / H)) if 0 < t < 2 * H / V else 0.0
    for i in range(n):
        t = i * DT - 0.3
        v = 2 + shape(t + R.LEAD_FT / V)
        y = out(alpha=2 + shape(t), alpha_vane=v)
        if fail == "frozen" and t > 0.1:
            held = v if held is None else held
            y["alpha_vane"] = held
        if fail in ("jump", "drop") and t > 0.2:
            y["alpha_vane"] += 10 if fail == "jump" else -10
        f.append(r.step(y, 1.0, DT)["flap"])
    return r, np.array(f)


def test_a_bad_vane_switches_relief_off_for_good():
    good, f0 = flown(wg=50.0)
    assert good.failed is None and f0.min() < -3
    for fail, why in (("jump", "jump"), ("drop", "jump"), ("frozen", ("frozen", "disagrees"))):
        r, f = flown(fail, 50.0)
        assert r.failed and r.failed in why
        assert np.all(f[-20:] == 0)
        assert np.abs(f).max() <= np.abs(f0).max() + 1e-9
        assert np.abs(np.diff(f)).max() <= R.FLAP_RATE * DT + 1e-9
    r.reset(out())
    assert r.failed is None


# ---- the real plant and law ----
def fly(name, mach, alt, H, relief=True, sign=1, flap=1.0, seconds=1.2):
    from autopilot import gust as W
    from autopilot.evaluate import moved
    from autopilot.law import Law
    from autopilot.plant import Aircraft, Plant

    a = Aircraft(name)
    plain = a.coefficients
    a.coefficients = lambda *x: plain(*x[:7], x[7] * flap, *x[8:])
    p = Plant(a)
    tr = p.trim(alt, mach)
    law = Law(a, relief=relief)
    o = p.reset(tr)
    law.reset(tr, tr.cmd)
    air = W.one_minus_cosine(H, W.design_gust(H, alt), "up" if sign > 0 else "down", start=0.2)
    b = []
    for _ in range(int((0.2 + 2 * H / o["V"] + seconds) * 80)):
        c = law.step(R.add_vane(o, air), dict(nz=1.0, roll_rate=0.0, throttle=tr.cmd["throttle"]))
        for _ in range(2):
            o = p.step(c, air(*moved(o, DT / 2)), DT / 2)
        b.append(o["bend_r"])
    return np.abs(np.array(b) - tr.outputs["bend_r"]).max(), law


@pytest.mark.parametrize("name", BOTH)
def test_gust_bending_falls_below_mach_1_for_any_likely_flap_lift(name):
    """Largest change over the gust lengths; the project's 15 % target."""
    HS = (75, 150, 350)
    for mach, alt in ((0.6, 1000), (0.9, 10000)):
        off = max(fly(name, mach, alt, H, False)[0] for H in HS)
        for flap in (0.8, 1.0, 1.8):
            r = [fly(name, mach, alt, H, flap=flap) for H in HS]
            assert max(x[0] for x in r) < 0.85 * off
            assert all(x[1].relief.failed is None for x in r)


@pytest.mark.parametrize("name", BOTH)
def test_relief_costs_no_margin(name):
    from autopilot import margins as M
    from autopilot.law import Law

    law = Law(name, relief=False)
    for alt, mach in ((0, 0.9), (10000, 0.6), (10000, 0.9), (20000, 1.05), (30000, 1.4)):
        r = M.rigid(name, alt, mach)
        a, b = M.margins(r, name, alt, mach, law=law), M.margins(r, name, alt, mach, relief=True, law=law)
        assert b["stable"]
        assert min(b["flap"]["gm_up"], b["flap"]["gm_down"]) > 6 and b["flap"]["pm"] > 45
        for s in ("tail", "aileron", "rudder"):
            assert all(min(b[s][k], 15) > min(a[s][k], 15) - 0.3 for k in ("gm_up", "gm_down"))
            assert min(b[s]["pm"], 90) > min(a[s]["pm"], 90) - 2
