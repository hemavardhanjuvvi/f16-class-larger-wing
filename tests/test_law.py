"""Stage 6 inner loops and margins. Needs data/stage6_gains.json and the plant."""

import math
import numpy as np
import pytest
from autopilot import law as L
from autopilot import margins as M
from autopilot.law import IN, Law
from autopilot.plant import Aircraft, Plant

DT = 1 / 80


def fly(name, alt, mach, pilot, seconds, relief=False, gust=lambda t: (0.0, 0.0, 0.0), law=None):
    p = Plant(Aircraft(name))
    t = p.trim(alt, mach)
    c = law or Law(name, relief=relief)
    p.reset(t)
    c.reset(t, t.cmd)
    o, rows = dict(t.outputs), []
    for i in range(int(seconds / DT)):
        u = dict(nz=t.outputs["nz"], roll_rate=0.0, sideslip=0.0, throttle=t.cmd["throttle"], **{}) | pilot(i * DT, o)
        o = p.step(c.step(o, u), gust(i * DT), DT)
        rows.append(dict(o, integral=c.info["integral"]))
    return {k: np.array([r[k] for r in rows]) for k in rows[0]}


# Margin code against loops with known answers ---------------------------------------------------------------------------------------------------------


def test_known_margins_stable():
    """L = 2/(s(s+1)(0.5s+1)): textbook gain margin 1.5 (3.52 dB); phase margin 11.4 deg at 1.24 rad/s."""
    w = np.geomspace(0.05, 50, 1500)
    s = 1j * w
    m = M.siso(2 / (s * (s + 1) * (0.5 * s + 1)), w)
    assert (
        m["gm_up"] == pytest.approx(20 * math.log10(1.5), abs=0.02)
        and m["pm"] == pytest.approx(11.4, abs=0.3)
        and m["gm_down"] == 99
    )


def test_known_margins_unstable_plant():
    """L = K e^(-sD)/(s-1) times (s+0): stable for K > 1, so the gain can fall by K; upper limit where the phase returns to -180."""
    w, K, D = np.geomspace(0.01, 200, 4000), 3.0, 0.1
    s = 1j * w
    m = M.siso(K * np.exp(-s * D) / (s - 1), np.r_[w])
    from scipy.optimize import brentq

    wu = brentq(lambda x: math.atan(x) - x * D, 1.0, 15.7)  # phase -180 + atan(w) - wD
    wc = math.sqrt(K * K - 1)
    assert m["gm_up"] == pytest.approx(20 * math.log10(math.hypot(1, wu) / K), abs=0.05)
    assert m["pm"] == pytest.approx(math.degrees(math.atan(wc) - wc * D), abs=0.1)
    # near w = 0 the loop is -K: the lower margin is the limit there
    assert abs(-K - (K / (0.01j - 1)).real) < 1e-3


def test_margins_are_where_stability_ends():
    """Raise the loop gain at the tail by the reported margin: the complete closed loop has to be on the edge."""
    name, alt, mach = "larger", 10000, 0.6
    r = M.rigid(name, alt, mach)
    m, K = M.margins(r, name, alt, mach)["tail"], M.controller(name, alt, mach, r["y"])
    P = M.aircraft(r, M.BEND_HZ[name])

    def growth(db):
        g = np.diag([10 ** (db / 20), 1, 1, 1])
        A = np.block([[P["A"], P["B"] @ g @ K["C"]], [K["B"] @ P["C"], K["A"]]])
        e = np.linalg.eigvals(A)
        return np.abs(e[np.abs(np.angle(e)) * 80 > 1.0]).max()  # leave the slow modes out

    assert growth(m["gm_up"] - 0.3) < 1 < growth(m["gm_up"] + 0.3)


# Law --------------------------------------------------------------------------------------------------------------------------------------------------


def test_linear_model_matches_step():
    """The matrices used for the margins give the same surface commands as the law that flies."""
    rng, name = np.random.default_rng(1), "baseline"
    t = Plant(Aircraft(name)).trim(10000, 0.7)
    y0 = dict(t.outputs) | dict(q=0.0, p=0.0, r=0.0, ny=0.0, phi=0.0)
    y0["nz"] = math.cos(y0["theta"] / L.R2D)
    c = Law(name, relief=False)
    m, x = c.linear(outputs=y0), np.zeros(len(L.ST))
    c.reset(y0, t.cmd)
    c.a0 = y0["alpha"]
    u0, a, b = np.array([t.cmd.get(s, 0.0) for s in L.OUT]), [], []
    for _ in range(80):
        d = rng.normal(size=len(IN)) * 1e-3
        x_, u = m["A"] @ x + m["B"] @ np.r_[d, np.zeros(5)], m["C"] @ x
        out = c.step(y0 | {k: y0[k] + v for k, v in zip(IN, d)}, dict(nz=y0["nz"]))
        a.append(u), b.append([out[s] for s in L.OUT] - u0)
        x = x_
    assert np.abs(np.array(a) - b).max() < 0.03 * np.abs(a).max()


@pytest.mark.parametrize("name", ["baseline", "larger"])
@pytest.mark.parametrize("alt,mach", [(10000, 0.6), (30000, 0.9), (30000, 1.4)])
def test_requirement_at_a_few_points(name, alt, mach):
    r = M.rigid(name, alt, mach)
    g, p = M.worst(M.margins(r, name, alt, mach))
    assert g > 5.9 and p > 44.5


@pytest.mark.parametrize("name", ["baseline", "larger"])
def test_g_step(name):
    r = fly(name, 15000, 0.8, lambda t, o: dict(nz=2.0 if t > 0.5 else 1.0), 5)
    late = r["nz"][int(3.0 / DT) : int(4.0 / DT)]
    assert abs(late.mean() - 2.0) < 0.1 and r["nz"].max() < 2.25
    assert np.abs(r["phi"]).max() < 1.0


@pytest.mark.parametrize("name", ["baseline", "larger"])
def test_roll_step(name):
    r = fly(name, 15000, 0.8, lambda t, o: dict(roll_rate=60.0 if 0.5 < t < 2.0 else 0.0), 4)
    ps = r["p"] * np.cos(np.radians(r["alpha"])) + r["r"] * np.sin(np.radians(r["alpha"]))
    assert 50 < ps[int(1.9 / DT)] < 68 and abs(ps[-1]) < 3 and np.abs(r["beta"]).max() < 2.0


@pytest.mark.parametrize("name", ["baseline", "larger"])
def test_limits_hold(name):
    full = lambda t, o: dict(nz=9.0 if t > 0.5 else 1.0, throttle=100.0)
    fast, slow = fly(name, 5000, 0.9, full, 4), fly(name, 15000, 0.4, full, 6)
    assert 8.0 < fast["nz"].max() < 9.5
    assert slow["alpha"].max() < 28.0 and np.isfinite(slow["alpha"]).all()
    push = fly(name, 5000, 0.8, lambda t, o: dict(nz=-6.0 if t > 0.5 else 1.0), 2.5)
    assert push["nz"].min() > -3.5
    for r in (fast, slow, push):
        assert np.abs(r["tail"]).max() <= 25.01 and np.abs(np.diff(r["tail"])).max() <= 60 * DT * 1.01


def test_no_windup():
    """Hold full aft stick on the angle-of-attack limit for 4 s, then ask for 1 g: the answer must come at once."""
    r = fly("baseline", 15000, 0.4, lambda t, o: dict(nz=9.0 if 0.5 < t < 4.5 else 1.0, throttle=100.0), 7.5)
    i = int(4.5 / DT)
    assert abs(r["integral"][:i]).max() < 40
    assert r["alpha"][i + int(0.6 / DT)] < r["alpha"][i] - 2.0
    assert r["nz"][i:].min() > -0.5


def test_hard_rolls_keep_control():
    """Roll reversal and roll while pushing at height: lost control with SLIP = 1."""
    from autopilot.law import Law
    from autopilot.plant import Aircraft, Plant

    reversal = lambda t: (1.0, 308.0 if 0.5 < t < 2 else -308.0 if 2 < t < 3.5 else 0.0)
    push = lambda t: (-1.0 if 0.5 < t < 4 else 1.0, 308.0 if 1 < t < 3 else 0.0)
    for name, mach, alt, stick in (
        ("baseline", 0.85, 35000, reversal),
        ("larger", 0.9, 25000, reversal),
        ("larger", 0.6, 20000, reversal),
        ("baseline", 0.7, 30000, push),
    ):
        a = Aircraft(name)
        p = Plant(a)
        tr = p.trim(alt, mach)
        o, law = p.reset(tr), Law(a, relief=True)
        law.reset(tr, tr.cmd)
        for _ in range(560):
            nz, roll = stick(o["t"])
            c = law.step(o, dict(nz=nz, roll_rate=roll, throttle=100.0))
            for _ in range(2):
                o = p.step(c, (0, 0, 0), 1 / 160)
            assert abs(o["alpha"]) < 30 and abs(o["beta"]) < 15, (name, mach, alt, o["t"])
