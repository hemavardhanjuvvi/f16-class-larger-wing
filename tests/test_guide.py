"""Guide and evaluate against a simple stand-in aircraft (point mass, load factor and roll rate follow their commands with a lag), plus a
short closed-loop run of the real modules when they exist."""

import math
from types import SimpleNamespace
import numpy as np
import pytest
from autopilot import evaluate as E
from autopilot import guide as G
from f16sim.atmosphere import atmosphere


class MockPlant:
    """Keeps to the output names of autopilot/__init__.py. Drag is fixed by speed and load factor; thrust is proportional to power."""

    def __init__(self, aircraft=None):
        self.aircraft = aircraft or SimpleNamespace(name="baseline", weight=21000.0)

    def trim(self, alt, mach, nz=1.0, gamma=0.0):
        V = mach * atmosphere(alt)[1]
        return SimpleNamespace(
            x=np.array([V, 0, 0, 0, 0, alt, nz, 0, 40.0], float),
            cmd=dict(tail=0, flap=0, aileron=0, rudder=0, throttle=40.0),
            outputs=None,
            residual=0.0,
        )

    def reset(self, trim):
        self.x, self.t, self.p = trim.x.copy(), 0.0, 0.0
        return self.out()

    def step(self, cmd, gust, dt):
        V, gam, psi, n, e, h, nz, phi, pw = self.x
        W, g = self.aircraft.weight, G.G0
        self.t += dt
        nz += dt * (cmd["nz"] - nz) / 0.25
        self.p += dt * (cmd["p"] - self.p) / 0.2
        pw += dt * (cmd["throttle"] - pw)
        phi += self.p * dt
        rho, a, *_ = atmosphere(h)
        q = 0.5 * rho * V * V
        T = pw / 100 * 26000 * (rho / G.RHO0) ** 0.7
        D = q * 300 * (0.02 + 0.12 * (nz * W / q / 300) ** 2)
        ph, ga = math.radians(phi), gam
        V += dt * ((T - D) / W * g - g * math.sin(ga))
        gam += dt * g / V * (nz * math.cos(ph) - math.cos(ga))
        psi += dt * g * nz * math.sin(ph) / (V * math.cos(ga))
        n += dt * V * math.cos(ga) * math.cos(psi)
        e += dt * V * math.cos(ga) * math.sin(psi)
        h += dt * V * math.sin(ga)
        self.x = np.array([V, gam, psi, n, e, h, nz, phi, pw])
        return self.out()

    def out(self):
        V, gam, psi, n, e, h, nz, phi, pw = self.x
        rho, a, *_ = atmosphere(h)
        q = 0.5 * rho * V * V
        d = math.degrees
        zero = dict.fromkeys(
            ("beta", "q", "r", "ny", "tail", "flap", "aileron", "rudder", "lef", "twist_r", "twist_l"), 0.0
        )
        return dict(
            zero,
            t=self.t,
            V=V,
            mach=V / a,
            qbar=q,
            qc=q,
            alt=h,
            alpha=2 + nz,
            p=self.p,
            nz=nz,
            nz_pilot=nz,
            phi=(phi + 180) % 360 - 180,
            theta=d(gam),
            psi=d(psi) % 360,
            gamma=d(gam),
            course=d(psi) % 360,
            north=n,
            east=e,
            hdot=V * math.sin(gam),
            thrust=pw * 260,
            power=pw,
            bend_r=4e4 * nz,
            bend_l=4e4 * nz,
        )


class MockLaw:
    def reset(self, trim, cmd):
        pass

    def step(self, o, pilot):
        return dict(
            nz=pilot["nz"], p=pilot["roll_rate"], throttle=pilot["throttle"], tail=0, flap=0, aileron=0, rudder=0
        )


def fly(target, seconds, alt=15000, mach=0.8, **lim):
    p = MockPlant()
    g = G.Guide(rate=80, **lim)
    targets = target if callable(target) else (lambda t: target)
    first = p.reset(p.trim(alt, mach))
    g.reset(first)
    return E.run(p, MockLaw(), lambda o: g.step(o, targets(o["t"])), None, seconds, p.trim(alt, mach)), g


def test_height_and_speed():
    r, _ = fly(dict(alt=20000, mach=0.7, climb=5000), 150)
    assert abs(r["alt"][-1] - 20000) < 40 and abs(r["mach"][-1] - 0.7) < 0.01
    assert r["alt"].max() < 20200 and r["hdot"].max() * 60 < 5600


def test_course_bank_limit_and_shortest_way():
    r, _ = fly(dict(course=-90.0, bank=40), 90)
    assert abs(G.wrap(r["course"][-1] + 90)) < 1
    assert -44 < r["phi"].min() < -30 and r["phi"].max() < 5
    assert abs(r["alt"] - 15000).max() < 150


def test_level_turn_holds_g_and_height():
    r, _ = fly(dict(alt=15000, mach=0.8, g=4.0, side=1), 25)
    k = r["t"] > 8
    assert abs(r["nz"][k] - 4).max() < 0.1 and abs(r["alt"][k] - 15000).max() < 250 and r["phi"][k].min() > 60


def test_waypoint_legs():
    nm = G.missions()["low"].legs
    assert nm[1].to
    m = G.Mission(
        "box",
        15000,
        0.8,
        [
            G.Leg("a", dict(bank=45), to=(60000, 0)),
            G.Leg("b", dict(bank=45), to=(60000, 60000)),
            G.Leg("c", dict(bank=45), to=(0, 60000)),
        ],
    )
    p = MockPlant()
    g = G.Guide()
    fly_it = G.Pilot(m, g)
    r = E.run(p, MockLaw(), fly_it.step, None, 400, p.trim(15000, 0.8), stop=lambda o: fly_it.done)
    assert fly_it.done and len(fly_it.log) == 3 and abs(r["east"][-1] - 60000) < 800
    assert np.hypot(r["north"] - 60000, r["east"] - 30000).min() < 1500  # passes the middle of leg b


def test_transition_has_no_jump():
    a, b = dict(alt=15000), dict(alt=15000, g=5.0, side=1, blend=2.5)
    r, _ = fly(lambda t: a if t < 5 else b, 12)
    assert abs(np.diff(r["cmd_nz"])).max() < 0.08 and abs(np.diff(r["cmd_roll_rate"])).max() < 4
    assert G.smooth(0) == 0 and G.smooth(1) == 1 and abs(G.smooth(0.5) - 0.5) < 1e-12


def test_envelope_protection():
    r, g = fly(dict(throttle=100, alt=2000), 120, alt=15000, mach=0.95)
    assert G.keas_of(r["qbar"].max()) < 806
    r, g = fly(dict(throttle=0), 200, alt=15000, mach=0.5, keas_min=170)
    assert "low speed protection" in g.flags and G.keas_of(r["qbar"].min()) > 150
    r, g = fly(dict(g=12.0), 4, mach=0.95)
    assert r["cmd_nz"].max() <= 9.0


def test_fuel_flow():
    assert G.fuel_flow(10000, 50) * 3600 == pytest.approx(8000)
    assert G.fuel_flow(20000, 100) * 3600 == pytest.approx(44000)
    assert G.fuel_flow(-500, 0) * 3600 == G.FUEL_IDLE


def test_limit_loads_from_stage5():
    for n in ("baseline", "larger"):
        L = E.limits(n)
        assert L["bend_max"] > 3e5 > 0 > L["bend_min"] and L["twist_max"] > 0 > L["twist_min"]
    assert E.limits("larger")["bend_max"] > E.limits("baseline")["bend_max"]


def test_nose_vane_sees_the_gust_first():
    """What the law gets as alpha_vane is the wing's own angle plus the air 20 ft further on, for both kinds of gust."""
    from autopilot import gust as W
    from autopilot.relief import LEAD_FT

    seen = []

    class P(MockPlant):
        def step(self, cmd, gust, dt):
            self.w = gust[2]
            return super().step(cmd, gust, dt)

        def out(self):
            o = super().out()
            o["alpha"] += math.degrees(getattr(self, "w", 0.0) / o["V"])
            return o

    class L(MockLaw):
        def step(self, o, u):
            seen.append(math.radians(o["alpha_vane"] - 2 - o["nz"]) * o["V"])
            return super().step(o, u)

    for g in (W.one_minus_cosine(100, 40.0, start=0.25), W.Dryden(seed=1)):
        p = P()
        seen.clear()
        r = E.run(p, L(), lambda o: dict(nz=1.0, roll_rate=0.0, throttle=40.0), g, 1.0, p.trim(10000, 0.8))
        t, w, s = r["t"], r["wg"], np.array(seen)
        assert abs(w).max() > 5
        if isinstance(g, W.Dryden):
            n = W.Dryden(seed=1)
            want = np.array(
                [n(a + LEAD_FT / v, dict(V=v, alt=h, course=0.0))[2] for a, v, h in zip(t, r["V"], r["alt"])]
            )
        else:
            want = np.interp(t + LEAD_FT / r["V"], t, w)
        assert abs(s - want)[2:-4].max() < 0.6 and abs(s - w)[2:-4].max() > 1.5


def test_lift_axis_in_a_turn():
    up = E.lift_axis(dict(phi=0, theta=5, psi=30, alpha=5))
    assert np.allclose(up, (0, 0, 1), atol=1e-12)
    right = E.lift_axis(dict(phi=90, theta=0, psi=0, alpha=0))
    assert np.allclose(right, (0, 1, 0), atol=1e-12)  # banked right, flying north: lift points east
    from autopilot import gust as W

    g = E.along_lift(W.one_minus_cosine(100, 40.0, start=0.25))
    o = dict(V=900.0, phi=90, theta=0, psi=0, alpha=0, north=0.0, east=0.0)
    assert g(0.1, o) == (0, 0, 0)
    w = g(0.3, o)
    assert w[1] > 5 and abs(w[2]) < 1e-9


def test_matrix_is_complete():
    J = E.jobs()
    assert len({j["key"] for j in J}) == len(J)
    g = [j for j in J if j["group"] == "gusts"]
    assert (
        {j["relief"] for j in g} == {True, False}
        and {j["H"] for j in g} >= {30, 350}
        and {j["aircraft"] for j in g} == {"baseline", "larger"}
    )
    assert len({j["seed"] for j in J if j["group"] == "turbulence"}) == 5
    t = [j for j in J if j["group"] == "turn_gusts" and j["axis"] == "wing"]
    assert len(t) == 64 and all(j["fuel"] == 1 for j in t)


def test_real_modules_hold_level_flight():
    pytest.importorskip("autopilot.plant")
    pytest.importorskip("autopilot.law")
    r = E.closed_loop(dict(aircraft="baseline", relief=True, fuel=0.5, alt=10000, mach=0.8), 4.0)[0]
    assert abs(r["nz"] - 1).max() < 0.1 and abs(r["alt"] - 10000).max() < 30
