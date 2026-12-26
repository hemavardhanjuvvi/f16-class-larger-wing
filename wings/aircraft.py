"""The three aircraft as lift, drag, weight and stability functions, all built the same way.

Low speed: NASA tunnel data for the F-16 (TP-1538, trimmed at 35% chord) and F-16XL (TM-1999-209703 run 190, which needs no trim).
The larger wing has no data: its lift is the F-16's multiplied by the vortex-lattice ratio, its leading-edge suction is the F-16's.
Mach effects: theory for lift slope; drag due to lift = CL^2 [s/(pi A) + (1-s)/lift slope], with s taken from the tunnel data.
"""

import csv
from dataclasses import dataclass
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq
from f16sim.atmosphere import atmosphere
from f16sim.models import Controls, Tp1538Aero, Tp1538Engine
from . import drag, tp3355, weight
from .geometry import ROOT, SPEC, cranked_arrow, falcon21, trapezoid
from .lift import subsonic, supersonic

D = SPEC["wing_study"]
ENGINE = Tp1538Engine()
ALPHA = np.arange(-5, 30.1, 2.5)


def f16(alpha, tail=0.0, beta=0.0, lef=None):
    """TP-1538 coefficients in wind axes: CL, CD, Cm at 35% chord, Cl, Cn."""
    cx, _, cz, cl, cm, cn = _AERO.coefficients(
        400.0, float(alpha), float(beta), 0, 0, 0, Controls(tail=float(tail), lef=lef)
    )
    a = np.radians(alpha)
    return -cz * np.cos(a) + cx * np.sin(a), -cx * np.cos(a) - cz * np.sin(a), cm, cl, cn


_AERO = Tp1538Aero()


@lru_cache
def xl_runs():
    out = {}
    for r in csv.DictReader(open(ROOT / "data/f16xl_static.csv")):
        out.setdefault(int(r["run"]), []).append([float(r[k]) for k in ("alpha", "CL", "CD", "Cm", "Cl", "Cn")])
    return {k: np.array(sorted(v)) for k, v in out.items()}


@lru_cache(maxsize=None)
def theory(name, mach):
    """Lift slope per radian and neutral point (ft), corrected by the one factor found against NASA data in each speed range."""
    pf = PLANFORMS[name]
    if mach < 1:
        a, x, _ = subsonic(pf, mach)
        return a * LOW_SPEED_FACTOR[name], x
    a, x = supersonic(pf, mach)
    return a / SUPERSONIC_FACTOR, x


PLANFORMS = dict(
    baseline=trapezoid(),
    larger=trapezoid("larger", SPEC["larger_wing"]["area_factor"]),
    cranked=cranked_arrow(),
    falcon21=falcon21(),
)
SUPERSONIC_FACTOR = float(
    np.mean(
        [
            supersonic(PLANFORMS[n], M)[0] / 57.2958 / c
            for n, d in (("baseline", tp3355.F16C), ("falcon21", tp3355.FALCON21))
            for M, c in zip(tp3355.MACH, d["cla_per_deg"])
        ]
    )
)


@lru_cache
def low_speed(name):
    """alpha, CL, CD (own reference area) from the tunnel."""
    if name == "cranked":
        r = xl_runs()[190]
        return r[:, 0], r[:, 1], r[:, 2]
    c = np.array([f16(a, brentq(lambda h: f16(a, h)[2], -25, 25))[:2] for a in ALPHA])
    return ALPHA, c[:, 0], c[:, 1]


def _slope(name):
    a, cl, _ = low_speed(name)
    return (np.interp(10, a, cl) - np.interp(0, a, cl)) / np.radians(10)


_vlm = {n: subsonic(PLANFORMS[n], 0.1)[0] for n in ("baseline", "larger", "cranked")}
MEASURED = dict(baseline=(f16(5, lef=0)[0] - f16(0, lef=0)[0]) / np.radians(5), cranked=_slope("cranked"))
LOW_SPEED_FACTOR = {n: MEASURED.get(n, MEASURED["baseline"] / _vlm["baseline"] * _vlm[n]) / _vlm[n] for n in _vlm}
TUNNEL_CD0 = dict(
    baseline=min(f16(a, lef=0)[1] for a in np.arange(-3, 3, 0.25)), cranked=float(low_speed("cranked")[2].min())
)


@lru_cache
def suction(name):
    """Leading-edge suction fraction against CL: 1 = ideal wing, 0 = lift tilts straight back with the chord."""
    src = "baseline" if name == "larger" else name
    pf = PLANFORMS[src]
    a, cl, cd = low_speed(src)
    ok = (a >= 4) & (a <= 30)
    cl, cd = cl[ok], cd[ok]
    full, none = cl**2 / (np.pi * pf.span**2 / pf.sref), cl**2 / (_vlm[src] * LOW_SPEED_FACTOR[src])
    return cl, np.clip((none - (cd - TUNNEL_CD0[src])) / (none - full), 0, 1)


DRAG_LEVEL = (
    TUNNEL_CD0["baseline"] * 300 / drag.friction(PLANFORMS["baseline"], drag.re_per_ft(30000, 0.8), 0.8)
)  # NASA total / computed friction, F-16


@lru_cache(maxsize=None)
def zero_lift(name, mach, alt):
    """D/q at zero lift, ft2, without missiles below Mach 1 and with NASA's tunnel fit (two tip or wing missiles) above.

    Below Mach 1: friction times the F-16's own total/friction ratio. The F-16XL's tunnel value is about a third higher than this
    estimate, on a small model; the mean of the two is used and the uncertainty run spans both.
    """
    pf = PLANFORMS[name]
    re = drag.re_per_ft(alt, mach)
    if mach < 1:
        est = drag.friction(pf, re, mach) * DRAG_LEVEL
        return est * (1 + XL_GAP / 2) if name == "cranked" else est
    return drag.friction(pf, re, mach, form=False) + drag.wave(pf, mach) + SUPERSONIC_REST


XL_GAP = (
    TUNNEL_CD0["cranked"] * 600 / (drag.friction(PLANFORMS["cranked"], drag.re_per_ft(30000, 0.8), 0.8) * DRAG_LEVEL)
    - 1
)
SUPERSONIC_REST = float(
    np.mean(
        [
            cd * 300 - drag.friction(PLANFORMS["baseline"], 2e6 / 15, M, False) - drag.wave(PLANFORMS["baseline"], M)
            for M, cd in zip(tp3355.MACH, tp3355.F16C["cdmin"])
        ]
    )
)
INDUCED_SUPERSONIC = float(
    np.mean(
        [
            1 / (4 * c * L * L) * a * 57.2958
            for d in (tp3355.F16C, tp3355.FALCON21)
            for c, L, a in zip(d["cdmin"], d["ld_max"], d["cla_per_deg"])
        ]
    )
)


@dataclass
class Aircraft:
    name: str
    empty: float
    fuel: float
    lift_k: float = 1.0  # the *_k and add-on terms exist for the uncertainty run
    drag_k: float = 1.0  # below Mach 1
    drag_k_fast: float = 1.0  # above Mach 1
    suction_add: float = 0.0
    warp_gain: float = (
        0.0  # share of supersonic drag due to lift removed by a wing whose leading edge stays behind the Mach cone
    )
    thrust_k: float = 1.0
    alpha_limit: float = D["alpha_limit_deg"]

    @property
    def pf(self):
        return PLANFORMS[self.name]

    def dq0(self, mach, alt):
        return zero_lift(self.name, mach, alt) * (self.drag_k if mach < 1 else self.drag_k_fast)

    def mass(self, fuel=0.5):
        return self.empty + D["operating_items_lb"] + fuel * self.fuel

    def cl(self, alpha):
        """Low-speed trimmed lift coefficient (own area)."""
        a, c, _ = low_speed("baseline" if self.name == "larger" else self.name)
        k = _vlm["larger"] / _vlm["baseline"] if self.name == "larger" else 1
        return float(np.interp(alpha, a, c)) * k * self.lift_k

    def induced(self, cl, mach):
        a = theory(self.name, mach)[0] * self.lift_k
        if mach > 1:
            return INDUCED_SUPERSONIC * (1 - self.warp_gain) * cl**2 / a
        c, s = suction(self.name)
        s = np.clip(np.interp(abs(cl), c, s) + self.suction_add, 0, 1)
        return cl**2 * (s / (np.pi * self.pf.span**2 / self.pf.sref) + (1 - s) / a)

    def drag(self, lift, mach, alt):
        """Drag, lb."""
        _, _, ps, _ = atmosphere(alt)
        q = 0.7 * ps * mach**2
        S = self.pf.sref
        return q * (self.dq0(mach, alt) + S * self.induced(lift / q / S, mach))

    def max_lift(self, mach, alt):
        _, _, ps, _ = atmosphere(alt)
        return 0.7 * ps * mach**2 * self.pf.sref * self.cl(self.alpha_limit)

    def thrust(self, mach, alt, power=100):
        return ENGINE.thrust(alt, mach, power) * self.thrust_k

    def sustained_g(self, mach, alt, fuel=0.5, power=100):
        T, top = self.thrust(mach, alt, power), min(self.max_lift(mach, alt), 9 * self.mass(fuel))
        f = lambda L: self.drag(L, mach, alt) - T
        return (top if f(top) < 0 else 0 if f(0) > 0 else brentq(f, 0, top)) / self.mass(fuel)

    def instant_g(self, mach, alt, fuel=0.5):
        return min(self.max_lift(mach, alt) / self.mass(fuel), 9.0)

    def excess_power(self, mach, alt, g=1.0, fuel=0.5):
        W = self.mass(fuel)
        return (self.thrust(mach, alt) - self.drag(g * W, mach, alt)) * mach * atmosphere(alt)[1] / W

    def cruise(self, mach=0.85, reserve=0.05):
        """Best lift/drag at this Mach over altitude at mid-cruise weight, and the Breguet range index (L/D x Mach x ln weight ratio)."""
        W = self.mass(0.5)
        best = max(
            (W / self.drag(W, mach, h), h)
            for h in range(20000, 48001, 2000)
            if self.thrust(mach, h, 50) > self.drag(W, mach, h)
        )
        return best[0], best[1], best[0] * mach * np.log(self.mass(1) / self.mass(reserve))

    def dash(self, mach=1.4, alt=40000, reserve=0.05):
        W = self.mass(0.5)
        L_D = W / self.drag(W, mach, alt)
        return L_D, L_D * mach * np.log(self.mass(1) / self.mass(reserve))

    def best_ld(self, mach, alt):
        k = self.induced(0.1, mach) / 0.01 if mach > 1 else None
        return (
            max(L / self.drag(L, mach, alt) for L in np.linspace(3000, 120000, 300))
            if k is None
            else 0.5 / np.sqrt(k * self.dq0(mach, alt) / self.pf.sref)
        )

    def approach_kt(self, fuel=0.1):
        rho = atmosphere(0)[0]
        return np.sqrt(2 * self.mass(fuel) / (rho * self.pf.sref * self.cl(D["approach_alpha_deg"]))) * 0.592484

    def gust_g(self, mach=0.8, alt=1000, fuel=0.5):
        rho, a, *_ = atmosphere(alt)
        return (
            rho * mach * a * self.pf.sref * theory(self.name, mach)[0] * self.lift_k * 30 / 2 / self.mass(fuel)
        )  # sharp 30 ft/s


def turn_rate(g, mach, alt):
    return np.degrees(32.174 * np.sqrt(max(g * g - 1, 0)) / (mach * atmosphere(alt)[1]))


def fleet(realism=None, **common):
    w = weight.build(realism)
    return {
        n: Aircraft(n, *w[n], **{"warp_gain": D["warp_gain"] if n == "cranked" else 0.0, **common})
        for n in ("baseline", "larger", "cranked")
    }
