"""Aerodynamic, engine and mass models. Every model returns loads about the 0.35c reference centre.

Signs: tail trailing edge down +, aileron and rudder as in TP-1538 (positive aileron rolls left, positive
rudder is trailing edge left). Angles in degrees, rates in rad/s.
"""

from dataclasses import dataclass
from pathlib import Path
import numpy as np
from .daveml import DaveModel
from .tables import Table

ROOT = Path(__file__).parents[1]
S, B, CBAR, XREF = 300.0, 30.0, 11.32, 0.35


@dataclass
class Controls:
    throttle: float = 0.0  # power lever angle, percent (50 = military, 100 = maximum afterburner)
    tail: float = 0.0
    aileron: float = 0.0
    rudder: float = 0.0
    lef: float | None = None  # leading-edge flap, deg; None = follow the steady F-16 schedule


@dataclass
class Mass:
    weight: float = 20500.0
    ixx: float = 9496.0
    iyy: float = 55814.0
    izz: float = 63100.0
    ixz: float = 982.0
    xcg: float = 0.35  # fraction of mean chord
    heng: float = 0.0  # engine angular momentum, slug-ft2/s (TP-1538 uses 160)
    g_ref: float = 32.174049

    @property
    def mass(self):
        return self.weight / self.g_ref

    @property
    def inertia(self):
        return np.array([[self.ixx, 0, -self.ixz], [0, self.iyy, 0], [-self.ixz, 0, self.izz]])


class NescAero:
    """NASA's published check-case model (Stevens and Lewis tables). Verification only. Flap already built in."""

    alpha_range = (-10.0, 45.0)

    def __init__(self):
        self.m = DaveModel(ROOT / "refs/nesc/f16_model/F16_package/F16_S119_source/F16_aero.dml")

    def coefficients(self, V, alpha, beta, p, q, r, c: Controls, qbar=None, ps=None):
        o = self.m.evaluate(vt=V, alpha=alpha, beta=beta, p=p, q=q, r=r, el=c.tail, ail=c.aileron, rdr=c.rudder)
        return tuple(o[k] for k in ("cx", "cy", "cz", "cl", "cm", "cn"))


class NescEngine:
    def __init__(self):
        self.m = DaveModel(ROOT / "refs/nesc/f16_model/F16_package/F16_S119_source/F16_prop.dml")

    def thrust(self, alt, mach, power):
        return self.m.evaluate(ALT=alt, RMACH=mach, PWR=power)["FEX"]


def lef_schedule(alpha, qbar_over_ps):
    """Steady-state leading-edge flap command, deg (TP-1538 Appendix A)."""
    return min(max(1.38 * alpha - 9.05 * qbar_over_ps + 1.45, 0.0), 25.0)


class Tp1538Aero:
    """Full TP-1538 wind-tunnel database, summed exactly as in its Appendix B.

    Not included: speed brake and deep-stall increments, and the aileron-yaw correction that Table III lists but the
    equations never use. Low-speed data only (no compressibility).
    """

    alpha_range = (-20.0, 45.0)  # leading-edge flap data stop at 45 deg

    def __init__(self):
        d = np.load(ROOT / "data/tp1538_aero.npz")
        axes = {
            (20, 19, 5): ("alpha1", "beta1", "dh1"),
            (20, 19, 3): ("alpha1", "beta1", "dh2"),
            (20, 19): ("alpha1", "beta1"),
            (14, 19): ("alpha2", "beta1"),
            (20,): ("alpha1",),
            (14,): ("alpha2",),
            (5,): ("dh1",),
        }
        self.t = {
            k: Table([d[a] for a in axes[d[k].shape]], d[k])
            for k in d.files
            if k not in ("alpha1", "alpha2", "beta1", "dh1", "dh2")
        }

    def coefficients(self, V, alpha, beta, p, q, r, c: Controls, qbar=0.0, ps=1.0):
        t, a, b, h = self.t, alpha, beta, c.tail
        lef = lef_schedule(a, qbar / ps) if c.lef is None else c.lef
        L, da, dr = 1 - lef / 25.0, c.aileron / 20.0, c.rudder / 30.0
        qh, b2v = CBAR * q / (2 * V), B / (2 * V)

        def longitudinal(n):
            base, zero, up = t[f"C{n}"](a, b, h), t[f"C{n}"](a, b, 0.0), t[f"C{n}_lef"](a, b)
            if n == "m":
                base = base * t["eta_el"](h) + t["deltaCm"](a)
            return base + (up - zero) * L + qh * (t[f"C{n}q"](a) + t[f"deltaC{n}q_lef"](a) * L)

        def lateral(n):
            if n == "y":
                base = zero = t["Cy"](a, b)
            else:
                base, zero = t[f"C{n}"](a, b, h), t[f"C{n}"](a, b, 0.0)
            up, ail = t[f"C{n}_lef"](a, b), t[f"C{n}_a20"](a, b) - zero
            ail_lef = t[f"C{n}_a20_lef"](a, b) - up - ail
            tot = base + (up - zero) * L + (ail + ail_lef * L) * da + (t[f"C{n}_r30"](a, b) - zero) * dr
            tot += b2v * (
                (t[f"C{n}r"](a) + t[f"deltaC{n}r_lef"](a) * L) * r + (t[f"C{n}p"](a) + t[f"deltaC{n}p_lef"](a) * L) * p
            )
            return tot + (t[f"deltaC{n}beta"](a) * b if n != "y" else 0.0)

        return longitudinal("x"), lateral("y"), longitudinal("z"), lateral("l"), longitudinal("m"), lateral("n")


_ALT = [0, 10000, 20000, 30000, 40000, 50000]
_MACH = [0.2, 0.4, 0.6, 0.8, 1.0]
THRUST_LB = {  # TP-1538 Table VI(b); rows are altitude, columns are Mach
    "idle": [
        [635, 60, -1020, -2700, -3600],
        [425, 25, -710, -1900, -1400],
        [690, 345, -300, -1300, -595],
        [1010, 755, 350, -247, -342],
        [1330, 1130, 910, 600, -200],
        [1700, 1525, 1360, 1100, 700],
    ],
    "mil": [
        [12680, 12610, 12640, 12390, 11680],
        [9150, 9312, 9839, 10176, 9848],
        [6313, 6610, 7090, 7750, 8050],
        [4040, 4290, 4660, 5320, 6100],
        [2470, 2600, 2840, 3250, 3800],
        [1400, 1560, 1660, 1930, 2310],
    ],
    "max": [
        [21420, 22700, 24240, 26070, 28886],
        [15700, 16860, 18910, 21075, 23319],
        [11225, 12250, 13760, 15975, 18300],
        [7323, 8154, 9285, 11115, 13484],
        [4435, 5000, 5700, 6860, 8642],
        [2600, 2835, 3215, 3950, 5057],
    ],
}


class Tp1538Engine:
    """Steady thrust from TP-1538 Table VI. Valid from Mach 0.2 to 1.0; held constant outside."""

    def __init__(self):
        self.t = {k: Table([_ALT, _MACH], v) for k, v in THRUST_LB.items()}

    def thrust(self, alt, mach, power):
        lo, mil, hi = (self.t[k](alt, mach) for k in ("idle", "mil", "max"))
        return lo + (mil - lo) * power / 50 if power < 50 else mil + (hi - mil) * (power - 50) / 50


@dataclass
class Vehicle:
    aero: object
    engine: object
    mass: Mass

    def loads(self, alt, atmos, vel_body, omega, c: Controls):
        """Aerodynamic force, aerodynamic moment about the centre of gravity, and thrust, all in body axes."""
        rho, a, ps, _ = atmos
        u, v, w = vel_body
        V = max(float(np.sqrt(u * u + v * v + w * w)), 0.1)
        alpha, beta = np.degrees(np.arctan2(w, u)), np.degrees(np.arcsin(v / V))
        qbar = 0.5 * rho * V * V
        cx, cy, cz, cl, cm, cn = self.aero.coefficients(
            V, float(alpha), float(beta), *(float(x) for x in omega), c, qbar=qbar, ps=ps
        )
        arm = XREF - self.mass.xcg
        F = qbar * S * np.array([cx, cy, cz])
        M = qbar * S * np.array([B * cl, CBAR * (cm + cz * arm), B * cn - CBAR * cy * arm])
        return F, M, self.engine.thrust(alt, V / a, c.throttle)


def nasa_checkcase_vehicle():
    return Vehicle(NescAero(), NescEngine(), Mass(xcg=0.25))


def baseline_vehicle(xcg=0.35):
    return Vehicle(Tp1538Aero(), Tp1538Engine(), Mass(xcg=xcg, heng=160.0))
