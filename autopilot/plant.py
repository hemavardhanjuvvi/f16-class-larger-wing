"""Aircraft and Plant: a fast six-degree-of-freedom model of the F-16 ("baseline") and the larger wing, Mach 0.2 to 1.6. Contract: autopilot/__init__.py.

Aero: data/stage6_aero.npz (autopilot/build_aero.py lists what is measured, computed and assumed). Low speed is the full TP-1538 data; above Mach 0.3 the lift
slope, neutral point, drag and control power follow stage 4 CFD trends tied to NASA's values. Above 10 deg angle of attack the Mach factor on lift and
drag fades to nothing at 25 deg (assumed: TP-1538 is low-speed and the CFD stops at 8 deg), so buffet and shock stall are NOT modelled.
Flaperons: right = flap + aileron, left = flap - aileron, one actuator each. Both are limited to 21.5 deg up to q = 600 psf and to constant hinge
moment above it (Plant.flap_limit; the assumption the stage 5 wing was sized with). Symmetric lift comes from NASA's measured rolling moment and the
project's flap load shape; thin-aerofoil theory gives about twice as much, so treat flap lift as -20 % / +80 %.
Bending and twist: CFD load distribution at the wing-body lift the plant actually has (not at the CFD's own angle), plus roll damping, sideslip and flaperon
parts, less wing structure and wing fuel times nz, less the same mass times roll acceleration (roll_inertia=False leaves that last part out).
Gusts: the wing feels a vertical gust through a first-order lag of 0.644 c/V (area of R. T. Jones' gust function for aspect ratio 3); the tail feels it a
further tail arm / V later. Lag of the aircraft's own motion is left out because TP-1538's damping data already contain it.
Thrust: TP-1538 Table VI, held at its Mach 1 value above Mach 1 (as in stage 3). It is too low for steady flight above about Mach 1.2 to 1.5; see Trim.vdot.
"""

from bisect import bisect_right as _bis
import math
from collections import deque
from dataclasses import dataclass
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from f16sim.atmosphere import atmosphere
from f16sim.models import THRUST_LB

ROOT = Path(__file__).parents[1]
G = 32.174049
D2R, R2D = math.pi / 180, 180 / math.pi
FLAP_Q, X_PILOT = (
    600.0,
    15.0,
)  # psf, structures/loads.py; ft from the centre of gravity to the pilot's seat, from the canopy position (assumed)
SURF = ("tail", "flap", "aileron", "rudder")


def _actuators():
    A = dict(
        tail=((-25.0, 25.0), 60.0, 0.0495),
        flap=((-21.5, 21.5), 80.0, 0.0495),
        aileron=((-21.5, 21.5), 80.0, 0.0495),
        rudder=((-30.0, 30.0), 120.0, 0.0495),
        lef=((0.0, 25.0), 25.0, 0.136),
    )
    f = ROOT / "data/autopilot.yaml"
    if f.exists():
        import yaml

        Y = (yaml.safe_load(f.read_text(encoding="utf8")) or {}).get("actuators", {})
        for k in A:
            if k in Y:
                A[k] = (
                    tuple(map(float, Y[k]["pos"]["value"])),
                    float(Y[k]["rate"]["value"]),
                    float(Y[k]["tau"]["value"]),
                )
    return {k: dict(pos=p, rate=r, tau=t) for k, (p, r, t) in A.items()}


ACT = _actuators()
_Z = np.load(ROOT / "data/stage6_aero.npz")
_BETA = _Z["beta"].tolist()

_TH = [[THRUST_LB[k][i] for i in range(6)] for k in ("idle", "mil", "max")]


def _cells(T):
    n, m = T.shape[:2]
    return [
        [np.concatenate([T[i : i + 2, j : j + 2, k].reshape(4, -1) for k in (0, 1)]) for j in range(m - 1)]
        for i in range(n - 1)
    ]


_CELLS = {n: _cells(_Z[f"{n}_ls"]) for n in ("baseline", "larger")}


class Aircraft:
    """fuel: share of internal fuel. np_shift, cg_shift: fractions of mean chord, aft +. lift_scale: lift slope. control_scale: all surfaces.
    cn_da=True adds TP-1538 Table III's aileron yaw term, which NASA's own equations do not use (taken as per degree of aileron; the units are my reading)."""

    def __init__(
        self, name="baseline", fuel=0.5, np_shift=0.0, cg_shift=0.0, lift_scale=1.0, control_scale=1.0, cn_da=False
    ):
        self.name, self.fuel, self.np_shift, self.cg_shift, self.lift_scale, self.control_scale, self.cn_da = (
            name,
            fuel,
            np_shift,
            cg_shift,
            lift_scale,
            control_scale,
            cn_da,
        )
        g = self.geo = dict(zip(_Z["geo_cols"].tolist(), _Z[f"{name}_geo"].tolist()))
        self.S, self.b, self.c, self.tail_arm = g["S"], g["b"], g["c"], g["tail_arm"]
        self.cells = _CELLS[name]
        self.mcols = _Z["mach_cols"].tolist()
        self.mtab = _Z[f"{name}_mach"].tolist()
        self._mc = (None, None)
        x = fuel - 0.5
        wf = 2 * g["wing_fuel"] * x
        body = x * g["internal_fuel"] - wf
        k = (
            g["wing_k"] ** 2
        )  # NASA's masses are at half fuel; fuselage fuel spread with a 6 ft radius of gyration in pitch (assumed)
        self.weight = g["W"] + x * g["internal_fuel"]
        self.mass = self.weight / G
        self.ixx = g["ixx"] + wf / G * k
        self.iyy = g["iyy"] + body / G * 36
        self.izz = g["izz"] + wf / G * k + body / G * 36
        self.ixz = g["ixz"]
        self.xcg = g["cg"] + cg_shift
        self.wing_weight = g["wing_half"] + g["wing_fuel"] * x
        self.wing_arm = g["wing_y"] - 41.5 / 12
        self.wing_roll = g["wing_k"] ** 2 - 41.5 / 12 * g["wing_y"]  # each wing with its fuel

    def at_mach(self, mach):
        """Everything that depends on Mach alone, linear in a 0.05 grid; held outside Mach 0.2 to 1.6."""
        if self._mc[0] == mach:
            return self._mc[1]
        f = min(max((mach - 0.2) / 0.05, 0.0), 27.999999)
        i = int(f)
        f -= i
        a, b = self.mtab[i], self.mtab[i + 1]
        v = [p + f * (q - p) for p, q in zip(a, b)]
        self._mc = (mach, v)
        return v

    def thrust(self, alt, mach, power):
        x = min(max(alt / 10000.0, 0.0), 4.999999)
        i = int(x)
        x -= i
        y = min(max((mach - 0.2) / 0.2, 0.0), 3.999999)
        j = int(y)
        y -= j
        w = ((1 - x) * (1 - y), (1 - x) * y, x * (1 - y), x * y)
        lo, mil, hi = (w[0] * T[i][j] + w[1] * T[i][j + 1] + w[2] * T[i + 1][j] + w[3] * T[i + 1][j + 1] for T in _TH)
        return lo + (mil - lo) * power / 50 if power < 50 else mil + (hi - mil) * (power - 50) / 50

    def coefficients(self, mach, alpha, beta, ph, qh, rh, tail, flap, aileron, rudder, lef, dalpha_tail=0.0):
        """Body-axis Cx Cy Cz Cl Cm Cn about 35% of the baseline chord, and the wing-root load coefficients (load / q): bending r, l and twist r, l.
        ph, qh, rh: pb/2V, qc/2V, rb/2V in rad. dalpha_tail: extra angle of attack at the tail, deg."""
        g = self.geo
        M = self.at_mach(mach)
        kL, rL, dx, Cz0, Cm0, kD, CD0, kt, ktm, kf, kr, ka, eps = M[:13]
        rB, rT, fB, fT, fY, fX = M[25:]
        cs = self.control_scale
        x = (alpha + 20.0) / 5.0
        x = 0.0 if x < 0.0 else 12.999999 if x > 12.999999 else x
        i = int(x)
        x -= i
        b = -29.999999 if beta < -30.0 else 29.999999 if beta > 30.0 else beta
        j = _bis(_BETA, b) - 1
        y = (b - _BETA[j]) / (_BETA[j + 1] - _BETA[j])
        L = 1 - lef / 25.0
        p, q, r, s = (1 - x) * (1 - y), (1 - x) * y, x * (1 - y), x * y
        v = np.dot(np.array((p, q, r, s, p * L, q * L, r * L, s * L)), self.cells[i][j]).tolist()
        h = -25.0 if tail < -25.0 else 25.0 if tail > 25.0 else tail
        if h < 0:
            k, t, w = (0, (h + 25.0) / 15.0, 15.0) if h < -10.0 else (1, (h + 10.0) / 10.0, 10.0)
        else:
            k, t, w = (2, h / 10.0, 10.0) if h < 10.0 else (3, (h - 10.0) / 15.0, 15.0)
        dZ, dX, dM = (v[n + k] + t * (v[n + k + 1] - v[n + k]) for n in (0, 5, 10))
        sZ, sM = (v[k + 1] - v[k]) / w, (v[k + 11] - v[k + 10]) / w  # tail force and its slope per degree
        if h < 0:
            t = -h / 25.0
            dl, dn = v[15] * t, v[18] * t
        else:
            t = h / 25.0
            dl, dn = v[17] * t, v[20] * t
        Cz, Cx, Cm, Cl, Cn, Cy, aCl, aCn, aCy, rCl, rCn, rCy, Czq, Cxq, Cmq, Clp, Clr, Cnp, Cnr, Cyp, Cyr, Cnda = v[21:]
        A = abs(alpha)
        f = 1.0 if A <= 10.0 else 0.0 if A >= 25.0 else (25.0 - A) / 15.0
        kl = 1 + (kL - 1) * f
        k = rL * kl * self.lift_scale
        ca, sa = math.cos(alpha * D2R), math.sin(alpha * D2R)
        cd = -Cx * ca - Cz * sa
        dC = k * (Cz - g["cz_zero"])
        z = g["cz_zero"] * rL + Cz0 + dC
        m = (
            Cm0 + g["cm_zero"] + k * (Cm - g["cm_zero"]) + (dx + self.np_shift) * dC
        )  # dx: neutral point aft of NASA's low-speed one
        cd = CD0 + (1 + (kD - 1) * f) * rL * kl * kl * rL * (cd - g["cd_zero"])
        xx = -(cd + z * sa) / ca + cs * kt * dX + Cxq * qh
        zq = Czq * qh
        tq = Cmq * qh * self.c / self.tail_arm
        tq = max(min(tq, abs(zq)), -abs(zq))
        wing = z + zq - tq  # wing-body share of the lift; the tail's share of pitch damping lift follows from Cmq
        dt = dalpha_tail * (1 - eps)
        aC = aCl * ka * cs
        fz = flap * aC * self.b / fY
        down = (
            -eps * fz / (0.065 * k) if k else 0.0
        )  # flap lift; its downwash at the tail as an angle, deg (aircraft lift slope 0.065 per deg, NASA)
        if flap or aileron:
            R, Q = flap + aileron, flap - aileron
            xx += (
                0.5
                * (0.4 if mach < 1 else 0.9)
                * aC
                * self.b
                / fY
                * (R * math.sin(R * D2R) + Q * math.sin(Q * D2R))
                * ca
            )  # flap drag: the part of the flap's lift that acts on the flap itself leans back with it (share assumed)
        ztail = cs * kt * dZ + kt * sZ * (dt - down)
        mtail = cs * ktm * dM + ktm * sM * (dt - down)
        zz = wing + tq + ztail + fz
        mm = m + mtail + Cmq * qh * ktm + fz * fX / self.c
        ff = f
        bf = beta if A < 30 else 0.0
        fin = (kf - 1) * ff * bf
        damp = kl * (Clp * ph + Clr * rh)
        lb = kl * Cl
        dcl = kr * cs * rudder
        act = ka * cs * aileron
        cy = Cy + g["cyb_fin"] * fin + aCy * act + rCy * dcl + Cyp * ph * kl + Cyr * rh * kf
        cl = lb + g["clb_fin"] * fin + cs * dl * kt + aC * aileron + rCl * dcl + damp
        cn = (
            Cn
            + g["cnb_fin"] * fin
            + cs * dn * kt
            + aCn * act
            + rCn * dcl
            + kl * Cnp * ph
            + kf * Cnr * rh
            + (Cnda * aileron if self.cn_da else 0.0)
        )
        B, T = self.wing_root(mach, -wing)
        sb = self.S * self.b
        ro = -(damp + lb) * sb
        aa = -aC * sb
        rr, ll = (flap + aileron) * aa, (flap - aileron) * aa
        return (
            xx,
            cy,
            zz,
            cl,
            mm,
            cn,
            B + ro * rB + rr * fB,
            B - ro * rB + ll * fB,
            T + ro * rT + rr * fT,
            T - ro * rT + ll * fT,
        )

    def wing_root(self, mach, cn):
        """Bending and twist / q of each wing (ft3) without roll or flaperons, from the CFD distribution at this wing-body normal force coefficient: two straight lines."""
        n0, n1, n2, B0, B1, B2, T0, T1, T2 = self.at_mach(mach)[13:22]
        if cn < n1:
            t = (cn - n0) / (n1 - n0)
            return B0 + t * (B1 - B0), T0 + t * (T1 - T0)
        t = (cn - n1) / (n2 - n1)
        return B1 + t * (B2 - B1), T1 + t * (T2 - T1)

    def static_margin(self, mach, alpha=(0.0, 5.0), lef=0.0):
        """-dCm/dCL about the actual centre of gravity, tail fixed at 0; fraction of the aircraft's own mean chord, stable +."""
        o = []
        for a in alpha:
            X, _, Z, _, M, *_ = self.coefficients(mach, a, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, lef)
            o.append((X * math.sin(a * D2R) - Z * math.cos(a * D2R), M + Z * (0.35 - self.xcg)))
        return -(o[1][1] - o[0][1]) / (o[1][0] - o[0][0])


@dataclass
class Trim:
    """x: u v w (ft/s) p q r (rad/s) quaternion NED->body, altitude (ft), leading-edge flap (deg), power (%). residual: largest of the accelerations left (g, rad/s2), the
    nz error and the surface over-travel. vdot (ft/s2): steady speed change left when thrust is short or drag is not enough at idle; thrust_ok says which."""

    x: np.ndarray
    cmd: dict
    outputs: dict
    residual: float
    thrust_ok: bool = True
    vdot: float = 0.0

    @property
    def ok(self):
        return self.residual < 1e-5


def _lef_cmd(alpha_led, qbar, ps):
    return min(max(1.38 * alpha_led - 9.05 * qbar / ps + 1.45, ACT["lef"]["pos"][0]), ACT["lef"]["pos"][1])


def _quat(ph, th, ps):
    a, b, c, d, e, f = (
        math.cos(ph / 2),
        math.sin(ph / 2),
        math.cos(th / 2),
        math.sin(th / 2),
        math.cos(ps / 2),
        math.sin(ps / 2),
    )
    return a * c * e + b * d * f, b * c * e - a * d * f, a * d * e + b * c * f, a * c * f - b * d * e


def _dcm(a, b, c, d):
    return (
        a * a + b * b - c * c - d * d,
        2 * (b * c + a * d),
        2 * (b * d - a * c),
        2 * (b * c - a * d),
        a * a - b * b + c * c - d * d,
        2 * (c * d + a * b),
        2 * (b * d + a * c),
        2 * (c * d - a * b),
        a * a - b * b - c * c + d * d,
    )


def _power_target(cmd, p):
    """TP-1538 Fig. 66: (target, 1/s)."""
    if cmd >= 50:
        t, k = (cmd, 5.0) if p >= 50 else (60.0, None)
    else:
        t, k = (40.0, 5.0) if p >= 50 else (cmd, None)
    if k is None:
        e = t - p
        k = 1.0 if e <= 25 else 0.1 if e >= 50 else 1.9 - 0.036 * e
    return t, k


LON_LAT = ("V", "alpha", "theta", "q", "beta", "phi", "p", "r")
LIN_IN = ("tail", "flap", "aileron", "rudder", "throttle", "wg", "lef")
LIN_OUT = (
    "V",
    "mach",
    "qbar",
    "alpha",
    "beta",
    "p",
    "q",
    "r",
    "nz",
    "ny",
    "nz_pilot",
    "phi",
    "theta",
    "gamma",
    "hdot",
    "bend_r",
    "bend_l",
    "twist_r",
    "twist_l",
)


class Plant:
    def __init__(self, aircraft, roll_inertia=True):
        self.ac = aircraft
        self.roll_inertia = roll_inertia
        a = aircraft
        self._gam = a.ixx * a.izz - a.ixz**2
        self.heng = 160.0

    @staticmethod
    def flap_limit(qbar):
        """Largest allowed deflection of each flaperon, deg."""
        return ACT["aileron"]["pos"][1] * min(1.0, FLAP_Q / max(qbar, 1.0))

    # ---- forces and rates ----
    def _rates(self, s, act, wind, atm, dtail=0.0, full=False):
        """s: u v w p q r e0..e3 h (rad). act: tail flap aileron rudder lef power. wind: NED ft/s. Returns the 13 rates (incl. north, east) and, if full, what outputs need."""
        u, v, w, p, q, r, e0, e1, e2, e3, h = s
        A = self.ac
        rho, a0, ps, _ = atm
        c = _dcm(e0, e1, e2, e3)
        n, e, d = wind
        if n or e or d:
            ua, va, wa = (
                u - c[0] * n - c[1] * e - c[2] * d,
                v - c[3] * n - c[4] * e - c[5] * d,
                w - c[6] * n - c[7] * e - c[8] * d,
            )
        else:
            ua, va, wa = u, v, w
        V = math.sqrt(ua * ua + va * va + wa * wa)
        al = math.atan2(wa, ua) * R2D
        be = math.asin(max(-1.0, min(1.0, va / V))) * R2D
        mach = V / a0
        qb = 0.5 * rho * V * V
        b2v = A.b / (2 * V)
        C = A.coefficients(mach, al, be, p * b2v, q * A.c / (2 * V), r * b2v, *act[:5], dtail)
        T = A.thrust(h, mach, act[5])
        qs = qb * A.S
        m = A.mass
        arm = 0.35 - A.xcg
        X, Y, Z = qs * C[0], qs * C[1], qs * C[2]
        l, mm, nn = qs * A.b * C[3], qs * A.c * (C[4] + C[2] * arm), qs * (A.b * C[5] - A.c * C[1] * arm)
        H = self.heng
        I1, I2, I3, J = A.ixx, A.iyy, A.izz, A.ixz
        L1 = l - q * (r * I3 - p * J) + r * q * I2
        N1 = nn - p * q * I2 + q * (p * I1 + H - r * J)
        pd = (I3 * L1 + J * N1) / self._gam
        rd = (J * L1 + I1 * N1) / self._gam
        qd = (mm - r * (p * I1 + H - r * J) + p * (r * I3 - p * J)) / I2
        ud, vd, wd = (
            (X + T) / m + G * c[2] - q * w + r * v,
            Y / m + G * c[5] - r * u + p * w,
            Z / m + G * c[8] - p * v + q * u,
        )
        o = (
            ud,
            vd,
            wd,
            pd,
            qd,
            rd,
            0.5 * (-e1 * p - e2 * q - e3 * r),
            0.5 * (e0 * p + e2 * r - e3 * q),
            0.5 * (e0 * q - e1 * r + e3 * p),
            0.5 * (e0 * r + e1 * q - e2 * p),
            -(c[2] * u + c[5] * v + c[8] * w),
        )
        return (o, (V, al, be, mach, qb, ps, T, X, Y, Z, C, c)) if full else o

    def _outputs(self, s, act, o, f, t=0.0, north=0.0, east=0.0, alpha=None):
        u, v, w, p, q, r = s[:6]
        V, al, be, mach, qb, ps, T, X, Y, Z, C, c = f
        A = self.ac
        W = A.weight
        nz, ny = -Z / W, Y / W
        pd, qd = o[3], o[4]
        vn, ve, hd = c[0] * u + c[3] * v + c[6] * w, c[1] * u + c[4] * v + c[7] * w, o[10]
        vg = math.sqrt(vn * vn + ve * ve)
        ww = A.wing_weight
        rel = ww * A.wing_arm * nz
        ro = ww / G * A.wing_roll * pd if self.roll_inertia else 0.0
        tw = 0.5 * ww * nz  # wing mass 0.5 ft behind the 40% chord line (assumed)
        qc = (
            ps * ((1 + 0.2 * mach**2) ** 3.5 - 1)
            if mach < 1
            else ps * (166.9216 * mach**7 / (7 * mach**2 - 1) ** 2.5 - 1)
        )
        return dict(
            t=t,
            V=V,
            mach=mach,
            qbar=qb,
            qc=qc,
            alt=s[10],
            alpha=al if alpha is None else alpha,
            beta=be,
            p=p * R2D,
            q=q * R2D,
            r=r * R2D,
            nz=nz,
            ny=ny,
            nz_pilot=nz + X_PILOT * (qd - p * r) / G,
            phi=math.atan2(c[5], c[8]) * R2D,
            theta=-math.asin(max(-1.0, min(1.0, c[2]))) * R2D,
            psi=math.atan2(c[1], c[0]) * R2D,
            gamma=math.atan2(hd, vg) * R2D,
            course=math.atan2(ve, vn) * R2D,
            north=north,
            east=east,
            hdot=hd,
            thrust=T,
            tail=act[0],
            flap=act[1],
            aileron=act[2],
            rudder=act[3],
            lef=act[4],
            power=act[5],
            bend_r=qb * C[6] - rel + ro,
            bend_l=qb * C[7] - rel - ro,
            twist_r=qb * C[8] + tw,
            twist_l=qb * C[9] + tw,
        )

    # ---- trim ----
    def trim(self, alt, mach, nz=1.0, gamma=0.0, mode="turn"):
        """Steady flight. nz = 1: wings level (body-axis nz then comes out as cos theta). nz > 1 with mode "turn": coordinated right-hand turn on a constant flight path
        angle gamma, all surfaces solved. mode "pullup", or nz < 1: wings level, flight path at gamma, the pitch rate that goes with nz (a quasi-steady point of a pull-up or push-over).
        If thrust cannot hold the speed, power stays at its limit and the steady speed change is given in vdot. Check .ok: tail or flaperon travel may run out."""
        atm = atmosphere(alt)
        V = mach * atm[1]
        qb = 0.5 * atm[0] * V * V
        ga = gamma * D2R
        turn = nz > 1.0001 and mode == "turn"
        sg = math.sin(ga)
        keep = {}

        def build(z, limited):
            if turn:
                al, be, ph, om, tail, ail, rud, last = z
            else:
                al, tail, om, last = z
                be = ph = ail = rud = 0.0
            a, b, f = al * D2R, be * D2R, ph * D2R
            ca, sa, cb, sb, cf, sf = math.cos(a), math.sin(a), math.cos(b), math.sin(b), math.cos(f), math.sin(f)
            A, B = ca * cb, sf * sb + cf * sa * cb
            th = math.atan2(A * B + sg * math.sqrt(max(A * A - sg * sg + B * B, 0.0)), A * A - sg * sg)
            om *= D2R
            rate = (-math.sin(th) * om, sf * math.cos(th) * om, cf * math.cos(th) * om) if turn else (0.0, om, 0.0)
            s = (V * A, V * sb, V * sa * cb, *rate, *_quat(f, th, 0.0), alt)
            thr = limited if limited is not None else last
            act = (tail, 0.0, ail, rud, _lef_cmd(al, qb, atm[2]), thr)
            return s, act, (last if limited is not None else 0.0), th

        def res(z, limited=None):
            z = [float(v) for v in z]
            s, act, vd, th = build(z, limited)
            o, f = self._rates(s, act, (0.0, 0.0, 0.0), atm, full=True)
            keep["last"] = s, act, vd, o, f
            n = -f[9] / self.ac.weight
            e = [(o[0] - vd * s[0] / V) / G, (o[2] - vd * s[2] / V) / G, o[4]]
            if turn:
                return np.array(e + [(o[1] - vd * s[1] / V) / G, o[3], o[5], n - nz, f[8] / self.ac.weight])
            return np.array(e + [z[2] * 0.01 if nz == 1 else n - nz])

        if turn:
            ph = math.degrees(math.acos(min(1 / nz, 1)))
            z0 = [min(3.0 + nz, 20.0), 0.0, ph, G * math.tan(ph * D2R) / V * R2D, -2.0, 0.0, 0.0, 50.0]
            lo = [-15.0, -8.0, 0.0, 0.0, -25.0, -21.5, -30.0, 0.0]
            hi = [40.0, 8.0, 89.9, 200.0, 25.0, 21.5, 30.0, 100.0]
        else:
            z0 = [3.0 * nz, -2.0, (nz - 1) * G / V * R2D, 30.0]
            lo = [-18.0, -25.0, -100.0, 0.0]
            hi = [40.0, 25.0, 100.0, 100.0]

        def solve(limited):
            best = None
            L, U = list(lo), list(hi)
            scale = [1.0] * (len(z0) - 1) + [10.0]
            if limited is not None:
                L[-1], U[-1] = -400.0, 400.0
            for a in (z0[0], 10.0, 20.0):
                g = list(z0)
                g[0] = a if nz >= 0 else -abs(a) / 2
                if limited is not None:
                    g[-1] = 0.0
                r = least_squares(
                    res,
                    g,
                    bounds=(L, U),
                    args=(limited,),
                    x_scale=scale,
                    xtol=1e-13,
                    ftol=1e-13,
                    gtol=1e-13,
                    max_nfev=40,
                )
                if best is None or r.cost < best.cost:
                    best = r
                if np.max(np.abs(r.fun)) < 1e-7:
                    break
            return best

        r = solve(None)
        limited = None
        if np.max(np.abs(r.fun)) > 1e-6:
            for lim in (100.0, 0.0) if r.x[-1] > 50 else (0.0, 100.0):
                q = solve(lim)
                if np.max(np.abs(q.fun)) < min(1e-6, np.max(np.abs(r.fun))):
                    r, limited = q, lim
                    break
            else:
                if np.max(np.abs(q.fun)) < np.max(np.abs(r.fun)):
                    r, limited = q, lim
        err = float(np.max(np.abs(res([float(v) for v in r.x], limited))))
        s, act, vd, o, f = keep["last"]
        act = tuple(map(float, act))
        over = max(abs(act[2]) - self.flap_limit(qb), 0.0)
        return Trim(
            np.array([*s, act[4], act[5]]),
            dict(tail=act[0], flap=0.0, aileron=act[2], rudder=act[3], throttle=act[5]),
            self._outputs(s, act, o, f),
            max(err, over),
            limited is None,
            vd,
        )

    # ---- linear model ----
    def linear(self, trim):
        """Rigid body about a trim; central differences. States V (ft/s) alpha theta q beta phi p r in deg and deg/s, V alpha beta being the aircraft's own motion through still air. Inputs:
        surface positions (deg), "throttle" = engine power reached (%), "wg" = vertical gust (ft/s, up +) felt by wing and tail at once, "lef" = leading-edge flap (deg), frozen
        otherwise: at low speed close it with lef = 1.38 alpha (0.136 s lag, plus the alpha lead) to match step(). Output alpha includes the gust."""
        x = trim.x
        alt = float(x[10])
        atm = atmosphere(alt)
        V0 = math.sqrt(float(x[0] ** 2 + x[1] ** 2 + x[2] ** 2))
        o = trim.outputs
        y0 = [V0, o["alpha"], o["theta"], o["q"], o["beta"], o["phi"], o["p"], o["r"]]
        u0 = [o["tail"], o["flap"], o["aileron"], o["rudder"], o["power"], 0.0, o["lef"]]

        def f(z):
            z = z.tolist()
            V, al, th, q, be, ph, p, r = z[:8]
            tail, flap, ail, rud, power, wg, lef = z[8:]
            a, b, t, h = al * D2R, be * D2R, th * D2R, ph * D2R
            cb = math.cos(b)
            s = (
                V * math.cos(a) * cb,
                V * math.sin(b),
                V * math.sin(a) * cb,
                p * D2R,
                q * D2R,
                r * D2R,
                *_quat(h, t, 0.0),
                alt,
            )
            act = (tail, flap, ail, rud, lef, power)
            d, F = self._rates(s, act, (0.0, 0.0, -wg), atm, full=True)
            u, v, w = s[:3]
            Vd = (u * d[0] + v * d[1] + w * d[2]) / V
            Q, R, P = s[4], s[5], s[3]
            xd = [
                Vd,
                (u * d[2] - w * d[0]) / (u * u + w * w) * R2D,
                (Q * math.cos(h) - R * math.sin(h)) * R2D,
                d[4] * R2D,
                (d[1] * V - v * Vd) / (V * math.sqrt(u * u + w * w)) * R2D,
                (P + math.tan(t) * (Q * math.sin(h) + R * math.cos(h))) * R2D,
                d[3] * R2D,
                d[5] * R2D,
            ]
            y = self._outputs(s, act, d, F)
            return np.array(xd + [y[k] for k in LIN_OUT])

        z0 = np.array(y0 + u0)
        h = [1.0] + [0.05] * 7 + [0.05] * 4 + [0.5, 0.5, 0.05]
        J = np.array([(f(z0 + e) - f(z0 - e)) / (2 * k) for k, e in zip(h, np.diag(h))]).T
        return dict(
            A=J[:8, :8],
            B=J[:8, 8:],
            C=J[8:, :8],
            D=J[8:, 8:],
            states=list(LON_LAT),
            inputs=list(LIN_IN),
            outputs=list(LIN_OUT),
        )

    # ---- simulation ----
    def reset(self, trim):
        x = [float(v) for v in trim.x]
        c = {k: float(v) for k, v in trim.cmd.items()}
        self.s = tuple(x[:11])
        self.t = self.north = self.east = 0.0
        self.act = [c["tail"], c["flap"], c["aileron"], c["rudder"], x[11], x[12]]
        self.fr, self.fl = c["flap"] + c["aileron"], c["flap"] - c["aileron"]
        self.lead = trim.outputs["alpha"]
        self.wgf = 0.0
        self.hist = deque([0.0] * 400, maxlen=400)
        self._k1 = self._rates(self.s, self.act, (0.0, 0.0, 0.0), atmosphere(self.s[10]))
        self.out = dict(trim.outputs)
        return self.out

    def step(self, cmd, gust=(0.0, 0.0, 0.0), dt=1 / 160):
        """One time step (midpoint rule; actuators, engine and gust filters exact for a command held over the step). Keep dt constant within a run and at or below 0.01 s."""
        s, o = self.s, self.out
        act0 = self.act
        V, qb, ps = o["V"], o["qbar"], o["qbar"] / (0.7 * o["mach"] ** 2)

        def move(x, c, lim, name):
            a = ACT[name]
            c = min(max(c, lim[0]), lim[1])
            d = (c - x) * (1 - math.exp(-dt / a["tau"]))
            m = a["rate"] * dt
            return x + min(max(d, -m), m)

        lm = self.flap_limit(qb)
        fl, a = float(cmd.get("flap", 0.0)), float(cmd["aileron"])
        F = ACT["flap"]["pos"]
        fl = min(max(fl, F[0]), F[1])
        self.fr = move(self.fr, fl + a, (-lm, lm), "aileron")
        self.fl = move(self.fl, fl - a, (-lm, lm), "aileron")
        al = o["alpha"]
        self.lead += (al - self.lead) * (1 - math.exp(-7.25 * dt))
        lef = move(act0[4], _lef_cmd(2 * al - self.lead, qb, ps), ACT["lef"]["pos"], "lef")
        tgt, k = _power_target(min(max(float(cmd["throttle"]), 0.0), 100.0), act0[5])
        act = [
            move(act0[0], float(cmd["tail"]), ACT["tail"]["pos"], "tail"),
            (self.fr + self.fl) / 2,
            (self.fr - self.fl) / 2,
            move(act0[3], float(cmd["rudder"]), ACT["rudder"]["pos"], "rudder"),
            lef,
            tgt + (act0[5] - tgt) * math.exp(-k * dt),
        ]
        ug, vg, wg = (float(g) for g in gust)
        old = self.wgf
        self.wgf += (wg - old) * (1 - math.exp(-dt * V / (0.644 * self.ac.c)))
        self.hist.append(self.wgf)
        x = min(self.ac.tail_arm / V / dt, 397.0)
        i = int(x)
        x -= i
        H = self.hist
        wt = H[-1 - i] * (1 - x) + H[-2 - i] * x
        dtail = (wt - self.wgf) / V * R2D if (wt or self.wgf) else 0.0
        atm = atmosphere(s[10])
        h = dt / 2
        k1 = self._k1
        mid = tuple([a + h * b for a, b in zip(s, k1)])
        ma = [(a + b) / 2 for a, b in zip(act0, act)]
        wf = (ug, vg, -(old + self.wgf) / 2)
        k2, f2 = self._rates(mid, ma, wf, atm, dtail, True)
        s = [a + dt * b for a, b in zip(s, k2)]
        n = 1 / math.sqrt(s[6] ** 2 + s[7] ** 2 + s[8] ** 2 + s[9] ** 2)
        s[6] *= n
        s[7] *= n
        s[8] *= n
        s[9] *= n
        s = tuple(s)
        c = f2[11]
        self.north += dt * (c[0] * mid[0] + c[3] * mid[1] + c[6] * mid[2])
        self.east += dt * (c[1] * mid[0] + c[4] * mid[1] + c[7] * mid[2])
        wind = (ug, vg, -self.wgf)
        atm = atmosphere(s[10])
        self._k1, f = self._rates(s, act, wind, atm, dtail, True)
        self.t += dt
        self.s, self.act = s, act
        c = f[11]
        al = f[1] + (wg - self.wgf) * c[8] / f[0] * R2D if wg != self.wgf else None
        self.out = self._outputs(s, act, self._k1, f, self.t, self.north, self.east, al)
        return self.out  # alpha as a vane reads it: the whole gust, no lag
