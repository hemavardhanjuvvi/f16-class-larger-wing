"""Limit air loads on the right wing, from the stage 4 surface pressures.

Run: python -m structures.loads       Prints the cases and writes data/stage5_loads.json.

Load factors: +9 g with full internal fuel is the U.S. Air Force's public F-16 figure; -3 g and the 1.5 ultimate factor are the usual
military fighter criteria. Everything here is LIMIT load and air load only: no inertia relief, no 1.5.
Trim: air load normal to the body = nz x weight, and zero pitching moment about the centre of gravity (35% of the baseline mean chord, same
station for both aircraft). CFD has the tail at zero deflection, so a tail increment is added at the quarter chord (half chord above
Mach 1) of the exposed tail's mean chord. Thrust, leading-edge flaps and wing bending are left out; inlet and nozzle forces are not in the CFD.
Neutral point: CFD puts it 0.94 ft too far aft at low speed, so its tail pushes down more (or lifts less) and its wing carries more than with
NASA's value. Wing loads therefore use the CFD moments as they are; tail_nasa_lb is the tail load with NASA's neutral point (Mach 0.9 and below).
Rolls: full allowed flaperon with no roll rate yet, the worst moment for the wing. Allowed = 21.5 deg up to q = 600 psf, then constant hinge
moment (assumed). At Mach 0.9 at sea level that is 10.8 deg, about 250 deg/s once rolling by NASA's low-speed data; the F-16's command limit is 308 (TP-1538).
Speed limit: 800 knots equivalent, q = 2,167 psf (assumed, close to the F-16's public Mach 1.2 at sea level).
Angles: up to 2 deg above the CFD range and, for -3 g, up to 3.3 deg below it, by extending the nearest straight line. Slower 9 g turns (332 to 451 knots
on the larger wing) need 10 to 25 deg, which the CFD does not cover.
Axes: CFD feet, x aft, y right, z up.
"""

import json
from dataclasses import asdict, dataclass
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq
from cad import dimensions as d
from f16sim.atmosphere import atmosphere
from f16sim.models import Controls, Tp1538Aero
from wings import weight
from wings.geometry import SPEC, trapezoid

PF = dict(baseline=trapezoid(), larger=trapezoid("larger", SPEC["larger_wing"]["area_factor"]))
XS = d.SHIFT / 12
K = SPEC["baseline"]["model_scale"] / 12
WL = SPEC["outer_shape"]["wl_reference_in"]
XCG, ZCG, ZWING = PF["baseline"].xref + XS, WL * K, (WL + SPEC["outer_shape"]["wing_placement"]["z"]) * K
ANGLES = {0.3: (0, 5, 10), 0.6: (0, 4, 8), 0.9: (0, 4, 8), 1.4: (0, 4, 8), 1.6: (0, 4, 8)}
NZ, NZ_NEG, ROLL_SHARE, GUST, AXIS = 9.0, -3.0, 0.8, 30.0, 0.40
KEAS, RHO0 = 800.0, atmosphere(0)[0]
QMAX = RHO0 * (KEAS / 0.592484) ** 2 / 2
HINGE, FLAP_SPAN = 0.79, 0.72
FLAP_ROOT = 3.6  # flaperon: hinge at 79% chord, from just outside the rear shelf to 72% of the exposed semispan
FLAP_MAX, FLAP_Q = 21.5, 600.0  # full deflection up to q = 600 psf, then constant hinge moment (assumed)


@dataclass
class Case:
    name: str
    aircraft: str
    nz: float
    mach: float
    alt_ft: float
    q_psf: float
    weight_lb: float
    wing_fuel_lb: float  # per side
    alpha_deg: float
    tail_lb: float  # whole horizontal tail, both sides, up +
    roll: bool = False
    note: str = ""
    flaperon_deg: float = 0.0  # right wing, trailing edge down +; the left wing has the opposite
    tail_nasa_lb: float = float("nan")


# ---- geometry and pressures ----
def ordinates(name):
    """Edges as functions of y (CFD ft), plus the flaperon and the ends of the exposed wing."""
    p = PF[name]
    le, te = (lambda y: p.wing[2](y) + XS), (lambda y: p.wing[3](y) + XS)
    tip = p.span / 2
    return dict(
        le=le,
        te=te,
        axis=lambda y: le(y) + AXIS * (te(y) - le(y)),
        root_y=p.root_y,
        tip_y=tip,
        z=ZWING,
        hinge=HINGE,
        flap_y=(FLAP_ROOT, p.root_y + FLAP_SPAN * (tip - p.root_y)),
    )


@lru_cache
def skin(name):
    """Facets of the outer skin: point order, triangles, centres, half cross product (area, into the body), and which are wing or tail."""
    b = (d.ROOT / f"runs/mesh/{name}_medium.su2").read_bytes()
    i = b.index(b"MARKER_ELEMS", b.index(b"MARKER_TAG= airframe"))
    j = b.index(b"\n", i)
    T = np.array(b[j : b.index(b"MARKER_TAG", j)].split(), int).reshape(-1, 4)[:, 1:]
    del b
    A = _table(name, 0.3, 0, (0, 1, 2, 3))
    ids, P = A[:, 0].astype(int), A[:, 1:]
    at = np.full(ids.max() + 1, -1)
    at[ids] = np.arange(len(ids))
    T = at[T]
    X = P[T].mean(1)
    n = np.cross(P[T[:, 1]] - P[T[:, 0]], P[T[:, 2]] - P[T[:, 0]]) / 2
    o = ordinates(name)
    x, y, z = X.T
    wing = (y > 2.6) & (x > o["le"](y) - 0.05) & (x < o["te"](y) + 0.05)
    y0, y1, hle, hte = PF[name].parts[3]
    tail = (y > y0) & (x > hle(y) + XS - 0.1) & (z < ZWING + 0.3) & ~wing
    return T, X, n, wing, tail


def _table(name, mach, alpha, columns):
    return np.loadtxt(
        d.ROOT / f"runs/{name}_medium/M{mach:g}_a{alpha:g}/surface.csv", delimiter=",", skiprows=1, usecols=columns
    )


@lru_cache(maxsize=None)
def _cp(name, mach, alpha):
    """Mean pressure coefficient of every facet at one CFD point."""
    T = skin(name)[0]
    r, mx, my, mz, E = _table(name, mach, alpha, (4, 5, 6, 7, 8)).T
    return ((0.4 * (E - 0.5 * (mx**2 + my**2 + mz**2) / r) / 101325 - 1) / (0.7 * mach**2))[T].mean(1)


def blend(f, name, mach, alpha):
    """f(name, mach, angle) in straight lines between the CFD angles, and in Mach between 0.6 and 0.9. Outside the angles the nearest line is extended."""
    if 0.6 < mach < 0.9:
        return blend(f, name, 0.6, alpha) * (0.9 - mach) / 0.3 + blend(f, name, 0.9, alpha) * (mach - 0.6) / 0.3
    a = ANGLES[mach]
    i = 0 if alpha < a[1] else 1
    w = (alpha - a[i]) / (a[i + 1] - a[i])
    return (1 - w) * f(name, mach, a[i]) + w * f(name, mach, a[i + 1])


def cp(name, mach, alpha):
    return blend(_cp, name, mach, alpha)


# ---- balance ----
@lru_cache(maxsize=None)
def _sums(name, mach, alpha):
    _, X, n, _, tail = skin(name)
    F = _cp(name, mach, alpha)[:, None] * n
    return 2 * np.array(
        [F[:, 2].sum(), ((X[:, 2] - ZCG) * F[:, 0] - (X[:, 0] - XCG) * F[:, 2]).sum(), F[tail, 2].sum()]
    )


def body(name, mach, alpha):
    """Whole aircraft per unit q, tail at zero: normal force (ft2), nose-up moment about the centre of gravity (ft3), and the tail's own normal force (ft2)."""
    return blend(_sums, name, mach, alpha)


def tail_arm(name, mach):
    """Distance from the centre of gravity back to the point where the tail increment acts."""
    y0, y1, le, te = PF[name].parts[3]
    y = np.linspace(y0, y1, 200)
    c = te(y) - le(y)
    return float(np.trapezoid((le(y) + (0.25 if mach < 1 else 0.5) * c) * c, y) / np.trapezoid(c, y)) + XS - XCG


def extra_np(mach):
    """How far aft, in feet, CFD puts the low-speed neutral point compared with NASA's tunnel."""
    c = json.loads((d.ROOT / "data/stage4_results.json").read_text())["checks"]["low_speed_neutral_point"]
    return (c[0] - c[1]) / 100 * PF["baseline"].cref if mach < 1 else 0.0


def trimmed(name, mach, alpha, shift=0.0):
    """Trimmed normal force / q, and the tail increment / q that balances the moment. shift moves the lift due to angle forward, ft."""
    N, M, _ = body(name, mach, alpha)
    t = (M + (shift * (N - body(name, mach, 0)[0]) if shift else 0)) / tail_arm(name, mach)
    return N + t, t


def find_alpha(name, mach, area, shift=0.0):
    return brentq(lambda a: trimmed(name, mach, a, shift)[0] - area, -12, 14, xtol=1e-7)


def altitude(mach, q):
    return brentq(lambda h: 0.7 * atmosphere(h)[2] * mach**2 - q, -6000, 80000)


def weights(name):
    """(label, weight, wing fuel per side): full internal fuel, and wing tanks empty with the fuselage full."""
    e, f = weight.build()[name]
    w = SPEC["wing_study"]["wing_fuel_baseline_lb"] * (PF[name].sref / 300) ** 1.5
    g = float(e + SPEC["wing_study"]["operating_items_lb"] + f)
    return ("full fuel", g, w / 2), ("wing tanks empty", g - w, 0.0)


# name, nz, Mach, altitude (None: from q), angle of attack or q if set, flaperon sign
PLAN = [
    ("Pull-up M0.9 sea level", NZ, 0.9, 0, None, 0),
    ("Pull-up M0.9 8 deg", NZ, 0.9, None, 8.0, 0),
    ("Corner M0.9 10 deg", NZ, 0.9, None, 10.0, 0),
    ("Pull-up M1.4 800 kt", NZ, 1.4, None, None, 0),
    ("Pull-up M1.4 8 deg", NZ, 1.4, None, 8.0, 0),
    ("Pull-up M1.6 800 kt", NZ, 1.6, None, None, 0),
    ("Push-over M0.9 sea level", NZ_NEG, 0.9, 0, None, 0),
    ("Push-over M1.4 800 kt", NZ_NEG, 1.4, None, None, 0),
    ("Roll, flaperon down M0.9", ROLL_SHARE * NZ, 0.9, 0, None, 1),
    ("Roll, flaperon up M0.9", ROLL_SHARE * NZ, 0.9, 0, None, -1),
    ("Roll, flaperon down M1.4", ROLL_SHARE * NZ, 1.4, None, None, 1),
]


@lru_cache
def _cases(name):
    out = []
    for fuel, W, wf in weights(name):
        for label, nz, m, alt, a, flap in PLAN:
            if a is None:
                q = QMAX if alt is None else 0.7 * atmosphere(alt)[2] * m**2
                a = find_alpha(name, m, nz * W / q)
            else:
                q = nz * W / trimmed(name, m, a)[0]
            t = trimmed(name, m, a)[1]
            tail = lambda a, t: float(q * (body(name, m, a)[2] + t))
            s = extra_np(m)
            a2 = find_alpha(name, m, nz * W / q, s)
            out_of = a < 0 or a > ANGLES[m][-1]
            note = (
                f"pressures extended {-a if a < 0 else a - ANGLES[m][-1]:.1f} deg beyond the CFD angles"
                if out_of
                else ""
            )
            if flap:
                note = "; ".join(filter(None, [note, "largest deflection before the aircraft starts to roll"]))
            out.append(
                Case(
                    f"{label}, {fuel}",
                    name,
                    nz,
                    m,
                    float(altitude(m, q) if alt is None else alt),
                    float(q),
                    W,
                    wf,
                    float(a),
                    tail(a, t),
                    bool(flap),
                    note,
                    flap * flap_limit(q),
                    tail(a2, trimmed(name, m, a2, s)[1]),
                )
            )
        out.append(gust(name, W, wf, fuel))
    return tuple(out)


def cases(name):
    return list(_cases(name))


def gust(name, W, wf, fuel="", mach=0.8, alt=1000.0, up=GUST):
    """Sharp-edged gust from level flight: the angle jumps, the tail setting and speed do not, and the aircraft is free to pitch (no moment balance)."""
    V = mach * atmosphere(alt)[1]
    q = 0.7 * atmosphere(alt)[2] * mach**2
    a0 = find_alpha(name, mach, W / q)
    t = trimmed(name, mach, a0)[1]
    a = a0 + np.degrees(np.arctan(up / V))
    N, _, own = body(name, mach, a)
    return Case(
        f"Gust {up:.0f} ft/s M0.8, {fuel}",
        name,
        float(q * (N + t) / W),
        mach,
        alt,
        float(q),
        W,
        wf,
        float(a),
        float(q * (own + t)),
        False,
        f"level flight at {a0:.2f} deg plus the gust; moment not balanced",
    )


# ---- flaperon ----
def flap_limit(q):
    return FLAP_MAX * min(1.0, FLAP_Q / q)


def roll_coefficient(name, mach, alpha, q, deflection):
    """Rolling-moment coefficient (own area and span), right wing up +. NASA TP-1538 at low speed, all of it put on the wing, times the CFD lift-slope
    ratio, and above Mach 1 times the drop in flap effectiveness in linear theory (a flap no longer loads the wing ahead of its hinge)."""
    ps = q / (0.7 * mach**2)
    c = -float(_aero().coefficients(1000.0, alpha, 0, 0, 0, 0, Controls(aileron=1.0), qbar=q, ps=ps)[3]) * deflection

    def share(n):
        o = ordinates(n)
        y = np.linspace(*o["flap_y"], 100)
        return np.trapezoid((o["te"](y) - o["le"](y)) * y, y) / PF[n].sref / PF[n].span

    slope = lambda m: float(body("baseline", m, ANGLES[m][1])[0] - body("baseline", m, 0)[0]) / ANGLES[m][1]
    h = np.arccos(1 - 2 * HINGE)
    drop = (1 - HINGE) / (1 - (h - np.sin(h)) / np.pi) if mach > 1 else 1.0
    return c * share(name) / share("baseline") * slope(mach) / slope(0.3) * drop


@lru_cache
def _aero():
    return Tp1538Aero()


def flap_shape(s, mach):
    """Pressure jump along the chord for a flap: thin-aerofoil theory below Mach 1 (its endless leading-edge peak capped at 0.5% chord), uniform behind the hinge above."""
    if mach > 1:
        return (s > HINGE).astype(float)
    t, h = np.arccos(1 - 2 * np.clip(s, 0.005, 0.995)), np.arccos(1 - 2 * HINGE)
    return (np.pi - h) / np.tan(t / 2) + np.log(
        np.abs(np.sin((t + h) / 2)) / np.maximum(np.abs(np.sin((t - h) / 2)), 0.01)
    )


def flap_cp(c):
    """Extra pressure coefficient per facet of the right wing: half the jump on each surface, scaled to NASA's rolling moment for both wings."""
    _, X, n, wing, _ = skin(c.aircraft)
    o = ordinates(c.aircraft)
    x, y, _ = X.T
    on = wing & (y > o["flap_y"][0]) & (y < o["flap_y"][1])
    f = np.zeros(len(X))
    f[on] = flap_shape((x[on] - o["le"](y[on])) / (o["te"](y[on]) - o["le"](y[on])), c.mach) * np.sign(n[on, 2])
    p = PF[c.aircraft]
    return (
        f
        * roll_coefficient(c.aircraft, c.mach, c.alpha_deg, c.q_psf, c.flaperon_deg)
        * p.sref
        * p.span
        / (2 * (f * n[:, 2] * y).sum())
    )


# ---- what the structure sees ----
def facets(case, ymin_ft):
    """Facet centres (ft) and limit air force (lb) on the right wing outboard of ymin_ft, inside the wing's own outline (carried in to the body side)."""
    if ymin_ft < 2.6:
        raise ValueError("inboard of 2.6 ft the facets belong to the fuselage")
    _, X, n, wing, _ = skin(case.aircraft)
    on = wing & (X[:, 1] > ymin_ft)
    p = cp(case.aircraft, case.mach, case.alpha_deg) + (flap_cp(case) if case.flaperon_deg else 0)
    return X[on], case.q_psf * p[on, None] * n[on]


def shear_moment_torsion(case, y_ft):
    """V up; M bending at buttline y about a fore-and-aft axis, tip up +; T about the swept 40% chord line itself, nose up +. Air load only."""
    y = np.atleast_1d(np.asarray(y_ft, float))
    X, F = facets(case, float(y.min()))
    x40 = ordinates(case.aircraft)["axis"]
    e = np.array([x40(1.0) - x40(0.0), 1.0, 0.0])
    e /= np.linalg.norm(e)
    o = np.argsort(X[:, 1])
    k = np.searchsorted(X[o, 1], y, side="right")
    outboard = lambda A: np.vstack([np.cumsum(A[o][::-1], 0)[::-1], np.zeros(3)])[
        k
    ]  # sums over everything beyond each buttline
    R = outboard(F)
    m = outboard(np.cross(X, F)) - np.cross(np.c_[x40(y), y, np.full(len(y), ZWING)], R)
    return R[:, 2], m[:, 0], m @ e


def vn(name="larger"):
    """V-n diagram at sea level, full internal fuel. Maximum lift: NASA's F-16 at 25 deg (tail balancing), and at -20 to 0 deg for negative lift, times the
    CFD lift-slope ratio of the wings; low-speed values at every speed."""
    W = weights(name)[0][1]
    S = PF[name].sref
    A = _aero()
    C = lambda a, h: A.coefficients(400.0, float(a), 0, 0, 0, 0, Controls(tail=h))
    cn = lambda a: -float(C(a, brentq(lambda h: C(a, h)[4], -25, 25))[2])
    slope = lambda n: (body(n, 0.3, 5)[0] - body(n, 0.3, 0)[0]) / PF[n].sref
    r = slope(name) / slope("baseline")
    top, low = cn(25) * r, min(cn(a) for a in range(-20, 1, 5)) * r
    v = np.linspace(0, KEAS, 81)
    q = RHO0 * (v / 0.592484) ** 2 / 2
    mach = v / 0.592484 / atmosphere(0)[1]
    ms = sorted(ANGLES)
    cla = np.interp(
        mach, ms, [(body(name, m, ANGLES[m][1])[0] - body(name, m, 0)[0]) / np.radians(ANGLES[m][1]) for m in ms]
    )
    dn = np.divide(q * cla * GUST, W * v / 0.592484, out=np.zeros_like(v), where=v > 0)
    keas = lambda n, c: float(np.sqrt(2 * n * W / S / c / RHO0) * 0.592484)
    return dict(
        aircraft=name,
        weight_lb=W,
        altitude_ft=0,
        cn_max=top,
        cn_min=low,
        speed_keas=v,
        n_max=np.minimum(q * S * top / W, NZ),
        n_min=np.maximum(q * S * low / W, NZ_NEG),
        gust_up=1 + dn,
        gust_down=1 - dn,
        corner_keas=keas(NZ, top),
        negative_corner_keas=keas(NZ_NEG, low),
        limit_keas=KEAS,
        points=[
            dict(name=c.name, keas=float(np.sqrt(2 * c.q_psf / RHO0) * 0.592484), nz=c.nz)
            for c in cases(name)
            if c.weight_lb == W
        ],
    )


def main(root=3.0):
    out = dict(
        units="lb, ft, ft-lb; limit air load on the right wing; T about the swept 40% chord line, nose up +",
        centre_of_gravity_x_ft=XCG,
        root_buttline_ft=root,
        cases={},
        curves={},
        governing={},
    )
    clean = lambda v: v.tolist() if isinstance(v, np.ndarray) else v
    for n in PF:
        y = np.linspace(root, PF[n].span / 2 - 0.05, 41)
        R = {c.name: shear_moment_torsion(c, y) for c in cases(n)}
        out["cases"][n] = [
            asdict(c)
            | dict(
                tail_nasa_lb=None if np.isnan(c.tail_nasa_lb) else c.tail_nasa_lb,
                V=float(R[c.name][0][0]),
                M=float(R[c.name][1][0]),
                T=float(R[c.name][2][0]),
            )
            for c in cases(n)
        ]
        out["curves"][n] = dict(y_ft=y.tolist(), **{k: dict(zip("VMT", (v.tolist() for v in r))) for k, r in R.items()})
        pick = lambda i, f: f(R, key=lambda k: R[k][i][0])
        out["governing"][n] = dict(
            bending_up=pick(1, max),
            bending_down=pick(1, min),
            torsion_nose_up=pick(2, max),
            torsion_nose_down=pick(2, min),
        )
    out["vn"] = {k: clean(v) for k, v in vn().items()}
    (d.ROOT / "data/stage5_loads.json").write_text(json.dumps(out, indent=1), encoding="utf8")
    return out


if __name__ == "__main__":
    r = main()
    for n, cs in r["cases"].items():
        print(
            f"\n{n}\n{'case':44s}{'nz':>6}{'W lb':>8}{'alpha':>7}{'q psf':>7}{'alt ft':>8}{'V lb':>9}{'M ft-lb':>10}{'T ft-lb':>9}{'tail lb':>9}{'NASA np':>9}"
        )
        for c in cs:
            print(
                f"{c['name']:44s}{c['nz']:6.2f}{c['weight_lb']:8.0f}{c['alpha_deg']:7.2f}{c['q_psf']:7.0f}{c['alt_ft']:8.0f}{c['V']:9.0f}{c['M']:10.0f}{c['T']:9.0f}{c['tail_lb']:9.0f}{c['tail_nasa_lb'] or float('nan'):9.0f}"
            )
        print(r["governing"][n])
