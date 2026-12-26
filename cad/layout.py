"""Numbers for the full CAD: wing sections and zones, landing-gear motion, frames. Inches, CAD axes (x right, y up, z aft). No SolidWorks needed.

Run: python -m cad.layout      prints the landing-gear geometry and its clearances
"""

import json
import numpy as np
from functools import lru_cache
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from . import dimensions as d, variant

Y = variant.spec()
F = Y["full_cad"]
O = Y["outer_shape"]
VAL = d.evaluate(d.variables(Y))
K = Y["baseline"]["model_scale"]
Z0 = O["wl_reference_in"] * K
WING = json.loads((d.ROOT / "data/stage6_wing.json").read_text(encoding="utf8"))["l_roll"]


# ---- wing sections ----
@lru_cache
def _airfoil():
    """The same smooth curve SolidWorks draws through the section points: a cubic spline over the distance between points."""
    p = np.array(d.airfoil())
    t = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]
    c = CubicSpline(t, p)
    f = np.linspace(0, t[-1], 20001)
    q = c(f)
    i = int(q[:, 0].argmin())
    return q[: i + 1][::-1], q[i:]


def up(s):
    a = _airfoil()[0]
    return np.interp(s, a[:, 0], a[:, 1])


def lo(s):
    a = _airfoil()[1]
    return np.interp(s, a[:, 0], a[:, 1])


def chord(y):
    return VAL["wing_root_chord"] * (1 - (1 - VAL["wing_taper"]) * np.asarray(y) / VAL["wing_half_span"])


def le(y):
    return VAL["wing_root_le_z"] + np.asarray(y) * np.tan(np.radians(VAL["wing_le_sweep"]))


def at(s, v, y):
    return (
        float(le(y) + s * chord(y)),
        float(VAL["wing_wl"] + v * chord(y)),
    )  # (z, y) of a point given in chord fractions


def zones():
    """Span zones of the sized box: name -> (start, end) buttline; the thicknesses of skins, spars and ribs come with them."""
    from structures import verify as V

    b = V.sized_box(WING)
    L = b.lay
    yr = L.y_rib()
    j, r = float(b.ye[1]), max(float(y) for y in b.ye if y <= yr[0] + L.root_zone * (yr[-1] - yr[0]) + 0.1)
    ends = [("J", yr[0], j), ("R", j, r), ("0", r, yr[1])] + [(str(i), yr[i], yr[i + 1]) for i in range(1, len(yr) - 1)]
    return [(n, float(a), float(c)) for n, a, c in ends], L, {n: z["t"] for n, z in WING["zones"].items()}


# ---- landing gear ----
def unit(v):
    v = np.asarray(v, float)
    return v / np.linalg.norm(v)


def between(a, b):
    """Shortest turn from direction a to b: (axis, degrees)."""
    a, b = unit(a), unit(b)
    return unit(np.cross(a, b)), float(np.degrees(np.arccos(np.clip(a @ b, -1, 1))))


def turn(p, c, w, deg):
    a = np.radians(deg)
    v = np.asarray(p, float) - c
    return c + v * np.cos(a) + np.cross(w, v) * np.sin(a) + np.outer(v @ w, w).reshape(v.shape) * (1 - np.cos(a))


@lru_cache
def gear():
    """Wheel places and hinge lines, right side."""
    g = F["gear"]
    rad = g["main_tyre"][0] / 2
    x, y, z, tilt, yaw = g["main_stowed"]
    t, q = np.radians([tilt, yaw])
    down = np.array([g["track"] / 2, g["ground_y"] + rad * (1 - g["squash"]), g["main_z"]])
    stowed = np.array([x, y, z])
    px, py = g["main_pivot"]
    o = g["leg_offset"]
    flat = unit([-np.sin(t), np.cos(t) * np.cos(q), np.sin(q)])
    e0, e1 = down - [o, 0, 0], stowed + o * flat  # leg ends: inboard of the wheel, above it when stowed
    f = lambda pz: np.linalg.norm(e0 - [px, py, pz]) - np.linalg.norm(e1 - [px, py, pz])
    mp = np.array([px, py, brentq(f, z, 440)])
    w, ang = between(e0 - mp, e1 - mp)  # the leg swings about w
    w2, ang2 = between(
        turn(np.array([-1.0, 0, 0]), np.zeros(3), w, ang), flat
    )  # then the wheel tilts on the end of the leg
    rn = g["nose_tyre"][0] / 2
    zn = g["main_z"] - g["wheel_base"]
    axle = np.array([0, g["ground_y"] + rn * (1 - g["squash"]), zn])
    piv = np.array([0, *g["nose_pivot"]])
    L = float(np.linalg.norm(axle - piv))
    return dict(
        main_down=down,
        main_stowed=stowed,
        main_end=e0,
        main_end_stowed=e1,
        main_pivot=mp,
        main_axis=w,
        main_turn=ang,
        main_leg=float(np.linalg.norm(e0 - mp)),
        wheel_axis=w2,
        wheel_turn=ang2,
        nose_down=axle,
        nose_pivot=piv,
        nose_leg=L,
        nose_stowed=piv + [0, 1.05, (L**2 - 1.05**2) ** 0.5],
        nose_turn=float(np.degrees(np.arctan2(axle[1] - piv[1], piv[2] - axle[2]))),
    )


# ---- body sections ----
@lru_cache
def _rows(code):
    b = {v: k for k, v in d.BODIES.items()}.get(code)
    rows = O[b]["sections"] if b else O["strake_shelf"]["sections"] if code == "S" else d.internal(O)[code]
    c = CubicSpline(
        [r[0] * K + d.SHIFT for r in rows],
        np.array(rows)[:, 1:] * K,
        bc_type="natural" if len(rows) > 2 else "not-a-knot",
    )
    return lambda z: np.moveaxis(c(z), -1, 0)


def spline(code):
    return _rows(code)


def edge(code, z, x, inset=0.0):
    """Height of the top and bottom of a body at station z and distance x from the middle (nan outside)."""
    r = _rows(code)(z)
    if code == "S":
        w, t, b, e = r
        m = O["strake_shelf"]["edge_z"] * K
        f = np.abs(x) / w
        g = np.where(f <= 1, 1 - f * f, np.nan)
        return Z0 + m + e + (t - m - e) * g - inset, Z0 + m - e + (b - m + e) * g + inset
    w, t, b, s = r
    nu, nl = d.exponents(code, O)
    f = np.abs(x) / (w - inset)
    q = lambda n: np.where(f <= 1, np.maximum(1 - np.minimum(f, 1) ** n, 0) ** (1 / n), np.nan)
    return Z0 + s + (t - inset - s) * q(nu), Z0 + s - (s - b - inset) * q(nl)


def tyre(kind, n=24):
    """Points on the outside of a tyre, wheel axle along x, centre at 0. The shoulders are rounded."""
    D, W, rim = F["gear"][kind]
    a = np.linspace(0, 2 * np.pi, 2 * n, endpoint=False)
    s = np.linspace(-1, 1, n)
    r = rim / 2 + (D - rim) / 2 * (1 - np.abs(s) ** 3.5) ** (1 / 3.5)
    return np.array([[W / 2 * q, h * np.cos(b), h * np.sin(b)] for q, h in zip(s, r) for b in a])


def clearances():
    g = gear()
    out = {}
    c, w, ang = g["main_pivot"], g["main_axis"], g["main_turn"]
    for name, kind, move in (
        (
            "main",
            "main_tyre",
            lambda p: turn(turn(p + g["main_down"], c, w, ang), g["main_end_stowed"], g["wheel_axis"], g["wheel_turn"]),
        ),
        ("nose", "nose_tyre", None),
    ):
        P = tyre(kind)
        Q = (
            move(P) if move else np.c_[P[:, 2], P[:, 0], P[:, 1]] + g["nose_stowed"]
        )  # the nose wheel turns 90 deg to lie flat
        low = np.fmin(edge("M", Q[:, 2], Q[:, 0])[1], edge("N", Q[:, 2], Q[:, 0])[1] if Q[:, 2].max() < 285 else np.inf)
        duct = edge("Q", Q[:, 2], Q[:, 0], -0.1)
        out[name] = dict(
            to_belly=float(np.nanmin(Q[:, 1] - low)),
            to_duct=float(np.nanmin(np.where(Q[:, 1] < duct[1] + 9, duct[1] - Q[:, 1], np.nan))),
            z=(float(Q[:, 2].min()), float(Q[:, 2].max())),
            x=(float(Q[:, 0].min()), float(Q[:, 0].max())),
            outside=int(np.isnan(low).sum()),
        )
    return out


if __name__ == "__main__":
    g = gear()
    print({k: (np.round(v, 1).tolist() if isinstance(v, np.ndarray) else v) for k, v in g.items()})
    print(clearances())
    print(zones()[0])
