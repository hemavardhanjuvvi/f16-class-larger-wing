"""Python preview of the shape, drawn over NASA's three-view. Used to check the shape data before and after CAD."""

import re
import numpy as np
from scipy.interpolate import CubicSpline
from . import dimensions as d


def closed(P, n=160):
    """Smooth closed curve through points (columns are coordinates)."""
    P = np.vstack([P, P[:1]])
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    return CubicSpline(s, P, bc_type="periodic")(np.linspace(0, s[-1], n))


def body(code, y, vals, n=160):
    o = y["outer_shape"]
    m = max(int(k[1:3]) for k in vals if re.fullmatch(code + r"\d\d_w", k)) + 1
    ev = lambda e: d.evaluate([*((k, repr(v)) for k, v in vals.items()), ("_", e)])["_"]
    secs, xs = [], []
    for i in range(m):
        if code == "S":
            q = lambda k: vals[f"S{i:02d}_{k}"]
            e = vals["strake_edge_wl"]
            f = np.linspace(-1, 1, 41)
            b2 = 1 - f**2
            secs.append(
                np.r_[
                    np.c_[q("w") * f, e + q("e") + (q("t") - e - q("e")) * b2],
                    np.c_[q("w") * f[::-1], e - q("e") + (q("b") - e + q("e")) * b2],
                ]
            )
        else:
            secs.append(
                closed(np.array([(s * ev(a) if a else 0.0, ev(u)) for s, a, u in d.section_points(code, i, o)]), n)
            )
        xs.append(vals[f"{code}{i:02d}_z"])
    zz = np.linspace(xs[0], xs[-1], 260)
    return (
        zz,
        CubicSpline(xs, np.array(secs), axis=0)(zz)
        if len(xs) > 2
        else np.array([secs[0] + (secs[-1] - secs[0]) * (t - xs[0]) / (xs[-1] - xs[0]) for t in zz]),
        xs,
        secs,
    )
