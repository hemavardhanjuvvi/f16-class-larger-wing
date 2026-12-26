"""Zero-lift drag: turbulent flat-plate friction plus supersonic wave drag by the area rule. Areas are full scale, ft2.

Wave drag cuts the CAD body and the thin wings with Mach planes at many roll angles and applies von Karman's slender-body
formula to each equivalent area curve. The curves are fitted with a limited number of sine terms, so it is a smoothed estimate.
"""

from functools import lru_cache
import numpy as np
from f16sim.atmosphere import atmosphere
from .geometry import ROOT, SPEC, trapezoid, tan

B = SPEC["baseline"]
K = B["model_scale"] / 12
WET = {k: v * B["model_scale"] ** 2 for k, v in B["wetted_area_model_scale_ft2"].items()}
LEN = {
    "fuselage": 47.52,
    "htail": B["htail_model_scale"]["mac_in"] * K,
    "vtail": B["vtail_model_scale"]["mac_in"] * K,
    "ventral": B["ventral_model_scale"]["mac_in"] * K,
}
TERMS, ANGLES = (
    8,
    8,
)  # 8 terms: the setting whose leftover drag is the same for the F-16C and Falcon 21 (see calibrate.py)


def cf(re, mach=0.0):
    """Turbulent flat plate, Prandtl-Schlichting, with the usual compressibility factor."""
    return 0.455 / np.log10(re) ** 2.58 / (1 + 0.144 * mach**2) ** 0.65


def re_per_ft(alt, mach):
    rho, a, _, T = atmosphere(alt)
    return rho * mach * a / (2.2697e-8 * T**1.5 / (T + 198.72))


def exposed_wing(pf):
    y0, y1, le, te, t = pf.wing
    y = np.linspace(y0, y1, 400)
    return y, le(y), np.maximum(te(y) - le(y), 0), t(y)


def wetted(pf):
    """Wetted area and reference length by component. The body keeps NASA's measured area; only what changes is recomputed."""
    y, _, c, t = exposed_wing(pf)
    area = 2 * np.trapezoid(c, y)
    out = {"wing": (2.02 * area, np.trapezoid(c * c, y) / np.trapezoid(c, y))}
    if pf.name in ("baseline", "larger"):
        body = WET["fuselage"]
        out["wing"] = (WET["wing"] * area / _base_exposed(), out["wing"][1])
    elif pf.name == "falcon21":
        body = 3.814 * 225
        out["wing"] = (3.360 * 225, pf.cref)
    else:  # wider wing root blend, plus the fuselage plugs
        plan = sum((b - a) * sum((q[2] + q[3] - q[0] - q[1]) / 2 for q in ch) for a, b, ch in pf.strips()) * 2 - area
        base = trapezoid()
        bp = (
            sum((b - a) * sum((q[2] + q[3] - q[0] - q[1]) / 2 for q in ch) for a, b, ch in base.strips()) * 2
            - _base_exposed()
            - _tail_plan()
        )
        girth = 20.0
        body = WET["fuselage"] + pf.body_stretch * girth + 2.02 * (plan - bp - pf.body_stretch * 2 * 3.44)
    out["fuselage"] = (body, LEN["fuselage"] + pf.body_stretch)
    out["vtail"] = (WET["vtail"], LEN["vtail"])
    if pf.htail:
        out["htail"] = (WET["htail"], LEN["htail"])
        out["ventral"] = (WET["ventral"], LEN["ventral"])
    return out


@lru_cache
def _base_exposed():
    y, _, c, _ = exposed_wing(trapezoid())
    return 2 * np.trapezoid(c, y)


def _tail_plan():
    return B["htail_model_scale"]["area_both_ft2"] * B["model_scale"] ** 2 * np.cos(np.radians(10))


def friction(pf, re_ft, mach, form=True):
    """Friction drag area D/q, ft2. The form factor is subsonic only: above Mach 1 the pressure drag is counted as wave drag."""
    ff = {"fuselage": 1.10, "wing": 1.08, "htail": 1.10, "vtail": 1.08, "ventral": 1.08}
    return sum(a * cf(re_ft * l, mach) * (ff[k] if form else 1) for k, (a, l) in wetted(pf).items())


# --- wave drag ---
@lru_cache
def _mesh():
    m = np.load(ROOT / "cad/mesh.npz")
    P = m["P"] / 12
    T = P[m["F"]]
    n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])[:, 2] / 2
    size = np.linalg.norm(np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]), axis=1) / 2
    z = T[:, :, 2].mean(1)
    flat = abs(n) > 0.98 * size
    inlet = flat & (n < 0) & (abs(z - 30) < 0.3)
    base = flat & (n > 0) & (abs(z - 532 / 12) < 0.3)  # flow-through duct: leave these faces out
    keep = ~(inlet | base)
    return T[keep], n[keep], T[:, :, 2].min()


def body_areas(xi, beta, th, stretch):
    """Area cut by the Mach planes x = xi + beta (y cos + z sin), from the CAD surface. Exact for a triangulated surface."""
    T, n, _ = _mesh()
    x = T[:, :, 2] + stretch * np.clip((T[:, :, 2] - 24) / 6, 0, 1)
    s = np.sort(x - beta * (T[:, :, 0] * np.cos(th) + (T[:, :, 1] - 8.25) * np.sin(th)), axis=1)
    a, b, c = s.T
    q = np.asarray(xi)[:, None]
    ab, bc, ac = np.maximum(b - a, 1e-9), np.maximum(c - b, 1e-9), np.maximum(c - a, 1e-9)
    f = np.where(
        q <= a, 0, np.where(q >= c, 1, np.where(q < b, (q - a) ** 2 / (ab * ac), 1 - (c - q) ** 2 / (bc * ac)))
    )
    return -(f * n).sum(1)


def thickness(u):
    """Thickness/chord shape of the NACA 64A series, scaled to 1 at its maximum (fit good to 2%)."""
    u = np.clip(u, 0, 1)
    return np.interp(
        u,
        [0, 0.0125, 0.025, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1],
        [0, 0.242, 0.336, 0.469, 0.647, 0.868, 0.974, 0.999, 0.926, 0.789, 0.608, 0.408, 0.205, 0.004],
    )


def panel_areas(xi, beta, th, y, le, c, t, z=lambda y: 0 * y):
    """The same cut through a pair of thin surfaces: integral of local thickness along the cut."""
    out = np.zeros(len(xi))
    for side in (1, -1):
        x = np.asarray(xi)[:, None] + beta * (side * y * np.cos(th) + z(y) * np.sin(th))
        cc = np.maximum(c, 1e-6)
        out += np.trapezoid(thickness((x - le) / cc) * t * c * ((x > le) & (x < le + c)), y, axis=1)
    return out


def _tail():
    _h, o = B["htail_model_scale"], SPEC["outer_shape"]["htail_placement"]
    root, _te = o["root_bl"] * K, o["te_fs"] * K
    p = trapezoid().parts[-1]
    y = np.linspace(root, p[1], 120)
    return y, p[2](y), p[3](y) - p[2](y), 0.0475 + 0 * y, lambda q: -(q - root) * tan(10)


@lru_cache(maxsize=None)
def _body_cuts(mach, stretch, angles):
    """Per roll angle: angle, start and end of the body, cosine-spaced cut positions, areas. Independent of the wing, so kept."""
    beta, phi, out = np.sqrt(mach**2 - 1), np.linspace(0, np.pi, 101)[1:-1], []
    for th in np.linspace(-np.pi / 2, np.pi / 2, angles + 1)[:-1] + np.pi / 2 / angles:
        probe = np.linspace(-15, 75, 181)
        S = body_areas(probe, beta, th, stretch)
        lo, hi = probe[np.nonzero(abs(S) > 1e-3)[0][0] - 1], probe[np.nonzero(abs(S - S[-1]) > 1e-3)[0][-1] + 1]
        x = lo + (hi - lo) * (1 - np.cos(phi)) / 2
        out.append((th, lo, hi, x, body_areas(x, beta, th, stretch)))
    return beta, phi, out


def fit_drag(phi, area, length, terms):
    """von Karman: S'(x) = sum a_n sin(n phi) gives D/q = pi/4 sum n a_n^2. The a_n come from a least-squares fit to S."""
    n = np.arange(2, terms + 1)[:, None]
    F = np.vstack(
        [
            length / 4 * (phi - np.sin(2 * phi) / 2),
            length / 4 * (np.sin((n - 1) * phi) / (n - 1) - np.sin((n + 1) * phi) / (n + 1)),
        ]
    )
    a = np.linalg.lstsq(F.T, area, rcond=None)[0]
    return np.pi / 4 * (np.arange(1, terms + 1) * a**2).sum()


def area_curves(pf, mach, angles=ANGLES):
    beta, phi, cuts = _body_cuts(mach, pf.body_stretch, angles)
    shift = _mesh()[2] - _nose_x()
    wing0 = exposed_wing(trapezoid())
    y0, y1, le, te, t = pf.wing
    edge = le
    if pf.name == "cranked":  # include the blend between body and wing
        g = [p for p in pf.parts if p[0] >= 3.43]
        y0 = 3.44
        edge = lambda q: np.array([next(p[2](v) for p in g if v <= p[1] + 1e-9) for v in q])
    y = np.linspace(y0, y1, 400)
    L, C, T = edge(y), np.maximum(te(y) - edge(y), 0), t(y)
    for th, lo, hi, x, S in cuts:
        A = S - panel_areas(x - shift, beta, th, *wing0) + panel_areas(x - shift, beta, th, y, L, C, T)
        if not pf.htail:
            A = A - panel_areas(x - shift - pf.body_stretch, beta, th, *_tail())
        yield phi, x, A, hi - lo


def wave(pf, mach, terms=TERMS, angles=ANGLES):
    """Wave drag area D/q, ft2, averaged over roll angle."""
    return float(np.mean([fit_drag(phi, A, l, terms) for phi, _, A, l in area_curves(pf, mach, angles)]))


def _nose_x():
    return SPEC["outer_shape"]["main_body"]["sections"][0][0] * K
