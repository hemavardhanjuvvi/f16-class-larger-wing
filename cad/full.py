"""Build every part of the full aircraft in SolidWorks. Run: python -m cad.full [part ...]      (SolidWorks must be closed)

Parts go to cad/full/*.SLDPRT and their measurements to data/stage7_parts.json. All are drawn where they sit in the aircraft.
Everything comes from data/aircraft.yaml (section full_cad), data/stage6_wing.json and the outer shape of stage 2: change those and run this again.
"""

import json
import sys
import time
import numpy as np
from . import dimensions as d, layout as L
from .solids import Solid, poly, rect
from .sw import solidworks

OUT, DATA = d.ROOT / "cad/full", d.ROOT / "data/stage7_parts.json"
F, W = L.F, L.F["wing"]
GREY, BLUE, ORANGE, GREEN, DARK, RED = (
    (0.78, 0.8, 0.83),
    (0.35, 0.55, 0.8),
    (0.95, 0.6, 0.2),
    (0.45, 0.7, 0.45),
    (0.3, 0.3, 0.33),
    (0.8, 0.3, 0.3),
)


# ---- wing ----
def wing_at(s, v, y):
    return L.at(s, v, y)


def stepped(y, face, t, n=4, wide=0.0):
    """Inner side of a skin at buttline y as line pieces, front to back: thickness t[k] over each third of the box."""
    _, lay, _ = Z
    e = np.linspace(lay.front, lay.rear, lay.chord_zones + 1)
    e[0] -= wide
    e[-1] += wide
    f, g = (L.up, -1) if face == "upper" else (L.lo, 1)
    out = []
    for k in range(len(t)):
        p = [(a[0], a[1] + g * t[k]) for a in (wing_at(s, f(s), y) for s in np.linspace(e[k], e[k + 1], n))]
        if out and abs(t[k] - t[k - 1]) > 1e-9:
            out.append([out[-1][-1], p[0]])
        out.append(p)
    return out


def outer(y, face, s0, s1, n=9, off=0.0):
    f, g = (L.up, 1) if face == "upper" else (L.lo, -1)
    return [(a[0], a[1] + g * off) for a in (wing_at(s, f(s), y) for s in np.linspace(s0, s1, n))]


def back(pieces):
    return [p[::-1] for p in pieces[::-1]]


def skin_t(face, zone):
    return [Z[2][f"{face} skin {zone} {k}"] for k in range(3)]


def wing_skin(p, side, face):
    """Whole wing box less its inside, which leaves the two skins; keep one."""
    s = []
    for y in (Z[0][0][1], Z[0][-1][2]):
        u, l = outer(y, "upper", Z[1].front, Z[1].rear, 13), outer(y, "lower", Z[1].front, Z[1].rear, 13)
        s.append(p.draw("BL", side * y, [[u, [u[-1], l[-1]], l[::-1], [l[0], u[0]]]], "Wing box"))
    p.body("Wing box", s)
    for n, a, b in Z[0]:
        s = []
        for y in (a - 0.05 if n == "J" else a, b + 0.05 if n == Z[0][-1][0] else b):
            u, l = (
                stepped(y, "upper", skin_t("upper", n), wide=0.004),
                stepped(y, "lower", skin_t("lower", n), wide=0.004),
            )
            s.append(
                p.draw("BL", side * y, [[*u, [u[-1][-1], l[-1][-1]], *back(l), [l[0][0], u[0][0]]]], f"Inside {n}")
            )
        p.body(f"Inside zone {n}", s, cut=True)
    p.drop((lambda b, v: b[4] < 102.5) if face == "upper" else (lambda b, v: b[4] > 102.5))


def spar_edges(b, y, zone):
    """Fore and aft faces (z) of spar b at buttline y."""
    lay = Z[1]
    s = lay.front + (lay.rear - lay.front) * b / lay.bays
    z = float(L.le(y) + s * L.chord(y))
    m = float((L.le(100) + s * L.chord(100)) - (L.le(0) + s * L.chord(0))) / 100
    kind = "front" if b == 0 else "rear" if b == lay.bays else "inner"
    t = Z[2][f"{kind} spar {0 if zone == 'R' else zone}"] * np.hypot(1, m)
    return (z, z + t) if b == 0 else (z - t, z) if b == lay.bays else (z - t / 2, z + t / 2)


def substructure(p, side):
    zs, lay, t = Z
    yr = lay.y_rib()
    for n, a, b in zs:
        s = []
        for y in (a, b):
            u, l = stepped(y, "upper", skin_t("upper", n)), stepped(y, "lower", skin_t("lower", n))
            s.append(
                p.draw("BL", side * y, [[*u, [u[-1][-1], l[-1][-1]], *back(l), [l[0][0], u[0][0]]]], f"Inside {n}")
            )
        p.body(f"Inside zone {n}", s, merge=n != "J")
    loops = []
    for r in range(len(yr) - 1):
        ta, tb = t[f"rib {r}"], t[f"rib {r + 1}"]
        y0 = yr[r] + (ta if r == 0 else ta / 2)
        y1 = yr[r + 1] - (tb if r == len(yr) - 2 else tb / 2)
        mine = [(n, max(a, y0), min(b, y1)) for n, a, b in zs if a < y1 and b > y0]
        bays = range(0, lay.bays, 2 if r >= lay.half_from else 1)
        step = 2 if r >= lay.half_from else 1
        for b in bays:
            fore = [q for n, a, c in mine for q in ((spar_edges(b, a, n)[1], a), (spar_edges(b, c, n)[1], c))]
            aft = [
                q for n, a, c in mine for q in ((spar_edges(b + step, a, n)[0], a), (spar_edges(b + step, c, n)[0], c))
            ]
            ring = []
            for z, y in fore + aft[::-1]:
                if not ring or np.hypot(ring[-1][0] - side * y, ring[-1][1] - z) > 1e-4:
                    ring.append((side * y, z))
            loops.append(poly(ring))
    p.slab("Bays between spars and ribs", "WL", 102.0, 40.0, loops, cut=True)
    lug_notch(p, side)


# ---- wing-to-body joint ----
def joints():
    """Titanium lugs sized by stage 5's rule for the loads of stage 5, with as many pins side by side as it takes to fit the depth of the wing."""
    from structures import verify as V

    fit = json.loads((d.ROOT / "data/stage5_verify.json").read_text(encoding="utf8"))["joints"]["fittings"]
    lay = Z[1]
    ti = V.titanium()
    out = []
    for b in lay.joints:
        s = lay.front + (lay.rear - lay.front) * b / lay.bays
        zc = float(L.le(41.5) + s * L.chord(41.5))
        best = None
        for n in (1, 2, 3, 4):
            q = {f: V.lug(fit[f"spar {b} {f}"]["check"]["limit_lb"] / n, ti) for f in ("upper", "lower")}
            w = max(v["width_in"] for v in q.values())
            half = n * w / 2
            z = np.linspace(zc - half, zc + half, 15)
            ys = np.linspace(34, 41.5, 5)
            f = lambda g, y: L.VAL["wing_wl"] + g((z - L.le(y)) / L.chord(y)) * L.chord(y)
            top = min(f(L.up, y).min() for y in ys) - 0.13
            low = max(f(L.lo, y).max() for y in ys) + 0.13
            room = top - low - 2 * (q["upper"]["lug_in"] + q["lower"]["lug_in"])
            if room >= 0.1 and 2 * half < 18.4:
                best = dict(
                    spar=b,
                    z=zc,
                    pins=n,
                    width=w,
                    top=float(top),
                    low=float(low),
                    room=float(room),
                    upper=q["upper"],
                    lower=q["lower"],
                )
                break
        if best is None:
            raise RuntimeError(f"no lug fits at spar {b}")
        out.append(best)
    return out


FACE = 40.2  # buttline where the body side of the joint ends


def lug_plan(j, f):
    j[f]
    w = j["width"]
    x = FACE - w / 2
    return (
        x,
        [j["z"] + (i - (j["pins"] - 1) / 2) * w for i in range(j["pins"])],
        x - w / 2,
    )  # pin buttline, pin z, inner end of the lug


def lug_y(j, f, a, b):
    t = j[f]["lug_in"]
    return (
        (j["top"] - b * t, j["top"] - a * t) if f == "upper" else (j["low"] + a * t, j["low"] + b * t)
    )  # heights at a and b lug thicknesses in from the surface


def tang(j, f):
    """Flat foot that carries the lug under the wing skin: height range and thickness."""
    z = np.linspace(j["z"] - 4, j["z"] + 4, 9)
    ys = np.linspace(41.5, 47, 4)
    t = max(
        Z[2][f"{f} skin {n} {k}"]
        for n in "JR"
        for k in range(3)
        if abs((Z[1].front + 0.62 * (k + 0.5) / 3) - (Z[1].front + 0.62 * j["spar"] / 12)) < 0.16
    )
    g = L.up if f == "upper" else L.lo
    h = np.array([L.VAL["wing_wl"] + g((z - L.le(y)) / L.chord(y)) * L.chord(y) for y in ys])
    return (h.min() - t - 0.02 - 0.6, h.min() - t - 0.02) if f == "upper" else (h.max() + t + 0.02, h.max() + t + 0.62)


def lug_notch(p, side):
    """Room for the feet of the lugs in the spars and the root rib."""
    if "structure" in p.name:
        for j in JOINTS:
            for f in ("upper", "lower"):
                a, b = tang(j, f)
                p.slab(
                    f"Notch spar {j['spar']} {f}",
                    "FS",
                    j["z"],
                    8.1,
                    [rect(side * 41, a - 0.02, side * 47.02, b + 0.02)],
                    cut=True,
                )


def wing_lugs(p, side):
    for j in JOINTS:
        for f in ("upper", "lower"):
            x, zp, inner = lug_plan(j, f)
            y0, y1 = lug_y(j, f, 0.5, 1.5)
            a, b = tang(j, f)
            w = j["pins"] * j["width"]
            p.slab(f"Lug {j['spar']} {f}", "FS", j["z"], w, [rect(side * inner, y0, side * 41.48, y1)])
            p.slab("Offset", "FS", j["z"], 8.0, [rect(side * 40.35, min(a, y0), side * 41.48, max(b, y1))], merge=True)
            p.slab("Foot", "FS", j["z"], 8.0, [rect(side * 41.3, a, side * 47, b)], merge=True)
            p.slab(
                "Pin holes",
                "WL",
                (y0 + y1) / 2,
                2 * (y1 - y0) * 0.55 + 0.02,
                [("circle", (side * x, z), j[f]["bolt_in"] / 2) for z in zp],
                cut=True,
            )


def root_of(j):
    return (
        min(lug_plan(j, f)[2] for f in ("upper", "lower")) - 1.0
    )  # buttline where the frame hands over to the titanium lugs


def body_lugs(p, side):
    s = [p.draw("BL", side * y, [glove(y, 0.12)], "Glove") for y in (31.0, FACE)]
    p.body("Wing glove inside", s)
    p.slab(
        "Pads",
        "WL",
        102,
        40,
        [
            rect(side * root_of(j), j["z"] - j["pins"] * j["width"] / 2, side * 41, j["z"] + j["pins"] * j["width"] / 2)
            for j in JOINTS
        ],
        cut=True,
        keep_inside=True,
    )
    for j in JOINTS:
        w = j["pins"] * j["width"] + 0.5
        ends = []
        for f in ("upper", "lower"):
            x, zp, inner = lug_plan(j, f)
            y0, y1 = lug_y(j, f, 0.5, 1.5)
            ends.append(inner)
            p.slab(
                f"Slot {j['spar']} {f}",
                "FS",
                j["z"],
                w,
                [rect(side * (inner - 0.12), y0 - 0.01, side * 41, y1 + 0.01)],
                cut=True,
            )
        a, b = lug_y(j, "lower", 0, 2)[1], lug_y(j, "upper", 0, 2)[0]
        if b - a > 0.2:
            p.slab("Space between", "FS", j["z"], w, [rect(side * (min(ends) - 0.4), a, side * 41, b)], cut=True)
        for f in ("upper", "lower"):
            x, zp, _ = lug_plan(j, f)
            a, b = lug_y(j, f, -1.5, 2.02)
            p.slab(
                "Pin holes",
                "WL",
                (a + b) / 2,
                b - a,
                [("circle", (side * x, z), j[f]["bolt_in"] / 2) for z in zp],
                cut=True,
            )


def pins(p, side):
    for j in JOINTS:
        for f in ("upper", "lower"):
            x, zp, _ = lug_plan(j, f)
            a, b = lug_y(j, f, 0, 2)
            p.slab(
                f"Pins {j['spar']} {f}",
                "WL",
                (a + b) / 2,
                b - a,
                [("circle", (side * x, z), j[f]["bolt_in"] / 2) for z in zp],
            )


def glove(y, inset=0.0, s1=1.0):
    """Whole wing section (or its nose, up to s1) moved in by inset, as a closed chain."""
    a, b = max(0.0, inset / L.chord(y) * 3), s1 - (inset / L.chord(y) * 14 if s1 == 1 else 0)
    s = a + (b - a) * np.linspace(0, 1, 13) ** 2
    u = [(q[0], q[1] - inset) for q in (L.at(x, L.up(x), y) for x in s)]
    l = [(q[0], q[1] + inset) for q in (L.at(x, L.lo(x), y) for x in s)]
    if inset == 0:
        return [u, [u[-1], l[-1]], l[::-1]]
    if u[0][1] <= l[0][1]:
        m = (u[0][1] + l[0][1]) / 2
        u[0], l[0] = (u[0][0], m + 0.02), (l[0][0], m - 0.02)
    return [u, [u[-1], l[-1]], l[::-1], [l[0], u[0]]]


# ---- wing moving surfaces ----
def nose_arc(c, r, sign, n=9):
    a = np.linspace(np.pi / 2, -np.pi / 2, n)
    return [(c[0] + sign * r * np.cos(q), c[1] + r * np.sin(q)) for q in a]


def flap_section(y, t=None):
    c = L.chord(y)
    h = W["flap_hinge"]
    mid = (L.up(h) + L.lo(h)) / 2
    if t is None:
        s = np.linspace(h, 1, 8)
        u = [L.at(x, L.up(x), y) for x in s]
        l = [L.at(x, L.lo(x), y) for x in s]
        n = nose_arc(L.at(h, mid, y), W["flap_nose"] * c, -1)
        return [u, [u[-1], l[-1]], l[::-1], [l[0], n[-1]], n[::-1], [n[0], u[0]]]
    s = np.linspace(h + 0.010, 0.985, 400)
    s = s[(L.up(s) - L.lo(s)) * c > 2 * t + 0.12]
    s = np.linspace(s[0], s[-1], 5)
    u = [(q[0], q[1] - t) for q in (L.at(x, L.up(x), y) for x in s)]
    l = [(q[0], q[1] + t) for q in (L.at(x, L.lo(x), y) for x in s)]
    return [u, [u[-1], l[-1]], l[::-1], [l[0], u[0]]]


def flap_end():
    tip = Z[1].tip
    root = L_ROOT
    return 12 * (root + W["flap_span"] * (tip + 0.12 - root))


def hollow(p, side, section, y0, y1, title, t):
    p.body(title, [p.draw("BL", side * y, [section(y)], title) for y in (y0, y1)])
    p.body("Hollow", [p.draw("BL", side * y, [section(y, t)], "Hollow") for y in (y0 + 0.12, y1 - 0.12)], cut=True)


def lef_section(y, t=None):
    c = L.chord(y)
    h = W["lef_hinge"]
    mid = (L.up(h) + L.lo(h)) / 2
    r = (L.up(h) - L.lo(h)) / 2 * 0.97
    if t is None:
        s = h * np.linspace(0, 1, 9) ** 2
        u = [L.at(x, L.up(x), y) for x in s]
        l = [L.at(x, L.lo(x), y) for x in s]
        n = nose_arc(L.at(h, mid, y), r * c, 1)
        return [u, [u[-1], n[0]], n, [n[-1], l[-1]], l[::-1]]
    s = np.linspace(0.002, h, 400)
    s = s[(L.up(s) - L.lo(s)) * c > 2 * t + 0.1]
    s = np.linspace(s[0], s[-1], 6)
    u = [(q[0], q[1] - t) for q in (L.at(x, L.up(x), y) for x in s)]
    l = [(q[0], q[1] + t) for q in (L.at(x, L.lo(x), y) for x in s)]
    return [u, [u[-1], l[-1]], l[::-1], [l[0], u[0]]]


def leading_edge(p, side):
    hollow(p, side, lef_section, W["lef_bl"][0], W["lef_bl"][1], "Leading-edge flap", W["control_skin"])


def flaperon(p, side):
    hollow(p, side, flap_section, W["flap_bl_in"], flap_end(), "Flaperon", W["control_skin"])


def fixed_te(p, side):
    def sec(y, t=None):
        s0 = Z[1].rear + 0.0008
        o = t or 0.0
        s = np.linspace(s0, 1, 400)
        s = s[(L.up(s) - L.lo(s)) * L.chord(y) > 2 * o + (0.1 if t else 0)] if t else s
        s = np.linspace(s[0] + o / 40, s[-1], 6)
        u = [(q[0], q[1] - o) for q in (L.at(x, L.up(x), y) for x in s)]
        l = [(q[0], q[1] + o) for q in (L.at(x, L.lo(x), y) for x in s)]
        return [u, [u[-1], l[-1]], l[::-1], [l[0], u[0]]]

    hollow(p, side, sec, flap_end() + 1.0, Z[1].tip * 12, "Fixed trailing edge", W["control_skin"])


def wing_tip(p, side):
    p.body(
        "Wing tip", [p.draw("BL", side * y, [glove(y)], "Tip") for y in (Z[1].tip * 12 + 0.02, L.VAL["wing_half_span"])]
    )


# ---- tails ----
V_ = L.VAL


def arcs(le, te, mid, half, kind):
    """Two-arc section; kind BL: thickness up, WL: thickness sideways."""
    m = (le + te) / 2
    P = (lambda z, h: (z, mid + h)) if kind == "BL" else (lambda z, h: (mid + h, z))
    return [[P(le, 0), P(m, half), P(te, 0)], [P(te, 0), P(m, -half), P(le, 0)]]


def cell(le, te, mid, half, s0, s1, t, kind, x=0):
    s = np.linspace(s0, s1, 5)
    c = te - le
    h = 4 * half * s * (1 - s) - t
    P = (lambda z, q: (z, mid + q)) if kind == "BL" else (lambda z, q: (mid + q, z))
    u = [P(le + a * c, b) for a, b in zip(s, h)]
    l = [P(le + a * c, -b) for a, b in zip(s, h)]
    return [u, [u[-1], l[-1]], l[::-1], [l[0], u[0]]]


def tail_at(x):
    """Horizontal tail at buttline x: leading edge, trailing edge, height, half thickness."""
    f = (x - V_["htail_root_bl"]) / (V_["htail_tip_bl"] - V_["htail_root_bl"])
    g = lambda a, b: a + f * (b - a)
    c = g(V_["htail_root_chord"], V_["htail_tip_chord"])
    return (
        V_["htail_te_z"] - c,
        V_["htail_te_z"],
        g(V_["htail_root_wl"], V_["htail_tip_wl"]),
        g(V_["htail_root_half_thk"], V_["htail_tip_half_thk"]),
    )


def htail(p, side):
    x0, x1 = V_["htail_root_bl"] + F["htail"]["gap"], V_["htail_tip_bl"]
    p.body("Horizontal tail", [p.draw("BL", side * x, [arcs(*tail_at(x), "BL")], "Tail") for x in (x0, x1)])
    b, z, te = V_["htail_clip_bl"], V_["htail_clip_z"], V_["htail_te_z"]
    p.slab(
        "Clipped corner",
        "WL",
        90,
        30,
        [poly([(side * x1, z), (side * (x1 + 5), z), (side * (x1 + 5), te + 5), (side * b, te + 5), (side * b, te)])],
        cut=True,
    )
    pz = F["htail"]["pivot_z"]
    for a, c, y0, y1 in (
        (0.05, 0.270, 43.0, 109.8),
        (0.275, 0.60, 63, 109.8),
        (0.605, 0.92, 43.0, 94),
        (0.605, 0.68, 94.1, 109.8),
    ):
        p.body(
            "Hollow",
            [p.draw("BL", side * x, [cell(*tail_at(x), a, c, 0.07, "BL")], "Cell") for x in (y0, y1)],
            cut=True,
        )
    for ends in (((0.275, 0.425), (0.275, 0.29)), ((0.472, 0.60), (0.336, 0.60))):
        p.body(
            "Hollow beside the spindle",
            [p.draw("BL", side * x, [cell(*tail_at(x), *e, 0.07, "BL")], "Cell") for x, e in zip((43.0, 62.5), ends)],
            cut=True,
        )
    s = [p.draw("BL", side * x, [("circle", (pz, tail_at(x)[2]), r)], "Spindle") for x, r in ((28.2, 1.75), (62, 1.2))]
    p.body("Spindle", s, merge=True)
    p.join()
    p.body(
        "Spindle bore",
        [p.draw("BL", side * x, [("circle", (pz, tail_at(x)[2]), q)], "Bore") for x, q in ((28.1, 1.2), (60, 0.75))],
        cut=True,
    )


def fin_at(y):
    f = (y - V_["vtail_root_wl"]) / V_["vtail_span"]
    g = lambda a, b: a + f * (b - a)
    le = g(V_["vtail_root_le_z"], V_["vtail_tip_le_z"])
    return (
        le,
        le + g(V_["vtail_root_chord"], V_["vtail_tip_chord"]),
        0.0,
        g(V_["vtail_root_half_thk"], V_["vtail_tip_half_thk"]),
    )


FIN_Y = 124.3


def fin(p, side):
    y0, y1 = F["rudder"]["y"]
    h = F["rudder"]["hinge"]
    p.body("Fin", [p.draw("WL", y, [arcs(*fin_at(y), "WL")], "Fin") for y in (FIN_Y, V_["vtail_tip_wl"])])
    q = lambda y, s: (fin_at(y)[0] + s * (fin_at(y)[1] - fin_at(y)[0]), y)
    p.slab(
        "Room for the rudder",
        "BL",
        0,
        20,
        [
            poly(
                [
                    q(y0 - 0.8, h - 0.029),
                    (640, y0 - 0.8),
                    (640, y1 + 0.4 + 0.07 * (640 - q(y1, h)[0])),
                    q(y1 + 0.4, h - 0.029),
                ]
            )
        ],
        cut=True,
    )
    for a, c in ((0.04, 0.296), (0.30, 0.496), (0.50, 0.688)):
        for u, v in ((124.5, 144.9), (145.1, 180.4), (180.6, 216)):
            p.body("Hollow", [p.draw("WL", y, [cell(*fin_at(y), a, c, 0.08, "WL")], "Cell") for y in (u, v)], cut=True)
    fin_low(p)


def fin_low(p):
    p.body(
        "Hollow",
        [p.draw("WL", y, [cell(*fin_at(y), 0.70, 0.93, 0.09, "WL")], "Cell") for y in (124.5, 144.9)],
        cut=True,
    )


def rudder(p, side):
    h = F["rudder"]["hinge"]

    def sec(y, t=None):
        le, te, _, half = fin_at(y)
        c = te - le
        T = lambda s: 4 * half * s * (1 - s) + 0.03
        z = lambda s: le + s * c
        if t:
            s = np.linspace(h + 0.004, 1, 400)
            s = s[T(s) > t + 0.06]
            s = np.linspace(s[0], s[-1], 5)
            u = [(T(a) - t, z(a)) for a in s]
            l = [(-(T(a) - t), z(a)) for a in s]
            return [u, [u[-1], l[-1]], l[::-1], [l[0], u[0]]]
        s = np.linspace(h, 1, 6)
        u = [(T(a), z(a)) for a in s]
        l = [(-T(a), z(a)) for a in s]
        r = T(h)
        n = [(r * np.cos(a), z(h) - r * np.sin(a)) for a in np.linspace(0, np.pi, 9)]
        return [u, [u[-1], l[-1]], l[::-1], n[::-1]]  # no short steps at the nose: they twist the loft

    y0, y1 = F["rudder"]["y"]
    t = W["control_skin"]
    p.body("Rudder", [p.draw("WL", y, [sec(y)], "Rudder") for y in (y0, y1)])
    p.body("Hollow", [p.draw("WL", y, [sec(y, t)], "Hollow") for y in (y0 + 0.1, y1 - 0.1)], cut=True)


def ventral(p, side):
    def at(k):
        b = side * V_[f"ventral_{k}_bl"]
        return arcs(V_[f"ventral_{k}_le_z"], V_[f"ventral_{k}_te_z"], b, V_[f"ventral_{k}_half_thk"], "WL")

    p.body("Ventral fin", [p.draw("WL", V_[f"ventral_{k}_wl"], [at(k)], "Ventral") for k in ("root", "mid")])
    p.body(
        "Ventral fin tip", [p.draw("WL", V_[f"ventral_{k}_wl"], [at(k)], "Ventral") for k in ("mid", "tip")], merge=True
    )
    rounds(p, "M", 0, cut=True)
    keep_low(p)

    def inner(y):
        a, b = "root", "mid"
        f = (y - V_["ventral_root_wl"]) / (V_["ventral_mid_wl"] - V_["ventral_root_wl"])
        g = lambda q: V_[f"ventral_{a}_{q}"] + f * (V_[f"ventral_{b}_{q}"] - V_[f"ventral_{a}_{q}"])
        return cell(g("le_z"), g("te_z"), side * g("bl"), g("half_thk"), 0.10, 0.88, 0.06, "WL")

    p.body("Hollow", [p.draw("WL", y, [inner(y)], "Cell") for y in (67.0, 56.5)], cut=True)


def keep_low(p):
    p.drop(lambda b, v: b[4] > 72.5 and b[1] > 66)


# ---- body ----
def ring(code, z, inset=0.0):
    """Outline of a body section at station z, moved in by inset, as in the outer shape of stage 2."""
    r = L.spline(code)(z)
    if code == "S":
        w, t, b, e = r
        w, t, b, e = w - inset, t - inset, b + inset, max(e - inset, 0.06)
        m = O_["strake_shelf"]["edge_z"] * L.K
        f = np.array([1, 0.66, 0.33, 0, -0.33, -0.66, -1])
        u = [(w * a, L.Z0 + m + e + (t - m - e) * (1 - a * a)) for a in f]
        l = [(w * a, L.Z0 + m - e + (b - m + e) * (1 - a * a)) for a in f]
        return [u, [u[-1], l[-1]], l[::-1], [l[0], u[0]]]
    w, t, b, s = r
    nu, nl = d.exponents(code, O_)
    w, t, b = w - inset, t - inset, b + inset
    U, D = d.quarter(nu), d.quarter(nl)
    R = [(w * a, s + (t - s) * c) for a, c in U[::-1]] + [(w, s)] + [(w * a, s - (s - b) * c) for a, c in D]
    pts = [(0, t), *R, (0, b), *[(-x, y) for x, y in R[::-1]], (0, t)]
    return [[(x, y + L.Z0) for x, y in pts]]


def stations(code, z0=None, z1=None):
    rows = (
        L.O[{v: k for k, v in d.BODIES.items()}.get(code, "strake_shelf")]["sections"]
        if code not in "QX"
        else d.internal(L.O)[code]
    )
    z = [r[0] * L.K + d.SHIFT for r in rows]
    a, b = z0 or z[0], z1 or z[-1]
    return [a, *[q for q in z if a + 3 < q < b - 3], b]


def rounds(p, code, inset, cut=False, merge=False, z0=None, z1=None):
    return p.body(
        {"M": "Main body", "N": "Inlet body", "S": "Strakes and shelf", "C": "Canopy", "Q": "Duct", "X": "Nozzle"}[code]
        + (" inside" if inset > 0 else ""),
        [p.draw("FS", z, [ring(code, z, inset)], code) for z in stations(code, z0, z1)],
        cut,
        merge,
    )


O_ = L.O
T = F["skin_in"]
Z_M = (30.0, 577.05)


def solid_body(p, inset, z0=None, gloves=True):
    rounds(p, "M", inset)
    rounds(p, "N", inset, merge=True)
    rounds(p, "S", inset, merge=True)
    if gloves:
        for s in (1, -1):
            p.body("Wing glove", [p.draw("BL", s * y, [glove(y, inset)], "Glove") for y in (28.0, 41.45)], merge=True)
    p.join()


def shell(p):
    """Outer body less the same body one skin thickness smaller."""
    solid_body(p, 0)
    for c in "MNS":
        rounds(p, c, T, cut=True)
    for s in (1, -1):
        p.body("Wing glove inside", [p.draw("BL", s * y, [glove(y, T)], "Glove") for y in (28.0, 41.46)], cut=True)


G = L.gear()
BR = F["speedbrake"]
SHELF_END = 553.5
MAIN_DOOR, NOSE_DOOR = (1.2, 29.7, 325.5, 394.5), (-9.7, 9.7, 226.0, 281.5)  # openings: x from, to, z from, to


def openings(p, gap=0.0):
    for s in (1, -1):
        x0, x1, z0, z1 = MAIN_DOOR
        p.slab("Main gear opening", "WL", 68, 24, [rect(s * x0, z0, s * x1, z1)], cut=True)
    x0, x1, z0, z1 = NOSE_DOOR
    p.slab("Nose gear opening", "WL", 60, 13, [rect(x0, z0, x1, z1)], cut=True)


def box_room(p):
    """Slot for the wing box, a little larger than the box."""
    for s in (1, -1):

        def sec(y):
            u, l = outer(y, "upper", 0.1585, 0.7815, off=0.03), outer(y, "lower", 0.1585, 0.7815, off=0.03)
            return [u, [u[-1], l[-1]], l[::-1], [l[0], u[0]]]

        p.body("Slot for the wing", [p.draw("BL", s * y, [sec(y)], "Slot") for y in (41.46, 62)], cut=True)


def body_skin(p, side):
    shell(p)
    p.slab("Radome joint", "FS", 41, 82, [rect(-40, 60, 40, 140)], cut=True)
    rounds(p, "C", 0, cut=True)
    box_room(p)
    openings(p)
    for s in (1, -1):
        p.slab(
            "Speed brake opening",
            "WL",
            100,
            14,
            [rect(s * (BR["bl"][0] - 0.1), BR["z"] - 0.1, s * (BR["bl"][1] + 0.1), SHELF_END + 1)],
            cut=True,
        )
        p.body(
            "Spindle hole",
            [p.draw("BL", s * x, [("circle", (F["htail"]["pivot_z"], tail_at(x)[2]), 1.95)], "Hole") for x in (30, 44)],
            cut=True,
        )
        _y, _z = tail_at(41.7)[2], F["htail"]["pivot_z"]
        p.slab("Room for the tail to move", "BL", s * 41.7, 0.9, [rect(478, 99, 578, 103)], cut=True) if False else None
    p.drop(lambda b, v: v < 4)


def radome(p, side):
    rounds(p, "M", 0)
    rounds(p, "M", T * 2.5, cut=True)
    p.slab("Radome joint", "FS", 330, 496, [rect(-60, 40, 60, 160)], cut=True)
    p.slab("Nose cap", "FS", 30.6, 1.2, [ring("M", 30.0, 0.05)], merge=True)
    p.body(
        "Probe",
        [
            p.draw("FS", z, [("circle", (0, L.Z0 + q[3] * L.K), q[1] * L.K)], "Probe")
            for z, q in zip((V_["P00_z"], 30.2), d.internal(O_)["P"])
        ],
        merge=True,
    )
    p.join()


def canopy(p, side):
    rounds(p, "C", 0)
    rounds(p, "C", 0.5, cut=True, z0=126, z1=247)
    rounds(p, "M", 0, cut=True)
    p.drop(lambda b, v: v < 60 or b[4] < 121)


def fairing(p, side):
    k = lambda q, t: arcs(
        V_[f"fairing_{q}_le_z"] + t * 6, V_[f"fairing_{q}_te_z"] - t * 6, 0, V_[f"fairing_{q}_half_thk"] - t, "WL"
    )
    hs = ("low", "high")
    p.body("Fin fairing", [p.draw("WL", V_[f"fairing_{q}_wl"], [k(q, 0)], "Fairing") for q in hs])
    p.body(
        "Hollow",
        [p.draw("WL", V_[f"fairing_{q}_wl"] - (0.12 if q == "high" else 0), [k(q, 0.1)], "Hollow") for q in hs],
        cut=True,
    )
    rounds(p, "M", 0, cut=True)
    p.body(
        "Slot for the fin",
        [
            p.draw("WL", y, [arcs(*[a + b for a, b in zip(fin_at(y), (-0.3, 0.3, 0, 0.03))], "WL")], "Slot")
            for y in (FIN_Y - 6, 150)
        ],
        cut=True,
    )
    p.drop(lambda b, v: v < 2 or b[4] < 121)


def core(p, extra=0.0, cut=True, merge=False, parts="MNS"):
    """Inside of the frames: shallow rings in general, deeper ones where they carry the wing."""
    r, j = F["rim_in"] + extra, F["frames"]["joint_rim_in"] + extra
    a, b = JOINTS[0]["z"] - 9, JOINTS[-1]["z"] + 9
    if "M" in parts:
        rounds(p, "M", r, cut, merge, 84, a)
        rounds(p, "M", j, cut, merge or not cut, a, b)
        rounds(p, "M", r, cut, merge or not cut, b, 577.05)
    if "N" in parts:
        rounds(p, "N", r, cut, merge or not cut, 186.4, 285)
    if "S" in parts:
        rounds(p, "S", 2.5, cut, merge or not cut, 150, a)
        rounds(p, "S", 2.5, cut, merge or not cut, b, 515)


def engine_axis(z):
    return L.Z0 - 2.25 + (z - 360) / (577.05 - 360) * 2.7  # height of the middle: duct end to nozzle


def engine_r(z):
    e = F["engine"]
    a, b = e["max_dia_z"]
    return float(
        np.interp(
            z,
            [360, 577.05 - e["length"], a, b, 577.05],
            [16.5, e["inlet_dia"] / 2, e["max_dia"] / 2, e["max_dia"] / 2, 20.0],
        )
    )


def tunnel(p, gap, cut=True, end=600):
    """Duct and engine with a margin round them."""
    rounds(p, "Q", -gap, cut)
    zs = [360, 386.05, *F["engine"]["max_dia_z"], 577.05 + (1 if cut else 0)]
    for a, b in [q for q in zip(zs, zs[1:]) if q[0] < end]:
        p.body(
            "Engine space",
            [p.draw("FS", z, [("circle", (0, engine_axis(z)), engine_r(z) + gap)], "Engine") for z in (a, b)],
            cut,
            merge=not cut,
        )


def frame_list():
    f = F["frames"]
    return sorted([(float(z), float(t)) for z, t in f["plain"]] + [(j["z"], f["joint_thickness"]) for j in JOINTS])


KEEL = (62.9, 70.0)  # height of the keel beam that joins the frames between the main gear bays


def frames(p, side):
    solid_body(p, T)
    fr = frame_list()
    p.slab("Nose", "FS", 41.05, 82.1, [rect(-60, 30, 60, 170)], cut=True)
    core(p)
    tunnel(p, 0.5)
    bands = sorted(F["frames"]["longerons_y"])
    loops = []
    for (a, ta), (b, tb) in zip(fr, fr[1:]):
        ys = [40, *[q for y in bands for q in (y - 0.5, y + 0.5)], 140]
        loops += [rect(a + ta / 2, ys[i], b - tb / 2, ys[i + 1]) for i in range(0, len(ys), 2)]
    loops.append(rect(fr[-1][0] + fr[-1][1] / 2, 40, 600, 140))
    p.slab("Between frames", "BL", 0, 140, loops, cut=True)
    rounds(p, "C", 0, cut=True)
    for s in (1, -1):
        for j in JOINTS:
            w = j["pins"] * j["width"] / 2 + 2.4
            p.slab(
                "Room for the wing joint",
                "WL",
                102,
                26,
                [rect(s * root_of(j), j["z"] - w, s * 60, j["z"] + w)],
                cut=True,
            )
        x0, x1, z0, z1 = MAIN_DOOR
        p.slab("Main gear bay", "WL", 72, 30, [rect(s * (x0 - 0.3), z0, s * (x1 + 0.4), z1 + 2.4)], cut=True)
        z, y = F["htail"]["pivot_z"], tail_at(30.7)[2]
        p.slab("Tail bearing", "BL", s * 30.9, 4.2, [rect(z - 2.7, y - 2.5, z + 2.7, y + 2.5)], merge=True)
        p.body(
            "Spindle hole",
            [p.draw("BL", s * x, [("circle", (z, tail_at(x)[2]), 1.78)], "Hole") for x in (27.5, 45)],
            cut=True,
        )
    x0, x1, z0, z1 = NOSE_DOOR
    p.slab("Nose gear bay", "WL", 60, 16.5, [rect(x0, z0, x1, z1)], cut=True)
    p.slab("Keel beam between the main wheels", "BL", 0, 1.8, [rect(288, KEEL[0], 410, KEEL[1])], merge=True)
    p.drop(lambda b, v: v < 6)


def door(p, side, plan, y, depth, title):
    solid_body(p, 0, gloves=False)
    [rounds(p, c, T, cut=True) for c in "MNS"]
    x0, x1, z0, z1 = plan
    p.slab(
        title,
        "WL",
        y,
        depth,
        [rect(side * (x0 + 0.08), z0 + 0.08, side * (x1 - 0.08), z1 - 0.08)],
        cut=True,
        keep_inside=True,
    )
    p.drop(lambda b, v: b[1] > y + depth / 2 - 1 or v < 2)


def main_door(p, side):
    door(p, side, MAIN_DOOR, 68, 24, "Main gear door")
    p.slab("Above the door", "WL", 120, 80, [rect(-60, 0, 60, 700)], cut=True)


def nose_door(p, side):
    x0, x1, z0, z1 = NOSE_DOOR
    door(p, side, (0, x1, z0, z1), 60, 13, "Nose gear door")
    p.slab("Above the door", "WL", 107, 81.2, [rect(-60, 0, 60, 700)], cut=True)


def split_height(z):
    return L.Z0 + O_["strake_shelf"]["edge_z"] * L.K


def speed_brake(p, side, face):
    x0, x1 = BR["bl"]
    y = split_height(0)
    up_ = face == "upper"
    rounds(p, "S", 0)
    p.slab(
        "Speed brake", "WL", 100, 40, [rect(side * x0, BR["z"], side * x1, SHELF_END + 1)], cut=True, keep_inside=True
    )
    p.slab("Half", "FS", 540, 60, [rect(-60, 60, 60, y + 0.03) if up_ else rect(-60, y - 0.03, 60, 140)], cut=True)
    g = lambda z: ring("S", z, 0.35)
    p.body("Hollow", [p.draw("FS", z, [g(z)], "Hollow") for z in stations("S", 529, 546)], cut=True)


# ---- engine, duct, gear, spaces ----
def duct(p, side):
    rounds(p, "Q", -0.12)
    p.body(
        "Duct to engine",
        [p.draw("FS", z, [("circle", (0, engine_axis(z)), engine_r(z) + 0.12)], "Duct") for z in (360, 385.9)],
        merge=True,
    )
    p.join()
    rounds(p, "Q", 0, cut=True)
    p.body(
        "Duct to engine inside",
        [p.draw("FS", z, [("circle", (0, engine_axis(z)), engine_r(z))], "Duct") for z in (360, 385.9)],
        cut=True,
    )


def engine(p, side):
    zs = [577.05 - F["engine"]["length"], *F["engine"]["max_dia_z"], 577.05]
    for i, (a, b) in enumerate(zip(zs, zs[1:])):
        p.body(
            "Engine",
            [p.draw("FS", z, [("circle", (0, engine_axis(z)), engine_r(z))], "Engine") for z in (a, b)],
            merge=i > 0,
        )
    p.join()
    p.body(
        "Nozzle",
        [p.draw("FS", z, [("circle", (0, engine_axis(z)), r)], "Nozzle") for z, r in ((532.5, 16.5), (577.05, 19.5))],
        cut=True,
    )
    p.body(
        "Fan face",
        [p.draw("FS", z, [("circle", (0, engine_axis(z)), r)], "Fan") for z, r in ((zs[0], 16.6), (zs[0] + 9, 15.6))],
        cut=True,
    )
    p.body(
        "Spinner",
        [
            p.draw("FS", z, [("circle", (0, engine_axis(z)), r)], "Spinner")
            for z, r in ((zs[0] + 1, 0.8), (zs[0] + 9.2, 5.5))
        ],
        merge=True,
    )


def wheel_loop(kind, c, side_off=0.0):
    D, w, rim = F["gear"][kind]
    s = np.linspace(-1, 1, 13)
    r = rim / 2 + (D - rim) / 2 * (1 - np.abs(s) ** 3.5) ** (1 / 3.5)
    return [
        [(c[0] + w / 2 * a, c[1] + b) for a, b in zip(s, r)],
        [(c[0] + w / 2, c[1] + rim / 2), (c[0] + w / 2, c[1] + 1.3)],
        [(c[0] + w / 2, c[1] + 1.3), (c[0] - w / 2, c[1] + 1.3)],
        [(c[0] - w / 2, c[1] + 1.3), (c[0] - w / 2, c[1] + rim / 2)],
    ]


def main_wheel(p, side):
    x, y, z = G["main_down"]
    p.spin("Main wheel", "FS", z, wheel_loop("main_tyre", (side * x, y)), [(side * x - 9, y), (side * x + 9, y)])
    a = side * (x - F["gear"]["leg_offset"] + 1.95)
    b = side * (x + 3.8)
    p.slab("Axle", "BL", (a + b) / 2, abs(b - a), [("circle", (z, y), 1.29)])


def tube(p, a, b, r, title, merge=False, n=10):
    """Round bar from a to b: circles square to it, drawn on the two planes that cross it best."""
    a, b = np.array(a, float), np.array(b, float)
    w = (b - a) / np.linalg.norm(b - a)
    k = int(np.abs(w).argmax())
    kind = ("BL", "WL", "FS")[k]
    i, j = {0: (2, 1), 1: (0, 2), 2: (0, 1)}[k]
    t = np.linspace(0, 2 * np.pi, n + 1)
    e1 = np.cross(w, np.eye(3)[(k + 1) % 3])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(w, e1)
    s = []
    for c in (a, b):
        q = c + r * (np.cos(t)[:, None] * e1 + np.sin(t)[:, None] * e2)
        q = q + ((c[k] - q[:, k]) / w[k])[:, None] * w
        q[-1] = q[0]
        s.append(p.draw(kind, c[k], [[[(float(v[i]), float(v[j])) for v in q]]], title))
    return p.body(title, s, merge=merge)


def main_leg(p, side):
    m = np.array([side, 1, 1])
    r = F["gear"]["leg_radius"]
    e, v, w = G["main_end"], G["main_pivot"], G["main_axis"]
    tube(p, e * m, v * m, r, "Leg")
    w = w * np.sign(w[0])
    tube(p, (v - 2.6 * w) * m, (v + 2.6 * w) * m, 1.3, "Trunnion", merge=True)
    p.join()


def nose_line():
    a, b = G["nose_down"], G["nose_pivot"]
    u = (b - a) / np.linalg.norm(b - a)
    return a, b, u, a + u * 11.0  # wheel centre, pivot, direction up the leg, end of the leg


def nose_wheel(p, side):
    """Wheel with its one-sided fork. The whole part turns on the end of the leg to lie flat."""
    a, b, u, k = nose_line()
    x, y, z = a
    p.spin("Nose wheel", "FS", z, wheel_loop("nose_tyre", (0, y)), [(-6, y), (6, y)])
    p.slab("Axle", "BL", -0.3, 5.8, [("circle", (z, y), 1.29)])
    n = np.array([0, -u[2], u[1]]) * 0.9
    c = [a - u * 1.2 - n, a - u * 1.2 + n, k + u * 0.9 + n, k + u * 0.9 - n]
    p.slab("Fork", "BL", -3.12, 0.36, [poly([(q[2], q[1]) for q in c])])
    tube(p, k + [-3.0, 0, 0], k + [1.35, 0, 0], 0.9, "Arm")


def nose_leg(p, side):
    a, b, u, k = nose_line()
    tube(p, k + u * 2.4, b, 1.35, "Nose leg")
    tube(p, k + u * 1.42, k + u * 4, 0.5, "Swivel pin", merge=True)
    p.slab("Trunnion", "BL", 0, 12, [("circle", (b[2], b[1]), 1.0)], merge=True)
    p.join()


def slice_z(p, a, b):
    p.slab(f"Between {a:.0f} and {b:.0f}", "BL", 0, 200, [rect(a, 20, b, 200)], cut=True, keep_inside=True)


def fuel(p, side, z0, z1):
    """Fuel cells: everything between the frames from skin to skin, less the duct, the engine, the gear bays and the longerons."""
    rounds(p, "M", T + 0.15, z0=84, z1=577.05)
    rounds(p, "N", T + 0.15, merge=True) if z0 < 280 else None
    p.join()
    slice_z(p, z0, z1)
    tunnel(p, 0.8, end=z1)
    rounds(p, "C", 0, cut=True) if z0 < 240 else None
    x0, x1, a, b = MAIN_DOOR
    if z1 > 325:
        p.slab("Main gear bay", "WL", 60, 56.3, [rect(-(x1 + 1.5), a - 0.5, x1 + 1.5, b + 3)], cut=True)
    if z0 < 280:
        p.slab("Nose gear bay", "WL", 60, 24, [rect(-11, 220, 11, 283)], cut=True)
    if z0 < 410:
        p.slab("Keel beam", "BL", 0, 2.2, [rect(287, 50, 411, KEEL[1] + 0.3)], cut=True)
    loops = [rect(z - t / 2 - 0.1, 20, z + t / 2 + 0.1, 200) for z, t in frame_list() if z0 < z < z1]
    p.slab("Frames", "BL", 0, 140, loops, cut=True)
    p.slab(
        "Longerons",
        "BL",
        0,
        140,
        [rect(z0 - 5, y - 0.6, z1 + 5, y + 0.6) for y in F["frames"]["longerons_y"]],
        cut=True,
    )
    p.drop(lambda b, v: v < 300)


def cockpit(p, side):
    rounds(p, "M", F["rim_in"] + 0.2, z0=84, z1=577.05)
    rounds(p, "C", 0.8, merge=True, z0=129, z1=245)
    p.join()
    slice_z(p, 138.4, 231.6)
    rounds(p, "Q", -0.8, cut=True)


def avionics(p, side):
    rounds(p, "M", F["rim_in"] + 0.2, z0=84, z1=577.05)
    slice_z(p, 84.2, 137.6)


def nose_space(p, side):
    rounds(p, "M", 1.0)
    slice_z(p, 44, 81.6)


Z = L.zones()
JOINTS = None
L_ROOT = None
TARGET = {}


def targets():
    """Weights of what is bought in or only outlined here: engine as published, gear from cad/weights.py, spaces nothing."""
    from . import weights

    g = weights.gear()
    TARGET.update(
        engine=F["engine"]["weight_lb"],
        nose_wheel=g["nose"] * 0.5,
        nose_leg=g["nose"] * 0.5,
        **{f"main_{k}_{t}": g["main"] / 4 for k in ("wheel", "leg") for t in ("right", "left")},
        **{n: 0.001 for n in PARTS if n.startswith("space_")},
    )


PARTS = {}
JOINT_Z = float(L.le(41.5) + (Z[1].front + (Z[1].rear - Z[1].front) * Z[1].joints[0] / Z[1].bays) * L.chord(41.5))


def part(name, make, material="aluminium", colour=GREY, sides=True, **k):
    for tag, s in (("_right", 1), ("_left", -1)) if sides else (("", 1),):
        PARTS[name + tag] = (lambda p, s=s: make(p, s, **k), material, colour)


part("wing_upper_skin", wing_skin, colour=BLUE, face="upper")
part("wing_lower_skin", wing_skin, colour=BLUE, face="lower")
part("wing_structure", substructure, colour=GREEN)
part("wing_lugs", wing_lugs, "titanium", ORANGE)
part("body_lugs", body_lugs, "titanium", ORANGE)
part("joint_pins", pins, "steel", DARK)
part("leading_edge_flap", leading_edge, colour=RED)
part("flaperon", flaperon, colour=RED)
part("wing_fixed_trailing_edge", fixed_te)
part("wing_tip", wing_tip)


part("horizontal_tail", htail, colour=RED)
part("fin", fin, sides=False)
part("rudder", rudder, colour=RED, sides=False)
part("ventral_fin", ventral)
part("body_skin", body_skin, sides=False)
part("radome", radome, sides=False, colour=DARK)
part("canopy", canopy, "acrylic", (0.5, 0.7, 0.8), False)
part("fin_fairing", fairing, sides=False)
part("body_frames", frames, colour=GREEN, sides=False)
part("inlet_duct", duct, colour=(0.9, 0.85, 0.6), sides=False)
part("engine", engine, "titanium", DARK, False)
part("main_wheel", main_wheel, colour=DARK)
part("main_leg", main_leg, "steel", ORANGE)
part("nose_wheel", nose_wheel, colour=DARK, sides=False)
part("nose_leg", nose_leg, "steel", ORANGE, False)
part("main_gear_door", main_door)
part("nose_gear_door", nose_door)
part("speed_brake_upper", speed_brake, colour=RED, face="upper")
part("speed_brake_lower", speed_brake, colour=RED, face="lower")
part("space_fuel_forward", fuel, colour=(0.9, 0.75, 0.4), sides=False, z0=236.0, z1=JOINT_Z - 9)
part("space_fuel_middle", fuel, colour=(0.9, 0.75, 0.4), sides=False, z0=JOINT_Z - 8.8, z1=439.0)
part("space_cockpit", cockpit, colour=(0.6, 0.8, 0.9), sides=False)
part("space_avionics", avionics, colour=(0.7, 0.6, 0.8), sides=False)
part("space_nose", nose_space, colour=(0.7, 0.6, 0.8), sides=False)


def setup():
    global JOINTS, L_ROOT
    from structures import loads

    JOINTS = joints()
    L_ROOT = loads.ordinates("larger")["root_y"]


def main(names):
    setup()
    targets()
    OUT.mkdir(exist_ok=True)
    done = json.loads(DATA.read_text(encoding="utf8")) if DATA.exists() else {}
    fresh = "--missing" in names
    names = [n for n in names if n != "--missing"]
    if names == ["joints"]:
        print(json.dumps(JOINTS, indent=0))
        print("flaperon ends at", flap_end())
        return
    pick = [n for n in PARTS if not names or any(n.startswith(a) for a in names)]
    pick = [n for n in pick if not (fresh and (OUT / f"{n}.SLDPRT").exists())]
    with solidworks() as app:
        for n in pick:
            t = time.time()
            make, mat, col = PARTS[n]
            p = Solid(app, n, mat, col)
            try:
                make(p)
                p.weigh(TARGET.get(n))
                r = p.save(OUT)
                done[n] = r
                print(
                    f"{n}: {r['bodies']} bodies, {r['weight_lb']:.1f} lb, box {np.round(r['box'], 1).tolist()}, problems {r['problems']}, {time.time() - t:.0f} s",
                    flush=True,
                )
            except Exception as e:
                print(f"{n}: FAILED {type(e).__name__}: {str(e)[:300]}", flush=True)
                p.m.SaveAs3(str(OUT / f"failed_{n}.SLDPRT"), 0, 1)
            app.CloseAllDocuments(True)
            DATA.write_text(json.dumps(done, indent=1), encoding="utf8")


if __name__ == "__main__":
    main(sys.argv[1:])
