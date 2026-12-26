"""Shell models with exact answers, to prove structures/ccx.py.

Run: python -m structures.ccx_known           the checks, to data/ccx_known_cases.json
     python -m structures.ccx_known timing    time and memory of a multi-spar box of 1,700 to 6,000 quads
"""

import json
import sys
import numpy as np
import psutil
from scipy.optimize import brentq
from structures.ccx import (
    POINTS,
    ROOT,
    RUNS,
    Model,
    SolverError,
    buckle,
    frequency,
    gradient,
    read_frd,
    slopes,
    static,
    strain,
)

KNOWN = RUNS / "known"
FILE = ROOT / "data/ccx_known_cases.json"
E, NU = 10.3e6, 0.33
G = E / 2 / (1 + NU)


def grid(o, a, b, na, nb):
    """Points of an na x nb panel of 8-node quads: origin, two edge vectors."""
    s, t = np.linspace(0, 1, 2 * na + 1)[:, None, None], np.linspace(0, 1, 2 * nb + 1)[None, :, None]
    return np.array(o, float) + s * np.array(a, float) + t * np.array(b, float)


def merge(panels, thickness, **kw):
    """Model from (points, property) panels; coincident points become one node, so panels that touch are joined."""
    N, Q, P, key = [], [], [], {}
    for pts, p in panels:
        I = -np.ones(pts.shape[:2], int)
        for i, j in np.ndindex(*I.shape):
            if i % 2 and j % 2:
                continue
            k = tuple(np.round(pts[i, j], 6) + 0.0)
            if k not in key:
                key[k] = len(N)
                N.append(pts[i, j])
            I[i, j] = key[k]
        for i in range(0, I.shape[0] - 1, 2):
            for j in range(0, I.shape[1] - 1, 2):
                Q.append(
                    [
                        I[i, j],
                        I[i + 2, j],
                        I[i + 2, j + 2],
                        I[i, j + 2],
                        I[i + 1, j],
                        I[i + 2, j + 1],
                        I[i + 1, j + 2],
                        I[i, j + 1],
                    ]
                )
                P.append(p)
    return Model(np.array(N), np.array(Q), np.array(P), np.array(thickness, float), **{"E": E, "nu": NU, **kw})


def plate(a, b, na, nb, t, **kw):
    return merge([(grid((0, 0, 0), (a, 0, 0), (0, b, 0), na, nb), 0)], [t], **kw)


def box(L, w, h, ts, tw, nl, nw, nh, webs=2, ribs=0, **kw):
    """Closed box along x: skins at z = +-h/2 (normals outward), webs across y, optional ribs. Properties: 0 skins, 1 webs, 2 ribs."""
    y = np.linspace(-w / 2, w / 2, webs)
    p = [
        (grid((0, y[0], h / 2), (L, 0, 0), (0, w, 0), nl, nw * (webs - 1)), 0),
        (grid((0, y[-1], -h / 2), (L, 0, 0), (0, -w, 0), nl, nw * (webs - 1)), 0),
    ]
    p += [(grid((0, a, -h / 2), (L, 0, 0), (0, 0, h), nl, nh), 1) for a in y] + [
        (grid((x, -w / 2, -h / 2), (0, w, 0), (0, 0, h), nw * (webs - 1), nh), 2)
        for x in np.linspace(0, L, ribs + 1)[1:]
        if ribs
    ]
    return merge(p, [ts, tw, tw], **kw)


def at(m, **k):
    return np.flatnonzero(np.all([np.abs(m.nodes[:, "xyz".index(a)] - v) < 1e-6 for a, v in k.items()], axis=0))


def line_load(m, on, comp, per):
    """Consistent nodal loads for a force per length along the element edges whose three nodes are all in 'on'."""
    f = np.zeros((len(m.nodes), 3))
    s = np.isin(m.quads, on)
    done = set()
    for i, j, k in ((0, 1, 4), (1, 2, 5), (2, 3, 6), (3, 0, 7)):
        for q in m.quads[s[:, i] & s[:, j] & s[:, k]]:
            if q[k] in done:
                continue
            done.add(q[k])
            d = np.linalg.norm(m.nodes[q[i]] - m.nodes[q[j]]) * per / 6
            f[q[i], comp] += d
            f[q[j], comp] += d
            f[q[k], comp] += 4 * d
    return f


def pressure(m, p):
    """Consistent nodal loads for a uniform pressure in +z on flat rectangular quads: corners -1/12, midsides +1/3."""
    X = m.nodes[m.quads[:, :4]]
    F = p * np.linalg.norm(np.cross(X[:, 1] - X[:, 0], X[:, 3] - X[:, 0]), axis=1)
    f = np.zeros((len(m.nodes), 3))
    np.add.at(f[:, 2], m.quads, F[:, None] * np.array([-1 / 12] * 4 + [1 / 3] * 4))
    return f


def second_opinion(m, folder):
    """Membrane stress of the first case worked out only from the displacements (in-plane strains, plane stress), in the element axes of static()."""
    X, conn, U = read_frd(folder / "case.frd", len(m.quads))
    e = 0
    for p in POINTS:
        N = slopes(p)
        e = e + strain(gradient(N, X[conn])[0], U[0][conn])[1] / 8
    side = m.nodes[m.quads[:, 1]] - m.nodes[m.quads[:, 0]]
    g = np.einsum("an,enk->aek", slopes(np.zeros(3)), X[conn])
    n = np.cross(g[0], g[1])
    n /= np.linalg.norm(n, axis=1)[:, None]
    a = side / np.linalg.norm(side, axis=1)[:, None]
    A = np.stack([a, np.cross(n, a)], 1)
    e = np.einsum("eia,eab,ejb->eij", A, e, A)
    c = m.E / (1 - m.nu**2)
    return np.stack(
        [c * (e[:, 0, 0] + m.nu * e[:, 1, 1]), c * (e[:, 1, 1] + m.nu * e[:, 0, 0]), m.E / (1 + m.nu) * e[:, 0, 1]], 1
    )


def box_theory(w, h, ts, tw, webs):
    """I, mean shear flow of an outer and the inner web per unit shear, and shear area, for 2 webs or 3 equal webs."""
    c = w / (webs - 1)
    I = 2 * w * ts * h * h / 4 + webs * tw * h**3 / 12 + w * ts**3 / 6
    g = h * ts / 2 / I  # skin flow gradient
    if webs == 2:
        qo, qm = g * c / 2, 0.0
    else:
        A = h / tw + 2 * c / ts + 2 * h / tw
        qo = (g * c * c / ts + 2 * g * c * h / tw) / A
        qm = g * c - qo  # no twist: circulation of q/t round one cell is zero
    z = np.linspace(-h / 2, h / 2, 2001)
    s = np.linspace(0, c, 2001)
    web = lambda q: q + tw / I * (h * h / 4 - z * z) / 2
    sq = lambda q, x: np.trapezoid(q * q, x)
    flex = (2 * sq(web(qo), z) + (sq(web(2 * qm), z) if webs == 3 else 0)) / tw + 2 * (webs - 1) * sq(
        qo - g * s, s
    ) / ts
    return I, web(qo).mean(), web(2 * qm).mean() if webs == 3 else 0.0, 1 / flex


def cases():
    out = {}

    def add(name, value, exact, note=""):
        out[name] = dict(
            computed=float(value),
            exact=float(exact),
            error_percent=round(100 * (float(value) / float(exact) - 1), 2),
            note=note,
        )
        print(f"{name:52s}{value:14.6g}{exact:14.6g}{out[name]['error_percent']:8.2f}%  {note}", flush=True)

    all6 = (1, 2, 3, 4, 5, 6)
    # 1, 5: cantilever strip
    L, b, t = 20.0, 1.0, 0.2
    m = plate(L, b, 20, 2, t)
    m.fixed = [(at(m, x=0), all6)]
    tip = at(m, x=L)
    I = b * t**3 / 12
    f = line_load(m, tip, 2, 1.0)
    r = static(m, [f, 3 * f], KNOWN / "strip")
    add(
        "1 plate cantilever, tip deflection",
        r["u"][0, tip, 2].mean(),
        L**3 / 3 / E / I + 1.2 * L / G / b / t,
        "the clamp also stops the sideways Poisson curl near the root",
    )
    add("1 same, second load case (3 x load)", r["u"][1, tip, 2].mean(), 3 * (L**3 / 3 / E / I + 1.2 * L / G / b / t))
    m0 = plate(L, b, 20, 2, t, nu=0.0)
    m0.fixed = m.fixed
    add(
        "1 same, Poisson ratio 0",
        static(m0, [f], KNOWN / "strip")["u"][0, tip, 2].mean(),
        L**3 / 3 / E / I + 1.2 * L * 2 / E / b / t,
    )
    k = 16
    add("1 bending stress at the top, 8.5 in from the root", r["sb"][0, k, 0], -(L - 8.5) * t / 2 / I)
    mass = m.rho * b * t * L
    hz, v = frequency(m, KNOWN / "strip", 4)
    up = np.abs(v[:, :, 2]).max(1) > 0.5
    add("5 plate cantilever, first bending frequency", hz[0], 1.8751041**2 / 2 / np.pi * np.sqrt(E * I / mass / L**3))
    add("5 second bending frequency", hz[up][1], 4.6940911**2 / 2 / np.pi * np.sqrt(E * I / mass / L**3))
    side = 1.8751041**2 / 2 / np.pi * np.sqrt(E * t * b**3 / 12 / mass / L**3)
    add("5 first sideways bending frequency", hz[~up][0], side)
    extra = line_load(m, tip, 0, 1.0)[:, 0] * mass
    hz, _ = frequency(m, KNOWN / "strip", 2, extra)
    a = brentq(lambda a: 1 + np.cos(a) * np.cosh(a) - a * (np.sin(a) * np.cosh(a) - np.cos(a) * np.sinh(a)), 0.5, 1.8)
    add("5 same with a tip mass equal to the plate", hz[0], a * a / 2 / np.pi * np.sqrt(E * I / mass / L**3))
    # large deflection of a tip-loaded strip, P L^2 / EI = 1 (Mattiasson: tip drop 0.30172 L, shortening 0.05643 L)
    r = static(m, [f * E * I / L**2], KNOWN / "strip", nlgeom=True)
    add("1 large deflection, P L^2/EI = 1", r["u"][0, tip, 2].mean(), 0.30172 * L)
    add("1 large deflection, tip shortening", -r["u"][0, tip, 0].mean(), 0.05643 * L)
    add(
        "1 large deflection, root bending stress",
        r["sb"][0, 0, 0],
        -E * I / L**2 * (L * (1 - 0.05643) - 0.5) * t / 2 / I,
        "element beside the clamp",
    )
    # 2, 6: boxes in bending
    L, w, h, ts, tw = 100.0, 12.0, 5.0, 0.1, 0.08
    for webs, tag in ((2, "2 box"), (3, "6 box with inner spar")):
        m = box(L, w, h, ts, tw, 25, 8 if webs == 2 else 4, 4, webs)
        m.fixed = [(at(m, x=0), (1, 2, 3))]
        I, qo, qm, As = box_theory(w, h, ts, tw, webs)
        P = 1000.0
        f = np.zeros((len(m.nodes), 3))
        ys = np.linspace(-w / 2, w / 2, webs)
        share = np.array([1.0] * 2 if webs == 2 else [qo, qm, qo])
        share = share / share.sum()
        for y, s in zip(ys, share):
            f += line_load(m, at(m, x=L, y=y), 2, P * s / h)
        folder = KNOWN / (tag.split()[0] + "_box")
        r = static(m, [f], folder)
        own = second_opinion(m, folder)
        tip = at(m, x=L)
        X = m.nodes[m.quads[:, :4]].mean(1)
        mid = np.abs(X[:, 0] - 50) < 2.1
        top = mid & (X[:, 2] > h / 2 - 0.01)
        at50 = (L - X[top][0, 0]) * P * h / 2 / I
        add(
            f"{tag} bending, tip deflection",
            f[tip, 2] @ r["u"][0, tip, 2] / P,
            L**3 / 3 / E / I * P + P * L / G / As,
            f"shear part {100 * P * L / G / As / (L**3 / 3 / E / I * P):.1f}%",
        )
        add(f"{tag} skin stress at mid-span", r["s"][0, top, 0].mean(), -at50)
        j = np.flatnonzero(top)[np.argmin(np.abs(X[top, 1] - (0 if webs == 3 else w / 2)))]
        add(f"{tag} skin stress in the element at the junction", r["s"][0, j, 0], -at50, "mid-span")
        o = mid & (np.abs(np.abs(X[:, 1]) - w / 2) < 0.01)
        add(f"{tag} mean shear flow, outer web", np.abs(r["N"][0, o, 2]).mean(), P * qo)
        if webs == 3:
            o = mid & (np.abs(X[:, 1]) < 0.01) & (np.abs(X[:, 2]) < h / 2 - 0.01)
            add(f"{tag} mean shear flow, inner web", np.abs(r["N"][0, o, 2]).mean(), P * qm)
        d = {}
        out[f"{tag} stress gap, % of peak"] = d
        edge = np.isin(m.quads, np.concatenate([at(m, y=y, z=z) for y in ys for z in (-h / 2, h / 2)])).any(1)
        root = np.isin(m.quads, at(m, x=0)).any(1)
        size = np.abs(r["s"][0]).max(1)
        for k, sel in (
            ("away_from_junctions", ~edge & ~root),
            ("next_to_junctions", edge & ~root),
            ("at_the_clamped_root", root),
        ):
            d[k] = round(float(100 * (np.abs(own - r["s"][0]).max(1) / size.max())[sel].max()), 3)
        print(f"   membrane stress against that from the displacements alone, largest gap, % of peak: {d}")
    # 3: torsion
    m = box(L, w, h, ts, tw, 25, 8, 4)
    A = w * h
    T = 10000.0
    q = T / 2 / A
    root = at(m, x=0)
    m.fixed = [
        (root, (2, 3)),
        (np.concatenate([at(m, x=0, y=0, z=h / 2), at(m, x=0, y=0, z=-h / 2), at(m, x=0, y=w / 2, z=0)]), (1,)),
    ]
    f = (
        line_load(m, at(m, x=L, y=w / 2), 2, q)
        + line_load(m, at(m, x=L, y=-w / 2), 2, -q)
        + line_load(m, at(m, x=L, z=h / 2), 1, -q)
        + line_load(m, at(m, x=L, z=-h / 2), 1, q)
    )
    r = static(m, [f], KNOWN / "3_box")
    c = lambda y, z: at(m, x=L, y=y, z=z)[0]
    add(
        "3 box torsion, tip twist (rad)",
        (r["u"][0, c(w / 2, 0), 2] - r["u"][0, c(-w / 2, 0), 2]) / w,
        T * L / 4 / A**2 / G * (2 * w / ts + 2 * h / tw),
    )
    mid = np.abs(m.nodes[m.quads[:, :4], 0].mean(1) - 50) < 2.1
    for p, s in ((0, "skin"), (1, "web")):
        v = np.abs(r["N"][0, mid & (m.prop == p), 2])
        add(f"3 box torsion, shear flow in the {s}", v.mean(), q, f"spread {100 * np.ptp(v) / q:.2f}%")
    # 4: buckling
    b, t = 10.0, 0.1
    D = E * t**3 / 12 / (1 - NU**2)
    for a, tag, k in (
        (20.0, "4 plate a/b = 2, compression, k = 4", 4.0),
        (10.0, "4 square plate, pure shear, k = 9.325", 9.325),
    ):
        m = plate(a, b, int(a * 1.2), 12, t)
        e = [at(m, x=0), at(m, x=a), at(m, y=0), at(m, y=b)]
        m.fixed = [(np.unique(np.concatenate(e)), (3,)), (at(m, x=0, y=0), (1, 2)), (at(m, x=a, y=0), (2,))]
        Ncr = k * np.pi**2 * D / b**2
        P = 5 * Ncr  # load far above critical on purpose
        f = (
            line_load(m, e[0], 0, P) + line_load(m, e[1], 0, -P)
            if a == 20
            else line_load(m, e[0], 1, -P)
            + line_load(m, e[1], 1, P)
            + line_load(m, e[2], 0, -P)
            + line_load(m, e[3], 0, P)
        )
        lam, shape, d = buckle(m, f, KNOWN / "4_plate", 4, True)
        add(
            tag,
            lam[0] * P,
            Ncr,
            f"energy ratio agrees to {100 * np.abs(d['energy'] / d['raw'] - 1)[d['kept']].max():.3f}%",
        )
        if a == 20:
            kk = sorted((n * b / a + a / n / b) ** 2 for n in range(1, 8))
            add("4 same, second factor", lam[1] * P, Ncr * kk[1] / 4)
    m = box(30.0, b, b, t, t, 24, 8, 8)
    ends = np.concatenate([at(m, x=0), at(m, x=30)])
    side = lambda c: ends[np.abs(np.abs(m.nodes[ends, c]) - b / 2) < 1e-6]
    m.fixed = [(side(1), (2,)), (side(2), (3,)), (at(m, x=0, y=0, z=b / 2), (1,))]
    Ncr = 4 * np.pi**2 * D / b**2
    lam, _, d = buckle(
        m, line_load(m, at(m, x=0), 0, Ncr) + line_load(m, at(m, x=30), 0, -Ncr), KNOWN / "4_tube", 4, True
    )
    add("4 square tube, four walls k = 4, joined at corners", lam[0], 1.0)
    # 7: pressure
    a, t, p = 20.0, 0.1, 0.1
    D = E * t**3 / 12 / (1 - NU**2)
    m = plate(a, a, 11, 11, t)
    m.fixed = [
        (np.unique(np.concatenate([at(m, x=0), at(m, x=a), at(m, y=0), at(m, y=a)])), (3,)),
        (at(m, x=0, y=0), (1, 2)),
        (at(m, x=a, y=0), (2,)),
    ]
    r = static(m, [pressure(m, p)], KNOWN / "7_plate")
    i, j = np.meshgrid(np.arange(1, 200, 2), np.arange(1, 200, 2))
    s = np.sin(i * np.pi / 2) * np.sin(j * np.pi / 2) / i / j / (i * i + j * j) ** 2
    W = 16 * p * a**4 / np.pi**6 / D * s
    k = 60
    mom = D * np.pi**2 / a**2 * ((i * i + NU * j * j) * W).sum()
    mid = r["u"][0][at(m, x=a * 5 / 11, y=a / 2)[0], 2]
    x = a * 5 / 11
    add(
        "7 pressure on a supported plate, near-centre deflection",
        mid,
        (W * np.sin(i * np.pi * x / a) / np.sin(i * np.pi / 2)).sum(),
    )
    add("7 centre bending stress", r["sb"][0, k, 0], 6 * mom / t**2)
    return out


def wing(nl, nw, nh=2):
    """Box of 9 webs and 8 ribs, 200 x 80 x 8 in, with six independent load cases."""
    m = box(200.0, 80.0, 8.0, 0.15, 0.1, nl, nw, nh, webs=9, ribs=8)
    m.fixed = [(at(m, x=0), (1, 2, 3))]
    x, y, z = m.nodes.T
    F = np.zeros((6, len(x), 3))
    top = z > 3.99
    for f, w in zip(F, (1 + 0 * x, x / 200, y / 40, x * y / 8000, (x / 200) ** 2, (y / 40) ** 2)):
        f[top, 2] = 20000 * w[top] / np.abs(w[top]).sum()
    return m, F


def timing():
    """A size that does not fit in memory is recorded as failed. Times are on a PC shared with other work, so processor seconds are the fairer measure."""
    out = {}
    for nl, nw, tag in ((20, 3, "1700"), (32, 4, "3000"), (44, 4, "4000"), (56, 5, "6000")):
        m, F = wing(nl, nw)
        rec = out[tag] = dict(
            quads=len(m.quads), nodes=len(m.nodes), free_mb_before=psutil.virtual_memory().available >> 20
        )
        folder = KNOWN / f"timing_{tag}"
        try:
            rec["static_1_case"] = static(m, F[:1], folder)["stats"]
            rec["static_6_cases"] = static(m, F, folder)["stats"]
            if tag == "3000":
                lam, _, d = buckle(m, F[0], folder, 5, True)
                rec |= dict(
                    buckling=d["stats"],
                    factors=lam.tolist(),
                    all_factors=d["raw"].tolist(),
                    energy_ratio=d["energy"].tolist(),
                )
        except (SolverError, MemoryError) as e:
            rec["failed"] = str(e).replace(str(ROOT), "")[-300:]
        print(tag, rec, flush=True)
    return out


if __name__ == "__main__":
    old = json.loads(FILE.read_text()) if FILE.exists() else {}
    key = "timing" if "timing" in sys.argv else "cases"
    old[key] = timing() if key == "timing" else cases()
    FILE.write_text(json.dumps(old, indent=1))
