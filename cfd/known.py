"""Two cases with known answers, run with the same solver settings as the aircraft. Run: python -m cfd.known

1. 10 degree wedge at Mach 2: exact shock theory. 2. NACA 0012 at Mach 0.3, 2 degrees: with no friction and no
shock the drag must be zero, and lift follows thin-aerofoil theory with thickness and Mach corrections.
"""

import json
import numpy as np
from scipy.optimize import brentq
from .run import BASE, RUNS, solve


def write2d(path, P, T, marks):
    with open(path, "w") as f:
        f.write(f"NDIME= 2\nNELEM= {len(T)}\n")
        np.savetxt(f, np.c_[np.full(len(T), 5), T], "%d")
        f.write(f"NPOIN= {len(P)}\n")
        np.savetxt(f, P, "%.10g")
        f.write(f"NMARK= {len(marks)}\n")
        for n, e in marks.items():
            f.write(f"MARKER_TAG= {n}\nMARKER_ELEMS= {len(e)}\n")
            np.savetxt(f, np.c_[np.full(len(e), 3), e], "%d")


def mesh2d(path, loops, marks, size):
    import gmsh

    gmsh.initialize(["", "-nopopup"], interruptible=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        g = gmsh.model.geo
        tags = []
        cl = []
        for pts in loops:
            q = [g.addPoint(x, y, 0, h) for x, y, h in pts]
            L = [g.addLine(q[i], q[(i + 1) % len(q)]) for i in range(len(q))]
            tags += L
            cl.append(g.addCurveLoop(L))
        g.addPlaneSurface(cl)
        g.synchronize()
        gmsh.model.mesh.generate(2)
        n, x, _ = gmsh.model.mesh.getNodes()
        P = x.reshape(-1, 3)[:, :2]
        idx = np.zeros(int(n.max()) + 1, int)
        idx[n.astype(int)] = range(len(n))
        T = idx[gmsh.model.mesh.getElementsByType(2)[1].astype(int)].reshape(-1, 3)
        used = np.unique(T)
        m = np.full(len(P), -1)
        m[used] = range(len(used))
        T = m[T]
        a = P[used]
        u, v = a[T[:, 1]] - a[T[:, 0]], a[T[:, 2]] - a[T[:, 0]]
        s = u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0] < 0
        T[s] = T[s][:, [1, 0, 2]]
        E = {
            k: m[
                idx[np.concatenate([gmsh.model.mesh.getElementsByType(1, tags[i])[1] for i in v]).astype(int)]
            ].reshape(-1, 2)
            for k, v in marks.items()
        }
    finally:
        gmsh.finalize()
    path.parent.mkdir(parents=True, exist_ok=True)
    write2d(path, a, T, E)
    return len(a)


def wedge(level=0.02, scheme="ROE"):
    th = np.radians(10)
    M = 2.0
    f = lambda b: 2 / np.tan(b) * (M * M * np.sin(b) ** 2 - 1) / (M * M * (1.4 + np.cos(2 * b)) + 2) - np.tan(th)
    b = brentq(f, np.radians(30.1), np.radians(60))
    mn = M * np.sin(b)
    p = 1 + 2.8 / 2.4 * (mn * mn - 1)
    folder = RUNS / f"known/wedge_{scheme}"
    h = level
    n = mesh2d(
        folder / "m.su2",
        [[(-0.5, 0, h), (0, 0, h), (1, np.tan(th), h), (1, 1.5, h), (-0.5, 1.5, h)]],
        dict(sym=[0], wall=[1], out=[2], top=[3], inflow=[4]),
        h,
    )
    t = (
        BASE.format(mach=M, alpha=0, scheme=scheme, cfl=5, cflmax=60, iters=800, eps="1E-6", mesh="m.su2", restart="NO")
        + "REF_AREA= 1\nREF_LENGTH= 1\nMARKER_EULER= ( wall )\nMARKER_SYM= ( sym )\nMARKER_FAR= ( top, inflow, out )\nMARKER_MONITORING= ( wall )\nMARKER_PLOTTING= ( wall )\n"
    )
    r = solve(folder, t)
    cp = (p - 1) / (0.7 * M * M)
    return dict(nodes=n, exact_cd=float(cp * np.tan(th)), cd=r["CD"], exact_shock_deg=float(np.degrees(b)))


def naca0012(h=0.002, scheme="ROE", eps="1E-6", iters=3000, extra="", tag="", mach=0.8, alpha=1.25):
    x = (1 - np.cos(np.linspace(0, np.pi, 120))) / 2
    y = 0.6 * (0.2969 * np.sqrt(x) - 0.126 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4)
    s = lambda q: h * (0.35 + 1.0 * min(1, 12 * q))
    F = [(q, v, s(q)) for q, v in zip(x[::-1], y[::-1])] + [(q, -v, s(q)) for q, v in zip(x[1:-1], y[1:-1])]
    a = np.linspace(0, 2 * np.pi, 41)[:-1]
    far = [(40 * np.cos(t), 40 * np.sin(t), 4.0) for t in a]
    k = len(far)
    folder = RUNS / f"known/naca0012{tag}"
    n = mesh2d(folder / "m.su2", [far, F], dict(farfield=list(range(k)), wall=list(range(k, k + len(F)))), h)
    t = (
        BASE.format(
            mach=mach, alpha=alpha, scheme=scheme, cfl=5, cflmax=60, iters=iters, eps=eps, mesh="m.su2", restart="NO"
        )
        + extra
        + "REF_AREA= 1\nREF_LENGTH= 1\nMARKER_EULER= ( wall )\nMARKER_FAR= ( farfield )\nMARKER_MONITORING= ( wall )\nMARKER_PLOTTING= ( wall )\n"
    )
    r = solve(folder, t)
    return dict(
        nodes=n,
        cl=r["CL"],
        cd=r["CD"],
        iterations=r["iterations"],
        wobble=r["wobble"],
        residual_drop=r["residual_drop"],
    )


def main():
    out = {}
    for s in ("JST", "ROE"):
        r = naca0012(scheme=s, mach=0.3, alpha=2.0, tag=f"_low_{s}")
        r["theory_cl"] = float(2 * np.pi * (1 + 0.77 * 0.12) * np.radians(2) / np.sqrt(1 - 0.09))
        out[s] = dict(wedge=wedge(scheme=s), naca0012=r)
    (RUNS / "known/known.json").write_text(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
