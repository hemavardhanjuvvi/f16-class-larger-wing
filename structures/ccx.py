"""Thin interface to CalculiX 2.24 for shell models (8-node S8R quads). Inch, pound-force, psi; density in lbf*s^2/in^4."""

import os
import re
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path
import numpy as np
import psutil
from scipy.linalg import qr

ROOT = Path(__file__).resolve().parents[1]
CCX = ROOT / "solvers/calculix/calculix_2.24_4win/ccx_i4_static.exe"
RUNS = ROOT / "runs/structures"
THREADS = min(
    4, int(os.environ.get("CCX_THREADS", 4))
)  # for assembly and stresses only. The equation solver stays on one: with 4 threads it gave wrong answers now and then (one case 6% off), with no message
SOLVER = os.environ.get("CCX_SOLVER", "SPOOLES")
TOL = 0.01
HOURGLASS = 100.0
BALANCE = 1e-4  # largest gap allowed between the work of the loads and the strain energy (printed stress times strain from the displacements); normal is 1e-7 to 3e-5
RESERVE = 120.0  # MB of memory that must stay free on the PC; a solver using over 150 MB is stopped if it stays below this for 1.5 s


@dataclass
class Model:
    nodes: np.ndarray  # N x 3
    quads: np.ndarray  # M x 8, 0-based: corners 1-4, then midsides 12, 23, 34, 41
    prop: np.ndarray  # M, index into thickness
    thickness: np.ndarray
    E: float = 10.3e6
    nu: float = 0.33
    rho: float = 2.614e-4
    fixed: list = field(default_factory=list)  # (node index array, tuple of dof 1..6)

    def __post_init__(self):
        self.nodes = np.asarray(self.nodes, float)
        self.quads = np.asarray(self.quads, int)
        self.prop = np.asarray(self.prop, int)
        self.thickness = np.atleast_1d(np.asarray(self.thickness, float))


class SolverError(RuntimeError):
    pass


def run(folder, text, timeout=3500):
    """Write case.inp, run it, watch memory, raise with the solver's own message on any failure. Returns wall time, processor time and peak memory."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    for f in folder.glob("case.*"):
        f.unlink()
    (folder / "case.inp").write_text(text)
    t = time.time()
    env = os.environ | {"OMP_NUM_THREADS": str(THREADS), "CCX_NPROC_EQUATION_SOLVER": "1"}
    low = peak = work = cpu = 0
    free = lambda: psutil.virtual_memory().available / 2**20
    while free() < 3 * RESERVE and time.time() - t < 300:
        time.sleep(2)  # other programs may be holding the memory for a while
    t = time.time()
    with open(folder / "case.log", "w") as f:
        p = subprocess.Popen([str(CCX), "-i", "case"], cwd=folder, env=env, stdout=f, stderr=subprocess.STDOUT)
        try:
            while p.poll() is None:
                try:
                    q = psutil.Process(p.pid)
                    m = q.memory_info()
                    peak = m.pagefile / 2**20
                    work = max(work, m.peak_wset / 2**20)
                    c = q.cpu_times()
                    cpu = c.user + c.system
                except psutil.Error:
                    pass
                low = low + 1 if free() < RESERVE and work > 150 else 0
                if low > 30:
                    raise MemoryError(
                        f"CalculiX stopped at {peak:.0f} MB: this PC has under {RESERVE:.0f} MB of memory left ({folder})"
                    )
                if time.time() - t > timeout:
                    raise SolverError(f"CalculiX ran over {timeout} s in {folder}")
                time.sleep(0.05)
        finally:
            if p.poll() is None:
                p.kill()
                p.wait()
    log = (folder / "case.log").read_text(errors="ignore")
    L = log.splitlines()
    bad = [i for i, s in enumerate(L) if "*ERROR" in s]
    if bad or p.returncode or "Job finished" not in log:
        msg = "\n".join(s for i in bad[:5] for s in L[i : i + 4]) or "\n".join(L[-6:]) + (
            "\nNo message from the solver: it probably ran out of memory" if p.returncode else ""
        )
        raise SolverError(f"CalculiX failed in {folder} (exit code {p.returncode}):\n{msg}")
    return {"seconds": round(time.time() - t, 2), "cpu_seconds": round(cpu, 2), "memory_mb": round(work)}


def mesh_text(m, extra_mass=None):
    q, prop = m.quads, m.prop
    used = np.unique(q)
    if len(used) != len(m.nodes):
        raise ValueError(f"{len(m.nodes) - len(used)} nodes belong to no element")
    out = ["*NODE,NSET=ALL"] + [f"{i + 1},{x:.12g},{y:.12g},{z:.12g}" for i, (x, y, z) in enumerate(m.nodes)]
    for p in np.unique(prop):
        out += [f"*ELEMENT,TYPE=S8R,ELSET=P{p}"] + [
            f"{k + 1}," + ",".join(map(str, q[k] + 1)) for k in np.flatnonzero(prop == p)
        ]
    out += ["*MATERIAL,NAME=METAL", "*ELASTIC", f"{m.E:.10g},{m.nu:.10g}", "*DENSITY", f"{m.rho:.10g}"]
    for p in np.unique(prop):
        out += [f"*SHELL SECTION,ELSET=P{p},MATERIAL=METAL", f"{m.thickness[p]:.10g}"]
    if extra_mass is not None:
        values, group = np.unique(np.asarray(extra_mass, float), return_inverse=True)
        e = len(q)
        for g, v in enumerate(values):
            if v <= 0:
                continue
            k = np.flatnonzero(group == g)
            out += (
                [f"*ELEMENT,TYPE=MASS,ELSET=M{g}"]
                + [f"{e + i + 1},{n + 1}" for i, n in enumerate(k)]
                + [f"*MASS,ELSET=M{g}", f"{v:.10g}"]
            )
            e += len(k)
    out.append("*BOUNDARY")
    for nodes, dofs in m.fixed:
        out += [f"{n + 1},{d},{d}" for n in np.atleast_1d(nodes) for d in dofs]
    return "\n".join(out) + "\n"


def load_text(f):
    f = np.asarray(f, float)
    i, j = np.nonzero(f)
    return "*CLOAD,OP=NEW\n" + "".join(f"{a + 1},{b + 1},{f[a, b]:.10g}\n" for a, b in zip(i, j))


OUT = "*NODE OUTPUT\nU\n"  # binary, single precision; the text form has only 6 digits


def read_frd(path, n_elem):
    """Binary .frd of the expanded solids: coordinates, connectivity (M x 20 rows into them), displacement blocks (blocks, n, 3)."""
    b = Path(path).read_bytes()
    i = re.search(rb"\n    2C *(\d+) +\d+\n", b)
    n = int(i[1])
    a = np.frombuffer(b, np.dtype([("i", "<i4"), ("x", "<f8", 3)]), n, i.end())
    at = i.end() + a.nbytes
    e = re.match(rb"    3C *(\d+) +\d+\n", b[at : at + 200])
    c = np.frombuffer(b, "<i4", int(e[1]) * 24, at + e.end()) if int(e[1]) == n_elem else None
    if c is None:  # point masses are elements with one node: walk through the records
        rows, k = [], at + e.end()
        for _ in range(int(e[1])):
            typ = int(np.frombuffer(b, "<i4", 1, k + 4)[0])
            size = {4: 20}.get(typ, 1)
            if size == 20:
                rows.append(np.frombuffer(b, "<i4", 24, k))
            k += 4 * (4 + size)
        c = np.concatenate(rows)
    c = c.reshape(-1, 24)
    c = c[np.argsort(c[:, 0])]
    row = np.full(a["i"].max() + 1, -1)
    row[a["i"]] = np.arange(n)
    u = []
    for h in re.finditer(rb" -4  DISP .*?\n(?: -5 .*?\n)+", b):
        u.append(np.frombuffer(b, np.dtype([("i", "<i4"), ("u", "<f4", 3)]), n, h.end())["u"].astype(float))
    return a["x"].copy(), row[c[:, 4:]], np.array(u)


R3 = np.array(
    [
        [-1, -1, -1],
        [1, -1, -1],
        [1, 1, -1],
        [-1, 1, -1],
        [-1, -1, 1],
        [1, -1, 1],
        [1, 1, 1],
        [-1, 1, 1],
        [0, -1, -1],
        [1, 0, -1],
        [0, 1, -1],
        [-1, 0, -1],
        [-1, -1, 0],
        [1, -1, 0],
        [1, 1, 0],
        [-1, 1, 0],
        [0, -1, 1],
        [1, 0, 1],
        [0, 1, 1],
        [-1, 0, 1],
    ],
    float,
)


def slopes(p):
    """d(shape)/d(xi, eta, zeta) of the 20-node solid at point p."""
    a = 1 + R3 * p
    s = p @ R3.T
    r = R3
    corner = np.abs(r).sum(1) == 3
    out = np.zeros((3, 20))
    for k in range(3):
        o = [j for j in range(3) if j != k]
        mid = r[:, k] == 0
        rest = np.prod(a[:, o], axis=1)
        z = np.where(r[:, o] == 0, 1 - p[o] ** 2, a[:, o]).prod(1)
        out[k] = np.where(
            corner, r[:, k] * rest * (s - 2 + a[:, k]) / 8, np.where(mid, -2 * p[k] * rest / 4, r[:, k] * z / 4)
        )
    return out


POINTS = [
    np.array([x, y, z]) / np.sqrt(3) for z in (-1, 1) for y in (-1, 1) for x in (-1, 1)
]  # where the solver integrates, in its order; hourglass motion makes no strain there


def gradient(N, Xe):
    """Shape function slopes in global x, y, z (M x 3 x 20) and the volume factor of each solid."""
    J = np.einsum("an,enk->eak", N, Xe)
    return np.linalg.solve(J, np.broadcast_to(N, (len(J), 3, 20))), np.linalg.det(J)


def strain(B, Ue):
    h = np.einsum("ean,...enk->...eak", B, Ue)
    return h, (h + h.swapaxes(-1, -2)) / 2


def hooke(m, e):
    lam = m.E * m.nu / (1 + m.nu) / (1 - 2 * m.nu)
    return m.E / (1 + m.nu) * e + lam * np.trace(e, axis1=-2, axis2=-1)[..., None, None] * np.eye(3)


def read_stress(path, n_elem, cases):
    """Stress printed at the 8 points of every solid: (case, M, 8, 3, 3), global axes."""
    a = np.loadtxt(
        [l for l in Path(path).read_text().splitlines() if l[:10].strip().isdigit()], usecols=range(8), ndmin=2
    )
    n = 8 * n_elem
    a = a[-cases * n :].reshape(cases, n, 8)
    order = np.lexsort((a[0, :, 1], a[0, :, 0]))
    return a[:, order][..., [2, 5, 6, 5, 3, 7, 6, 7, 4]].reshape(cases, n_elem, 8, 3, 3)


def recover(m, X, conn, U, S, nlgeom=False):
    """Stress in the element axes: mean of the 4 points in each of the two layers, then a straight line through the thickness to the faces. Only in-plane components are kept:
    the solver ties fibres rigidly at junctions, clamps and thickness steps, which leaves a false through-thickness stress there. Stress from the displacements would be worse: they come in single precision, and assuming plane stress puts the bending stress beside a clamp 8% low."""
    q = m.quads
    t = m.thickness[m.prop]
    side = m.nodes[q[:, 1]] - m.nodes[q[:, 0]]
    layer = np.zeros((2, len(U), len(q), 3))
    energy = np.zeros(len(U))
    unit = lambda v: v / np.linalg.norm(v, axis=-1, keepdims=True)
    dot = lambda a, b: np.einsum("...i,...i", a, b)

    def axes(N, Xe, side):
        g = np.einsum("an,enk->aek", N, Xe)
        n = unit(np.cross(g[0], g[1]))
        e1 = unit(side - dot(side, n)[:, None] * n)
        return np.stack([e1, np.cross(n, e1), n], 1)

    for k, p in enumerate(POINTS):
        N = slopes(p)
        B, dv = gradient(N, X[conn])
        energy += (S[:, :, k] * strain(B, U[:, conn])[1]).sum((2, 3)) @ dv
        A = (
            [axes(N, (X + u)[conn], unit((X + u)[conn[:, 1]] - (X + u)[conn[:, 0]])) for u in U]
            if nlgeom
            else [axes(N, X[conn], side)] * len(U)
        )  # large deflection: axes turn with the element
        T = np.einsum("ceia,ceab,cejb->ceij", A, S[:, :, k], A)
        layer[k // 4] += np.stack([T[..., 0, 0], T[..., 1, 1], T[..., 0, 1]], -1) / 4
    s = layer.mean(0)
    sb = (layer[1] - layer[0]) / 2 * np.sqrt(3)
    vm = lambda s: np.sqrt(s[..., 0] ** 2 - s[..., 0] * s[..., 1] + s[..., 1] ** 2 + 3 * s[..., 2] ** 2)
    return dict(
        s=s,
        sb=sb,
        N=s * t[:, None],
        M=sb * t[:, None] ** 2 / 6,
        vm_top=vm(s + sb),
        vm_bottom=vm(s - sb),
        axes=axes(slopes(np.zeros(3)), X[conn], side),
        energy=energy,
    )


def middle(m, conn, U):
    """Displacement of the original nodes: mean of the two faces, which the solver ties to the original node."""
    out = np.zeros((len(U), len(m.nodes), 3))
    lo, hi = conn[:, [0, 1, 2, 3, 8, 9, 10, 11]], conn[:, [4, 5, 6, 7, 16, 17, 18, 19]]
    out[:, m.quads.ravel()] = ((U[:, lo] + U[:, hi]) / 2).reshape(len(U), m.quads.size, 3)
    return out


def independent(loads):
    """Pick the load cases that cannot be made from the others, and the factors that make every case from the picked ones."""
    F = np.array([f.ravel() for f in loads])
    size = np.linalg.norm(F, axis=1)
    if not size.all():
        raise ValueError(f"load case {int(np.argmin(size)) + 1} has no load")
    R, order = qr((F / size[:, None]).T, mode="r", pivoting=True)
    d = np.abs(np.diag(R))
    r = int((d > 1e-9 * d[0]).sum())
    pick = np.sort(order[:r])
    return pick, np.linalg.lstsq(F[pick].T, F.T, rcond=None)[0].T


def static(m, loads, folder, nlgeom=False):
    """Displacements and centre stresses for every load case, from one solver run. The solver factorises again for each case, so cases that are sums of others are not solved but combined (small deflection only).
    u (case, N, 3). For every quad (case, M, 3) as [11, 22, 12]: s membrane stress; sb bending stress on the top face (bottom is -sb); N = s t, force per length; M = sb t^2 / 6, moment per length.
    vm_top, vm_bottom (case, M): von Mises of s + sb and s - sb. axes (M, 3, 3) of the unloaded shape (large deflection stresses use axes that turn with the element), rows: 1 along corner 1 to corner 2 in the surface; 2 = 3 x 1; 3 the normal by the right-hand rule round corners 1-2-3-4. Top is the +3 face."""
    folder = Path(folder)
    loads = [np.asarray(f, float) for f in loads]
    if nlgeom and len(loads) > 1:  # each case starts from the unloaded shape
        r = [static(m, [f], folder / f"case{i + 1}", True) for i, f in enumerate(loads)]
        return {
            k: r[0][k] if k == "axes" else [x[k] for x in r] if k == "stats" else np.concatenate([x[k] for x in r])
            for k in r[0]
        }
    pick, mix = independent(loads)
    prints = "".join(f"*EL PRINT,ELSET=P{p},GLOBAL=YES\nS\n" for p in np.unique(m.prop))
    text = mesh_text(m) + "".join(
        f"*STEP{',NLGEOM,INC=200' if nlgeom else ''}\n*STATIC,SOLVER={SOLVER}\n"
        + ("0.25,1.,1e-5,1.\n" if nlgeom else "")
        + load_text(f)
        + OUT
        + prints
        + "*END STEP\n"
        for f in (loads[i] for i in pick)
    )
    stats = run(folder, text)
    X, conn, U = read_frd(folder / "case.frd", len(m.quads))
    U = U[-1:] if nlgeom else U
    if len(U) != len(pick):
        raise SolverError(f"{len(U)} results for {len(pick)} load cases in {folder}")
    if not np.isfinite(U).all():
        raise SolverError(f"Displacements are not finite in {folder}: is the model held?")
    S = np.einsum("ci,i...->c...", mix, read_stress(folder / "case.dat", len(m.quads), len(pick)))
    U = np.einsum("ci,ijk->cjk", mix, U)
    out = dict(u=middle(m, conn, U), **recover(m, X, conn, U, S, nlgeom))
    energy = out.pop("energy")
    work = np.array([(f * u).sum() for f, u in zip(loads, out["u"])])
    off = np.abs(energy - work) / np.maximum(energy, work)
    if not nlgeom and off.max() > BALANCE:
        raise SolverError(
            f"Work and strain energy differ by {100 * off.max():.2g}% in load case {off.argmax() + 1} of {folder}: the solution is not accurate"
        )
    return out | dict(stats=stats | {"cases_solved": len(pick)} | ({} if nlgeom else {"energy_gap": float(off.max())}))


def eigenvalues(path, title):
    """Rows of the first table under a title in the .dat file, as columns of numbers."""
    text = Path(path).read_text()
    at = text.find(title)
    rows = []
    if at < 0:
        raise SolverError(f"No '{title}' in {path}")
    for s in text[at:].splitlines()[1:]:
        w = s.split()
        if w and re.fullmatch(r"\d+", w[0]) and len(w) > 1:
            rows.append([float(x) for x in w])
        elif rows:
            break
    return np.array(rows)


def parting(conn, U):
    """Relative motion of the two faces against the motion of the mid-surface: a mode in which the mid-surface hardly moves is an hourglass mode. Strips one element wide show up to 10 on correct modes."""
    lo, hi = conn[:, [0, 1, 2, 3, 8, 9, 10, 11]], conn[:, [4, 5, 6, 7, 16, 17, 18, 19]]
    return np.array([np.abs(u[hi] - u[lo]).max() / max(np.abs(u[hi] + u[lo]).max() / 2, 1e-30) for u in U])


def rayleigh(m, X, conn, u0, modes):
    """Buckling factor of each mode from energies integrated here: strain energy over the work of the stress of u0. Independent of the eigenvalue solver."""
    K, W = np.zeros((2, len(modes)))
    for p in POINTS:
        B, dv = gradient(slopes(p), X[conn])
        s = hooke(m, strain(B, u0[conn])[1])
        for i, u in enumerate(modes):
            h, e = strain(B, u[conn])
            K[i] += dv @ (hooke(m, e) * e).sum((1, 2))
            W[i] -= dv @ np.einsum("eab,eak,ebk->e", s, h, h)
    return K / np.where(W == 0, 1e-300, W)


def buckle(m, load, folder, n=5, detail=False):
    """Small meshes only: above about 1,500 quads CalculiX returns false factors and this gives an empty list. Use verify.critical for the wing. Lowest n positive factors on the load, ascending, and their shapes (largest component 1).
    The solver searches from a fixed factor of 1 and goes silently wrong if the true factor is near or below 1, so the load is first scaled to a peak membrane stress of 1 psi.
    A mode is kept only if its factor is positive (negative: load reversed), agrees within 2% with the energy ratio of its own shape, and is not a thickness hourglass. Fewer than n may come back; none means no buckling found for this load direction."""
    folder = Path(folder)
    load = np.asarray(load, float)
    pre = static(m, [load], folder / "static")
    s = pre["s"][0]
    peak = (np.abs(s[:, 0] + s[:, 1]) / 2 + np.hypot((s[:, 0] - s[:, 1]) / 2, s[:, 2])).max()
    scale = 1 / peak
    for attempt in range(3):
        stats = run(
            folder,
            mesh_text(m)
            + f"*STEP\n*BUCKLE,SOLVER={SOLVER}\n{n + 2},{TOL:g}\n"
            + load_text(load * scale)
            + OUT
            + "*END STEP\n",
        )
        lam = eigenvalues(folder / "case.dat", "B U C K L I N G   F A C T O R   O U T P U T")[:, 1]
        X, conn, U = read_frd(folder / "case.frd", len(m.quads))
        U0, U = U[0], U[1:]
        own = rayleigh(m, X, conn, U0, U)
        part = parting(conn, U)
        if np.abs(middle(m, conn, U0[None]) / scale - pre["u"]).max() > 1e-3 * np.abs(pre["u"]).max():
            raise SolverError(f"The buckling run and the static run disagree in {folder}")
        good = (lam > 0) & (np.abs(own / lam - 1) < 0.02) & (part < HOURGLASS)
        if not good.any() or lam[good].min() > 10:
            break
        scale /= 1000
    k = np.flatnonzero(good)
    k = k[np.argsort(lam[k])][:n]
    shapes = middle(m, conn, U[k])
    shapes = shapes / np.abs(shapes).max((1, 2), keepdims=True) if len(k) else shapes
    out = lam[k] * scale, shapes
    return (
        out + (dict(raw=lam * scale, energy=own * scale, parting=part, kept=good, stats=stats, static=pre),)
        if detail
        else out
    )


def frequency(m, folder, n=6, extra_mass=None):
    """Lowest n frequencies (Hz) and shapes (largest component 1). Point masses move with their node and have no rotary inertia."""
    folder = Path(folder)
    run(folder, mesh_text(m, extra_mass) + f"*STEP\n*FREQUENCY,SOLVER={SOLVER}\n{n + 2}\n" + OUT + "*END STEP\n")
    hz = eigenvalues(folder / "case.dat", "E I G E N V A L U E   O U T P U T")[:, 3]
    X, conn, U = read_frd(folder / "case.frd", len(m.quads))
    k = np.flatnonzero(parting(conn, U) < HOURGLASS)[:n]
    shapes = middle(m, conn, U[k])
    return hz[k], shapes / np.abs(shapes).max((1, 2), keepdims=True)
