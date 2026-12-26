"""Independent checks of the sized wing box: all 24 load cases, whole-wing buckling, mesh convergence, frequencies, joint loads and twist.

Run: python -m structures.verify [tag] [--redo step ...]       tag: a sizing result, default l_dur. Steps: cases frequency joints twist buckling mesh finer
Writes data/stage5_verify.json after every step (finished steps are skipped on the next run; a changed sizing starts again) and data/stage5_field.npz:
nodes, quads, thickness, worst (highest utilisation of each quad over cases and checks), check, case (what gave it), usable (false: beside the joint, or root rib), u (governing case), mode (worst buckling shape), reactions.
Utilisation is load ratio: over 1 fails. Nothing here changes the sizing rules.
"""

import json
import shutil
import sys
import time
import numpy as np
import yaml
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import brentq
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import LinearOperator, eigsh, splu
from . import ccx, loads, size as S
from .box import G, Box, Layout
from cad import dimensions as d

OUT, FIELD, SIZED, RUN = (
    d.ROOT / "data/stage5_verify.json",
    d.ROOT / "data/stage5_field.npz",
    d.ROOT / "data/stage5_sizing.json",
    d.ROOT / "runs/structures",
)
WORK = RUN / "verify"
TAG = "l_dur"
STEPS = ("cases", "frequency", "joints", "twist", "buckling", "mesh", "finer")
JOINT = 5.3  # in; the pad beside the joint, one element row on the sizing mesh. Meshes must have a row edge at 5.28 in so that the pad keeps its length
MESHES = dict(
    coarse=dict(per_bay=1, size=5.0, deep=1), sizing={}, fine=dict(per_bay=4, size=2.5, deep=3)
)  # two or four elements a bay hold the same 4.8 in of skin at each joint; one holds a single line of nodes
FINER = [
    (2, 5.0),
    (4, 5.0),
    (2, 2.5),
    (4, 2.5),
    (6, 2.5),
    (4, 1.76),
]  # elements a bay, element length along the span (in): refines each direction by itself for the lowest buckling factor
CLEAR = 8.0  # in from the joint line; stresses are compared between meshes only beyond this
FITTING, NET = 1.15, 0.85  # fitting factor; assumed loss of net-section strength in a lug
BOLT = dict(
    name="steel bolt, 180 ksi (assumed, not in data/materials.yaml)", Ftu=180e3, Fsu=108e3, Fb=270e3, rho=0.283
)  # Fb: bending strength of a solid round pin with plastic bending, assumed 1.5 Ftu
Q9 = [
    0,
    1,
    2,
    3,
    0,
    1,
    2,
    3,
    4,
    5,
    6,
    7,
    0,
    1,
    2,
    3,
    4,
    5,
    6,
    7,
]  # original shell node of each node of the solver's 20-node solid


# ---- the sized box ----
def sizing(tag=TAG):
    if SIZED.exists():
        a = json.loads(SIZED.read_text(encoding="utf8"))
        if tag in a:
            return a[tag]
    return json.loads((RUN / f"{tag}.json").read_text(encoding="utf8"))


def layout(z, **mesh):
    return Layout(
        **(
            {k: tuple(v) if isinstance(v, list) else v for k, v in z["layout"].items()}
            | (dict(joint_zone=JOINT) if mesh else {})
            | mesh
        )
    )


def sized_box(z, **mesh):
    lay = layout(z, **mesh)
    return Box(lay, [z["zones"][n]["t"] for n in Box(lay).names])


def groups(box):
    """Quads in the row beside the joint, in the root rib, and in the rest of the wing. The first two sit on the clamped fitting edges."""
    y = box.nodes[box.corner][:, :, 1] - box.ye[0]
    rib = y.max(1) < 1e-6
    row = ~rib & (y.mean(1) < JOINT)
    return {"wing": ~rib & ~row, "joint row": row, "root rib": rib}


def forces(box, cases, mat):
    """Node forces by the sizing's own rule; the pressures are then dropped to leave memory for the solver."""
    f = S.case_loads(box, cases, mat)
    loads.skin.cache_clear()
    loads._cp.cache_clear()
    return f


def patient(f, tries=8):
    """Run a solver call; if the PC is short of memory, wait a minute and try again."""
    for n in range(tries):
        try:
            return f()
        except MemoryError as e:
            print("waiting for memory:", str(e)[:70], flush=True)
            time.sleep(60 if n < tries - 1 else 0)
    raise MemoryError("not enough free memory for the solver")


# ---- reactions ----
def nodal_forces(m, fs, folder):
    """Force of every node on the elements round it, from the stresses the solver printed in the static run just made in this folder: (case, N, 3).
    It equals the applied load at a free node, and applied load plus reaction at a held one."""
    folder = ccx.Path(folder)
    pick, mix = ccx.independent(fs)
    n = len(m.quads)
    X, conn, _ = ccx.read_frd(folder / "case.frd", n)
    T = ccx.read_stress(folder / "case.dat", n, len(pick))
    out = np.zeros((len(pick), len(m.nodes), 3))
    at = m.quads[:, Q9]
    for k, p in enumerate(ccx.POINTS):
        B, dv = ccx.gradient(ccx.slopes(p), X[conn])
        f = np.einsum("ceab,ebn,e->cena", T[:, :, k], B, dv)
        for c in range(len(pick)):
            np.add.at(out[c], at, f[c])
    return np.einsum("ci,inx->cnx", mix, out)


def reactions(box, m, fs, folder):
    """Support forces at the held nodes, and how well the solution balances. Largest out-of-balance force at any free node; total force and moment left over; all as fractions of the applied load."""
    F = np.array(fs)
    held = box.fixed()[0][0]
    R = nodal_forces(m, fs, folder) - F
    free = np.ones(len(m.nodes), bool)
    free[held] = False
    total = np.linalg.norm(F.sum(1), axis=1)
    arm = np.ptp(m.nodes[:, 1])
    left = F.sum(1) + R[:, held].sum(1)
    X = m.nodes - m.nodes[held].mean(0)
    turn = np.cross(X, F).sum(1) + np.cross(X[held], R[:, held]).sum(1)
    return (
        R[:, held],
        held,
        dict(
            node=float((np.abs(R[:, free]).max((1, 2)) / total).max()),
            force=float((np.linalg.norm(left, axis=1) / total).max()),
            moment=float((np.linalg.norm(turn, axis=1) / total / arm).max()),
        ),
    )


def at_joints(box, held, R):
    """Reactions gathered at the upper and lower fitting of each joint: (case, joint, upper or lower, 3). Web nodes are shared between the two by height, which keeps the bending moment."""
    i, _, k = box.ijk[held].T
    spar = i / 2 / box.lay.per_bay
    J = np.array(box.lay.joints)
    j = np.abs(spar[:, None] - J).argmin(1)
    h = k / (2 * box.lay.deep)
    out = np.zeros((len(R), len(J), 2, 3))
    for n in range(len(J)):
        for s, w in ((0, h), (1, 1 - h)):
            out[:, n, s] = np.einsum("cna,n->ca", R[:, j == n], w[j == n])
    return out


# ---- whole-wing buckling, assembled here ----
# CalculiX's *BUCKLE gives false factors equal to its own search start (1) on meshes over about 1,500 quads, so the two matrices are built here from its mesh and stresses and solved with SciPy.
# On smaller meshes the two agree to 0.01%, and CalculiX sometimes skips a mode (tests/test_verify.py).
def fibres(m, X, conn):
    """Matrix from free motions to the solids' nodes, following CalculiX: a shell node with one straight fibre through the thickness moves each of its nodes freely; where walls or thicknesses meet, the fibres move
    as one rigid body that may also swell evenly. Held nodes keep only the motions with no travel of the shell node itself."""
    at = m.quads[:, Q9].ravel()
    order = np.unique(np.stack([at, conn.ravel()], 1), axis=0)
    held = np.zeros(len(m.nodes), bool)
    r, c, v, n = [], [], [], 0
    for f, dofs in m.fixed:
        if tuple(dofs) != (1, 2, 3):
            raise ValueError("only full translation supports are handled")
        held[f] = True
    for o, ids in zip(np.unique(order[:, 0]), np.split(order[:, 1], np.flatnonzero(np.diff(order[:, 0])) + 1)):
        if len(ids) <= 3 and not held[o]:
            B = np.eye(3 * len(ids))
        else:
            d = X[ids] - m.nodes[o]
            size = np.abs(d).max()
            x, y, z = d.T / size
            O, I = np.zeros(len(ids)), np.ones(len(ids))
            B = np.stack(
                [
                    np.stack(q, 1).ravel()
                    for q in ([I, O, O], [O, I, O], [O, O, I], [O, -z, y], [z, O, -x], [-y, x, O], [x, y, z])
                ],
                1,
            )[:, 3 if held[o] else 0 :]
            U, s, _ = np.linalg.svd(B, full_matrices=False)
            B = U[:, s > 1e-6 * s[0]]
        i, j = np.indices(B.shape)
        q = B != 0
        r.append((3 * ids[:, None] + np.arange(3)).ravel()[i[q]])
        c.append(n + j[q])
        v.append(B[q])
        n += B.shape[1]
    return csr_matrix((np.concatenate(v), (np.concatenate(r), np.concatenate(c))), shape=(3 * len(X), n))


def assemble(X, conn, T, block, step=400):
    """T' K T, with element matrices from block(elements): (n, 60, 60)."""
    out = 0
    for a in range(0, len(conn), step):
        e = np.arange(a, min(a + step, len(conn)))
        d = (3 * conn[e][:, :, None] + np.arange(3)).reshape(len(e), 60)
        K = csr_matrix(
            (block(e).ravel(), (np.repeat(d, 60, 1).ravel(), np.tile(d, (1, 60)).ravel())), shape=(3 * len(X),) * 2
        )
        out = out + T.T @ (K @ T)
    return out.tocsc()


def critical(m, fs, folder, n=4, solved=False):
    """For every load: the lowest n buckling factors, their shapes at the shell nodes, and the number of modes below 99.9% of the lowest one (0 shows that none was missed). solved: the static run of these loads is already in the folder."""
    folder = ccx.Path(folder)
    if not solved:
        ccx.static(m, fs, folder)
    pick, mix = ccx.independent(fs)
    M = len(m.quads)
    X, conn, _ = ccx.read_frd(folder / "case.frd", M)
    S8 = np.einsum("ci,iekab->cekab", mix, ccx.read_stress(folder / "case.dat", M, len(pick)))
    T = fibres(m, X, conn)
    lam = m.E * m.nu / (1 + m.nu) / (1 - 2 * m.nu)
    mu = m.E / 2 / (1 + m.nu)
    I = np.eye(3)
    eye = lambda A: np.einsum("enm,ab->enamb", A, I).reshape(len(A), 60, 60)
    N = [ccx.slopes(p) for p in ccx.POINTS]

    def elastic(e):
        K = 0
        for q in N:
            B, dv = ccx.gradient(q, X[conn[e]])
            K = (
                K
                + np.einsum("e,ean,ebm->enamb", dv * lam, B, B).reshape(len(e), 60, 60)
                + np.einsum("e,ebn,eam->enamb", dv * mu, B, B).reshape(len(e), 60, 60)
                + eye(np.einsum("e,ecn,ecm->enm", dv * mu, B, B))
            )
        return K

    def stress(s):
        def f(e):
            K = 0
            for k, q in enumerate(N):
                B, dv = ccx.gradient(q, X[conn[e]])
                K = K - np.einsum("e,eab,ean,ebm->enm", dv, s[e, k], B, B)
            return eye(K)

        return f

    factor = lambda A: splu(A, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0, options=dict(SymmetricMode=True))
    K = assemble(X, conn, T, elastic)
    lu = factor(K)
    solve = LinearOperator(K.shape, lu.solve)
    out = []
    if (lu.U.diagonal() <= 0).any():
        raise ccx.SolverError(f"The stiffness matrix is not positive in {folder}")
    for s in S8:
        A = assemble(X, conn, T, stress(s))
        g, v = eigsh(A, n, M=K, Minv=solve, which="LA", tol=1e-7, ncv=max(40, 6 * n), maxiter=300)
        k = np.argsort(-g)
        g, v = g[k], v[:, k]
        f = 1 / g[g > 0]
        low = int((factor((K - 0.999 * f[0] * A).tocsc()).U.diagonal() < 0).sum()) if len(f) else 0
        u = ccx.middle(m, conn, (T @ v[:, g > 0]).T.reshape(-1, len(X), 3))
        out.append((f, u / np.abs(u).max((1, 2), keepdims=True), low))
    return out


# ---- shape of the bent wing ----
def section(box, u, j):
    """Mean height change (in) and streamwise twist (deg, nose up +) of the chord line at doubled span index j."""
    D = 2 * box.lay.deep
    q = np.flatnonzero((box.ijk[:, 1] == j) & np.isin(box.ijk[:, 2], (0, D)))
    x, z = box.nodes[q, 0], u[..., q, 2]
    a = x - x.mean()
    return z.mean(-1), -np.degrees(np.arctan((z * a).sum(-1) / (a * a).sum()))


def place(box, e):
    c = box.nodes[box.corner[e]].mean(0)
    L = box.lay
    return dict(
        zone=box.names[box.zone[e]],
        x_in=round(float(c[0]), 1),
        y_in=round(float(c[1]), 1),
        chord_fraction=round(float((c[0] - L.le(c[1])) / L.chord(c[1])), 3),
        span_fraction=round(float((c[1] - box.ye[0]) / np.ptp(box.ye)), 3),
    )


def worst(box, D, ok, names):
    """Highest ratio of every check, with its case and place."""
    out = {}
    for k, v in D.items():
        v = np.where(ok, v, 0)
        c, e = np.unravel_index(v.argmax(), v.shape)
        out[k.strip("_")] = dict(
            ratio=float(v[c, e]),
            ok=bool(v[c, e] <= 1),
            quads_over=int((v.max(0) > 1).sum()),
            case=names[c],
            **place(box, e),
        )
    return out


# ---- steps ----
def cases(z, data):
    mat = S.material()
    box = sized_box(z)
    cs = loads.cases(box.lay.aircraft)
    names = [c.name for c in cs]
    m = S.model(box, mat)
    fs = forces(box, cs, mat)
    folder = WORK / "cases"
    R = patient(lambda: ccx.static(m, fs, folder))
    D = S.demands(box, R, mat)
    part = groups(box)
    ok = part["wing"]
    every = np.ones(len(ok), bool)
    near, held, balance = reactions(box, m, fs, folder)
    keys = list(D)
    A = np.array([D[k] for k in keys])
    top = A.max(0)
    e = np.arange(len(ok))
    c = top.argmax(0)
    x = [
        np.where(np.char.startswith(np.array(box.names)[box.zone], f), A[keys.index("buckling")], 0).max(1)
        for f in ("upper", "lower")
    ]
    case = int(top.max(1).argmax())
    tip, twist = section(box, R["u"], 2 * (len(box.ye) - 1))
    np.savez_compressed(
        FIELD,
        nodes=box.nodes,
        quads=box.quads,
        thickness=box.t[box.zone],
        zone=box.zone,
        zone_names=np.array(box.names),
        usable=ok,
        worst=top.max(0).astype("f4"),
        check=A[:, c, e].argmax(0).astype("i1"),
        case=c.astype("i1"),
        check_names=np.array([k.strip("_") for k in keys]),
        case_names=np.array(names),
        by_check=A.max(1).astype("f4"),
        u=R["u"][case].astype("f4"),
        u_case=names[case],
        reactions=at_joints(box, held, near),
        mode=np.zeros((0, 3)),
    )
    w = box.weight(mat["rho"])
    ideal = sum(w.values())
    w |= dict(total=ideal, with_allowance=ideal * S.M["non_optimum_factor"])
    return dict(
        quads=len(box.quads),
        weight_lb=w,
        margin_asked=z.get("margin", 1.0),
        checks=worst(box, D, every, names),
        by_part={k: worst(box, D, q, names) for k, q in part.items()},
        governing=names[case],
        balance=balance | dict(energy_gap=R["stats"]["energy_gap"]),
        solver=R["stats"],
        by_case={
            n: dict(
                worst=float(top[i].max()),
                check=keys[int(A[:, i].max(1).argmax())].strip("_"),
                upper_skin_panel=float(x[0][i]),
                lower_skin_panel=float(x[1][i]),
                tip_in=float(tip[i]),
                tip_twist_deg=float(twist[i]),
            )
            for i, n in enumerate(names)
        },
    )


def flight(n):
    return n.rsplit(", ", 1)[0]


def two(rank):
    """The two highest cases from different flight conditions."""
    a = sorted(rank, key=rank.get, reverse=True)
    return [a[0], next(n for n in a if flight(n) != flight(a[0]))]


def where(box, shape):
    n = int(np.abs(shape).max(1).argmax())
    i, j, k = box.ijk[n]
    y = box.nodes[n, 1]
    return dict(
        y_in=round(float(y), 1),
        span_fraction=round(float((y - box.ye[0]) / np.ptp(box.ye)), 3),
        chord_fraction=round(float(box.frac(i)), 3),
        face={0: "lower skin", 2 * box.lay.deep: "upper skin"}.get(int(k), "web"),
    )


def buckling(z, data):
    mat = S.material()
    box = sized_box(z)
    m = S.model(box, mat)
    by = data["cases"]["by_case"]
    pick = two({n: v["upper_skin_panel"] for n, v in by.items() if "Push" not in n}) + two(
        {n: v["lower_skin_panel"] for n, v in by.items() if "Push" in n}
    )
    cs = {c.name: c for c in loads.cases(box.lay.aircraft)}
    out, low = {}, np.inf
    fs = forces(box, [cs[n] for n in pick], mat)
    for n, (lam, shapes, missed) in zip(pick, patient(lambda: critical(m, fs, WORK / "buckle"))):
        lam = [float(q) for q in lam]
        out[n] = dict(
            factors=lam,
            modes_missed=missed,
            ok=bool(lam and lam[0] >= S.SF and not missed),
            rule_panel_factor=S.SF / by[n]["upper_skin_panel" if "Push" not in n else "lower_skin_panel"],
            where=where(box, shapes[0]) if lam else None,
        )
        print(n, out[n], flush=True)
        if lam and lam[0] < low:
            low, name, mode = lam[0], n, shapes[0]
    with np.load(FIELD) as a:
        a = dict(a)
    np.savez_compressed(FIELD, **a | dict(mode=mode.astype("f4"), mode_case=name, mode_factor=low))
    return dict(needed=S.SF, lowest=low, case=name, ok=low >= S.SF, cases=out)


def sample(box, R, c, at):
    """Stresses of one case at fixed places (chord fraction, y), read between element centres so that every mesh is read at the same points. Skins: largest principal stress in size. Spars: shear averaged over the depth."""
    n = np.array(box.names)[box.zone]
    i, j, _ = box.ijk[box.corner].min(1).T
    s, r = R["s"][c], None
    mid, r = (s[:, 0] + s[:, 1]) / 2, np.hypot((s[:, 0] - s[:, 1]) / 2, s[:, 2])
    big = np.abs(mid) + r
    yc = (box.ye[1:] + box.ye[:-1]) / 2
    sc = (box.s[1:] + box.s[:-1]) / 2
    out = {}
    for face in ("upper", "lower"):
        g = np.zeros((len(sc), len(yc)))
        q = np.char.startswith(n, face)
        g[i[q] // 2, j[q] // 2] = big[q]
        out[face + " skin"] = RegularGridInterpolator((sc, yc), g, bounds_error=False, fill_value=None)(at)
    y = np.unique(at[:, 1])
    web = []
    for b in range(0, box.lay.bays + 1, 2):
        q = np.char.find(n, "spar") > 0
        q &= box.ijk[box.corner][:, :, 0].max(1) == 2 * b * box.lay.per_bay
        q &= box.ijk[box.corner][:, :, 0].min(1) == 2 * b * box.lay.per_bay
        web.append(np.interp(y, yc, np.bincount(j[q] // 2, np.abs(s[q, 2]), len(yc)) / box.lay.deep))
    return out | {"spar shear": np.array(web)}, y


def regions(V, at, y, box):
    out = {}
    f = lambda v: (np.asarray(v) - box.ye[0]) / np.ptp(box.ye)
    for k, v in V.items():
        p = f(at[:, 1]) if "skin" in k else np.broadcast_to(f(y), v.shape)
        for a, b in ((0, 0.2), (0.2, 0.4), (0.4, 0.6), (0.6, 0.8), (0.8, 1)):
            q = v[(p >= a) & (p < b)]
            out[f"{k} {a}-{b}"] = dict(peak_ksi=float(q.max() / 1e3), p95_ksi=float(np.percentile(q, 95) / 1e3))
    return out


def mesh_one(z, kw, pick, folder, tries):
    mat = S.material()
    base = sized_box(z)
    box = sized_box(z, **kw)
    m = S.model(box, mat)
    fs = forces(box, pick, mat)
    R = patient(lambda: ccx.static(m, fs, folder), tries)
    D = S.demands(box, R, mat)
    part = groups(box)
    near, held, balance = reactions(box, m, fs, folder)
    P = at_joints(box, held, near)
    names = [c.name for c in pick]
    s, y = np.meshgrid(
        (base.s[1:] + base.s[:-1]) / 2, np.linspace(base.ye[0] + CLEAR, base.ye[-1] - 3, 60), indexing="ij"
    )
    at = np.column_stack([s.ravel(), y.ravel()])
    vm = np.maximum(R["vm_top"], R["vm_bottom"])
    out = dict(
        mesh=dict(per_bay=box.lay.per_bay, size=box.lay.size, deep=box.lay.deep),
        quads=len(box.quads),
        first_row_in=float(box.ye[1] - box.ye[0]),
        pad_in=float(
            box.nodes[box.corner[np.char.find(np.array(box.names)[box.zone], " J") > 0]][:, :, 1].max(initial=box.ye[0])
            - box.ye[0]
        ),
        memory_mb=R["stats"]["memory_mb"],
        balance=balance | dict(energy_gap=R["stats"]["energy_gap"]),
        cases={},
    )
    fields = []
    for c, n in enumerate(names):
        V, yy = sample(box, R, c, at)
        fields.append(V)
        one = lambda q: {k.strip("_"): float(np.where(q, v[c], 0).max()) for k, v in D.items()}  # noqa: F821  (D is deleted only after the loop)
        tip, tw = section(box, R["u"][c], 2 * (len(box.ye) - 1))
        out["cases"][n] = dict(
            tip_in=float(tip),
            tip_twist_deg=float(tw),
            regions=regions(V, at, yy, box),
            ratios={k: one(q) for k, q in part.items()},
            wing_peaks=worst(box, {k: v[c : c + 1] for k, v in D.items()}, part["wing"], [n]),
            joint_row_peak_vm_ksi=float(vm[c][part["joint row"]].max() / 1e3),
            joint_row_mean_vm_ksi=float(
                np.average(vm[c][part["joint row"]], weights=box.area[part["joint row"]]) / 1e3
            ),
            joint_lb={
                f"spar {j} {s}": P[c, a, b].tolist()
                for a, j in enumerate(box.lay.joints)
                for b, s in enumerate(("upper", "lower"))
            },
        )
    del R, D
    for n, (lam, v, missed) in zip(names, patient(lambda: critical(m, fs, folder, 3, solved=True), tries)):
        out["cases"][n] |= dict(
            buckling=[float(q) for q in lam],
            modes_missed=missed,
            buckling_place=place(box, int(np.linalg.norm(v[0], axis=1)[box.quads].mean(1).argmax())),
        )
    return out, fields


def reread(m, fs, folder):
    """Stresses of a static run already in the folder."""
    folder = ccx.Path(folder)
    pick, mix = ccx.independent(fs)
    n = len(m.quads)
    X, conn, U = ccx.read_frd(folder / "case.frd", n)
    T = ccx.read_stress(folder / "case.dat", n, len(pick))
    return ccx.recover(m, X, conn, np.einsum("ci,ijk->cjk", mix, U), np.einsum("ci,i...->c...", mix, T))


def spans(box):
    """Which wall every quad lies in, and the two intervals it covers there: skins chord fraction and y, spars height and y, ribs chord fraction and height."""
    q = box.ijk[box.corner]
    lo, hi = q.min(1), q.max(1)
    D = 2 * box.lay.deep
    f = [box.frac, box.grid, lambda k: k / D]
    wall, u = [], []
    for a, b, k in zip(lo, hi, box.kind[box.zone]):
        flat, i, j = dict(skin=(2, 0, 1), spar=(0, 2, 1), rib=(1, 0, 2))[str(k)]
        wall.append((str(k), round(float(f[flat](a[flat])), 4)))
        u.append([f[i](a[i]), f[i](b[i]), f[j](a[j]), f[j](b[j])])
    return wall, np.array(u, float)


def averaging(base, box):
    """Matrix that averages quads of a fine mesh over every quad of the base mesh, weighted by overlap."""
    (w0, a), (w1, b) = spans(base), spans(box)
    r, c, v = [], [], []
    for w in set(w0):
        i, j = (np.array([n for n, x in enumerate(l) if x == w]) for l in (w0, w1))
        cut = lambda k: (
            np.clip(
                np.minimum(a[i, None, k + 1], b[None, j, k + 1]) - np.maximum(a[i, None, k], b[None, j, k]), 0, None
            )
            / (a[i, k + 1] - a[i, k])[:, None]
        )
        q = cut(0) * cut(2)
        m, n = np.nonzero(q > 1e-9)
        r.append(i[m])
        c.append(j[n])
        v.append(q[m, n])
    return csr_matrix((np.concatenate(v), (np.concatenate(r), np.concatenate(c))), shape=(len(w0), len(w1)))


def panels(base):
    """Matrix that averages base quads over a whole panel width: spar to spar for skins (two bays where every second spar is gone), full depth for webs."""
    wall, u = spans(base)
    L = base.lay
    rib = L.y_rib()[L.half_from]
    i = base.ijk[base.corner].min(1)[:, 0] // 2
    key = {}
    for n, ((k, at), x) in enumerate(zip(wall, u)):
        key.setdefault(
            (k, at, round(x[2], 3), int(i[n] // (L.per_bay * (2 if x[2] >= rib - 1e-6 else 1))))
            if k == "skin"
            else (k, at, round(x[2], 3))
            if k == "spar"
            else (k, at, int(i[n])),
            [],
        ).append(n)
    g = list(key.values())
    return csr_matrix(
        (
            np.concatenate([np.full(len(q) ** 2, 1 / len(q)) for q in g]),
            (np.concatenate([np.repeat(q, len(q)) for q in g]), np.concatenate([np.tile(q, len(q)) for q in g])),
        ),
        shape=(len(wall),) * 2,
    )


def patch(z, names):
    """The finest mesh, still in the mesh folder, judged by stresses averaged over patches of one sizing-mesh element; the panel rule over a whole panel width. Also how much of it is over 1 without averaging."""
    mat = S.material()
    base = sized_box(z)
    cs = [c for n in names for c in loads.cases(base.lay.aircraft) if c.name == n]
    box = sized_box(z, **MESHES["fine"])
    m = S.model(box, mat)
    fs = forces(box, cs, mat)
    R = reread(m, fs, WORK / "mesh")
    raw = S.demands(box, R, mat)
    W = averaging(base, box)
    mean = lambda W, v: np.stack([W @ q for q in v])
    full = lambda s, b: dict(
        s=s,
        **{
            k: np.sqrt((q := s + g * b)[..., 0] ** 2 - q[..., 0] * q[..., 1] + q[..., 1] ** 2 + 3 * q[..., 2] ** 2)
            for k, g in (("vm_top", 1), ("vm_bottom", -1))
        },
    )
    s, b = mean(W, R["s"]), mean(W, R["sb"])
    D = S.demands(base, full(s, b), mat)
    P = panels(base)
    D["buckling"] = S.demands(base, full(mean(P, s), mean(P, b)), mat)["buckling"]
    part = groups(base)
    fine = groups(box)
    skin = box.kind[box.zone] == "skin"
    share = lambda k, q: float(100 * box.area[q & (raw[k].max(0) > 1)].sum() / box.area[q].sum())
    hot = raw["yield_"].max(0)
    zone = np.array(box.names)[box.zone]
    return dict(
        patch="half a bay by 5.28 in; webs half depth by 5.28 in; panel rule: whole panel width or depth",
        cases=names,
        outside_joint_row={
            k: worst(base, D, part["wing"] | part["root rib"], names)[k] for k in (x.strip("_") for x in D)
        },
        joint_row=worst(base, D, part["joint row"], names),
        unaveraged_outside=worst(box, raw, fine["wing"] | fine["root rib"], names),
        unaveraged_joint_row=worst(box, raw, fine["joint row"], names),
        percent_area_over_1={
            k.strip("_"): dict(
                skin=share(k, skin),
                web=share(k, ~skin),
                skin_outside_joint_row=share(k, skin & ~fine["joint row"]),
                web_outside_joint_row=share(k, ~skin & ~fine["joint row"]),
            )
            for k in raw
        },
        yield_over_1={
            str(n): dict(
                ratio=float(hot[zone == n].max()),
                percent_of_zone=float(100 * box.area[(zone == n) & (hot > 1)].sum() / box.area[zone == n].sum()),
                **{k: v for k, v in place(box, int(np.where(zone == n, hot, 0).argmax())).items() if "fraction" in k},
            )
            for n in np.unique(zone[hot > 1])
        },
    )


def mesh(z, data):
    by = data["cases"]["by_case"]
    first = data["cases"]["governing"]
    second = data["buckling"]["case"]
    if second == first or "Push" in second:
        second = max((n for n in by if flight(n) != flight(first)), key=lambda n: by[n]["worst"])
    names = [first, second] + [
        n for n in [max((n for n in by if "Pull-up" in n), key=lambda n: by[n]["worst"])] if n not in (first, second)
    ]
    pick = [c for n in names for c in loads.cases(layout(z).aircraft) if c.name == n]
    out, fields, short = {}, {}, {}
    for tag, kw in MESHES.items():
        try:
            out[tag], fields[tag] = mesh_one(z, kw, pick, WORK / "mesh", 8 if tag in ("coarse", "sizing") else 3)
            print(tag, {k: v for k, v in out[tag].items() if k != "cases"}, flush=True)
        except (MemoryError, ccx.SolverError) as e:
            short[tag] = str(e)[:300]
            print(tag, "not solved:", short[tag], flush=True)
    a, b = list(out)[-2:]
    ch = lambda p, q: 100 * (q / p - 1) if p else None
    change = {}
    for c, n in enumerate(names):
        p, q = out[a]["cases"][n], out[b]["cases"][n]
        r = change[n] = dict(
            tip_in=ch(p["tip_in"], q["tip_in"]),
            tip_twist_deg=ch(p["tip_twist_deg"], q["tip_twist_deg"]),
            buckling=ch(p["buckling"][0], q["buckling"][0]) if p["buckling"] and q["buckling"] else None,
            **{k: ch(p[k], q[k]) for k in ("joint_row_peak_vm_ksi", "joint_row_mean_vm_ksi")},
        )
        r["regions"] = {
            k: {s: ch(p["regions"][k][s], q["regions"][k][s]) for s in ("peak_ksi", "p95_ksi")} for k in p["regions"]
        }
        r["point_by_point_rms"] = {
            k: float(100 * np.sqrt(np.mean((fields[b][c][k] - fields[a][c][k]) ** 2) / np.mean(fields[b][c][k] ** 2)))
            for k in fields[b][c]
        }
        r["ratios"] = {g: {k: ch(p["ratios"][g][k], q["ratios"][g][k]) for k in p["ratios"][g]} for g in p["ratios"]}
    return dict(clear_in=CLEAR, compared=[a, b], change_percent=change, meshes=out, not_solved=short) | (
        dict(patch=patch(z, names)) if "fine" in out else {}
    )


def limit(out, deeper):
    """Estimate of the factor on an endlessly fine mesh. Along the chord and along the span the error is taken as C / n^p, fitted to n = 1, 2, 3; the change from two to three elements through the webs gets the mean p. The three corrections are added."""
    g = lambda i: out[list(out)[i]]["factors"][0]
    f = g(3)
    tail = lambda p: 3**-p / (2**-p - 3**-p)
    fit = lambda a, b, c: brentq(lambda p: (1 - 2**-p) / (2**-p - 3**-p) - (a - b) / (b - c), 0.3, 8)
    p = fit(g(2), f, g(4)), fit(g(1), f, g(5))
    P = sum(p) / 2
    steps = dict(
        chord=(g(4) - f) * (1 + tail(p[0])), span=(g(5) - f) * (1 + tail(p[1])), web_depth=(deeper - f) * (1 + tail(P))
    )
    return dict(
        estimate=f + sum(steps.values()),
        start=f,
        corrections=steps,
        order=p,
        lowest_computed=min(deeper, *(v["factors"][0] for v in out.values())),
        three_through_webs=deeper,
    )


def rule_there(z, c, at):
    """The sizing's hand rule (long simply supported panel) near the place of the mode: at the nearest skin quad, the lowest within a panel or so, and with stress averaged over the whole panel width."""
    mat = S.material()
    box = sized_box(z)
    m = S.model(box, mat)
    R = patient(lambda: ccx.static(m, forces(box, c, mat), WORK / "finer"))
    P = panels(box)
    one = lambda q: S.SF / S.demands(box, q, mat)["buckling"][0]
    a = one(R)
    b = one({k: np.stack([P @ v for v in R[k]]) for k in ("s", "vm_top", "vm_bottom")})
    x = box.nodes[box.corner].mean(1)
    r = np.hypot(x[:, 0] - at["x_in"], x[:, 1] - at["y_in"])
    r[~np.char.startswith(np.array(box.names)[box.zone], at["zone"][:5])] = 1e9
    near = r < 12
    return dict(
        at_mode=float(a[r.argmin()]),
        lowest_within_12_in=float(a[near].min()),
        panel_average_at_mode=float(b[r.argmin()]),
        panel_average_lowest_within_12_in=float(b[near].min()),
    )


def finer(z, data):
    """Lowest buckling factor of the worst case as the skin mesh is refined along the chord and along the span separately, two elements through the webs."""
    mat = S.material()
    name = data["buckling"]["case"]
    c = [c for c in loads.cases(layout(z).aircraft) if c.name == name]
    out = {}
    for a, b in FINER:
        box = sized_box(z, per_bay=a, size=b, deep=2)
        k = f"{a} a bay, {box.ye[1] - box.ye[0]:.2f} in"
        try:
            lam, v, missed = patient(lambda: critical(S.model(box, mat), forces(box, c, mat), WORK / "finer", 2), 3)[0]
            out[k] = dict(
                quads=len(box.quads),
                factors=[float(q) for q in lam],
                modes_missed=missed,
                **place(box, int(np.linalg.norm(v[0], axis=1)[box.quads].mean(1).argmax())),
            )
        except (MemoryError, ccx.SolverError) as e:
            out[k] = dict(quads=len(box.quads), factors=[], failed=str(e)[:200])
        print(k, out[k], flush=True)
    return conclude(z, data, dict(case=name, needed=S.SF, meshes=out), c)


def conclude(z, data, r, c):
    out = r["meshes"]
    deeper = data["mesh"]["meshes"].get("fine", {}).get("cases", {}).get(r["case"], {}).get("buckling")
    if deeper and all(v["factors"] for v in out.values()):
        r["limit"] = limit(out, deeper[0])
        r["ok"] = r["limit"]["estimate"] >= S.SF
    return r | dict(hand_rule=rule_there(z, c, list(out.values())[-1]))


def shape_kind(box, v):
    """Bending, torsion or fore-and-aft, by which tip motion is larger."""
    z, t = section(box, v, 2 * (len(box.ye) - 1))
    q = box.ijk[:, 1] == box.ijk[:, 1].max()
    x = np.abs(v[q, 0]).mean()
    turn = abs(np.radians(t)) * np.ptp(box.nodes[q, 0]) / 2
    return max((abs(z), "bending"), (turn, "torsion"), (x, "fore and aft"))[1]


def frequency(z, data, factor=None, n=4):
    """Held rigidly at the joints. factor: real box weight over ideal shell weight; default 840 lb (published F-16 box) over the baseline box sized by the same rules."""
    mat = S.material()
    box = sized_box(z)
    m = S.model(box, mat)
    note = "given"
    if factor is None:
        try:
            factor, note = (
                S.M["f16_check"]["torque_box_lb"] / sum(sizing("b_dur")["weight_lb"].values()),
                "840 lb over b_dur",
            )
        except FileNotFoundError:
            factor, note = S.M["non_optimum_factor"], "non_optimum_factor (no b_dur)"
    own, flaps, fuel = (
        box.structure_mass(mat["rho"]),
        S.hung(box),
        box.fluid(max(c.wing_fuel_lb for c in loads.cases(box.lay.aircraft))),
    )
    out = dict(factor=factor, factor_from=note)
    for name, w in (
        ("ideal structure", None),
        ("structure", own * (factor - 1)),
        ("structure and flaps", own * (factor - 1) + flaps),
        ("structure, flaps and full wing fuel", own * (factor - 1) + flaps + fuel),
    ):
        hz, v = patient(lambda: ccx.frequency(m, WORK / "frequency", n, None if w is None else w / G))
        out[name] = dict(
            weight_lb=float(own.sum() + (0 if w is None else w.sum())),
            hz=[float(q) for q in hz],
            kind=[shape_kind(box, q) for q in v],
        )
        print(name, out[name], flush=True)
    return out


def titanium(t=1.0):
    q = yaml.safe_load((d.ROOT / "data/materials.yaml").read_text(encoding="utf8"))["ti_6al_4v_annealed_plate"]
    r = next(r for r in q["by_thickness"] if t <= r["thickness_max_in"])
    a = lambda *k: min(r[f"{n}_ksi"]["A"] for n in k) * 1e3
    return dict(
        Ftu=a("Ftu_L", "Ftu_LT"),
        Fty=a("Fty_L", "Fty_LT"),
        Fsu=a("Fsu"),
        rho=q["constants"]["density_lb_in3"]["value"],
        bearing={1.5: (a("Fbru_eD_1_5"), a("Fbry_eD_1_5")), 2.0: (a("Fbru_eD_2_0"), a("Fbry_eD_2_0"))},
    )


def lug(P, mat):
    """Lightest lug and pin for a limit load P (lb): one lug between two cheeks of half its thickness, pin in double shear. Ultimate load is P x 1.5 x 1.15, yield load P x 1.15.
    Lug: bearing, tension beside the hole, shear-out along the two 40 degree planes. Pin: shear and bending together, arm = a quarter of the lug plus half a cheek."""
    U, Y = P * S.SF * FITTING, P * FITTING
    best = None
    for D in np.arange(0.5, 3.01, 0.125):
        for r in (1.5, 2.0):
            Fbru, Fbry = mat["bearing"][r]
            need = {
                "bearing": U / D / Fbru,
                "bearing yield": Y / D / Fbry,
                "net tension": U / ((2 * r - 1) * D * mat["Ftu"] * NET),
                "net yield": Y / ((2 * r - 1) * D * mat["Fty"]),
                "shear-out": U / (2 * (r * D - D / 2 * np.cos(np.radians(40))) * mat["Fsu"]),
            }
            t = max(0.25, np.ceil(max(need.values()) * 16 - 1e-9) / 16)
            rs = U / 2 / (np.pi * D * D / 4) / BOLT["Fsu"]
            rb = U / 2 * (t / 4 + t / 4) * 32 / np.pi / D**3 / BOLT["Fb"]
            pin = 1 / np.hypot(rs, rb)
            if pin < 1:
                continue
            W = 2 * r * D
            own = (W * W * 1.0 + np.pi * W * W / 8 - np.pi * D * D / 4) * t * mat["rho"]
            bolt = (
                np.pi / 4 * D * D * (2 * t + 1.5 * D) * BOLT["rho"]
            )  # shank of one width behind the hole; head and nut as 1.5 diameters
            if best is None or 2 * own + bolt < best["total_lb"]:
                best = dict(
                    limit_lb=P,
                    ultimate_lb=U,
                    bolt_in=float(D),
                    lug_in=float(t),
                    width_in=float(W),
                    edge_over_d=r,
                    margins={k: float(t / v - 1) for k, v in need.items()} | dict(pin=float(pin - 1)),
                    wing_side_lb=float(own + bolt),
                    total_lb=float(2 * own + bolt),
                )
    return best


def joints(z, data):
    with np.load(FIELD) as a:
        P = a["reactions"]
        names = list(a["case_names"])
    box = sized_box(z)
    depth = [
        float(box.depth[(box.ijk[:, 1] == 0) & (box.ijk[:, 0] == 2 * b * box.lay.per_bay)].max())
        for b in box.lay.joints
    ]
    size = np.linalg.norm(P, axis=-1)
    g = names.index(data["cases"]["governing"])
    out = {}
    for n, b in enumerate(box.lay.joints):
        for s, face in enumerate(("upper", "lower")):
            c = int(size[:, n, s].argmax())
            fit = lambda q: q is not None and 4 * q["lug_in"] <= depth[n]
            best = lug(float(size[c, n, s]), titanium())
            pair, three = (lug(float(size[c, n, s]) / q, titanium()) for q in (2, 3))
            out[f"spar {b} {face}"] = dict(
                governing_case=dict(zip(("aft", "outboard", "up"), P[g, n, s].tolist())),
                largest_case=names[c],
                largest_case_lb=dict(zip(("aft", "outboard", "up"), P[c, n, s].tolist())),
                check=best,
                fits=fit(best),
                two_pins_each=pair,
                two_pins_fit=fit(pair),
                **({} if fit(pair) else dict(three_pins_each=three, three_pins_fit=fit(three))),
                box_depth_in=depth[n],
            )  # upper and lower stacks, each two lug thicknesses, must fit in the depth of the box
    share = P[g, ..., 2].sum(1) / P[g, ..., 2].sum()
    w = sum(v["check"]["wing_side_lb"] for v in out.values() if v["check"])
    ideal = data["cases"]["weight_lb"]["with_allowance"]
    return dict(
        case=names[g],
        meaning="limit force of the body on the wing, lb; web forces shared to the upper and lower fitting by height",
        vertical_share=share.tolist(),
        total_lb=P[g].sum((0, 1)).tolist(),
        fittings=out,
        factors=dict(ultimate=S.SF, fitting=FITTING, net_tension_efficiency=NET),
        lug="Ti-6Al-4V annealed plate, data/materials.yaml",
        bolt=BOLT,
        wing_side_lb=w,
        both_sides_lb=sum(v["check"]["total_lb"] for v in out.values() if v["check"]),
        allowance_lb=S.M["root_fitting_fraction"] * ideal,
        note="Four rigid supports; a flexible body would share the load differently. The resultant of all three forces is put on one pin. two_pins_each and three_pins_each: the same fitting with its load shared equally between that many pins, weights per pin. Fatigue, prying and bushings not checked.",
    )


def twist(z, data):
    """Twist of the streamwise chord in the 9 g cases, re-solved here; negative is nose down (washout)."""
    mat = S.material()
    box = sized_box(z)
    cs = [c for c in loads.cases(box.lay.aircraft) if c.nz == loads.NZ and "full fuel" in c.name]
    R = patient(lambda: ccx.static(S.model(box, mat), forces(box, cs, mat), WORK / "twist"))
    J = range(0, 2 * len(box.ye) - 1, 2)
    y = box.ye
    c = box.lay.chord(y)
    out = {}
    for n, k in enumerate(cs):
        a = np.array([section(box, R["u"][n], j) for j in J]).T
        mean = np.trapezoid(a[1] * c, y) / np.trapezoid(c, y)
        out[k.name] = dict(
            alpha_deg=k.alpha_deg,
            twist_deg=a[1].tolist(),
            height_in=a[0].tolist(),
            mean_deg=float(mean),
            relief_percent_of_alpha=float(-100 * mean / k.alpha_deg),
        )
    return dict(
        y_in=y.tolist(),
        cases=out,
        note="Screening from rigid-wing pressures, one pass: the loads were not recalculated on the bent wing. Washout moves lift inboard, so rigid loads should overstate bending. FLUTTER IS NOT CHECKED, nor divergence, aileron reversal or gust response.",
    )


def run(tag=TAG, redo=()):
    z = sizing(tag)
    key = dict(tag=tag, zones={k: v["t"] for k, v in z["zones"].items()}, layout=z["layout"])
    data = json.loads(OUT.read_text(encoding="utf8")) if OUT.exists() else {}
    key = json.loads(json.dumps(key))
    if data.get("sizing") != key:
        data = dict(sizing=key)
    for s in set(redo) | ({"buckling", "joints"} if "cases" in redo else set()):
        data.pop(s, None)  # the field file is written by cases and completed by buckling
    for s in STEPS:
        if s in data:
            continue
        t = time.time()
        print("==", s, flush=True)
        data[s] = globals()[s](z, data)
        data[s]["seconds"] = round(time.time() - t)
        OUT.write_text(json.dumps(data, indent=1), encoding="utf8")
        print(s, "done in", data[s]["seconds"], "s", flush=True)
    for s in ("frequency", "twist", "finer"):
        shutil.rmtree(WORK / s, ignore_errors=True)
    return data


if __name__ == "__main__":
    a = sys.argv[1:]
    k = a.index("--redo") if "--redo" in a else len(a)
    r = run(*(a[:k] or [TAG]), redo=a[k + 1 :])
    for k, v in r["cases"]["checks"].items():
        print(f"{k:12s}{v['ratio']:7.3f} {'ok  ' if v['ok'] else 'FAIL'} {v['zone']}, {v['case']}")
    q = r["finer"]
    print(
        "whole-wing buckling, estimated for an endlessly fine mesh",
        round(q["limit"]["estimate"], 2) if "limit" in q else "not available",
        "hand rule",
        round(q["hand_rule"]["lowest_within_12_in"], 2),
    )
    print(
        "whole-wing buckling",
        round(r["buckling"]["lowest"], 2),
        "needed",
        r["buckling"]["needed"],
        r["buckling"]["case"],
    )
