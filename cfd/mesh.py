"""Half-aircraft inviscid mesh from the CAD STEP file. Run: python -m cfd.mesh baseline medium

Output is an SU2 mesh in feet with x aft, y to the right, z up. Markers: airframe, duct (inside of inlet and nozzle, not counted in
the forces), engine_face, nozzle_face, base (rim around the nozzle, not counted either), symmetry, farfield.
"""

import json
import sys
import time
import numpy as np
from cad import dimensions as d
from cad.variant import spec

STEP = dict(baseline=d.ROOT / "cad/f16_class_baseline.step", larger=d.ROOT / "cad/f16_class_larger_wing.step")
LEVEL = dict(coarse=1.0, medium=0.6, fine=0.4)  # multiplies every element size
OUT = d.ROOT / "runs/mesh"
STRAKE = ""
RADIUS = 6000.0  # far field, inches: about 10 aircraft lengths


def write_su2(path, P, tets, faces):
    with open(path, "w") as f:
        f.write(f"NDIME= 3\nNELEM= {len(tets)}\n")
        np.savetxt(f, np.c_[np.full(len(tets), 10), tets], "%d")
        f.write(f"NPOIN= {len(P)}\n")
        np.savetxt(f, P, "%.10g")
        f.write(f"NMARK= {len(faces)}\n")
        for n, t in faces.items():
            f.write(f"MARKER_TAG= {n}\nMARKER_ELEMS= {len(t)}\n")
            np.savetxt(f, np.c_[np.full(len(t), 5), t], "%d")


def build(name, level="medium"):
    import gmsh

    k = LEVEL[level]
    vals = d.evaluate(d.variables(spec() if name == "larger" else d.load()))
    t0 = time.time()
    gmsh.initialize(["", "-nopopup"], interruptible=False)
    try:
        opt = gmsh.option.setNumber
        opt("General.Terminal", 0)
        gmsh.option.setString("Geometry.OCCTargetUnit", "INCH")
        opt("General.NumThreads", 4)
        occ = gmsh.model.occ
        body = occ.importShapes(str(STEP[name]))
        body = [b for b in body if b[0] == 3]
        ball = occ.addSphere(0, 100, 330, RADIUS)
        box = occ.addBox(0, -2 * RADIUS, -2 * RADIUS, 2 * RADIUS, 4 * RADIUS, 4 * RADIUS)
        air, _ = occ.intersect([(3, ball)], [(3, box)])
        air, _ = occ.cut(air, body)
        occ.synchronize()
        if len(air) != 1:
            raise RuntimeError(f"expected one air volume, got {air}")
        tag = {n: [] for n in ("airframe", "duct", "engine_face", "nozzle_face", "base", "symmetry", "farfield")}
        info = {}
        for _, s in gmsh.model.getEntities(2):
            x0, y0, z0, x1, y1, z1 = gmsh.model.getBoundingBox(2, s)
            c = occ.getCenterOfMass(2, s)
            flat = z1 - z0 < 0.1
            if x1 < 0.01:
                q = "symmetry"
            elif max(x1, y1, z1) > 1000:
                q = "farfield"
            elif flat and abs(c[2] - vals["Q02_z"]) < 0.2:
                q = "engine_face"
            elif flat and abs(c[2] - min(vals["X00_z"], vals["X01_z"])) < 0.2:
                q = "nozzle_face"
            elif flat and abs(c[2] - max(vals["X00_z"], vals["X01_z"])) < 0.2:
                q = "base"
            elif inside(s, gmsh, vals):
                q = "duct"
            else:
                q = "airframe"
            tag[q].append(s)
            info[s] = (q, round(occ.getMass(2, s) / 144, 2))
        sizes(gmsh, tag, vals, k)
        gmsh.model.mesh.generate(2)
        print(f"{time.time() - t0:.0f}s surface mesh", flush=True)
        opt("Mesh.Algorithm3D", 10)
        gmsh.model.mesh.generate(3)
        gmsh.model.mesh.optimize("Netgen") if "--netgen" in sys.argv else None
        ids, xyz, _ = gmsh.model.mesh.getNodes()
        P = xyz.reshape(-1, 3)
        tets = gmsh.model.mesh.getElementsByType(4)[1].astype(int)
        idx = np.full(int(ids.max()) + 1, -1)
        used = np.unique(tets)
        pos = np.zeros(int(ids.max()) + 1, int)
        pos[ids.astype(int)] = np.arange(len(ids))
        idx[used] = np.arange(len(used))
        P = P[pos[used]]
        T = idx[tets].reshape(-1, 4)
        F = {
            n: idx[np.concatenate([gmsh.model.mesh.getElementsByType(2, s)[1] for s in v]).astype(int)].reshape(-1, 3)
            for n, v in tag.items()
        }
        q = gmsh.model.mesh.getElementQualities(gmsh.model.mesh.getElementsByType(4)[0], "minSICN")
    finally:
        gmsh.finalize()
    P = P[:, [2, 0, 1]] / 12
    vol = np.einsum("ij,ij->i", np.cross(P[T[:, 1]] - P[T[:, 0]], P[T[:, 2]] - P[T[:, 0]]), P[T[:, 3]] - P[T[:, 0]]) / 6
    flip = vol < 0
    T[flip] = T[flip][:, [1, 0, 2, 3]]
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / f"{name}_{level}.su2"
    write_su2(path, P, T, F)
    area = {
        n: float(np.linalg.norm(np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]]), axis=1).sum() / 2)
        for n, t in F.items()
    }
    r = dict(
        nodes=len(P),
        tets=len(T),
        min_quality=float(q.min()),
        low_quality=int((q < 0.05).sum()),
        half_area_ft2=area,
        triangles={n: len(t) for n, t in F.items()},
        seconds=round(time.time() - t0),
        faces={str(k): v for k, v in info.items() if v[0] not in ("airframe",)},
    )
    path.with_suffix(".json").write_text(json.dumps(r, indent=1))
    return r


def inside(s, gmsh, vals):
    """True for the walls of the inlet duct and nozzle cavity: faces whose centre lies within the duct radius, facing inwards."""
    x0, y0, z0, x1, y1, z1 = gmsh.model.getBoundingBox(2, s)
    lip, face = vals["Q00_z"], vals["Q02_z"]
    a, b = sorted((vals["X00_z"], vals["X01_z"]))
    duct = abs(z0 - lip) < 1 and abs(z1 - face) < 1 and y1 <= max(vals["Q00_t"], vals["Q01_t"], vals["Q02_t"]) + 1
    return duct or (abs(z0 - a) < 0.5 and abs(z1 - b) < 0.5 and x1 <= max(vals["X00_w"], vals["X01_w"]) + 2)


def sizes(gmsh, tag, vals, k):
    """Element sizes in inches: fine at the wing and tail edges, growing away from the surface."""
    f = gmsh.model.mesh.field
    opt = gmsh.option.setNumber
    edges = []
    for _, c in gmsh.model.getEntities(1):  # leading, trailing and tip edges of the lifting surfaces
        up, _ = gmsh.model.getAdjacencies(1, c)
        x0, y0, z0, x1, y1, z1 = gmsh.model.getBoundingBox(1, c)
        strake = (
            z1 - z0 > 60 and x1 < 60 and x1 > 20 and 95 < (y0 + y1) / 2 < 107 and "strake" in STRAKE
        )  # its sharp side edge sheds a vortex well ahead of the wing
        if (x0 > 40 or strake) and any(s in tag["airframe"] for s in up):
            edges.append(c)
    skin = tag["airframe"] + tag["duct"] + tag["engine_face"] + tag["nozzle_face"] + tag["base"]
    out = []
    for ents, kind, near, slope in ((edges, "CurvesList", 1.0, 0.16), (skin, "SurfacesList", 5.0, 0.22)):
        a = f.add("Distance")
        f.setNumbers(a, kind, ents)
        f.setNumber(a, "Sampling", 200 if kind == "CurvesList" else 60)
        b = f.add("MathEval")
        f.setString(b, "F", f"{near * k}+{slope}*F{a}")
        out.append(b)
    m = f.add("Min")
    f.setNumbers(m, "FieldsList", out)
    f.setAsBackgroundMesh(m)
    for n, v in (
        ("Mesh.MeshSizeExtendFromBoundary", 0),
        ("Mesh.MeshSizeFromPoints", 0),
        ("Mesh.MeshSizeFromCurvature", 16 / k),
        ("Mesh.MeshSizeMin", 0.35 * k),
        ("Mesh.MeshSizeMax", 1200),
        ("Mesh.Algorithm", 6),
        ("Mesh.Optimize", 1),
    ):
        opt(n, v)


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if not x.startswith("-")]
    print(json.dumps(build(*a), indent=1))
