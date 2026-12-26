"""Check the exported shape against NASA's numbers without using SolidWorks. Run: python -m cad.check

Reads cad/f16_class_baseline.step with Gmsh (an independent reader), plus the face areas SolidWorks reported in cad/measured.json.
"""

import json
import numpy as np
from . import dimensions as d
from .preview import closed

CUTS = (70.0, 100.0, 130.0, 160.0)  # wing buttlines, inches
STEP = d.ROOT / "cad/f16_class_baseline.step"
# How SolidWorks' features are grouped into NASA's components. Mirrored parts count twice.
# NASA's fin area (0.572 ft2, model) is more than twice the exposed fin planform (0.243 ft2), so it must include the fairing below it.
FUSELAGE = ("Main body", "Canopy", "Inlet body", "Strakes and shelf", "Probe")


def solid():
    """Volume, area, extents (inches) and a triangle mesh of the STEP file."""
    import gmsh

    gmsh.initialize(["", "-nopopup"], interruptible=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setString("Geometry.OCCTargetUnit", "INCH")
        occ = gmsh.model.occ
        occ.importShapes(str(STEP))
        occ.synchronize()
        vols, faces = gmsh.model.getEntities(3), gmsh.model.getEntities(2)
        out = dict(solids=len(vols), faces=len(faces), area_ft2=sum(occ.getMass(*f) for f in faces) / 144)
        # a closed solid: every edge is shared by exactly two faces
        count = {}
        for f in faces:
            for e in gmsh.model.getBoundary([f], combined=False, oriented=False):
                count[e] = count.get(e, 0) + 1
        out["open_edges"] = sum(1 for e, n in count.items() if n != 2)
        signs = np.concatenate([[np.sign(t)] for _, t in gmsh.model.getBoundary(vols, oriented=True)])
        order = [abs(t) for _, t in gmsh.model.getBoundary(vols, oriented=True)]
        gmsh.option.setNumber("Mesh.MeshSizeMin", 1.0)
        gmsh.option.setNumber("Mesh.MeshSizeMax", 8.0)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 24)
        gmsh.model.mesh.generate(2)
        ids, xyz, _ = gmsh.model.mesh.getNodes()
        P = xyz.reshape(-1, 3)
        idx = np.zeros(int(ids.max()) + 1, int)
        idx[ids.astype(int)] = np.arange(len(ids))
        t = [gmsh.model.mesh.getElementsByType(2, f[1])[1] for f in faces]
        F = idx[np.concatenate(t).astype(int)].reshape(-1, 3)
        sg = dict(zip(order, signs))
        w = np.concatenate([np.full(len(q) // 3, sg[f[1]]) for q, f in zip(t, faces)])
        c = P[F]
        out["mesh_volume_ft3"] = abs((w * np.einsum("ij,ij->i", c[:, 0], np.cross(c[:, 1], c[:, 2]))).sum()) / 6 / 1728
        T = P[F]
        out["mesh_area_ft2"] = np.linalg.norm(np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]), axis=1).sum() / 288
        out["low"], out["high"] = P.min(0), P.max(0)
        gmsh.model.mesh.clear()
        cuts = {}
        gmsh.option.setNumber("Mesh.MeshSizeMin", 0.02)
        gmsh.option.setNumber("Mesh.MeshSizeMax", 0.6)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 90)
        for bl in CUTS:  # wing sections: exact plane cuts of the solid, z range covers the wing only
            r = occ.addRectangle(-420, 80, bl, 235, 60)
            occ.rotate([(2, r)], 0, 0, bl, 0, 1, 0, np.pi / 2)
            occ.translate([(2, r)], bl, 0, -bl + bl)
            res, _ = occ.intersect(vols, [(2, r)], removeObject=False, removeTool=True)
            occ.synchronize()
            edges = gmsh.model.getBoundary([q for q in res if q[0] == 2], combined=True, oriented=False)
            gmsh.model.mesh.generate(1)
            cuts[bl] = np.concatenate(
                [gmsh.model.mesh.getNodes(1, e[1], includeBoundary=True)[1].reshape(-1, 3) for e in edges]
            )
            gmsh.model.mesh.clear()
        out["cuts"] = cuts
        return out, P, F
    finally:
        gmsh.finalize()


def wing_from_cuts(cuts, half_span):
    """Reference area, sweep, mean chord and thickness of the wing, from exact sections of the exposed panel."""
    bl = np.array(sorted(cuts))
    le = np.array([cuts[b][:, 2].min() for b in bl])
    te = np.array([cuts[b][:, 2].max() for b in bl])
    thick = []
    for b, l, t in zip(bl, le, te):
        S = cuts[b]
        q = (S[:, 2] - l) / (t - l)
        h = S[:, 1]
        grid = np.linspace(0.3, 0.5, 21)
        np.argmin(S[:, 2])
        mid = np.polyval(np.polyfit(q, h, 3), q)
        u, v = h > mid, h <= mid
        f = lambda m: np.interp(grid, np.sort(q[m]), h[m][np.argsort(q[m])])
        thick.append((f(u) - f(v)).max() / (t - l))
    a, root = np.polyfit(bl, te - le, 1)
    tip = root + a * half_span
    lam = tip / root
    return dict(
        area_ft2=half_span * (root + tip) / 144,
        sweep=np.degrees(np.arctan(np.polyfit(bl, le, 1)[0])),
        mac_ft=2 / 3 * root * (1 + lam + lam**2) / (1 + lam) / 12,
        taper=lam,
        thickness=float(np.mean(thick)),
    )


def wing_outboard(P, F, root, vals):
    """Skin area (both sides, ft2) of the wing outboard of a buttline."""
    T = P[F]
    for _ in range(4):  # split triangles so that the cut line is resolved
        a, b, c = T[:, 0], T[:, 1], T[:, 2]
        ab, bc, ca = (a + b) / 2, (b + c) / 2, (c + a) / 2
        T = np.concatenate([np.stack(q, 1) for q in ((a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca))])
        c = T.mean(1)
        keep = (
            (abs(c[:, 0]) > root - 15)
            & (c[:, 2] < vals["wing_root_le_z"] + vals["wing_root_chord"] + 1)
            & (abs(c[:, 1] - vals["wing_wl"]) < 15)
        )
        T = T[keep]
    c = T.mean(1)
    T = T[abs(c[:, 0]) > root]
    return np.linalg.norm(np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]), axis=1).sum() / 288


def inlet_area(y, vals):
    o = y["outer_shape"]
    ev = lambda e: d.evaluate([*((k, repr(v)) for k, v in vals.items()), ("_", e)])["_"]
    q = closed(np.array([(s * ev(a) if a else 0.0, ev(u)) for s, a, u in d.section_points("Q", 0, o)]), 2000)
    x, z = q[:-1].T
    return abs(np.dot(x, np.roll(z, 1)) - np.dot(z, np.roll(x, 1))) / 288


def table(y=None):
    """Rows of (quantity, NASA, this model, unit)."""
    y = y or d.load()
    vals = d.evaluate(d.variables(y))
    b = y["baseline"]
    k = b["model_scale"]
    s, P, F = solid()
    size = s["high"] - s["low"]
    w = wing_from_cuts(s.pop("cuts"), size[0] / 2)
    m = json.loads((d.ROOT / "cad/measured.json").read_text(encoding="utf8"))["face_area_ft2"]
    wet = {q: v * k**2 for q, v in b["wetted_area_model_scale_ft2"].items()}
    twice = {n: 2 * m[n] for n in ("Wing", "Horizontal tail", "Tail corner", "Ventral fin", "Ventral fin tip")}
    if abs(sum(twice.values()) / 2 - m["Left side"]) > 0.1:
        raise ValueError("left and right sides differ")
    # NASA's wing area matches a straight root at the widest part of the strake; skin inboard of that is counted with the fuselage
    root = max(r[1] for r in y["outer_shape"]["strake_shelf"]["sections"]) * k
    outer = wing_outboard(P, F, root, vals)
    inner = twice["Wing"] - outer
    ours = dict(
        fuselage=sum(m[n] for n in FUSELAGE) + inner,
        wing=outer,
        htail=twice["Horizontal tail"] + twice["Tail corner"],
        vtail=m["Vertical tail"] + m["Fin fairing"],
        ventral=twice["Ventral fin"] + twice["Ventral fin tip"],
    )
    rows = [
        ("Overall length", y["outer_shape"]["overall_length_in"] * k / 12, size[2] / 12, "ft"),
        ("Wing span", b["wing"]["span_ft"], size[0] / 12, "ft"),
        ("Wing area", b["wing"]["area_ft2"], w["area_ft2"], "ft²"),
        ("Wing mean chord", b["wing"]["mac_ft"], w["mac_ft"], "ft"),
        ("Wing leading-edge sweep", b["wing"]["le_sweep_deg"], w["sweep"], "°"),
        ("Wing taper", b["wing"]["taper"], w["taper"], ""),
        ("Wing thickness/chord", b["wing"]["thickness_ratio"], w["thickness"], ""),
        (
            "Inlet opening area",
            y["outer_shape"]["inlet_duct"]["inlet_area_in2"] * k**2 / 144,
            inlet_area(y, vals),
            "ft²",
        ),
    ]
    rows += [
        (f"Wetted area: {n}", wet[q], ours[q], "ft²")
        for n, q in (
            ("fuselage", "fuselage"),
            ("wing", "wing"),
            ("horizontal tails", "htail"),
            ("vertical tail", "vtail"),
            ("ventral fins", "ventral"),
        )
    ]
    rows.append(("Wetted area: total", sum(wet.values()), sum(ours.values()), "ft²"))
    s["wing_skin_inboard_ft2"] = inner
    s["duct_and_nozzle_ft2"] = m["Inlet duct"] + m["Nozzle"]
    s["solidworks_area_ft2"] = sum(m.values())
    return rows, s, P, F


if __name__ == "__main__":
    rows, s, P, F = table()
    print({k: (v if np.isscalar(v) else np.round(v, 2).tolist()) for k, v in s.items()})
    for n, a, b, u in rows:
        print(f"{n:32s}{a:10.3f}{b:10.3f} {u:4s}{100 * (b / a - 1):+7.2f}%")
    np.savez_compressed(d.ROOT / "cad/mesh.npz", P=P.astype("f4"), F=F.astype("i4"))
