"""SolidWorks part builder for the full CAD. Shapes are given as numbers in aircraft axes (inches) worked out by cad/layout.py; every sketch is locked in place."""

import numpy as np
from .sw import IN, NOTHING, PLANES, Part, call, doubles

ON_PLANE = {
    "FS": lambda u, v, o: (u, v, o),
    "WL": lambda u, v, o: (u, o, v),
    "BL": lambda u, v, o: (o, v, u),
}  # sketch point -> x, y, z
DENSITY = dict(
    aluminium=0.102, titanium=0.160, steel=0.283, acrylic=0.043
)  # lb/in3; aluminium 7050 and titanium as in data/materials.yaml


class Solid(Part):
    def __init__(self, app, name, material="aluminium", colour=(0.75, 0.77, 0.8)):
        super().__init__(app, {})
        self.name = name
        self.count = 0
        self.material = material
        self.ext.SetUserPreferenceDouble(7, 0, DENSITY[material] * 0.45359237 / IN**3)
        self.m.MaterialPropertyValues = doubles([*colour, 0.4, 0.9, 0.4, 0.3, 0, 0])
        self.planes = {}

    def label(self, title):
        self.count += 1
        return f"{title} {self.count:03d}"

    def plane_at(self, kind, o):
        o = round(float(o), 5)
        if (kind, o) not in self.planes:
            self.m.ClearSelection2(True)
            self.select(PLANES[kind][0], "PLANE")
            f = self.fm.InsertRefPlane(8 if o >= 0 else 264, abs(o) * IN, 0, 0, 0, 0)
            if f is None:
                raise RuntimeError(f"plane {kind} {o} failed")
            f.Name = f"{kind} {o:.3f}"
            self.planes[kind, o] = f.Name
        return self.planes[kind, o]

    def draw(self, kind, o, loops, title="Sketch", centre=None):
        """loops: closed chains of pieces; a piece is a list of points (2 = line, more = smooth curve) or ("circle", centre, radius). centre: two points of a centre line."""
        name = self.label(title)
        plane = self.plane_at(kind, o)
        self.m.ClearSelection2(True)
        self.select(plane, "PLANE")
        self.sm.InsertSketch(True)
        a = list(self.m.GetActiveSketch2.ModelToSketchTransform.ArrayData)

        def flat(q):
            p = [c * IN for c in ON_PLANE[kind](*q, o)]
            return [sum(p[i] * a[3 * i + j] for i in range(3)) + a[9 + j] for j in range(3)]

        self.sm.AddToDB = True
        self.sm.DisplayWhenAdded = False
        joins = []
        for loop in loops:
            if loop[0] == "circle":
                if self.sm.CreateCircleByRadius(*flat(loop[1]), loop[2] * IN) is None:
                    raise RuntimeError(f"circle failed in {name}")
                continue
            ends = []
            for c in loop:
                if len(c) == 2:
                    g = self.sm.CreateLine(*flat(c[0]), *flat(c[1]))
                    p = g and [g.GetStartPoint2, g.GetEndPoint2]
                else:
                    g = self.sm.CreateSpline2(doubles(v for q in c for v in flat(q)), False)
                    p = g and g.GetPoints2
                if g is None:
                    raise RuntimeError(f"curve failed in {name}")
                ends.append((p[0], p[-1]))
            joins += [(ends[i][1], ends[(i + 1) % len(ends)][0]) for i in range(len(ends))]
        if centre:
            self.sm.CreateCenterLine(*flat(centre[0]), *flat(centre[1]))
        self.sm.AddToDB = False
        for p, q in joins:
            if tuple(p.GetID) != tuple(q.GetID):
                self.m.ClearSelection2(True)
                p.Select4(False, NOTHING)
                q.Select4(True, NOTHING)
                self.m.SketchAddConstraints("sgMERGEPOINTS")
        self.m.ClearSelection2(True)
        self.m.Extension.SelectAll()
        self.m.SketchAddConstraints("sgFIXED")
        self.sm.InsertSketch(True)
        self.last(name)
        first = loops[0]
        at = (first[1][0] + first[2], first[1][1]) if first[0] == "circle" else first[0][0]
        return name, ON_PLANE[kind](*at, o)

    def body(self, title, sketches, cut=False, merge=False):
        f = self.loft(self.label(title), sketches, cut, merge)
        return f

    def slab(self, title, kind, middle, depth, loops, cut=False, merge=False, keep_inside=False):
        """Straight block (or cut) of this depth, half to each side of the sketch plane. keep_inside: cut away everything outside the loops."""
        s, _ = self.draw(kind, middle, loops, title + " sketch")
        self.m.ClearSelection2(True)
        self.select(s, "SKETCH")
        D = depth * IN
        if cut:
            f = self.fm.FeatureCut4(
                True,
                keep_inside,
                False,
                6,
                0,
                D,
                0,
                False,
                False,
                False,
                False,
                0,
                0,
                False,
                False,
                False,
                False,
                False,
                True,
                True,
                True,
                True,
                False,
                0,
                0,
                False,
                False,
            )
        else:
            f = self.fm.FeatureExtrusion3(
                True,
                False,
                False,
                6,
                0,
                D,
                0,
                False,
                False,
                False,
                False,
                0,
                0,
                False,
                False,
                False,
                False,
                merge,
                True,
                True,
                0,
                0,
                False,
            )
        if f is None:
            raise RuntimeError(f"{title} failed")
        f.Name = self.label(title)
        return f

    def spin(self, title, kind, o, loop, centre, merge=False, cut=False):
        s, _ = self.draw(kind, o, [loop], title + " sketch", centre)
        self.m.ClearSelection2(True)
        self.select(s, "SKETCH")
        f = self.fm.FeatureRevolve2(
            True, True, False, cut, False, False, 0, 0, 2 * np.pi, 0, False, False, 0, 0, 0, 0, 0, merge, True, True
        )
        if f is None:
            raise RuntimeError(f"{title} failed")
        f.Name = self.label(title)
        return f

    def drop(self, test):
        """Delete loose bodies for which test(box in inches, volume in3) is true."""
        kill = [
            b
            for b in self.bodies()
            if test([c / IN for c in call(b, "GetBodyBox")], b.GetMassProperties(1.0)[3] / IN**3)
        ]
        if kill:
            self.m.ClearSelection2(True)
            for i, b in enumerate(kill):
                b.Select2(i > 0, None) if False else self.select(b.Name, "SOLIDBODY", add=i > 0)
            if self.fm.InsertDeleteBody2(False) is None:
                raise RuntimeError("could not delete loose bodies")
        return len(kill)

    def join(self):
        if len(self.bodies()) > 1:
            self.combine(self.label("Join"))

    def report(self):
        p = call(self.ext, "CreateMassProperty")
        c = p.CenterOfMass
        b = [self_ for self_ in self.bodies()]
        box = np.array([call(q, "GetBodyBox") for q in b]) / IN
        return dict(
            bodies=len(b),
            volume_in3=p.Volume / IN**3,
            weight_lb=p.Mass / 0.45359237,
            cg=[q / IN for q in c],
            box=[*box[:, :3].min(0).tolist(), *box[:, 3:].max(0).tolist()],
        )

    def weigh(self, target):
        """Set the density so that the part has this weight in lb."""
        if target:
            w = self.report()["weight_lb"]
            self.ext.SetUserPreferenceDouble(7, 0, DENSITY[self.material] * 0.45359237 / IN**3 * target / w)

    def save(self, folder):
        self.finish()
        bad = self.problems()
        r = self.report() | dict(problems=bad, material=self.material)
        self.m.SetUserPreferenceToggle(198, True)
        self.m.ShowNamedView2("", 7)
        call(self.m, "ViewZoomtofit2")
        f = folder / f"{self.name}.SLDPRT"
        code = self.m.SaveAs3(str(f), 0, 1)
        if code:
            raise RuntimeError(f"{self.name} not saved, code {code}")
        r["title"] = call(self.m, "GetTitle")
        return r


def rect(u0, v0, u1, v1):
    p = [(u0, v0), (u1, v0), (u1, v1), (u0, v1)]
    return poly(p)


def poly(p):
    return [[p[i], p[(i + 1) % len(p)]] for i in range(len(p))]
