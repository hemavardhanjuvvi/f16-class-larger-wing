"""Small wrapper round the SolidWorks API: sketches whose every point is dimensioned to the linked dimensions file."""

import subprocess
from contextlib import contextmanager
import pythoncom
import win32com.client as win32

IN = 0.0254
NOTHING = win32.VARIANT(pythoncom.VT_DISPATCH, None)
ASK_FOR_VALUE, AUTO_RELATIONS, ASK_FOR_SHEET = 10, 9, 353  # user preferences switched off while building, then put back
PLANES = {
    "FS": ("Front Plane", "x", "y", "z"),
    "WL": ("Top Plane", "x", "z", "y"),
    "BL": ("Right Plane", "z", "y", "x"),
}  # plane, sketch axes, offset axis


def running():
    return "sldworks.exe" in subprocess.run(["tasklist"], capture_output=True, text=True).stdout.lower()


@contextmanager
def solidworks():
    """Start a private SolidWorks, and always close it and restore its preferences. Refuses to touch one that is already open."""
    if running():
        raise RuntimeError("SolidWorks is already open. Save your work, close it and run this again.")
    app = win32.dynamic.Dispatch("SldWorks.Application")
    old = {}
    try:
        for k in (ASK_FOR_VALUE, AUTO_RELATIONS, ASK_FOR_SHEET):
            old[k] = app.GetUserPreferenceToggle(k)
            app.SetUserPreferenceToggle(k, False)
        yield app
    finally:
        for k, v in old.items():
            app.SetUserPreferenceToggle(k, v)
        app.CloseAllDocuments(True)
        app.ExitApp()


def call(obj, name):
    """Run a no-argument API method. Late binding sometimes runs it on access and sometimes hands back the method."""
    v = getattr(obj, name)
    return v() if callable(v) and not hasattr(v, "_oleobj_") else v


def doubles(v):
    return win32.VARIANT(pythoncom.VT_ARRAY | pythoncom.VT_R8, [float(x) for x in v])


class Part:
    def __init__(self, app, values):
        self.app, self.val = app, values
        self.m = app.NewDocument(app.GetUserPreferenceStringValue(8), 0, 0, 0)
        self.ext, self.sm, self.fm, self.eq = (
            self.m.Extension,
            self.m.SketchManager,
            self.m.FeatureManager,
            self.m.GetEquationMgr,
        )
        self.ext.SetUserPreferenceInteger(263, 0, 3)  # unit system: inch, pound, second
        self.planes, self.equations, self.linked = {}, [], False

    def ev(self, formula):
        from .dimensions import evaluate

        return evaluate([*((k, repr(v)) for k, v in self.val.items()), ("_", formula)])["_"]

    def select(self, name, kind, at=(0, 0, 0), add=False, mark=0):
        if not self.ext.SelectByID2(name, kind, *[c * IN for c in at], add, mark, NOTHING, 0):
            raise RuntimeError(f"could not select {name}")

    def link(self, path, variables):
        """Create the global variables, then link them to the text file. Loading them through the link instead takes over ten minutes."""
        self.eq.AutomaticRebuild = False
        self.eq.AutomaticSolveOrder = False
        for n, e in variables:
            if self.eq.Add2(-1, f'"{n}"= {e}', False) < 0:
                raise RuntimeError(f"variable refused: {n} = {e}")
        call(self.eq, "EvaluateAll")
        self.eq.FilePath = str(path)
        self.eq.LinkToFile = True
        self.linked = True

    def tie(self, dimension, formula):
        self.equations.append((dimension, formula))  # added by apply_equations, once every feature has its final name

    def apply_equations(self):
        for n, e in self.equations:
            if self.eq.Add2(-1, f'"{n}"= {e}', False) < 0:
                raise RuntimeError(f"equation refused: {n} = {e}")
        return len(self.equations)

    def last(self, name):
        f = self.m.FeatureByPositionReverse(0)
        f.Name = name
        return f

    def plane(self, kind, formula):
        if (kind, formula) not in self.planes:
            name = f"{kind}{sum(k == kind for k, _ in self.planes) + 1:02d}"
            self.m.ClearSelection2(True)
            self.select(PLANES[kind][0], "PLANE")
            f = self.fm.InsertRefPlane(8, self.ev(formula) * IN, 0, 0, 0, 0)
            if f is None:
                raise RuntimeError(f"plane {name} failed")
            f.Name = name
            self.tie(f"D1@{name}", formula)
            self.planes[kind, formula] = name
        return self.planes[kind, formula]

    def sketch(self, name, kind, offset, points, curves):
        """points: list of (sign, formula, formula) in sketch axes; formula None in the first place means on the centreline.
        curves: lists of point numbers. 2 points make a line, more make a spline; first == last closes it."""
        plane = self.plane(kind, offset)
        axes = PLANES[kind]
        off = self.ev(offset)
        self.m.ClearSelection2(True)
        self.select(plane, "PLANE")
        self.sm.InsertSketch(True)
        sk = self.m.GetActiveSketch2
        a = list(sk.ModelToSketchTransform.ArrayData)

        def to_sketch(p):
            return [sum(p[i] * a[3 * i + j] for i in range(3)) + a[9 + j] for j in range(3)]

        xyz = []
        for s, u, v in points:
            c = {axes[1]: s * self.ev(u) if u else 0.0, axes[2]: self.ev(v), axes[3]: off}
            xyz.append([c[q] * IN for q in "xyz"])
        flat = [to_sketch(p) for p in xyz]
        made = {}
        self.sm.AddToDB = True
        self.sm.DisplayWhenAdded = False
        ends = []
        for c in curves:
            if len(c) == 2:
                seg = self.sm.CreateLine(*flat[c[0]], *flat[c[1]])
                got = [seg.GetStartPoint2, seg.GetEndPoint2]
            else:
                seg = self.sm.CreateSpline2(doubles(q for i in c for q in flat[i]), False)
                got = seg.GetPoints2
            if seg is None:
                raise RuntimeError(f"curve failed in {name}")
            for i, p in zip(c, got):
                if i in made:
                    ends.append((i, p))
                else:
                    made[i] = p
        self.sm.AddToDB = False
        for i, p in ends:  # weld neighbouring curves together
            q = made[i]
            if tuple(p.GetID) != tuple(q.GetID):
                self.m.ClearSelection2(True)
                q.Select4(False, NOTHING)
                p.Select4(True, NOTHING)
                self.m.SketchAddConstraints("sgMERGEPOINTS")
        for i, (s, u, v) in enumerate(points):
            p = made[i]
            for tag, formula, add, k in (
                ("u", u, self.m.AddHorizontalDimension2, 0),
                ("v", v, self.m.AddVerticalDimension2, 1),
            ):
                self.m.ClearSelection2(True)
                p.Select4(False, NOTHING)
                self.select("Point1@Origin", "EXTSKETCHPOINT", add=True)
                if formula is None:
                    self.m.SketchAddConstraints("sgVERTICALPOINTS2D")
                    continue
                d = add(flat[i][0] * 1.05, flat[i][1] * 1.05, 0)
                if d is None:
                    raise RuntimeError(f"dimension {tag}{i} failed in {name}")
                d.GetDimension2(0).Name = f"{tag}{i}"
                self.tie(f"{tag}{i}@{name}", formula)
        state = sk.GetConstrainedStatus
        self.sm.InsertSketch(True)
        self.last(name)
        return [c / IN for c in xyz[0]], state

    def loft(self, name, sketches, cut=False, merge=False):
        self.m.ClearSelection2(True)
        for i, (s, at) in enumerate(sketches):
            self.select(s, "SKETCH", at, i > 0, 1)
        if cut:
            f = self.fm.InsertCutBlend(False, True, False, 1.0, 0, 0, False, 0, 0, 0, True, True)
        else:
            f = self.fm.InsertProtrusionBlend2(
                False, True, False, 1.0, 0, 0, 1.0, 1.0, True, True, False, 0, 0, 0, merge, True, True, 0
            )
        if f is None:
            raise RuntimeError(f"loft {name} failed")
        f.Name = name
        return f

    def bodies(self):
        b = self.m.GetBodies2(0, False)
        return list(b) if b else []

    def mirror(self, name, bodies):
        self.m.ClearSelection2(True)
        self.select("Right Plane", "PLANE", mark=2)
        for b in bodies:
            self.select(b, "SOLIDBODY", add=True, mark=256)
        f = self.fm.InsertMirrorFeature2(True, False, False, False, 1)
        if f is None:
            raise RuntimeError("mirror failed")
        f.Name = name

    def combine(self, name):
        self.m.ClearSelection2(True)
        for i, b in enumerate(self.bodies()):
            self.select(b.Name, "SOLIDBODY", add=i > 0, mark=2)
        f = self.fm.InsertCombineFeature(15903, NOTHING, NOTHING)  # 15903 = add
        if f is None:
            raise RuntimeError("joining the bodies failed")
        f.Name = name

    def finish(self):
        self.m.ClearSelection2(True)
        if self.linked:
            call(self.eq, "EvaluateAll")
        if not self.m.ForceRebuild3(False):
            raise RuntimeError("rebuild failed")

    def features(self):
        f = call(self.m, "FirstFeature")
        while f is not None:
            yield f
            f = call(f, "GetNextFeature")

    def problems(self):
        """Every feature SolidWorks marks with an error or a warning, plus a geometry check of the solid."""
        bad = []
        for f in self.features():
            w = win32.VARIANT(pythoncom.VT_BYREF | pythoncom.VT_BOOL, False)
            c = f.GetErrorCode2(w)
            c = c[0] if isinstance(c, tuple) else c
            if c:
                bad.append((f.Name, c))
        for b in self.bodies():
            k = call(b, "Check3")
            n = call(k, "Count") if k is not None else 0
            if n:
                bad.append((b.Name, f"{n} geometry faults"))
        return bad

    def measure(self):
        p = call(self.ext, "CreateMassProperty")
        return dict(
            bodies=len(self.bodies()),
            volume_ft3=round(p.Volume / IN**3 / 1728, 3),
            area_ft2=round(p.SurfaceArea / IN**2 / 144, 2),
        )

    def pictures(self, folder, stem=""):
        from PIL import Image

        folder.mkdir(exist_ok=True)
        self.m.SetUserPreferenceToggle(198, True)  # hide planes and sketches
        for view, name in ((7, "iso"), (4, "side"), (5, "top"), (6, "bottom"), (1, "rear"), (2, "front")):
            self.m.ShowNamedView2("", view)
            call(self.m, "ViewZoomtofit2")
            f = folder / f"{stem}{name}.bmp"
            self.m.SaveBMP(str(f), 3000, 1900)
            if f.exists():
                im = Image.open(f).convert("RGB")
                im.save(f.with_suffix(".png"))
                im.close()
                f.unlink()
