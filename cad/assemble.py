"""Put the full aircraft together in SolidWorks and check it. Run: python -m cad.assemble      (SolidWorks must be closed; run cad.full first)

Every fixed part sits where it was drawn. Flaps, tails, rudder and speed brakes hang on hinge mates with one angle each. The landing gear is in the
assembly twice, down and up, and each configuration shows one of them. Results: cad/full/aircraft.SLDASM, data/stage7_assembly.json, pictures.
"""

import json
import time
import numpy as np
import pythoncom
import win32com.client as win32
from . import dimensions as d, full as A, layout as L
from .sw import IN, NOTHING, call, doubles, solidworks

ASM, DATA = A.OUT / "aircraft.SLDASM", d.ROOT / "data/stage7_assembly.json"
ASM_TEMPLATE = r"C:\ProgramData\SOLIDWORKS\SOLIDWORKS 2026\templates\Assembly.ASMDOT"
LIM = L.Y["baseline"]["control_limits_deg"]
G, W, F = L.gear(), L.F["wing"], L.F


def hinges():
    """Moving part -> (point on the hinge, its direction, {position name: angles in deg}); positive = trailing edge or petal down, rudder trailing edge left."""
    out = {}
    for tag, s in (("right", 1), ("left", -1)):
        m = np.array([s, 1, 1])
        for name, h, y0, y1, lim in (
            ("flaperon", W["flap_hinge"], W["flap_bl_in"], A.flap_end(), LIM["flaperon"]),
            ("leading_edge_flap", W["lef_hinge"], *W["lef_bl"], LIM["le_flap"]),
        ):
            mid = (L.up(h) + L.lo(h)) / 2
            P = [np.array([y, *L.at(h, mid, y)[::-1]]) for y in (y0, y1)]
            a = L.unit(P[1] - P[0])
            a = a * m
            a = a * s
            out[f"{name}_{tag}"] = (
                P[0] * m,
                a,
                (lim, -lim) if name == "flaperon" else (lim, -2.0),
            )  # axis always towards the right wing tip
        z = F["htail"]["pivot_z"]
        P = [np.array([x, A.tail_at(x)[2], z]) * m for x in (30, 60)]
        out[f"horizontal_tail_{tag}"] = (P[0], L.unit(P[1] - P[0]) * s, (LIM["htail"], -LIM["htail"]))
        b = F["speedbrake"]
        x = b["bl"][0]
        t, u = L.edge("S", b["z"], x)
        half = b["travel_deg"] / 2
        out[f"speed_brake_upper_{tag}"] = (np.array([x * s, float(t), b["z"]]), np.array([1.0, 0, 0]), (0.0, -half))
        out[f"speed_brake_lower_{tag}"] = (np.array([x * s, float(u), b["z"]]), np.array([1.0, 0, 0]), (half, 0.0))
    h = F["rudder"]["hinge"]
    P = [np.array([0, y, (q := A.fin_at(y))[0] + h * (q[1] - q[0])]) for y in F["rudder"]["y"]]
    out["rudder"] = (P[0], L.unit(P[1] - P[0]), (LIM["rudder"], -LIM["rudder"]))
    return out


def matrix(steps):
    """Rotation and shift (inches) for a list of (point, axis, deg) applied in order."""
    R, t = np.eye(3), np.zeros(3)
    for c, w, a in steps:
        q = np.array([L.turn(e, np.zeros(3), w, a) for e in np.eye(3)]).T
        R, t = q @ R, q @ (t - c) + c
    return R, t


def flat(R, t):
    return [*R.T.ravel(), *(np.asarray(t) * IN), 1.0, 0, 0, 0]  # SolidWorks keeps the rotation by columns


def gear_moves():
    """Part -> steps that take it from down (as drawn) to stowed; doors from closed (as drawn) to open."""
    up, open_ = {}, {}
    for tag, s in (("right", 1), ("left", -1)):
        m = np.array([s, 1, 1])
        f = lambda c, w, a: (
            c * m,
            w * np.array([1, s, s]),
            a,
        )  # a mirrored turn keeps its size; its axis is a pseudo-vector
        leg = f(G["main_pivot"], G["main_axis"], G["main_turn"])
        up[f"main_leg_{tag}"] = [leg]
        up[f"main_wheel_{tag}"] = [leg, f(G["main_end_stowed"], G["wheel_axis"], G["wheel_turn"])]
        for name, (_, x, z0, z1), xh, code, a in (
            ("main", A.MAIN_DOOR, A.MAIN_DOOR[0], "M", -88.0),
            ("nose", A.NOSE_DOOR, A.NOSE_DOOR[1], "N", 92.0),
        ):  # goose-neck hinge below the skin, so the open door hangs clear
            low = min(float(L.edge(code, z, xh)[1]) for z in np.linspace(z0, min(z1, 283 if code == "N" else z1), 9))
            open_[f"{name}_gear_door_{tag}"] = [(np.array([s * xh, low - 0.45, z0]), np.array([0, 0, 1.0]), a * s)]
    swing = (
        G["nose_pivot"],
        np.array([1.0, 0, 0]),
        180 - np.degrees(np.arctan2(*(G["nose_down"] - G["nose_pivot"])[[1, 2]])) - 180 + 360,
    )
    a = G["nose_down"] - G["nose_pivot"]
    b = G["nose_stowed"] - G["nose_pivot"]
    w, ang = L.between(a, b)
    swing = (G["nose_pivot"], w, ang)
    axle_line = L.unit(b)
    up["nose_leg"] = [swing]
    up["nose_wheel"] = [swing, (G["nose_stowed"], axle_line, 90.0)]
    return up, open_


MOVING_GEAR = lambda: gear_moves()
FIXED_SKINS = ("body_skin", "wing_upper_skin", "radome", "fin_fairing", "canopy", "ventral_fin")
POSES = {"Flight": 0, "Ground": 0, "Travel_A": 1, "Travel_B": -1}


def angle(name, pose, lim):
    if pose == "Ground":
        return {"flaperon": 20.0, "leading_edge_flap": 0.0}.get(name.rsplit("_", 1)[0], 0.0)
    return 0.0 if pose == "Flight" else lim[0] if pose == "Travel_A" else lim[1]


def arm(p, a):
    k = np.eye(3)[int(np.abs(a).argmin())]
    return L.unit(k - a * (k @ a)) * 12.0


def lines3d(m, title, p, a, b):
    """3D sketch with the hinge line (Line1) and an arm square to it (Line2), both from the hinge point."""
    sm = m.SketchManager
    m.ClearSelection2(True)
    sm.Insert3DSketch(True)
    sm.AddToDB = True
    for v in (a * 20.0, b):
        q = [*(p * IN), *((p + v) * IN)]
        sm.CreateLine(*q)
    sm.AddToDB = False
    m.ClearSelection2(True)
    m.Extension.SelectAll()
    m.SketchAddConstraints("sgFIXED")
    sm.Insert3DSketch(True)
    f = call(m, "FirstFeature")
    last = None
    while f is not None:
        if f.GetTypeName2 == "3DProfileFeature":
            last = f
        f = call(f, "GetNextFeature")
    last.Name = title


def opened(app, name):
    e, w = (win32.VARIANT(pythoncom.VT_BYREF | pythoncom.VT_I4, 0) for _ in "ab")
    m = app.OpenDoc6(str(A.OUT / f"{name}.SLDPRT"), 1, 1, "", e, w)
    if m is None:
        raise RuntimeError(f"cannot open {name}, code {e.value}")
    return m


def prepare(app, H):
    """Hinge lines in every moving part, and the matching set in one part of lines; weights of bought-in items."""
    sk = app.NewDocument(app.GetUserPreferenceStringValue(8), 0, 0, 0)
    for n, (p, a, _) in H.items():
        lines3d(sk, n, p, a, L.turn(arm(p, a), np.zeros(3), a, -90.0))
    if sk.SaveAs3(str(A.OUT / "hinge_lines.SLDPRT"), 0, 1):
        raise RuntimeError("hinge lines not saved")
    for n, (p, a, _) in H.items():
        m = opened(app, n)
        if m.FeatureByName("Hinge") is None:
            lines3d(m, "Hinge", p, a, arm(p, a))
            m.SaveAs3(str(A.OUT / f"{n}.SLDPRT"), 0, 1)
    app.CloseAllDocuments(True)


class Assembly:
    def __init__(self, app):
        self.app = app
        self.m = app.NewDocument(ASM_TEMPLATE, 0, 0, 0)
        self.ext = self.m.Extension
        self.comp = {}
        self.m._FlagAsMethod("AddComponents3", "FixComponent", "UnfixComponent", "GetComponents")

    def add(self, items):
        """items: (key, part name, 16 numbers)."""
        text = lambda v: win32.VARIANT(pythoncom.VT_ARRAY | pythoncom.VT_BSTR, v)
        got = self.m.AddComponents3(
            text([str(A.OUT / f"{n}.SLDPRT") for _, n, _ in items]),
            doubles(v for *_, t in items for v in t),
            text([""] * len(items)),
        )
        if not got or any(c is None for c in got):
            raise RuntimeError("some parts were not added")
        for (k, *_), c in zip(items, got):
            self.comp[k] = c
        self.names = {k: c.Name2 for k, c in self.comp.items()}

    def refresh(self):
        now = {c.Name2: c for c in self.m.GetComponents(True)}
        self.comp = {k: now[v] for k, v in self.names.items()}

    def fix(self, keys):
        self.m.ClearSelection2(True)
        [self.comp[k].Select4(i > 0, NOTHING, False) for i, k in enumerate(keys)]
        self.m.FixComponent()

    def free(self, keys):
        self.m.ClearSelection2(True)
        [self.comp[k].Select4(i > 0, NOTHING, False) for i, k in enumerate(keys)]
        self.m.UnfixComponent()

    def mate(self, title, kind, a, b, what, deg=0.0, align=2):
        self.m.ClearSelection2(True)
        t = call(self.m, "GetTitle").rsplit(".", 1)[0]
        for i, (item, sketch, key) in enumerate((a, b)):
            full = f"{item}@{sketch}@{self.comp[key].Name2}@{t}"
            if not self.ext.SelectByID2(full, what, 0, 0, 0, i > 0, 1, NOTHING, 0):
                raise RuntimeError("cannot select " + full)
        e = win32.VARIANT(pythoncom.VT_BYREF | pythoncom.VT_I4, 0)
        r = np.radians(deg)
        f = self.m.AddMate5(kind, align, False, 0, 0, 0, 1, 1, r, r, r, False, False, 0, e)
        f = f[0] if isinstance(f, tuple) else f
        if f is None:
            raise RuntimeError(f"mate {title} failed, code {e.value}")
        f.Name = title

    def hinge(self, n):
        for kind, item, what, deg in (
            (0, "Point1", "EXTSKETCHPOINT", 0),
            (0, "Line1", "EXTSKETCHSEGMENT", 0),
            (6, "Line2", "EXTSKETCHSEGMENT", 90.0),
        ):
            self.mate(
                {"Point1": "Pivot ", "Line1": "Axis ", "Line2": "Angle "}[item] + n,
                kind,
                (item, n, "hinge_lines"),
                (item, "Hinge", n),
                what,
                deg,
            )

    def clashes(self):
        """Every pair of parts that overlap, with the volume in cubic inches."""
        g = self.m.InterferenceDetectionManager
        g.TreatCoincidenceAsInterference = False
        g.IncludeMultibodyPartInterferences = False
        g.MakeInterferingPartsTransparent = False
        g.TreatSubAssembliesAsComponents = False
        n = call(g, "GetInterferenceCount")
        names = {c.Name2: k for k, c in self.comp.items()}
        out = {}
        for q in (call(g, "GetInterferences") or []) if n else []:
            k = " / ".join(sorted(names.get(c.Name2, c.Name2) for c in q.Components))
            out[k] = out.get(k, 0) + q.Volume / IN**3
        call(g, "Done")
        return dict(sorted(((k, round(v, 3)) for k, v in out.items() if v > 0.001), key=lambda x: -x[1]))

    def picture(self, name, view=7, hide=()):
        from PIL import Image

        hidden = [c for k, c in self.comp.items() if any(k.startswith(h) for h in hide)]
        for c in hidden:
            c.Visible = 0
        self.m.SetUserPreferenceToggle(198, True)
        self.m.ClearSelection2(True)
        self.m.ShowNamedView2("", view)
        call(self.m, "ViewZoomtofit2")
        folder = d.ROOT / "docs/stage7"
        folder.mkdir(exist_ok=True)
        f = folder / f"{name}.bmp"
        self.m.SaveBMP(str(f), 3600, 2250)
        if f.exists():
            im = Image.open(f).convert("RGB")
            g = np.asarray(im.convert("L"), float)
            e = (np.abs(np.diff(g, axis=0))[:, 1:] + np.abs(np.diff(g, axis=1))[1:]) > 25
            y, x = np.where(e[5:-5, 5:-5])
            im.crop((max(x.min() - 40, 0), max(y.min() - 40, 0), x.max() + 50, y.max() + 50)).save(
                f.with_suffix(".png")
            )
            im.close()
            f.unlink()  # trim the empty border
        for c in hidden:
            c.Visible = 1


def main():
    A.setup()
    H = hinges()
    up, open_ = gear_moves()
    still = flat(np.eye(3), np.zeros(3))
    out = {}
    t0 = time.time()
    say = lambda *a: print(f"{time.time() - t0:5.0f} s", *a, flush=True)
    items = (
        [(n, n, still) for n in A.PARTS]
        + [("hinge_lines", "hinge_lines", still)]
        + [(n + "@up", n, flat(*matrix(v))) for n, v in up.items()]
        + [(n + "@open", n, flat(*matrix(v))) for n, v in open_.items()]
    )
    with solidworks() as app:
        prepare(app, H)
        say("hinge lines ready")
        a = Assembly(app)
        a.add(items)
        a.fix(a.comp)
        a.free(H)
        say(len(items), "components")
        bad = []
        for n in H:
            try:
                a.hinge(n)
            except RuntimeError as e:
                bad.append(str(e))
        say("hinges", len(H), "failed", bad)
        a.m.SaveAs3(str(ASM), 0, 1)
        first = a.m.GetActiveConfiguration.Name
        for pose in POSES:
            a.m.AddConfiguration3(pose, "", "", 0)
            a.m.ShowConfiguration2(pose)
            a.refresh()
            down = pose == "Ground"
            for k, c in a.comp.items():
                gear = k in up or k in open_ or "@" in k
                if gear:
                    on = down if (k in up or k.endswith("@open")) else not down
                    c.SetSuppression2(2 if on else 0)
            for n, (_, _, lim) in H.items():
                q = a.m.Parameter(f"D1@Angle {n}")
                q is not None and q.SetSystemValue3(np.radians(90 + angle(n, pose, lim)), 1, NOTHING)
            a.m.ForceRebuild3(False)
            a.refresh()
            wrong = []
            for n, (p, w, lim) in H.items():
                T = a.comp[n].Transform2
                T = T if T is not None else a.comp[n].GetTotalTransform(True)
                if T is None:
                    wrong.append((n, "no position, state " + str(call(a.comp[n], "GetSuppression"))))
                    continue
                R = np.array(T.ArrayData[:9]).reshape(3, 3).T
                want = matrix([(p, w, angle(n, pose, lim))])[0]
                e = np.degrees(np.arccos(np.clip((np.trace(R.T @ want) - 1) / 2, -1, 1)))
                if e > 0.01:
                    wrong.append((n, round(float(e), 2)))
            out[pose] = dict(wrong_angles=wrong, clashes=a.clashes())
            say(pose, "wrong angles", wrong, "clashes", out[pose]["clashes"])
            a.picture(pose.lower())
            if pose == "Flight":
                a.picture("flight_inside", hide=FIXED_SKINS + ("main_gear_door", "nose_gear_door", "space_"))
                a.picture("flight_spaces", hide=FIXED_SKINS + ("body_frames",))
                a.picture("flight_top_inside", 5, hide=FIXED_SKINS + ("main_gear_door", "nose_gear_door", "space_"))
            if pose == "Ground":
                a.picture("ground_front", 2)
                a.picture("ground_side", 4)
                a.picture("ground_inside_side", 4, hide=FIXED_SKINS + ("space_",))
            DATA.write_text(json.dumps(out, indent=1), encoding="utf8")
        a.m.ShowConfiguration2("Flight")
        a.refresh()
        a.m.AddConfiguration3("Layout", "", "", 0)
        a.m.ShowConfiguration2("Layout")
        a.refresh()  # for the drawings: gear up, skins and spaces away
        for k, c in a.comp.items():
            if k.startswith(FIXED_SKINS + ("space_", "main_gear_door", "nose_gear_door")):
                c.SetSuppression2(0)
        a.m.ForceRebuild3(False)
        a.m.ShowConfiguration2("Flight")
        a.m.DeleteConfiguration2(first)
        a.m.SaveAs3(str(ASM), 0, 1)
        a.m.SaveAs3(str(A.OUT / "aircraft.step"), 0, 1)
        say("saved")
        app.CloseAllDocuments(True)
        a = Assembly(app)
        a.add([(n, n, still) for n in ("wing_lugs_right", "body_lugs_right", "joint_pins_right")])
        a.fix(a.comp)
        a.picture("wing_joint")
        a.m.SaveAs3(str(A.OUT / "wing_joint.SLDASM"), 0, 1)
        say("wing joint saved")
        app.CloseAllDocuments(True)
        for n, names in (
            (k, ("Hinge",)) if k in H else (k, tuple(H)) for k in (*H, "hinge_lines")
        ):  # hide the hinge lines, so they stay out of the drawings
            m = opened(app, n)
            [m.Extension.SelectByID2(q, "SKETCH", 0, 0, 0, i > 0, 0, NOTHING, 0) for i, q in enumerate(names)]
            call(m, "BlankSketch")
            m.SaveAs3(str(A.OUT / f"{n}.SLDPRT"), 0, 1)
            app.CloseAllDocuments(True)
        say("hinge lines hidden")


if __name__ == "__main__":
    main()
