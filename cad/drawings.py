"""Make the drawings in SolidWorks. Run: python -m cad.drawings      (SolidWorks must be closed; run cad.full and cad.assemble first)

The views are live views of the models. Dimension lines, labels and tables are drawn by this script from the same data the models are built from, so after a
change run it again. Writes cad/full/drawings.SLDDRW and docs/stage7/drawings.pdf. ANSI D sheets, 34 x 22 in; sheet positions below are in inches.
"""

import json
import threading
import pythoncom
import win32com.client as win32
import win32gui
from . import assemble as B, dimensions as d, full as A, layout as L
from .sw import IN, NOTHING, call, solidworks

TEMPLATE = r"C:\ProgramData\SOLIDWORKS\SOLIDWORKS 2026\templates\Drawing.DRWDOT"
TITLE = "F-16-class research aircraft, 25% larger wing"


def press_ok(stop):
    """SolidWorks asks for the sheet size in a dialog even when it is given one; accept it, and set the size afterwards."""
    while not stop.wait(1.0):
        h = win32gui.FindWindow("#32770", "Sheet Format/Size")
        b = win32gui.FindWindowEx(h, 0, "Button", "&OK") if h else 0
        if b:
            win32gui.PostMessage(b, 0xF5, 0, 0)


class Drawing:
    def __init__(self, app):
        self.app = app
        self.m = app.NewDocument(TEMPLATE, 12, 34 * IN, 22 * IN)
        self.m._FlagAsMethod("ActivateSheet")
        self.sm = self.m.SketchManager
        self.n = 0

    def sheet(self, title, scale):
        self.n += 1
        name = f"{self.n} {title}"
        if self.n == 1:
            call(self.m, "GetCurrentSheet").SetName(name)
        else:
            self.m.NewSheet4(name, 12, 13, 1, 1, False, "", 34 * IN, 22 * IN, "", 0, 0, 0, 0, 0, 0)
        self.m.ActivateSheet(name)
        self.m.SetupSheet5(name, 12, 13, 1, 1, False, "", 34 * IN, 22 * IN, "", True)
        print(name, flush=True)
        self.sm.AddToDB = True
        self.box(0.5, 0.5, 33.5, 21.5)
        self.box(24, 0.5, 33.5, 2.6)
        self.text(24.2, 2.4, TITLE, 0.16)
        self.text(24.2, 1.95, title, 0.26)
        self.text(24.2, 1.3, f"Sheet {self.n} of 6     Scale {scale}     Inches, unless marked", 0.13)
        self.text(24.2, 0.95, "Research and portfolio model from public data. Not for manufacture or flight.", 0.11)

    def line(self, x0, y0, x1, y1):
        return self.sm.CreateLine(x0 * IN, y0 * IN, 0, x1 * IN, y1 * IN, 0)

    def box(self, x0, y0, x1, y1):
        self.line(x0, y0, x1, y0)
        self.line(x1, y0, x1, y1)
        self.line(x1, y1, x0, y1)
        self.line(x0, y1, x0, y0)

    def text(self, x, y, t, h=0.12):
        """Text with its top left corner here."""
        n = self.m.CreateText2(t, x * IN, y * IN, 0, h * IN, 0)
        return n

    def table(self, x, y, widths, rows, h=0.12, title=None):
        row = h * 1.9
        if title:
            self.text(x, y + 0.32, title, 0.15)
        for i, r in enumerate(rows):
            cx = x
            [self.text(cx + 0.06 + sum(widths[:k]), y - i * row - h * 0.4, str(c), h) for k, c in enumerate(r)]
        for i in (0, 1, len(rows)):
            self.line(x, y - i * row, x + sum(widths), y - i * row)
        for k in range(len(widths) + 1):
            self.line(x + sum(widths[:k]), y, x + sum(widths[:k]), y - len(rows) * row)

    def view(self, model, direction, at, scale, config=None, shaded=False):
        self.sm.AddToDB = False
        v = self.m.CreateDrawViewFromModelView3(str(A.OUT / model), "*" + direction, at[0] * IN, at[1] * IN, 0)
        if v is None:
            raise RuntimeError(f"no view of {model}")
        if config:
            v.ReferencedConfiguration = config
        v.UseSheetScale = False
        v.ScaleDecimal = scale
        call(self.m, "GetCurrentSheet").SetScale(1.0, 1.0, False, False)
        v.UseSheetScale = False
        v.ScaleDecimal = scale
        v.SetDisplayMode3(False, 3 if shaded else 2, False, True)
        self.m.EditRebuild3
        v.SetDisplayTangentEdges2(1)
        o = v.GetOutline
        mid = [(o[0] + o[2]) / 2 / IN, (o[1] + o[3]) / 2 / IN]
        p = v.Position
        v.Position = win32.VARIANT(
            pythoncom.VT_ARRAY | pythoncom.VT_R8, [p[0] + (at[0] - mid[0]) * IN, p[1] + (at[1] - mid[1]) * IN]
        )
        self.m.ActivateSheet(call(call(self.m, "GetCurrentSheet"), "GetName"))
        self.m.ClearSelection2(True)
        self.sm.AddToDB = True
        t = list(v.ModelToViewTransform.ArrayData)
        return lambda *q: tuple(
            (sum(q[i] * IN * t[3 * i + j] for i in range(3)) * t[12] + t[9 + j]) / IN for j in range(2)
        )

    def dim(self, a, b, off, label, vertical=False):
        """Dimension between two sheet points, its line at this height (or position across, if vertical)."""
        if vertical:
            self.line(a[0], a[1], off, a[1])
            self.line(b[0], b[1], off, b[1])
            self.line(off, a[1], off, b[1])
            [self.line(off - 0.06, y - 0.06, off + 0.06, y + 0.06) for y in (a[1], b[1])]
            self.text(off + 0.1, (a[1] + b[1]) / 2 + 0.08, label, 0.13)
        else:
            self.line(a[0], a[1], a[0], off)
            self.line(b[0], b[1], b[0], off)
            self.line(a[0], off, b[0], off)
            [self.line(x - 0.06, off - 0.06, x + 0.06, off + 0.06) for x in (a[0], b[0])]
            self.text((a[0] + b[0]) / 2 - 0.04 * len(label), off + 0.2, label, 0.13)

    def tag(self, p, at, label):
        self.line(*p, at[0], at[1])
        self.text(at[0] + (0.05 if at[0] >= p[0] else -0.05 - 0.083 * len(label)), at[1] + 0.07, label, 0.12)


def clean_pdf(path):
    """SolidWorks writes the computer and user name into the file; take them out."""
    import pymupdf

    with pymupdf.open(path) as f:
        f.set_metadata(dict.fromkeys(("author", "subject", "keywords"), "") | dict(title=TITLE))
        f.xref_set_key(int(f.xref_get_key(-1, "Info")[1].split()[0]), "Author", "null")
        f.del_xml_metadata()
        data = f.tobytes(garbage=4, deflate=True)
    path.write_bytes(data)


def main():
    A.setup()
    V, F, _W, G = L.VAL, L.F, L.F["wing"], L.gear()
    B.hinges()
    P = json.loads((d.ROOT / "data/stage7_parts.json").read_text(encoding="utf8"))
    w = json.loads((d.ROOT / "data/stage7_weights.json").read_text(encoding="utf8"))
    lay, t = A.Z[1], A.Z[2]
    tip = V["wing_half_span"]
    ground = F["gear"]["ground_y"]
    nose, tail = P["radome"]["box"][2], P["fin"]["box"][5]
    ft = lambda v: f"{v:.1f} ({v / 12:.2f} ft)"
    with solidworks() as app:
        stop = threading.Event()
        threading.Thread(target=press_ok, args=(stop,), daemon=True).start()
        D = Drawing(app)
        s = 1 / 40
        D.sheet("General arrangement", "1:40")
        asm = "aircraft.SLDASM"
        q = D.view(asm, "Top", (8.5, 13.2), s, "Ground")
        D.dim(q(-tip, 100, 440), q(tip, 100, 440), 4.95, ft(2 * tip))
        D.dim(q(0, 100, nose), q(110, 100, tail), 15.2, ft(tail - nose), True)
        D.dim(q(-V["htail_tip_bl"], 90, 570), q(V["htail_tip_bl"], 90, 570), 5.45, ft(2 * V["htail_tip_bl"]))
        q = D.view(asm, "Right", (25.2, 17.0), s, "Ground")
        y = q(0, ground, 0)[1]
        D.dim(
            (q(0, 0, G["nose_down"][2])[0], y), (q(0, 0, G["main_down"][2])[0], y), y - 0.7, ft(F["gear"]["wheel_base"])
        )
        D.dim(
            q(0, ground, tail),
            q(0, V["vtail_tip_wl"], tail),
            31.3 if q(0, 0, tail)[0] > 24 else 16.9,
            ft(V["vtail_tip_wl"] - ground),
            True,
        )
        q = D.view(asm, "Back", (24.5, 11.0), s, "Ground")
        x = G["main_down"][0]
        y = q(0, ground, 0)[1]
        D.dim((min(q(x, 0, 0)[0], q(-x, 0, 0)[0]), y), (max(q(x, 0, 0)[0], q(-x, 0, 0)[0]), y), y - 0.7, ft(2 * x))
        D.view(asm, "Isometric", (19.0, 5.3), 1 / 55, "Flight", True)
        D.table(
            1,
            3.9,
            (3.6, 2.6),
            [
                ("Wing area", "375 ft2"),
                ("Aspect ratio, taper", "3.0, 0.2275"),
                ("Leading-edge sweep", "40 deg"),
                ("Section", "NACA 64A204"),
                ("Empty weight, estimate", "16,641 lb"),
                ("Weighed from this model", f"{w['total_lb']:,.0f} lb"),
                ("Limit load factor", "9 g"),
            ],
            title="Main figures",
        )
        D.sheet("Inside layout", "1:30")
        s = 1 / 30
        q = D.view(asm, "Right", (13, 17.2), s, "Layout")
        lambda p, at, l: D.tag(q(*p), at, l)
        y = 20.7
        for z, l, r in (
            (57, "Radome bay", 0),
            (112, "Avionics", 1),
            (185, "Cockpit", 0),
            (280, "Forward fuel", 1),
            (382, "Middle fuel", 0),
            (480, "Engine", 1),
            (530, "Fin and rudder", 0),
        ):
            a = q(0, 118 if z < 500 else 180, z)
            D.tag(a, (a[0] + 0.3, y - 0.45 * r if z < 440 else 20.9 - 0.45 * r), l)
        for p, l, r in (
            ((0, 70, 200), "Inlet duct", 0),
            ((0, 66, 270), "Nose wheel, stowed", 1),
            ((17, 75, 341), "Main wheel, stowed", 0),
            ((42, 100, 372), "Wing joint, 4 frames", 1),
            ((31, 97, F["htail"]["pivot_z"]), "Tail spindle", 0),
        ):
            a = q(*p)
            D.tag(a, (a[0] + 0.3, 14.2 - 0.45 * r), l)
        q = D.view(asm, "Top", (7, 7.0), 1 / 55, "Layout")
        D.view(asm, "Isometric", (19.5, 7.0), 1 / 42, "Layout", True)
        D.table(
            27.2,
            20.6,
            (1.2, 2.2, 2.4),
            [
                ("Frame", "Station z", "Thickness"),
                *[(i + 1, f"{z:.1f}", f"{h:.2f}") for i, (z, h) in enumerate(A.frame_list())],
            ],
            title="Body frames",
        )
        D.table(
            27.2,
            10.4,
            (3.8, 1.9),
            [
                ("Forward fuel cells", f"{P['space_fuel_forward']['volume_in3'] / 1728:.0f} ft3"),
                ("Middle fuel cells", f"{P['space_fuel_middle']['volume_in3'] / 1728:.0f} ft3"),
                ("Cockpit", f"{P['space_cockpit']['volume_in3'] / 1728:.0f} ft3"),
                ("Avionics", f"{P['space_avionics']['volume_in3'] / 1728:.0f} ft3"),
            ],
            title="Spaces",
        )
        D.text(
            27.2,
            8.2,
            "Stations are model z: nose of the body at 30.\nFrames and body skin are laid out for room and\nload path. They are not sized for strength.",
            0.12,
        )
        D.sheet("Wing structure, right side", "1:12")
        q = D.view("wing_structure_right.SLDPRT", "Top", (9, 14.8), 1 / 12)
        y0 = q(0, 100, 445)[1] - 0.5
        ys = [41.5, *lay.y_rib()[1:]]
        for a, b in zip(ys, ys[1:]):
            D.dim(q(a, 100, 440), q(b, 100, 440), y0, f"{b - a:.2f}")
        D.dim(q(41.5, 100, 440), q(ys[-1], 100, 440), y0 - 0.7, f"{ys[-1] - 41.5:.2f}")
        D.view("wing_structure_right.SLDPRT", "Isometric", (6, 3.6), 1 / 30, None, True)
        D.view("wing_upper_skin_right.SLDPRT", "Bottom", (15, 3.8), 1 / 26, None, True)
        D.text(12.4, 6.9, "Upper skin, seen from below", 0.13)
        row = lambda f: [
            ("Span zone, BL", "Front", "Middle", "Rear"),
            *[(f"{a:.1f} to {b:.1f}", *[f"{t[f'{f} skin {n} {k}']:.3f}" for k in range(3)]) for n, a, b in A.Z[0]],
        ]
        D.table(20, 20.3, (2.6, 1.1, 1.1, 1.1), row("upper"), title="Upper skin thickness")
        D.table(26.6, 20.3, (2.6, 1.1, 1.1, 1.1), row("lower"), title="Lower skin thickness")
        D.table(
            20,
            17.2,
            (2.6, 1.1, 1.1, 1.1),
            [
                ("Spar web, zone", "Front", "Inner", "Rear"),
                *[
                    (f"BL {a:.1f} to {b:.1f}", *[f"{t[f'{k} spar {n}']:.3f}" for k in ("front", "inner", "rear")])
                    for n, a, b in A.Z[0][:1] + [("0", A.Z[0][1][1], A.Z[0][2][2])] + A.Z[0][3:]
                ],
            ],
            title="Spar webs",
        )
        D.table(
            26.6,
            17.2,
            (2.6, 1.6),
            [
                ("Rib at BL", "Thickness"),
                *[(f"{y:.1f}", f"{t[f'rib {i}']:.3f}") for i, y in enumerate(lay.y_rib()) if f"rib {i}" in t],
            ],
            title="Ribs",
        )
        D.text(
            20,
            13.2,
            "Material: 7050-T7451 aluminium. Box from 16% to 78% of the chord.\n13 spars inboard of BL 136.5, 7 outboard.\nBuild-ups needed before manufacture (stage 6 fine-mesh peaks):\n  - 6 to 8% over the durability limit beside the joint bolts, on average\n  - small spots up to about 1.6 times it beside the bolts and near the tip.\nTaper every thickness step and add pads round the bolts.",
            0.13,
        )
        D.sheet("Wing joint, right side", "1:5")
        j = "wing_joint.SLDASM"
        q = D.view(j, "Top", (6.5, 12.5), 1 / 5)
        [
            D.tag(
                q(A.lug_plan(k, "upper")[0], 100, k["z"]),
                (10.2, q(0, 0, k["z"])[1]),
                f"Spar {k['spar']}, z {k['z']:.1f}",
            )
            for k in A.JOINTS
        ]
        q = D.view(j, "Front", (16.5, 17.0), 1 / 3)
        a, b = q(A.FACE, 97, 0), q(47, 97, 0)
        D.dim(q(30.0 + 2.1, 99, 0), q(47, 99, 0), q(0, 96, 0)[1] - 0.3, "14.9")
        D.text(15.3, q(0, 96, 0)[1] - 0.75, "Seen from the front, 1:3", 0.13)
        D.view(j, "Isometric", (16.5, 7.5), 1 / 5, None, True)
        D.table(
            22,
            20.3,
            (1.1, 1.3, 1.1, 1.7, 1.8, 1.8, 2.1),
            [
                ("Spar", "Face", "Pins", "Pin dia", "Lug thick", "Lug width", "Limit load, lb"),
                *[
                    (
                        k["spar"],
                        f,
                        k["pins"],
                        f"{k[f]['bolt_in']:.3f}",
                        f"{k[f]['lug_in']:.4f}",
                        f"{k['width']:.3f}",
                        f"{k[f]['limit_lb'] * k['pins']:,.0f}",
                    )
                    for k in A.JOINTS
                    for f in ("upper", "lower")
                ],
            ],
            title="Lugs and pins",
        )
        D.text(
            22,
            17.3,
            "Lugs: titanium. Pins: steel, vertical, in double shear.\nEach lug is sized for ultimate load 1.5 x limit x 1.15 fitting factor,\nwith the rule of stage 5. Lug width is the pitch between pins.\nThe body side of the joint is drawn with the same thickness.\nIts fastening to the frames is not designed.",
            0.13,
        )
        D.sheet("Moving surfaces", "1:18")
        s = 1 / 18
        for n, view, at, l in (
            ("flaperon_right", "Top", (6, 18), "Flaperon"),
            ("leading_edge_flap_right", "Top", (6, 11.4), "Leading-edge flap"),
            ("horizontal_tail_right", "Top", (15.5, 17), "Horizontal tail, all-moving"),
            ("rudder", "Right", (14, 10), "Rudder"),
            ("speed_brake_upper_right", "Top", (20.5, 9.5), "Speed brake petal, upper right"),
        ):
            D.view(n + ".SLDPRT", view, at, s)
            b = P[n]["box"]
            hgt = (b[5] - b[2] if view == "Top" else b[4] - b[1]) * s / 2
            D.text(at[0] - 1.4, at[1] - hgt - 0.3, l, 0.15)
        D.view(asm, "Isometric", (7, 4.0), 1 / 75, "Travel_A", True)
        D.view(asm, "Isometric", (17, 4.0), 1 / 75, "Travel_B", True)
        D.text(4, 1.2, "All surfaces at one limit", 0.13)
        D.text(14, 1.2, "All surfaces at the other limit", 0.13)
        f = lambda n: P[n]["weight_lb"]
        R = [
            ("Surface", "Travel, deg", "Hinge or pivot", "Drawn, lb each"),
            ("Flaperon", "+/- 21.5", "79% chord", f"{f('flaperon_right'):.0f}"),
            ("Leading-edge flap", "2 up, 25 down", "14.1% chord", f"{f('leading_edge_flap_right'):.0f}"),
            ("Horizontal tail", "+/- 25", f"z {F['htail']['pivot_z']:.0f}", f"{f('horizontal_tail_right'):.0f}"),
            ("Rudder", "+/- 30", "72% chord", f"{f('rudder'):.0f}"),
            (
                "Speed brake, 4 petals",
                "30 each",
                f"z {F['speedbrake']['z']:.1f}",
                f"{f('speed_brake_upper_right'):.0f}",
            ),
        ]
        D.table(23, 20.3, (3.1, 2.1, 2.3, 2.2), R, title="Travel and weight")
        D.text(
            23,
            18.0,
            "Flaperons, leading-edge flaps, rudder and brakes: 0.063 skins,\nhollow. Ribs, hinges and actuators inside them are not drawn.",
            0.13,
        )
        D.sheet("Body frames", "1:20")
        s = 1 / 20
        q = D.view("body_frames.SLDPRT", "Right", (15, 17.5), s)
        fr = A.frame_list()
        [D.text(q(0, 0, z)[0] - 0.16, 14.9 - 0.28 * (i % 2), f"{z:.0f}", 0.12) for i, (z, _) in enumerate(fr)]
        D.text(2, 14.4, "Frame stations, z", 0.12)
        D.view("body_frames.SLDPRT", "Top", (5, 7.6), 1 / 45)
        D.view("body_frames.SLDPRT", "Isometric", (17, 7.5), 1 / 26, None, True)
        D.view("body_frames.SLDPRT", "Front", (28, 10), s)
        D.text(
            23.5,
            6.8,
            "Frames at z "
            + ", ".join(f"{k['z']:.0f}" for k in A.JOINTS)
            + " carry the wing.\nTheir lower parts are cut by the main wheel bays, and only 1 to 2 in\nremain above the engine, so the wing bending path round the\nengine needs a proper frame design. Not sized for strength.",
            0.13,
        )
        stop.set()
        D.m.ForceRebuild3(False)
        f = A.OUT / "drawings.SLDDRW"
        code = D.m.SaveAs3(str(f), 0, 1)
        pdf = app.GetExportFileData(1)
        e, wn = (win32.VARIANT(pythoncom.VT_BYREF | pythoncom.VT_I4, 0) for _ in "ab")
        pdf.SetSheets(1, NOTHING)
        (d.ROOT / "docs/stage7").mkdir(exist_ok=True)
        ok = D.m.Extension.SaveAs(str(d.ROOT / "docs/stage7/drawings.pdf"), 0, 1, pdf, e, wn)
        print("saved", code, "pdf", ok, e.value)
    clean_pdf(d.ROOT / "docs/stage7/drawings.pdf")


if __name__ == "__main__":
    main()
