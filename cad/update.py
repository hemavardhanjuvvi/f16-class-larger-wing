"""Rebuild the SolidWorks part after data/aircraft.yaml has changed. Run: python -m cad.update      (SolidWorks must be closed)

python -m cad.update            regenerate cad/dimensions.txt, rebuild, check, save the part, STEP and pictures
python -m cad.update --trials   prove the link: change several dimensions one at a time, rebuild, measure, then restore
"""

import copy
import json
import sys
import time
import pythoncom
import win32com.client as win32
from . import dimensions as d
from .build import PART
from .sw import IN, Part, call, solidworks

STEP = PART.with_suffix(".step")


def open_part(app):
    e, w = (win32.VARIANT(pythoncom.VT_BYREF | pythoncom.VT_I4, 0) for _ in range(2))
    m = app.OpenDoc6(str(PART), 1, 1, "", e, w)
    if m is None:
        raise RuntimeError(f"could not open {PART.name}: {e.value}")
    p = Part.__new__(Part)
    p.app, p.m, p.linked = app, m, True
    p.ext, p.sm, p.fm, p.eq = m.Extension, m.SketchManager, m.FeatureManager, m.GetEquationMgr
    p.eq.AutomaticRebuild = False
    if (p.eq.FilePath or "").lower() != str(d.FILE).lower():
        p.eq.FilePath = str(d.FILE)
        p.eq.LinkToFile = True
    return p


def refresh(p, y):
    """Write the dimensions file, reload it in the part and rebuild. Returns what the part measures afterwards."""
    t = time.time()
    vals = d.evaluate(d.write(y=y))
    if not call(p.eq, "UpdateValuesFromExternalEquationFile"):
        raise RuntimeError("the dimensions file did not load")
    p.finish()
    out = p.measure() | extents(p) | {"problems": p.problems(), "seconds": round(time.time() - t, 1)}
    out["mismatches"] = compare(p, vals)
    return out


def extents(p):
    b = call(p.bodies()[0], "GetBodyBox")
    x0, y0, z0, x1, y1, z1 = [c / IN for c in b]
    return dict(length_in=round(z1 - z0, 2), span_in=round(x1 - x0, 2), height_in=round(y1 - y0, 2))


def compare(p, vals):
    """Global variables whose value in the part differs from the value Python works out from the same file."""
    bad, seen = [], 0
    for i in range(call(p.eq, "GetCount")):
        name = p.eq.Equation(i).split("=")[0].strip().strip('"')
        if name in vals:
            seen += 1
            if abs(p.eq.Value(i) - vals[name]) > 1e-3:
                bad.append((name, p.eq.Value(i), vals[name]))
    return bad if seen == len(vals) else bad + [f"only {seen} of {len(vals)} variables found"]


def trials(y):
    """Named changes to the source file. Each must rebuild cleanly and move the part by the expected amount."""

    def ch(*edits):
        q = copy.deepcopy(y)
        for path, v in edits:
            o = q
            for k in path[:-1]:
                o = o[k]
            o[path[-1]] = v
        return q

    b, o = y["baseline"], y["outer_shape"]
    spine = copy.deepcopy(o["main_body"]["sections"])
    spine[13][2] += 0.15
    spine[14][2] += 0.15
    return {
        "baseline": y,
        "wing area +25%": ch((("baseline", "wing", "area_ft2"), b["wing"]["area_ft2"] * 1.25)),
        "wing sweep 45 deg": ch((("baseline", "wing", "le_sweep_deg"), 45.0)),
        "tail span +10%": ch(
            (("baseline", "htail_model_scale", "semispan_in"), b["htail_model_scale"]["semispan_in"] * 1.1),
            (("baseline", "htail_model_scale", "area_both_ft2"), b["htail_model_scale"]["area_both_ft2"] * 1.1),
        ),
        "spine raised 2.25 in": ch((("outer_shape", "main_body", "sections"), spine)),
        "inlet area +10%": ch(
            (("outer_shape", "inlet_duct", "inlet_area_in2"), o["inlet_duct"]["inlet_area_in2"] * 1.1)
        ),
        "back to baseline": y,
    }


if __name__ == "__main__":
    if set(sys.argv[1:]) - {"--trials"}:
        sys.exit(__doc__)
    y = d.load()
    with solidworks() as app:
        p = open_part(app)
        if "--trials" in sys.argv:
            out = {}
            try:
                for name, q in trials(y).items():
                    out[name] = refresh(p, q)
                    print(name, out[name], flush=True)
            finally:
                d.write(y=y)
            (d.ROOT / "cad/trials.json").write_text(json.dumps(out, indent=1), encoding="utf8")
        else:
            r = refresh(p, y)
            print(r)
            if r["problems"] or r["mismatches"]:
                raise SystemExit("not saved: fix the problems above first")
            p.m.SetUserPreferenceToggle(198, True)
            p.m.ShowNamedView2("", 7)
            call(p.m, "ViewZoomtofit2")  # opens tidy: planes hidden
            print("part saved, code", p.m.SaveAs3(str(PART), 0, 1))
            print("STEP saved, code", p.m.SaveAs3(str(STEP), 0, 1))
            areas = {}
            for f in call(p.bodies()[0], "GetFaces"):
                n = call(call(f, "GetFeature"), "Name")
                areas[n] = areas.get(n, 0) + call(f, "GetArea") / IN**2 / 144
            (d.ROOT / "cad/measured.json").write_text(
                json.dumps(r | {"face_area_ft2": {k: round(v, 3) for k, v in areas.items()}}, indent=1), encoding="utf8"
            )
            print(areas)
            p.pictures(d.ROOT / "cad/img")
