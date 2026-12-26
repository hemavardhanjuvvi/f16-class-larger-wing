"""Make the larger-wing part from the baseline part. Run: python -m cad.variant      (SolidWorks must be closed)

The baseline file is copied and never changed. The copy follows its own generated file, cad/dimensions_larger_wing.txt, which is the
baseline's data/aircraft.yaml with the wing area multiplied by larger_wing.area_factor. The fuselage, tails and moment reference stay put.
"""

import copy
import json
import shutil
from . import dimensions as d, update
from .sw import IN, call, solidworks

PART, FILE = d.ROOT / "cad/f16_class_larger_wing.SLDPRT", d.ROOT / "cad/dimensions_larger_wing.txt"


def spec(y=None):
    q = copy.deepcopy(y or d.load())
    q["baseline"]["wing"]["area_ft2"] *= q["larger_wing"]["area_factor"]
    return q


def main():
    y = spec()
    base = d.write
    shutil.copyfile(update.PART, PART)
    update.PART = PART
    d.FILE = FILE
    d.write = lambda path=FILE, y=None: base(FILE, y)
    d.write(y=y)
    with solidworks() as app:
        p = update.open_part(app)
        r = update.refresh(p, y)
        print(r)
        if r["problems"] or r["mismatches"]:
            PART.unlink(missing_ok=True)
            raise SystemExit("not saved: fix the problems above first")
        p.m.ShowNamedView2("", 7)
        call(p.m, "ViewZoomtofit2")
        print("part", p.m.SaveAs3(str(PART), 0, 1), "STEP", p.m.SaveAs3(str(PART.with_suffix(".step")), 0, 1))
        areas = {}
        for f in call(p.bodies()[0], "GetFaces"):
            n = call(call(f, "GetFeature"), "Name")
            areas[n] = areas.get(n, 0) + call(f, "GetArea") / IN**2 / 144
        (d.ROOT / "cad/measured_larger_wing.json").write_text(
            json.dumps(r | {"face_area_ft2": {k: round(v, 3) for k, v in areas.items()}}, indent=1), encoding="utf8"
        )
        p.pictures(d.ROOT / "cad/img_larger_wing")


if __name__ == "__main__":
    main()
