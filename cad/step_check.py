"""Second opinion on the full CAD without SolidWorks. Run: python -m cad.step_check

Reads the neutral STEP file with the open-source gmsh/OpenCASCADE kernel, and compares body count and volume with what SolidWorks reported.
"""

import json
import gmsh
from . import dimensions as d, full as A


def main():
    p = json.loads((d.ROOT / "data/stage7_parts.json").read_text(encoding="utf8"))
    want = {n: v for n, v in p.items() if n in A.PARTS}
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.option.setString("Geometry.OCCTargetUnit", "INCH")
    got = gmsh.model.occ.importShapes(str(A.OUT / "aircraft.step"))
    gmsh.model.occ.synchronize()
    solids = [t for k, t in got if k == 3]
    vol = [gmsh.model.occ.getMass(3, t) for t in solids]
    gmsh.finalize()
    o = dict(
        bodies=len(solids),
        bodies_solidworks=sum(v["bodies"] for v in want.values()),
        volume_in3=sum(vol),
        volume_solidworks=sum(v["volume_in3"] for v in want.values()),
        smallest_in3=min(vol),
    )
    o["difference"] = o["volume_in3"] / o["volume_solidworks"] - 1
    (d.ROOT / "data/stage7_step_check.json").write_text(json.dumps(o, indent=1), encoding="utf8")
    print(o)


if __name__ == "__main__":
    main()
