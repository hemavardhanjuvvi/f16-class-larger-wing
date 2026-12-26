"""Two side studies. Finished points are reused; anything missing is run.

Run: python -m cfd.studies grid          scheme and mesh, F-16 at Mach 0.9          -> data/cfd_mesh_study.json
     python -m cfd.studies stability     why is the low-speed neutral point too far aft?   -> data/cfd_stability_tests.json
"""

import json
import os
import sys
from cad import dimensions as d
from . import mesh, run


def once(name, level, mach, alpha, tag="", folder=None, **kw):
    f = (folder or run.RUNS) / f"{name}_{level}{tag}" / f"M{mach:g}_a{alpha:g}/result.json"
    return json.loads(f.read_text()) if f.exists() else run.point(name, level, mach, alpha, iters=900, tag=tag, **kw)


def grid():
    """The upwind (ROE) runs were stopped after three: they cost more and showed the same mesh trend."""
    out, base = [], run.RUNS
    for scheme, cases in (
        ("JST", [(l, a) for l in ("coarse", "medium", "fine") for a in (0, 4)]),
        ("ROE", [("coarse", 0), ("coarse", 4), ("medium", 0)]),
    ):
        run.RUNS = base / f"grid_{scheme}"
        (run.RUNS / "mesh").mkdir(parents=True, exist_ok=True)
        for level, a in cases:
            src, dst = base / f"mesh/baseline_{level}.su2", run.RUNS / f"mesh/baseline_{level}.su2"
            if not src.exists():
                mesh.build("baseline", level)
            if not dst.exists():
                os.link(src, dst)
            out.append(once("baseline", level, 0.9, a, scheme=scheme) | {"scheme": scheme})
    run.RUNS = base
    return "cfd_mesh_study.json", out


def stability():
    """Sharpen the strake edge in the mesh, then take the engine jet away."""
    if not (mesh.OUT / "baseline_strake.su2").exists():
        mesh.STRAKE, mesh.LEVEL["strake"] = "strake", 0.5
        mesh.build("baseline", "strake")
        mesh.STRAKE = ""
    return "cfd_stability_tests.json", [once("baseline", "strake", 0.3, a, scheme="JST") for a in (0, 5)] + [
        once("baseline", "medium", 0.3, a, tag="_ft", scheme="JST", flow_through=True) | {"level": "medium, no engine"}
        for a in (0, 5)
    ]


if __name__ == "__main__":
    name, rows = {"grid": grid, "stability": stability}[sys.argv[1]]()
    (d.ROOT / "data" / name).write_text(json.dumps(rows, indent=1), encoding="utf8")
    print(name, len(rows))
