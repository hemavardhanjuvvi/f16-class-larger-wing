"""Does the change from one wing to the other depend on the mesh? Repeats two Mach numbers on a coarse mesh (about half the points).

Run: python -m cfd.increment       Writes data/cfd_coarse.json.
"""

import json
from cad import dimensions as d
from . import run
from .mesh import OUT, build

out = []
for name in ("baseline", "larger"):
    if not (OUT / f"{name}_coarse.su2").exists():
        build(name, "coarse")
    for M in (0.9, 1.6):
        for a in (0, 4, 8):
            f = run.RUNS / f"{name}_coarse" / f"M{M:g}_a{a:g}/result.json"
            r = json.loads(f.read_text()) if f.exists() else run.point(name, "coarse", M, a, iters=1200, scheme="JST")
            out.append(r)
            print(name, M, a, r["CL"], r["CD"], r["CMy"], flush=True)
(d.ROOT / "data/cfd_coarse.json").write_text(json.dumps(out, indent=1), encoding="utf8")
