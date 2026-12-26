"""All CFD points for the baseline and the larger wing. Run: python -m cfd.campaign       Finished points are kept, so it can be restarted.

Scheme and mesh were chosen by the refinement study (data/cfd_mesh_study.json). Results go to data/cfd_points.json.
"""

import json
from cad import dimensions as d
from . import run
from .mesh import OUT, build

SCHEME, LEVEL = "JST", "medium"
POINTS = {0.9: (0, 4, 8), 1.6: (0, 4, 8), 0.3: (0, 5, 10), 1.4: (0, 4, 8), 0.6: (0, 4, 8)}


def main():
    out = []
    FILE = d.ROOT / "data/cfd_points.json"
    for name in ("baseline", "larger"):
        if not (OUT / f"{name}_{LEVEL}.su2").exists():
            build(name, LEVEL)
    for M, alphas in POINTS.items():
        for name in ("baseline", "larger"):
            for a in alphas:
                f = run.RUNS / f"{name}_{LEVEL}" / f"M{M:g}_a{a:g}/result.json"
                try:
                    r = (
                        json.loads(f.read_text())
                        if f.exists()
                        else run.point(name, LEVEL, M, a, iters=1200, scheme=SCHEME)
                    )
                except Exception as e:
                    print(name, M, a, "FAILED", str(e)[-300:], flush=True)
                    continue
                out.append(r)
                print(
                    name,
                    M,
                    a,
                    *(f"{k} {r[k]:.4f}" for k in ("CL", "CD", "CMy")),
                    r["iterations"],
                    f"drop {r['residual_drop']:.1f}",
                    f"{r['seconds']}s",
                    flush=True,
                )
                FILE.write_text(json.dumps(out, indent=1), encoding="utf8")


if __name__ == "__main__":
    main()
