"""Three small local thickness increases found with the fine mesh, and what they do there. Carry them into the CAD in stage 7.

Run: python -m structures.local_fix      about 2 minutes, 1.5 GB of memory -> data/stage5_local_fix.json
"""

import json
from . import ccx, loads, size as S, verify as V
from cad import dimensions as d


def main():
    z = json.loads(json.dumps(V.sizing()))
    FIX = {"rear spar 4": 0.080, "inner spar J": 0.390, "inner spar 0": 0.180}
    mat = S.material()
    names = ["Roll, flaperon down M1.4, full fuel", "Pull-up M1.4 800 kt, full fuel"]
    cs = [c for n in names for c in loads.cases("larger") if c.name == n]
    w0 = sum(V.sized_box(z).weight(mat["rho"]).values())
    for k, v in FIX.items():
        z["zones"][k]["t"] = v
    add = sum(V.sized_box(z).weight(mat["rho"]).values()) - w0
    b = V.sized_box(z, per_bay=4, size=2.5, deep=3)
    m = S.model(b, mat)
    R = V.patient(lambda: ccx.static(m, V.forces(b, cs, mat), V.WORK / "fix"))
    D = S.demands(b, R, mat)
    P = V.groups(b)
    out = dict(thickness_in=FIX, added_lb_per_side=add, quads=len(b.quads))
    for g in ("wing", "joint row"):
        out[g] = {
            k: dict(ratio=round(v["ratio"], 3), zone=v["zone"], quads_over=v["quads_over"])
            for k, v in V.worst(b, D, P[g], names).items()
        }
    out["rear spar 4 yield"] = float(D["yield_"][:, b.zone == b.names.index("rear spar 4")].max())
    print(json.dumps(out, indent=1))
    (d.ROOT / "data/stage5_local_fix.json").write_text(json.dumps(out, indent=1), encoding="utf8")


if __name__ == "__main__":
    main()
