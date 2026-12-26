"""Does the model behave like a real F-16 wing? The baseline box is given the F-16's published skin thickness and compared with the General
Dynamics model and test in AFWAL-TR-88-3041: weight, deflection under a 30,000 lb test load, first frequencies. Then: what stress do the
F-16's skins see in my 9 g cases? That becomes the durability limit for the new wing.

Run: python -m structures.f16_check       -> data/stage5_f16_check.json
"""

import json
import numpy as np
from . import ccx, size as S
from .box import G, Box, Layout
from cad import dimensions as d

WEB = 0.15  # in; spar and rib webs. Not in the report; the effect of halving and doubling it is reported


def f16_box(web=WEB, lay=None):
    b = Box(lay or Layout("baseline"))
    inner, outer = S.M["f16_check"]["skin_in"]
    y0, y1 = b.ye[0], b.ye[-1]
    mid = b.nodes[b.corner].mean(1)[:, 1]
    for z, k in enumerate(b.kind):
        b.t[z] = np.interp(mid[b.zone == z].mean(), [y0, y1], [inner, outer]) if k == "skin" else web
    return b.place()


def test_load(b):
    """30,000 lb at buttline 120, shared 17/10/3 between three load cells at fuselage stations 341.9, 362.6 and 378.6 (30 in added for this frame)."""
    x = np.array([341.9, 362.6, 378.6]) + 30
    F = np.zeros((3, 3))
    F[:, 2] = [17000, 10000, 3000]
    z = np.array([b.nodes[np.abs(b.nodes[:, 1] - 120) < 4, 2].min()] * 3)
    return b.spread(np.column_stack([x, np.full(3, 120.0), z]), F)


def main():
    mat = S.material()
    out = {}
    ref = S.M["f16_check"]
    for tag, web, lay in (
        ("model", WEB, Layout("baseline")),
        ("thin_webs", WEB / 2, Layout("baseline")),
        ("thick_webs", WEB * 2, Layout("baseline")),
        ("whole_root_held", WEB, Layout("baseline", joints=())),
    ):
        b = f16_box(web, lay)
        m = S.model(b, mat)
        w = sum(b.weight(mat["rho"]).values())
        r = ccx.static(m, [test_load(b)], d.ROOT / "runs/structures/f16")
        near = np.abs(b.nodes[:, 1] - 120) < 3
        x = b.nodes[near, 0]
        at = np.average(r["u"][0][near, 2], weights=np.exp(-(((x - 386) / 15) ** 2)))
        extra = b.structure_mass(mat["rho"])
        f, _ = ccx.frequency(
            m, d.ROOT / "runs/structures/f16", 3, extra_mass=extra * (ref["torque_box_lb"] / w - 1) / G
        )
        out[tag] = dict(
            ideal_lb=w, factor=ref["torque_box_lb"] / w, deflection_in=float(at), frequency_hz=[float(q) for q in f]
        )
        print(tag, out[tag], flush=True)
    b = f16_box()
    cs = S.chosen("baseline")
    R = S.solve(b, mat, cs, d.ROOT / "runs/structures/f16")
    s = np.moveaxis(R["s"], -1, 0)
    mid, r = (s[0] + s[1]) / 2, np.hypot((s[0] - s[1]) / 2, s[2])
    ok = ~S.at_joint(b)
    name = np.array(b.names)[b.zone]
    rows = {}
    y = b.nodes[b.corner].mean(1)[:, 1]
    for face, v in (("lower", mid + r), ("upper", -(mid - r))):
        for lo, hi in ((0, 0.1), (0.1, 0.25), (0.25, 0.5), (0.5, 0.8)):
            q = (
                ok
                & np.char.startswith(name, face)
                & (y > b.ye[0] + lo * np.ptp(b.ye))
                & (y <= b.ye[0] + hi * np.ptp(b.ye))
            )
            a = v[:, q]
            i = np.unravel_index(a.argmax(), a.shape)
            rows[f"{face} {lo}-{hi}"] = dict(
                peak_ksi=float(a.max() / 1e3), p95_ksi=float(np.percentile(a.max(0), 95) / 1e3), case=cs[i[0]].name
            )
    out["limit_stress"] = rows
    print(json.dumps(rows, indent=0))
    (d.ROOT / "data/stage5_f16_check.json").write_text(json.dumps(out, indent=1), encoding="utf8")


if __name__ == "__main__":
    main()
