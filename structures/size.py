"""Choose every thickness in the wing box: solve the shell model for all load cases, compare with the limits, resize, repeat.

Run: python -m structures.size [l_dur b_dur ...]      about 7 minutes for each design in DESIGNS -> data/stage5_sizing.json
Rules, on stresses at limit load: no yield; and at 1.5 x limit no rupture (tension on the material left between fastener holes), no compression
yield and no buckling of any skin or web panel. The skins must also stay under a durability stress
at limit load, taken from the real F-16's skin thickness. Stresses are at element centres.
The row beside the joint has its own thicker skin zone; its stress depends on the mesh, so it needs a detailed fitting analysis.
"""

import json
import sys
import time
import numpy as np
import yaml
from . import ccx, loads
from .box import G, Box, Layout, panel_reserve
from cad import dimensions as d

M = yaml.safe_load((d.ROOT / "data/aircraft.yaml").read_text(encoding="utf8"))["structure"]
SF = M["ultimate_factor"]
MIN = dict(skin=M["min_gauge_in"]["skin"], spar=M["min_gauge_in"]["web"], rib=M["min_gauge_in"]["web"])
K = 1000.0
DURABLE = True  # False: static strength and buckling only


GOVERN = (
    "Pull-up M0.9 sea level",
    "Pull-up M1.4 800 kt",
    "Corner M0.9 10 deg",
    "Roll, flaperon down M0.9",
    "Roll, flaperon down M1.4",
)  # full fuel and wing tanks empty; all 24 are checked at the end


def chosen(name):
    return [
        c
        for c in loads.cases(name)
        if c.name.split(", full")[0].split(", wing")[0] in GOVERN or "Push-over" in c.name and "empty" not in c.name
    ]


def case_loads(box, cases, mat, non_structural=True):
    """Node forces for each limit case: air pressure, less the weight of structure, attached parts and fuel times the load factor."""
    out, _cache = [], {}
    for c in cases:
        P, F = loads.facets(c, box.lay.root)
        f = box.spread(P * 12, F)
        w = box.structure_mass(mat["rho"]) * M["non_optimum_factor"] + box.fluid(c.wing_fuel_lb)
        if non_structural:
            w = w + hung(box)
        f = f.copy()
        f[:, 2] -= c.nz * w
        out.append(f)
    return out


def hung(box):
    """Leading-edge flap, flaperon and edges: weights hung on the front and rear spars, lb per node."""
    L = box.lay
    s = M["secondary_psf"]
    w = np.zeros(len(box.nodes))
    y = box.nodes[:, 1]
    i, j, k = box.ijk.T
    ends = np.isin(k, (0, 2 * L.deep))
    for m, psf, frac in ((i == 0, s["leading_edge"], L.front), (i == 2 * box.nx, s["trailing_edge"], 1 - L.rear)):
        q = m & ends
        c = L.chord(y[q]) * frac
        total = psf * np.trapezoid(L.chord(box.ye) * frac, box.ye) / 144
        w[q] += total * c / c.sum()
    return w


def model(box, mat):
    return ccx.Model(box.nodes, box.quads, box.zone, box.t, mat["E"], mat["nu"], mat["rho"] / G, box.fixed())


def pitch(box):
    """Unsupported panel width of every quad: spar spacing for skins (square to the spars), depth for webs."""
    L = box.lay
    c = box.nodes[box.corner].mean(1)
    kind = box.kind[box.zone]
    y = c[:, 1]
    s = (c[:, 0] - L.le(y)) / L.chord(y)
    yr = L.y_rib()
    n = np.where(y > yr[L.half_from], L.bays // 2, L.bays) if L.half_from < len(yr) else np.full(len(y), L.bays)
    slope = np.array([(L.le(b + 1) + f * L.chord(b + 1)) - (L.le(b) + f * L.chord(b)) for b, f in zip(y, s)])
    w = L.chord(y) * (L.rear - L.front) / n * np.cos(np.arctan(slope))
    h = np.array([box.depth[q].max() for q in box.corner])
    return np.where(kind == "skin", w, h)


def demands(box, R, mat):
    """For each load case and quad, the ratio needed / available for strength and the panel buckling reserve (both at ultimate)."""
    s11, s22, s12 = np.moveaxis(R["s"], -1, 0)
    vm = np.maximum(R["vm_top"], R["vm_bottom"])
    mid, r = (s11 + s22) / 2, np.hypot((s11 - s22) / 2, s12)
    hi, lo = mid + r, mid - r
    skin = box.kind[box.zone] == "skin"
    net = np.where(skin, M["hole_factor"], 1.0)
    out = dict(
        yield_=vm / mat["Fty"],
        tension=SF * hi / (net * mat["Ftu"]),
        compression=-SF * lo / mat["Fcy"],
        shear=SF * r / mat["Fsu"],
    )
    if DURABLE:
        out["durability"] = np.where(skin, np.maximum(hi, -lo) / (M["durability_ksi"] * K), 0)
    t, b = box.t[box.zone], pitch(box)
    out["buckling"] = SF / panel_reserve(mat["Ec"], t, b, np.where(skin, -s22, 0), s12)
    return out


def at_joint(box):
    return (
        box.nodes[box.corner][:, :, 1].min(1) <= box.ye[0] + 1e-6
    )  # row beside the joint and the root rib: stresses there depend on the mesh


def material(name=None):
    a = yaml.safe_load((d.ROOT / "data/materials.yaml").read_text(encoding="utf8"))
    q = a["design"][name or M["alloy"]]
    return dict(
        E=q["E_msi"] * 1e6,
        Ec=q["Ec_msi"] * 1e6,
        nu=q["poisson"],
        rho=q["density_lb_in3"],
        **{k: q[k + "_ksi"] * K for k in ("Ftu", "Fty", "Fcy", "Fsu")},
    )


def solve(box, mat, cs, folder, tries=8):
    """Static solution; if the PC is short of memory, wait a minute and try again."""
    for n in range(tries):
        try:
            return ccx.static(model(box, mat), case_loads(box, cs, mat), folder)
        except MemoryError as e:
            print("waiting for memory:", str(e)[:70], flush=True)
            time.sleep(60)
    raise MemoryError("not enough free memory for the solver")


def size(lay, rounds=9, log=True, t=None, margin=1.0, tag=""):
    mat = material()
    cs = chosen(lay.aircraft)
    box = Box(lay, t)
    hist = []
    for n in range(rounds + 1):
        R = solve(box, mat, cs, d.ROOT / f"runs/structures/{lay.aircraft}_{lay.bays}{tag}")
        D = demands(box, R, mat)
        need = np.zeros(len(box.t))
        why = [""] * len(need)
        case = [""] * len(need)
        for k, v in D.items():
            f = v ** (1 / 3 if k == "buckling" else 1)
            for z in range(len(need)):
                q = f[:, box.zone == z]
                a = np.unravel_index(np.argmax(q), q.shape)
                if q[a] > need[z]:
                    need[z], why[z], case[z] = q[a], k.strip("_"), cs[a[0]].name
        w = box.weight(mat["rho"])
        hist.append(sum(w.values()))
        worst = max(need)
        if log:
            print(
                n,
                {k: round(v) for k, v in w.items()},
                f"worst {worst:.3f} in {box.names[int(np.argmax(need))]}: {why[int(np.argmax(need))]}, {case[int(np.argmax(need))]}; {R['stats']['seconds']} s",
                flush=True,
            )
        if n == rounds:
            break
        low = np.array([MIN[k] for k in box.kind])
        new = np.maximum(box.t * (need * margin) ** (0.8 if n < rounds - 3 else 1), low)
        if n == rounds - 1:
            new = (
                np.ceil(np.maximum(box.t * np.maximum(need * margin, 0.97), low) / 0.005 - 1e-6) * 0.005
            )  # last pass: round up to 0.005 in
        box.t = new
        box.place()
    return (
        box,
        R,
        D,
        dict(
            zones={
                n: dict(t=float(a), used=float(b), why=c, case=e)
                for n, a, b, c, e in zip(box.names, box.t, need, why, case)
            },
            weight_history=hist,
            weight_lb=w,
            tip_in=[float(u[:, 2][np.argmax(np.abs(u[:, 2]))]) for u in R["u"]],
            cases=[c.name for c in cs],
        ),
    )


OUT = d.ROOT / "data/stage5_sizing.json"
big = lambda **k: Layout("larger", **k)
# tag: layout, durability rule on, margin. The larger wing's loads were worked out for an aircraft 1.1% lighter than it turned out, hence 1.5%
DESIGNS = dict(
    b_dur=(Layout("baseline"), True, 1.0),
    l_dur=(big(), True, 1.015),
    b_joint=(Layout("baseline"), False, 1.0),
    l_static=(big(), False, 1.015),
    l_14=(big(bays=14, joints=(5, 7, 9, 11)), True, 1.015),
    l_10=(big(bays=10, joints=(3, 5, 7, 8)), True, 1.015),
)


def design(tag, rounds=9):
    """Size one design, starting from the saved thicknesses if there are any, and save it."""
    global DURABLE
    lay, DURABLE, margin = DESIGNS[tag]
    old = json.loads(OUT.read_text(encoding="utf8")) if OUT.exists() else {}
    z = old.get(tag, {}).get("zones", {})
    names = Box(lay).names
    box, R, D, o = size(
        lay, rounds, t=[z[n]["t"] for n in names] if set(names) == set(z) else None, margin=margin, tag="_" + tag
    )
    old[tag] = o | dict(layout=lay.__dict__, margin=margin)
    if max(q["used"] for q in o["zones"].values()) > 1.005:
        print("NOT SETTLED: run again for more rounds")
    OUT.write_text(json.dumps(old, indent=1), encoding="utf8")
    return old[tag]


if __name__ == "__main__":
    for a in sys.argv[1:] or DESIGNS:
        print(a, {k: round(v) for k, v in design(a)["weight_lb"].items()}, flush=True)
