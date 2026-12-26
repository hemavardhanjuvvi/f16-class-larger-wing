"""Size the wing box again with the rolling, load-relief and flown cases of stage 6 added to the stage 5 cases.

Run: python -m structures.resize larger; python -m structures.resize baseline; python -m structures.resize check      -> data/stage6_wing.json
Same rules as structures.size (yield, 1.5 x limit strength and panel buckling, durability). The F-16 is sized the same way because its published
box weight sets the factor from ideal to real weight. The larger wing keeps the three webs of stage 5's fine-mesh fix as least thicknesses.
"""

import os

os.environ.setdefault("CCX_THREADS", "4")
import json
import sys
import numpy as np
from cad import dimensions as d
from . import ccx, loads as L, roll_check as C, size as S, verify as V, weight as W

OUT = d.ROOT / "data/stage6_wing.json"
TAG = dict(larger="l_roll", baseline="b_roll")
MARGIN = dict(
    larger=1.02, baseline=1.0
)  # the larger wing's loads were worked out for a lighter aircraft; check() compares this with the weight it ends up with


def cases(name, every=False):
    """Stage 5 cases (those that govern, or all) and every stage 6 case."""
    flights = {"rolling pull-up": C.fly(name), "roll reversal": C.fly(name, True)} | {
        f"7.2 g turn, {H} ft gust": C.fly_gust(name, H) for H in C.GUST_H
    }
    return (L.cases(name) if every else S.chosen(name)) + C.make(name, flights)


def solve(box, mat, cs, folder):
    return V.patient(lambda: ccx.static(S.model(box, mat), C.node_forces(box, cs, mat), folder))


def size(name, rounds=9):
    old = C.design(name)
    mat = S.material()
    box = V.sized_box(old)
    cs = cases(name)
    names = [c.name for c in cs]
    low = np.array([S.MIN[k] for k in box.kind])
    hist = []
    S.DURABLE = True
    if name == "larger":
        for k, t in json.loads((d.ROOT / "data/stage5_local_fix.json").read_text(encoding="utf8"))[
            "thickness_in"
        ].items():
            low[box.names.index(k)] = t
    print(name, len(cs), "cases", flush=True)
    for n in range(rounds + 1):
        R = solve(box, mat, cs, V.RUN / f"resize_{name}")
        D = S.demands(box, R, mat)
        need = np.zeros(len(box.t))
        why = [""] * len(need)
        case = [""] * len(need)
        for k, v in D.items():
            f = v ** (1 / 3 if k == "buckling" else 1)
            for z in range(len(need)):
                q = f[:, box.zone == z]
                a = np.unravel_index(np.argmax(q), q.shape)
                if q[a] > need[z]:
                    need[z], why[z], case[z] = q[a], k.strip("_"), names[a[0]]
        w = box.weight(mat["rho"])
        hist.append(sum(w.values()))
        i = int(need.argmax())
        print(
            n,
            {k: round(v, 1) for k, v in w.items()},
            f"worst {need[i]:.3f} {box.names[i]}: {why[i]}, {case[i]}; {R['stats']['seconds']} s",
            flush=True,
        )
        if n == rounds:
            break
        want = need * MARGIN[name]
        new = np.maximum(box.t * want ** (0.8 if n < rounds - 3 else 1), low)
        if n == rounds - 1:
            new = np.ceil(np.maximum(box.t * np.maximum(want, 0.97), low) / 0.005 - 1e-6) * 0.005
        box.t = new
        box.place()
    out = json.loads(OUT.read_text(encoding="utf8")) if OUT.exists() else {}
    out[TAG[name]] = dict(
        zones={
            n: dict(t=float(a), used=float(b), why=c, case=e, stage5_t=old["zones"][n]["t"])
            for n, a, b, c, e in zip(box.names, box.t, need, why, case)
        },
        weight_history=hist,
        weight_lb=w,
        margin=MARGIN[name],
        cases=names,
        layout=old["layout"],
    )
    OUT.write_text(json.dumps(out, indent=1), encoding="utf8")


def top(D, names, q, box):
    return {
        k: dict(use=v["ratio"], case=v["case"], zone=v["zone"], quads_over=v["quads_over"])
        for k, v in V.worst(box, D, q, names).items()
    }


def fine_mesh(z, cs):
    """Fine mesh, as it is and averaged over one design-mesh element (panel rule: over one panel), as in verify.patch."""
    mat = S.material()
    base = V.sized_box(z)
    box = V.sized_box(z, **V.MESHES["fine"])
    R = solve(box, mat, cs, V.RUN / "resize_fine")
    names = [c.name for c in cs]
    raw = S.demands(box, R, mat)
    A, P = V.averaging(base, box), V.panels(base)
    mean = lambda M, v: np.stack([M @ q for q in v])
    full = lambda s, b: dict(
        s=s,
        **{
            k: np.sqrt((q := s + g * b)[..., 0] ** 2 - q[..., 0] * q[..., 1] + q[..., 1] ** 2 + 3 * q[..., 2] ** 2)
            for k, g in (("vm_top", 1), ("vm_bottom", -1))
        },
    )
    s, b = mean(A, R["s"]), mean(A, R["sb"])
    D = S.demands(base, full(s, b), mat)
    D["buckling"] = S.demands(base, full(mean(P, s), mean(P, b)), mat)["buckling"]
    g, h = V.groups(base), V.groups(box)
    skin = box.kind[box.zone] == "skin"
    return dict(
        cases=names,
        averaged={
            "wing": top(D, names, g["wing"] | g["root rib"], base),
            "joint row": top(D, names, g["joint row"], base),
        },
        local={
            "wing": top(raw, names, h["wing"] | h["root rib"], box),
            "joint row": top(raw, names, h["joint row"], box),
        },
        percent_area_over={
            k.strip("_"): dict(
                skin=float(100 * box.area[skin & (v.max(0) > 1)].sum() / box.area[skin].sum()),
                web=float(100 * box.area[~skin & (v.max(0) > 1)].sum() / box.area[~skin].sum()),
            )
            for k, v in raw.items()
        },
    )


def check():
    out = json.loads(OUT.read_text(encoding="utf8"))
    save = lambda: OUT.write_text(json.dumps(out, indent=1), encoding="utf8")
    mat = S.material()
    S.DURABLE = True
    r = out.setdefault("check", {})
    for name, tag in TAG.items():
        z = out[tag]
        box = V.sized_box(z)
        cs = cases(name, True)
        names = [c.name for c in cs]
        R = solve(box, mat, cs, V.RUN / "resize_check")
        D = S.demands(box, R, mat)
        every = np.ones(len(box.quads), bool)
        keys = list(D)
        A = np.array([D[k].max(1) for k in keys])
        r[name] = dict(
            cases=len(cs),
            highest=top(D, names, every, box),
            by_case={
                n: dict(
                    use=float(A[:, i].max()),
                    check=keys[int(A[:, i].argmax())].strip("_"),
                    buckling=float(D["buckling"][i].max()),
                )
                for i, n in enumerate(names)
            },
        )
        r[name]["passes"] = all(v["use"] <= 1 for v in r[name]["highest"].values())
        print(name, r[name]["highest"], flush=True)
        save()
        if name == "larger":
            big, bigD = cs, D
    z = out["l_roll"]
    b = r["larger"]["by_case"]
    pick = []
    for k in ("yield_", "shear", "durability", "buckling"):
        c = big[int(bigD[k].max(1).argmax())]
        if c not in pick:
            pick.append(c)
    new = [c for c in big if isinstance(c, C.RollCase)]
    r["fine_mesh_rolling"] = fine_mesh(
        z,
        sorted(new, key=lambda c: -b[c.name]["use"])[:1]
        + sorted(new, key=lambda c: -b[c.name]["buckling"])[:1]
        + [c for c in new if c.name == "Flown roll reversal: largest nose-up twist, plant spread"],
    )
    save()
    r["fine_mesh"] = fine_mesh(z, pick)
    print(r["fine_mesh"], flush=True)
    save()
    order = sorted(range(len(big)), key=lambda i: -b[big[i].name]["buckling"])
    some = [big[i] for i in order[:4]]
    some += [c for c in big if c.name in ("Roll, flaperon down M0.9, full fuel", "Push-over M0.9 sea level, full fuel")]
    box = V.sized_box(z)
    q = V.patient(lambda: V.critical(S.model(box, mat), C.node_forces(box, some, mat), V.RUN / "resize_buckle", 2))
    r["whole_wing_buckling"] = dict(
        needed=S.SF, design_mesh={c.name: dict(factor=float(x[0][0]), modes_missed=x[2]) for c, x in zip(some, q)}
    )
    low = min(range(len(some)), key=lambda i: q[i][0][0])
    for a, h, deep in ((4, 2.5, 2), (6, 2.5, 2), (4, 2.5, 3)):
        f = V.sized_box(z, per_bay=a, size=h, deep=deep)
        x = V.patient(
            lambda: V.critical(S.model(f, mat), C.node_forces(f, [some[low]], mat), V.RUN / "resize_buckle", 2)
        )[0]
        r["whole_wing_buckling"][f"{a} a bay, {h} in, {deep} deep"] = dict(
            case=some[low].name, factor=float(x[0][0]), modes_missed=x[2]
        )
        print(r["whole_wing_buckling"], flush=True)
        save()
    all_ = W.sizing() | {k: out[k] for k in TAG.values()}
    old = json.loads((d.ROOT / "data/stage5_weight.json").read_text(encoding="utf8"))
    W.RULES = dict(durability=(TAG["baseline"], TAG["larger"]))
    new = W.main(all_, write=False)
    k5 = old["weight"]["rules"]["durability"]["factor"]
    ideal = {t: sum(all_[t]["weight_lb"].values()) for t in ("l_dur", "b_dur", "l_roll", "b_roll")}
    fix = json.loads((d.ROOT / "data/stage5_local_fix.json").read_text(encoding="utf8"))["added_lb_per_side"]
    r["weight"] = dict(
        ideal_one_wing=ideal,
        added_both_wings_same_factor=2 * k5 * (ideal["l_roll"] - ideal["l_dur"]),
        of_which_stage5_fix=2 * k5 * fix,
        stage5_empty=old["weight"]["empty"]["central"],
        empty_recalibrated=new["weight"]["empty"]["central"],
    )
    r["weight"]["empty_same_factor"] = r["weight"]["stage5_empty"] + r["weight"]["added_both_wings_same_factor"]
    e = r["weight"]["empty_same_factor"]
    r["weight"]["loads_weight_ratio"] = (
        max(
            c["weight_lb"]
            for c in json.loads((d.ROOT / "data/stage5_loads.json").read_text(encoding="utf8"))["cases"]["larger"]
        )
        + e
        - old["stage3_empty_lb"]
    ) / max(
        c["weight_lb"]
        for c in json.loads((d.ROOT / "data/stage5_loads.json").read_text(encoding="utf8"))["cases"]["larger"]
    )
    r["fuel"] = new["fuel"]
    r["mass_recalibrated"] = new["mass"]["central"]
    r["performance"] = W.performance(dict(central=e))[0]
    r["frequency"] = V.frequency(z, {}, k5)
    save()
    W.show(new)
    print(json.dumps(r["weight"], indent=1), r["frequency"], flush=True)


if __name__ == "__main__":
    a = sys.argv[1] if len(sys.argv) > 1 else "check"
    size(a) if a in TAG else check()
