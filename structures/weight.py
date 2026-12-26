"""Wing weight build-up, fuel room, performance and mass properties with the sized wing boxes.

Run: python -m structures.weight       Writes data/stage5_weight.json. Needs the sizing results (data/stage5_sizing.json or runs/structures/<tag>.json).

Box: ideal shell weight x one factor, set so that the F-16 box sized by the same rule weighs the published 840 lb. The factor covers fasteners, caps, lands,
fittings and whatever the model leaves out. Flaps go with their plan area. Only DIFFERENCES from the F-16 are added to its real empty weight.
Body frames are not sized in this stage; frames() gives an allowance. Nothing else is allowed to grow: gear, tail, controls and fuel system stay the same.
"""

import json
from dataclasses import replace
import numpy as np
import yaml
from cad import dimensions as d

SPEC = d.load()
ST, WS, MASS = SPEC["structure"], SPEC["wing_study"], SPEC["baseline"]["mass"]
CHECK = ST["f16_check"]
ALLOY = yaml.safe_load((d.ROOT / "data/materials.yaml").read_text(encoding="utf8"))["design"][ST["alloy"]]
RULES = dict(durability=("b_dur", "l_dur"), static=("b_joint", "l_static"))
BOTH = ("baseline", "larger")  # sizing tags: F-16, larger wing. The first rule is the design rule
AF = SPEC["larger_wing"]["area_factor"]
G = 32.174
FACTOR_RANGE = (1.0, 2.0)  # real / ideal weight of the EXTRA box material
FRAME = dict(
    depth_in=6.0, depth_range=(7.0, 5.0)
)  # assumed: radial depth of the ring frames between the skin and the duct or engine
FUEL_DENSITY, USABLE = (
    6.5,
    0.80,
)  # lb/gal; assumed share of the net box volume that holds usable fuel (dry bays, air space, pipes, trapped fuel)


def sizing():
    """tag -> sizing result: the collected file if it is there, else the single runs."""
    f = d.ROOT / "data/stage5_sizing.json"
    if f.exists():
        return json.loads(f.read_text(encoding="utf8"))
    return {
        p.stem: q
        for p in sorted((d.ROOT / "runs/structures").glob("*.json"))
        if "weight_lb" in (q := json.loads(p.read_text(encoding="utf8")))
    }


def ideal(q):
    return float(sum(q["weight_lb"].values()))


# ---- 1. weight ----
def ring():
    """Circular ring with opposite couples M at its two sides (the wing roots). Elastic bending moment along a quarter, crown to side: M (1/2 - 2/pi cos a); end
    load 2M/(pi R) cos a. Returns (mean, peak) of bending / M and of end load x R / M."""
    a = np.linspace(0, np.pi / 2, 2001)
    mean = lambda f: float(np.trapezoid(f, a) / a[-1])
    m, n = np.abs(0.5 - 2 / np.pi * np.cos(a)), 2 / np.pi * np.cos(a)
    return (mean(m), float(m.max())), (mean(n), float(n.max()))


def body_radius():
    """Mean radius, in, of the main body where the wing frames sit (model stations 17 to 26), from its perimeter."""
    s = (
        np.array([q for q in SPEC["outer_shape"]["main_body"]["sections"] if 17 <= q[0] <= 26])
        * SPEC["baseline"]["model_scale"]
    )
    a, b = s[:, 1], (s[:, 2] - s[:, 3]) / 2
    return float(np.mean((3 * (a + b) - np.sqrt((3 * a + b) * (a + 3 * b))) / 2))


def frames(moment, depth=None, stress=None, taper=0.5):
    """Weight, lb, of ring frames that carry a limit wing-root moment (ft-lb, each side) around the body: two caps, each moment / (depth x stress), plus the end load.
    The number of frames cancels out. taper: 1 = caps follow the bending moment everywhere, 0 = one size all round, set by the peak."""
    h, s, R = depth or FRAME["depth_in"], (stress or ST["durability_ksi"]) * 1000, body_radius()
    (mb, mp), (nb, np_) = ring()
    m, n = taper * mb + (1 - taper) * mp, taper * nb + (1 - taper) * np_
    return ALLOY["density_lb_in3"] * 2 * np.pi * R * moment * 12 / s * (2 * m / h + n / R) * ST["non_optimum_factor"]


def root_moment(loads=None, y=CHECK["joint_bl_in"] / 12):
    """Largest limit bending moment at the body joint, ft-lb."""
    c = (loads or json.loads((d.ROOT / "data/stage5_loads.json").read_text(encoding="utf8")))["curves"]
    return {n: max(float(np.interp(y, c[n]["y_ft"], q["M"])) for k, q in c[n].items() if k != "y_ft") for n in BOTH}


def buildup(box, flap_area, moment):
    """box: ideal lb per wing, rule -> (F-16, larger). flap_area: ft2 per wing, name -> (leading, trailing edge). moment: root_moment()."""
    psf = np.array([ST["secondary_psf"][k] for k in ("leading_edge", "trailing_edge")])
    raw = {n: float(psf @ np.array(flap_area[n])) for n in BOTH}
    cal = (CHECK["with_flaps_lb"] - CHECK["torque_box_lb"]) / raw["baseline"]
    flaps = {n: raw[n] * cal for n in BOTH}
    rules = {}
    for r, (b, l) in box.items():
        k = CHECK["torque_box_lb"] / b
        rules[r] = dict(
            ideal=dict(baseline=b, larger=l),
            factor=k,
            box=dict(baseline=k * b, larger=k * l),
            one_wing={n: k * w + flaps[n] for n, w in zip(BOTH, (b, l))},
        )
        rules[r]["both_wings"] = {n: 2 * w for n, w in rules[r]["one_wing"].items()}
        rules[r]["extra"] = rules[r]["both_wings"]["larger"] - rules[r]["both_wings"]["baseline"]
    main = next(iter(box))
    extra = {r: l - b for r, (b, l) in box.items()}
    f2 = 2 * (flaps["larger"] - flaps["baseline"])
    dM = moment["larger"] - moment["baseline"]
    strong = min(ALLOY["Ftu_ksi"], ALLOY["Fcy_ksi"]) / ST["ultimate_factor"]
    h = FRAME["depth_range"]
    frame = dict(central=frames(dM), low=frames(dM, h[0], strong, 1), high=frames(dM, h[1], None, 0))
    wing = dict(
        central=rules[main]["extra"],
        low=2 * FACTOR_RANGE[0] * min(extra.values()) + f2,
        high=2 * FACTOR_RANGE[1] * max(extra.values()) + f2,
    )
    parts = {
        "sizing rule": sorted(q["extra"] - wing["central"] for q in rules.values()),
        "real / ideal factor": [2 * k * extra[main] + f2 - wing["central"] for k in FACTOR_RANGE],
        "frame allowance": [frame[k] - frame["central"] for k in ("low", "high")],
    }
    likely = [float(s * np.sqrt(sum(max(s * v[i], 0) ** 2 for v in parts.values()))) for i, s in ((0, -1), (-1, 1))]
    e0 = WS["empty_weight_lb"]["baseline"]
    total = {k: wing[k] + frame[k] for k in wing}
    return dict(
        rules=rules,
        flaps_one_wing=flaps,
        flap_psf=(psf * cal).tolist(),
        extra_wing=wing,
        extra_frames=frame,
        extra_total=total,
        extra_likely=[total["central"] + v for v in likely],
        spread=parts,
        empty={k: e0 + v for k, v in total.items()},
        f16_frames_same_method=frames(moment["baseline"]),
        root_moment_ftlb=moment,
    )


# ---- geometry of the sized boxes (imports the aircraft model: slow) ----
def sized_box(q, name):
    from .box import Box, Layout

    box = Box(Layout(**(q.get("layout") or dict(aircraft=name))))
    box.t = np.array([q["zones"][n]["t"] for n in box.names])
    return box.place()


def flap_areas(box):
    L = box.lay
    a = np.trapezoid(L.chord(box.ye), box.ye) / 144
    return float(a * L.front), float(a * (1 - L.rear))


# ---- 2. fuel ----
def wing_fuel(name):
    return WS["wing_fuel_baseline_lb"] * (AF**1.5 if name == "larger" else 1)  # both wings


def fuel_check(gross_in3, metal_in3, name):
    """Per side: fuel needed against room in the box, the metal taken out."""
    need = wing_fuel(name) / 2
    net = gross_in3 - metal_in3
    room = net * USABLE / 231 * FUEL_DENSITY
    vol = need / FUEL_DENSITY * 231
    return dict(
        gross_in3=gross_in3,
        net_in3=net,
        needed_lb=need,
        needed_gal=need / FUEL_DENSITY,
        room_lb=room,
        share_of_net=vol / net,
        fits=bool(room >= need),
        both_wings_room_lb=2 * room,
    )


# ---- 4. mass properties ----
def points(box, box_lb, flaps_lb, fuel_lb):
    """One wing as weights (lb) at points (ft, CFD axes): the box by its own thicknesses, flaps by chord, fuel by local depth."""
    L = box.lay
    c = box.nodes[box.corner].mean(1)
    w = box.area * box.t[box.zone]
    W, P = [w * box_lb / w.sum()], [c]
    y = (box.ye[1:] + box.ye[:-1]) / 2
    ch = L.chord(y)
    z = np.full(len(y), box.nodes[:, 2].mean())
    area = np.array([L.front, 1 - L.rear])
    for s, a in zip((L.front / 2, (1 + L.rear) / 2), area / area.sum()):
        v = ch * np.diff(box.ye)
        W.append(flaps_lb * a * v / v.sum())
        P.append(np.c_[L.le(y) + s * ch, y, z])
    W.append(box.fluid(fuel_lb))
    P.append(box.nodes)
    return np.concatenate(W), np.vstack(P) / 12


def add_inertia(old, W0, groups, xcg, zcg):
    """New inertias (slug-ft2) about the new centre of gravity. groups: (sign, weights, points) for one side; the other side is its mirror image."""
    dW = sum(2 * s * w.sum() for s, w, _ in groups)
    W = W0 + dW
    X = sum(2 * s * (w * (p[:, 0] - xcg)).sum() for s, w, p in groups) / W
    Z = sum(2 * s * (w * (p[:, 2] - zcg)).sum() for s, w, p in groups) / W
    I = np.array(old, float)
    for s, w, p in groups:
        x2, y2, z2 = ((p - [xcg, 0, zcg]) ** 2).T
        I += 2 * s / G * np.array([(w * (y2 + z2)).sum(), (w * (x2 + z2)).sum(), (w * (x2 + y2)).sum()])
    return dict(
        weight_lb=float(W),
        added_lb=float(dW),
        cg_aft_ft=float(X),
        cg_up_ft=float(Z),
        **dict(zip(("ixx", "iyy", "izz"), (I - W / G * np.array([Z * Z, X * X + Z * Z, X * X])).tolist())),
    )


def mass_properties(boxes, B, xcg, zcg, rule, case="central"):
    """NASA's half-fuel F-16 less its own wings, plus the larger ones, plus the frames. Half of the wing fuel is in the wings; pilot, body and fuselage fuel do not change."""
    r = B["rules"][rule]
    scale = lambda n: r["box"][n] + (B["extra_wing"][case] - B["extra_wing"]["central"]) / 2 * (n == "larger")
    g = {n: points(boxes[n], scale(n), B["flaps_one_wing"][n], wing_fuel(n) / 4) for n in BOTH}
    b = boxes["baseline"]
    R = body_radius() / 12
    x = float(b.nodes[b.fixed()[0][0], 0].mean()) / 12
    a = np.radians(np.arange(5, 180, 10) - 90)
    ringed = np.c_[np.full(len(a), x), R * np.cos(a), zcg + R * np.sin(a)]  # right half of a ring at the wing joints
    out = add_inertia(
        [MASS[f"i{k}_slug_ft2"] for k in ("xx", "yy", "zz")],
        MASS["weight_lb"],
        [(-1, *g["baseline"]), (1, *g["larger"]), (1, np.full(len(a), B["extra_frames"][case] / 2 / len(a)), ringed)],
        xcg,
        zcg,
    )
    c = {
        n: dict(
            one_wing_lb=float(w.sum()),
            y_ft=float(w @ p[:, 1] / w.sum()),
            radius_of_gyration_y_ft=float(np.sqrt(w @ p[:, 1] ** 2 / w.sum())),
        )
        for n, (w, p) in g.items()
    }
    t = [q.span / 2 for q in (boxes[n].lay.pf for n in BOTH)]
    return out | dict(
        ixz=MASS["ixz_slug_ft2"],
        cg_aft_pct_chord=100 * out["cg_aft_ft"] / boxes["larger"].lay.pf.cref,
        wing=c,
        ixx_per_100lb_on_each_tip=float(200 / G * (t[1] ** 2 - t[0] ** 2)),
    )


# ---- 3. performance ----
def performance(empty):
    """Every stage 3 measure for the F-16, the stage 4 aircraft and the same aircraft at the new empty weights."""
    from cfd import analyse
    from wings import compare, stability
    from wings.aircraft import fleet

    rows = analyse.load()
    S = {n: {m: analyse.slopes(rows, n, m) for m in sorted({q["mach"] for q in rows})} for n in analyse.AREA}
    big = analyse.with_cfd(S)[0]
    F = dict(baseline=fleet()["baseline"], stage4=big) | {
        ("stage5" if k == "central" else f"stage5_{k}"): replace(big, empty=float(e)) for k, e in empty.items()
    }
    return {k: compare.measures(a) for k, a in F.items()}, {
        k: [float(v) for v in stability.inertia(a)] for k, a in F.items()
    }


def main(S=None, write=True, perform=True):
    S = S or sizing()
    rules = {r: t for r, t in RULES.items() if all(q in S for q in t)}
    if not rules:
        raise SystemExit(f"No complete F-16 / larger pair of sizing runs yet. Found: {', '.join(S) or 'none'}")
    L = json.loads((d.ROOT / "data/stage5_loads.json").read_text(encoding="utf8"))
    rule = next(iter(rules))
    boxes = {n: sized_box(S[t], n) for n, t in zip(BOTH, rules[rule])}
    B = buildup(
        {r: tuple(ideal(S[t]) for t in v) for r, v in rules.items()},
        {n: flap_areas(b) for n, b in boxes.items()},
        root_moment(L),
    )
    rho = ALLOY["density_lb_in3"]
    old = json.loads((d.ROOT / "data/stage4_results.json").read_text(encoding="utf8"))["performance"]["stage3"][
        "empty_lb"
    ]
    e0 = WS["empty_weight_lb"]["baseline"]
    W = max(c["weight_lb"] for c in L["cases"]["larger"])
    out = dict(
        design_rule=rule,
        tags=rules,
        weight=B,
        stage3_empty_lb=old,
        stage3_extra_lb=old - e0,
        loads_weight_ratio=(W + B["empty"]["central"] - old) / W,
        worst_used={t: max(z["used"] for z in S[t]["zones"].values()) for v in rules.values() for t in v},
        fuel={n: fuel_check(boxes[n].volume(), B["rules"][rule]["box"][n] / rho, n) for n in BOTH},
    )
    out["fuel"]["larger_no_tighter_than_f16"] = (
        out["fuel"]["larger"]["share_of_net"] <= out["fuel"]["baseline"]["share_of_net"]
    )  # the F-16 is known to carry its fuel, so this does not hang on USABLE
    if "l_14" in S:
        out["fourteen_bays"] = dict(
            ideal=ideal(S["l_14"]),
            extra_wing=2
            * B["rules"]["durability" if "durability" in rules else rule]["factor"]
            * (ideal(S["l_14"]) - ideal(S[rules[rule][1]])),
        )
    k = SPEC["baseline"]["model_scale"] / 12
    zcg = SPEC["outer_shape"]["wl_reference_in"] * k
    out["mass"] = {
        c: mass_properties(boxes, B, L["centre_of_gravity_x_ft"], zcg, rule, c) for c in ("central", "low", "high")
    }
    if perform:
        out["performance"], out["stage3_inertia_method"] = performance(B["empty"])
    if write:
        (d.ROOT / "data/stage5_weight.json").write_text(json.dumps(out, indent=1), encoding="utf8")
    return out


def show(o):
    B = o["weight"]
    row = lambda k, *v, f="10.0f": print(
        f"{k:34s}" + "".join(f"{x:{f}}" if not isinstance(x, str) else f"{x:>{f.split('.')[0]}s}" for x in v)
    )
    row("\nWing weight, lb", "F-16", "larger", "change")
    for r, q in B["rules"].items():
        row(f"{r}: ideal box, one wing", *q["ideal"].values(), q["ideal"]["larger"] - q["ideal"]["baseline"])
        row(f"  x {q['factor']:.3f}", *q["box"].values(), q["box"]["larger"] - q["box"]["baseline"])
        row("  with flaps, both wings", *q["both_wings"].values(), q["extra"])
    if "fourteen_bays" in o:
        print(f"14 bays instead of 12: {o['fourteen_bays']['extra_wing']:+.0f} lb, both wings")
    m = B["root_moment_ftlb"]
    row("limit moment at the joint, ft-lb", *m.values(), m["larger"] - m["baseline"])
    row("\nLarger wing less F-16, lb", "low", "central", "high")
    for t, k in (
        ("wings", "extra_wing"),
        ("body frames (allowance)", "extra_frames"),
        ("total", "extra_total"),
        ("empty weight", "empty"),
    ):
        row(t, *(B[k][c] for c in ("low", "central", "high")))
    print(
        f"independent spreads combined: {B['extra_likely'][0]:+.0f} to {B['extra_likely'][1]:+.0f} lb;",
        "; ".join(f"{k} {a:+.0f}/{b:+.0f}" for k, (a, b) in B["spread"].items()),
    )
    print(
        f"stage 3: {o['stage3_empty_lb']:.0f} lb ({o['stage3_extra_lb']:+.0f}), handbook range +460 to +1200. Loads used that weight: at the new one they are x {o['loads_weight_ratio']:.3f}"
    )
    print("\nFuel per side")
    [
        print(
            f"  {n:9s} box {q['gross_in3']:7.0f} in3, net {q['net_in3']:7.0f}; needs {q['needed_lb']:4.0f} lb = {q['needed_gal']:4.0f} gal, {100 * q['share_of_net']:.0f}% of net; room for {q['room_lb']:.0f} lb: {100 * (q['room_lb'] / q['needed_lb'] - 1):+.0f}%"
        )
        for n, q in o["fuel"].items()
        if n in BOTH
    ]
    print(
        f"  room taken as {USABLE:.0%} of net; larger wing no tighter than the F-16's: {o['fuel']['larger_no_tighter_than_f16']}"
    )
    row("\nMass, half fuel", "weight", "Ixx", "Iyy", "Izz", "CG aft ft", "% chord")
    row("F-16, NASA", MASS["weight_lb"], *(MASS[f"i{k}_slug_ft2"] for k in ("xx", "yy", "zz")), "0", "0")
    for c, q in o["mass"].items():
        print(
            f"{'larger, ' + c:34s}{q['weight_lb']:10.0f}{q['ixx']:10.0f}{q['iyy']:10.0f}{q['izz']:10.0f}{q['cg_aft_ft']:10.3f}{q['cg_aft_pct_chord']:10.2f}"
        )
    if "performance" in o:
        a = o["stage3_inertia_method"]["stage5"]
        print(f"{'  stage 3 method':34s}{'':10s}{'':10s}{a[0]:10.0f}{a[1]:10.0f}")
        p = o["performance"]
        print("\n" + " " * 26 + "".join(f"{k:>14s}" for k in p) + "   stage5 / F-16")
        [
            print(
                f"{k:26s}"
                + "".join(f"{p[a][k]:14.3f}" for a in p)
                + f"{100 * (p['stage5'][k] / p['baseline'][k] - 1):+10.1f}%"
            )
            for k in p["baseline"]
        ]


if __name__ == "__main__":
    show(main())
