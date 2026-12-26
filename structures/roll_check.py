"""Does the wing sized in stage 5 still pass when the aircraft is already rolling? Stage 5 put full flaperon on a wing with no roll rate.

Run: python -m structures.roll_check [--no-buckling]      -> data/stage6_roll_check.json
It flies the present control law first, so after a change to the law just run it again.

Load cases, one wing each, at Mach 0.9 and 1,000 ft, full fuel and wing tanks empty:
  - 7.2 g with roll rates of 0, 120 and 240 deg/s (or the highest rate flown, if more), for the wing going down and the wing going up, with the largest flaperon flown;
  - 9 g with both flaperons at -11 deg (load relief), trimmed for it;
  - the worst moments of two flown manoeuvres (their own g, speed, roll rate, roll acceleration and flaperons): the stage 6 rolling pull-up, and
    the same with full opposite stick after one second (not one of the stage 6 tests);
  - the worst moments of a 7.2 g turn that meets an up gust of 100, 200 or 350 ft with relief on. Bending, twist and flaperon angle are from the same instant.
    A gust is not trimmed: the angle of attack is the one that gives the plant's own bending on that wing.
Roll rate changes the angle of attack along the span by p y / V. The pressure change comes from the stage 4 CFD, scaled so that both wings together give the
plant's roll damping (NASA data). Two spreads over the chord are run: "local", the CFD at each facet's own angle, and "plant", the CFD change from 0 to 4 deg at every
angle, which is what the plant uses. They differ on the wing going down: above 4 deg the CFD puts new lift further aft, so "plant" gives more nose-up twist there. Sideslip, yaw rate and wing bending are left out. Trim is stage 5's, which puts more lift on the wing than the plant does.
Weights of structure and fuel act with nz and, in addition, with roll rate squared (outward) and roll acceleration.
Signs: p and p_dot + when this wing goes down; flaperon trailing edge down +; twist about the swept 40% chord line, nose up +.
"""

import os

os.environ.setdefault("CCX_THREADS", "1")
import json
import math
import shutil
import sys
from dataclasses import dataclass, replace
import numpy as np
from scipy.optimize import brentq
from cad import dimensions as d
from f16sim.atmosphere import atmosphere
from . import ccx, loads as L, size as S, verify as V
from .box import G

OUT = d.ROOT / "data/stage6_roll_check.json"
WORK = V.RUN / "roll_check"
DESIGNS = dict(larger="l_dur", baseline="b_dur")
MACH, ALT, RATES, NZ_ROLL, RELIEF, GUST_H = (
    0.9,
    1000.0,
    (0.0, 120.0, 240.0),
    L.ROLL_SHARE * L.NZ,
    -11.0,
    (100, 200, 350),
)
BL = 41.5 / 12


@dataclass
class RollCase(L.Case):
    p_dps: float = 0.0
    pdot_dps2: float = 0.0
    flap_both_deg: float = 0.0  # part of flaperon_deg that the other wing has too: it changes the trim
    damping: float = 0.0  # factor on the strip-theory pressures; set by make()
    spread: str = "local"
    group: str = ""


# ---- air loads ----
def flap_sums(c):
    """Normal force and nose-up moment / q of both flaperons at the common deflection."""
    if not c.flap_both_deg:
        return 0.0, 0.0
    _, X, n, _, _ = L.skin(c.aircraft)
    F = L.flap_cp(replace(c, flaperon_deg=c.flap_both_deg))[:, None] * n
    return 2 * F[:, 2].sum(), 2 * ((X[:, 2] - L.ZCG) * F[:, 0] - (X[:, 0] - L.XCG) * F[:, 2]).sum()


def trim(c):
    """Angle of attack and tail load that give nz and no pitching moment, flaperons included."""
    arm = L.tail_arm(c.aircraft, c.mach)
    a = L.find_alpha(c.aircraft, c.mach, c.nz * c.weight_lb / c.q_psf)
    for _ in range(4 if c.flap_both_deg else 0):
        N, M = flap_sums(replace(c, alpha_deg=a))
        a = brentq(
            lambda a: (b := L.body(c.aircraft, c.mach, a))[0] + N + (b[1] + M) / arm - c.nz * c.weight_lb / c.q_psf,
            -12,
            14,
            xtol=1e-8,
        )
    N, M = flap_sums(replace(c, alpha_deg=a))
    b = L.body(c.aircraft, c.mach, a)
    return replace(c, alpha_deg=float(a), tail_lb=float(c.q_psf * (b[2] + (b[1] + M) / arm)))


def speed(c):
    return c.mach * atmosphere(c.alt_ft)[1]


def local_cp(name, mach, alpha):
    """Pressure coefficient of every facet with its own angle of attack: the same straight lines as loads.blend."""
    a = L.ANGLES[mach]
    C = [L._cp(name, mach, x) for x in a]
    f = lambda i: C[i] + (alpha - a[i]) / (a[i + 1] - a[i]) * (C[i + 1] - C[i])
    return np.where(alpha < a[1], f(0), f(1))


def strip_cp(c, p):
    """Change of pressure coefficient when the angle grows by p y / V, two-dimensional: no allowance yet for the rest of the wing."""
    y = L.skin(c.aircraft)[1][:, 1]
    if c.spread == "plant":
        a = L.ANGLES[c.mach][1]
        return (
            (L._cp(c.aircraft, c.mach, a) - L._cp(c.aircraft, c.mach, 0)) / a * np.degrees(np.radians(p) * y / speed(c))
        )
    return local_cp(c.aircraft, c.mach, c.alpha_deg + np.degrees(np.radians(p) * y / speed(c))) - L.cp(
        c.aircraft, c.mach, c.alpha_deg
    )


def plant_damping(c):
    """Rolling moment / q (ft3) that opposes this roll rate in the stage 6 plant."""
    from autopilot.plant import Aircraft

    a = Aircraft(c.aircraft)
    f = lambda ph: a.coefficients(c.mach, c.alpha_deg, 0.0, ph, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)[3]
    return -(f(np.radians(c.p_dps) * a.b / 2 / speed(c)) - f(0.0)) * a.S * a.b


def damping_factor(c):
    if not c.p_dps:
        return 0.0
    _, X, n, _, tail = L.skin(c.aircraft)
    on = ~tail
    both = strip_cp(c, c.p_dps) - strip_cp(c, -c.p_dps)
    return float(plant_damping(c) / (both[on] * n[on, 2] * X[on, 1]).sum())


def facets(c, ymin=BL):
    """As loads.facets, with the roll-rate part."""
    X, F = L.facets(c, ymin)
    if getattr(c, "p_dps", 0.0):
        _, Y, n, wing, _ = L.skin(c.aircraft)
        on = wing & (Y[:, 1] > ymin)
        F = F + c.q_psf * c.damping * strip_cp(c, c.p_dps)[on, None] * n[on]
    return X, F


# ---- what the structure sees ----
def node_forces(box, cs, mat):
    """As size.case_loads, plus the roll's inertia loads."""
    out = []
    own = box.structure_mass(mat["rho"]) * S.M["non_optimum_factor"] + S.hung(box)
    y, z = box.nodes[:, 1], box.nodes[:, 2] - L.ZCG * 12
    for c in cs:
        X, F = facets(c, box.lay.root)
        f = box.spread(X * 12, F).copy()
        w = own + box.fluid(c.wing_fuel_lb)
        f[:, 2] -= c.nz * w
        f += inertia(w, y, z, getattr(c, "p_dps", 0.0), getattr(c, "pdot_dps2", 0.0))
        out.append(f)
    return out


def inertia(w, y, z, p, pdot):
    """Force (lb) of weights w at y outboard and z above the roll axis (in): outward for a steady roll; against the acceleration, this wing going down +."""
    p, a = np.radians(p), np.radians(pdot)
    f = np.zeros((len(w), 3))
    f[:, 1] = w / G * (p * p * y - a * z)
    f[:, 2] = w / G * (p * p * z + a * y)
    return f


def root_loads(name, X, F):
    """Up shear (lb), bending (tip up +) and twist (nose up +) in ft-lb at buttline 41.5 in; X in ft."""
    ax = L.ordinates(name)["axis"]
    e = np.array([ax(1.0) - ax(0.0), 1.0, 0.0])
    e /= np.linalg.norm(e)
    R = F.sum(0)
    m = np.cross(X, F).sum(0) - np.cross([ax(BL), BL, L.ZWING], R)
    return float(R[2]), float(m[0]), float(m @ e)


# ---- the cases ----
def fly(name, reverse=False):
    """The stage 6 rolling pull-up with the present law; reverse: opposite stick after one second."""
    from autopilot import evaluate as E

    job = dict(aircraft=name, relief=True, mach=MACH, alt=ALT, fuel=1.0)
    _, p = E._plant(name, 1.0)
    f, sec = E.script("rolling_pull", p.trim(ALT, MACH).cmd)
    pilot = (
        (lambda o, t: dict(f(o, t), roll_rate=308.0 if 2 <= o["t"] < 3 else -308.0 if 3 <= o["t"] < 4 else 0.0))
        if reverse
        else f
    )
    r, _ = E.closed_loop(job, sec, pilot)
    r["pdot"] = np.gradient(r["p"], r["t"])
    return r


def fly_gust(name, H):
    """The stage 6 turn at 7.2 g that meets an up gust along the lift axis (evaluate.turn_gust), relief on; only the part from the gust on."""
    from autopilot import evaluate as E, guide, gust

    job = dict(aircraft=name, relief=True, mach=MACH, alt=ALT, g=NZ_ROLL, H=H, sign=1, fuel=1.0, axis="wing")
    at = E.TURN_GUST_AT

    def hold(o, tr):
        return dict(
            nz=NZ_ROLL,
            roll_rate=guide.clip(1.6 * guide.wrap(tr.outputs["phi"] - o["phi"]), -60, 60),
            sideslip=0.0,
            throttle=tr.cmd["throttle"],
        )

    r, _ = E.closed_loop(job, at + 3.0, hold, E.along_lift(E.gust_profile(gust, job, at)))
    r["pdot"] = np.gradient(r["p"], r["t"])
    return {k: v[r["t"] >= at - 0.02] for k, v in r.items()}


def match_bending(c, net):
    """Give the case the angle of attack at which the wing's root bending is the plant's (net of weight and roll inertia there)."""
    from autopilot.plant import Aircraft

    a = Aircraft(c.aircraft, fuel=1.0)
    air = net + a.wing_weight * a.wing_arm * c.nz - a.wing_weight / 32.174 * a.wing_roll * np.radians(c.pdot_dps2)
    c = replace(
        c,
        alpha_deg=float(
            brentq(lambda x: root_loads(c.aircraft, *L.facets(replace(c, alpha_deg=x), BL))[1] - air, -5, 12, xtol=1e-6)
        ),
    )
    return replace(
        c, damping=damping_factor(c)
    )  # roll rate is under 1 deg/s in these cases, so its lift is left out of the match


def wing_of(r, side):
    """A flight seen from one wing: (roll rate, roll acceleration, flaperon, net bending, net twist)."""
    s = 1 if side == "r" else -1
    return s * r["p"], s * r["pdot"], r["flap"] + s * r["aileron"], r["bend_" + side], r["twist_" + side]


def moments(r):
    """Where the flight loads a wing most: {what: (side, index)}. Only from 1.5 s on, after the pull-up has settled."""
    on = r["t"] > 1.5
    out = {}
    for what, k, sign in (
        ("largest nose-up twist", 4, 1),
        ("largest nose-down twist", 4, -1),
        ("largest bending", 3, 1),
    ):
        out[what] = max(
            ((s, int(np.where(on, sign * wing_of(r, s)[k], -np.inf).argmax())) for s in "rl"),
            key=lambda q: sign * wing_of(r, q[0])[k][q[1]],
        )
    return out


def ready(c):
    c = trim(c)
    return replace(c, damping=damping_factor(c))


def make(name, flights):
    """All load cases of one aircraft, trimmed."""
    q0 = 0.7 * atmosphere(ALT)[2] * MACH**2
    r = flights["rolling pull-up"]
    roll = (r["t"] >= 2) & (r["t"] < 3.2)
    flap = float(np.abs(r["aileron"][roll]).max())
    top = max(RATES[-1], 10 * math.ceil(np.abs(r["p"]).max() / 10 - 0.01))
    out, full = [], L.weights(name)[0]
    new = lambda label, group, W, wf, nz, q, alt=ALT, **k: ready(
        RollCase(label, name, float(nz), MACH, float(alt), float(q), W, wf, 0.0, 0.0, group=group, **k)
    )
    for fuel, W, wf in L.weights(name):
        for p in (*RATES[:-1], top):
            for way, s in (("down", 1), ("up", -1)):
                out.append(
                    new(
                        f"7.2 g, {p:.0f} deg/s, wing going {way}, {fuel}",
                        "7.2 g rolls",
                        W,
                        wf,
                        NZ_ROLL,
                        q0,
                        roll=True,
                        flaperon_deg=-s * flap,
                        p_dps=s * p,
                    )
                )
        out.append(
            new(
                f"9 g, flaperons {RELIEF:.0f} deg, {fuel}",
                "9 g with relief",
                W,
                wf,
                L.NZ,
                q0,
                flaperon_deg=RELIEF,
                flap_both_deg=RELIEF,
            )
        )
    for f, r in flights.items():
        for what, (side, i) in moments(r).items():
            p, a, e, bend, _ = (float(v[i]) for v in wing_of(r, side))
            gust = "gust" in f
            out.append(
                new(
                    f"Flown {f}: {what}",
                    "flown turn with gust" if gust else "flown " + f,
                    full[1],
                    full[2],
                    r["nz"][i],
                    r["qbar"][i],
                    r["alt"][i],
                    roll=True,
                    flaperon_deg=e,
                    flap_both_deg=float(r["flap"][i]),
                    p_dps=p,
                    pdot_dps2=a,
                    note=f"t = {r['t'][i]:.2f} s, {'right' if side == 'r' else 'left'} wing",
                )
            )
            if gust:
                out[-1] = match_bending(replace(out[-1], tail_lb=float("nan")), bend)
    more = [replace(c, name=c.name + ", plant spread", spread="plant") for c in out if c.p_dps > 5]
    return out + [replace(c, damping=damping_factor(c)) for c in more]


# ---- is the twist real? ----
def twist_check(name, r):
    """The plant's largest nose-up twist taken apart, and the plant's still-air twist against structures.loads for the stage 5 cases without flaperons."""
    from autopilot.plant import Aircraft
    from autopilot.evaluate import limits

    side, i = moments(r)["largest nose-up twist"]
    k = 8 if side == "r" else 9
    a = Aircraft(name, fuel=1.0)
    D = np.pi / 180
    v = {q: float(r[q][i]) for q in ("mach", "alpha", "beta", "tail", "flap", "aileron", "rudder", "lef")}
    V_ = float(r["V"][i])
    b = a.b / 2 / V_
    v |= dict(ph=r["p"][i] * D * b, qh=r["q"][i] * D * a.c / 2 / V_, rh=r["r"][i] * D * b)
    q = float(r["qbar"][i])
    T = q * a.coefficients(**v)[k]
    part = lambda *z: float(T - q * a.coefficients(**v | dict.fromkeys(z, 0.0))[k])
    parts = dict(
        roll_rate=part("ph"),
        flaperon=part("aileron", "flap"),
        sideslip_and_yaw=part("beta", "rh"),
        pitch_rate=part("qh"),
        wing_weight=float(0.5 * a.wing_weight * r["nz"][i]),
    )
    total = float(r["twist_" + side][i])
    parts["steady lift and the rest"] = total - sum(parts.values())
    gap = []
    for c in L.cases(name):
        if not c.flaperon_deg:
            gap.append(
                c.q_psf * a.wing_root(c.mach, L.body(name, c.mach, c.alpha_deg)[0] / a.S)[1]
                - root_loads(name, *L.facets(c, BL))[2]
            )
    lim = limits(name)["twist_max"]
    return dict(
        twist_ft_lb=total,
        time_s=float(r["t"][i]),
        roll_rate_dps=float(r["p"][i]),
        nz=float(r["nz"][i]),
        stage5_nose_up=lim,
        stage5_nose_down=limits(name)["twist_min"],
        ratio=total / lim,
        parts=parts,
        largest_gap_plant_to_stage5_ft_lb=float(np.abs(gap).max()),
        buttline_in=BL * 12,
        axis="40% chord, both",
    )


# ---- solve and judge ----
def design(name):
    """The sized box; the larger wing with stage 5's three thicker webs."""
    z = json.loads(json.dumps(V.sizing(DESIGNS[name])))
    fix = (
        json.loads((d.ROOT / "data/stage5_local_fix.json").read_text(encoding="utf8"))["thickness_in"]
        if name == "larger"
        else {}
    )
    for k, t in fix.items():
        z["zones"][k]["t"] = t
    return z


def judge(box, m, mat, cs, folder):
    fs = node_forces(box, cs, mat)
    R = V.patient(lambda: ccx.static(m, fs, folder))
    D = S.demands(box, R, mat)
    [c.name for c in cs]
    tip, tw = V.section(box, R["u"], 2 * (len(box.ye) - 1))
    upper = np.char.startswith(np.array(box.names)[box.zone], "upper")
    by = {}
    for i, c in enumerate(cs):
        v, b, t = root_loads(c.aircraft, box.nodes / 12, fs[i])
        use = {k.strip("_"): float(x[i].max()) for k, x in D.items()}
        k = max(use, key=use.get)
        e = int(D["yield_" if k == "yield" else k][i].argmax())
        by[c.name] = dict(
            group=getattr(c, "group", "stage 5"),
            nz=c.nz,
            q_psf=c.q_psf,
            alpha_deg=c.alpha_deg,
            p_dps=getattr(c, "p_dps", 0.0),
            pdot_dps2=getattr(c, "pdot_dps2", 0.0),
            flaperon_deg=c.flaperon_deg,
            damping_factor=getattr(c, "damping", 0.0),
            spread=getattr(c, "spread", ""),
            net_shear_lb=v,
            net_bending_ft_lb=b,
            net_twist_ft_lb=t,
            use=use,
            worst=use[k],
            check=k,
            place=V.place(box, e),
            upper_skin_panel=float(np.where(upper, D["buckling"][i], 0).max()),
            tip_in=float(tip[i]),
            tip_twist_deg=float(tw[i]),
            note=c.note,
        )
    return by, fs, R["stats"]


def highest(by, pick=lambda v: True):
    out = {}
    for k in next(iter(by.values()))["use"]:
        n = max((n for n in by if pick(by[n])), key=lambda n: by[n]["use"][k])
        out[k] = dict(use=by[n]["use"][k], case=n)
    return out


def check(name, buckling=True):
    z = design(name)
    mat = S.material()
    box = V.sized_box(z)
    m = S.model(box, mat)
    flights = {"rolling pull-up": fly(name), "roll reversal": fly(name, True)} | {
        f"7.2 g turn, {H} ft gust": fly_gust(name, H) for H in GUST_H
    }
    r = flights["rolling pull-up"]
    twist = twist_check(name, r)
    old = L.cases(name)
    new = make(name, flights)
    flown = {
        k: dict(
            roll_rate_max=float(np.abs(f["p"]).max()),
            nz_max=float(f["nz"].max()),
            flaperon_max=float(max(np.abs(f["flap"] + f["aileron"]).max(), np.abs(f["flap"] - f["aileron"]).max())),
            **{f"plant {w}": float(wing_of(f, s)[3 if "bending" in w else 4][i]) for w, (s, i) in moments(f).items()},
        )
        for k, f in flights.items()
    }
    a, fa, _ = judge(box, m, mat, old, WORK)
    b, fb, stats = judge(box, m, mat, new, WORK)
    groups = {g: highest(b, lambda v, g=g: v["group"] == g) for g in dict.fromkeys(v["group"] for v in b.values())}
    asked = lambda v: v["group"] != "flown roll reversal"
    span = lambda by, f=lambda v: True: {
        k: [min(v[k] for v in by.values() if f(v)), max(v[k] for v in by.values() if f(v))]
        for k in ("net_bending_ft_lb", "net_twist_ft_lb")
    }
    out = dict(
        design=DESIGNS[name],
        twist_check=twist,
        flown=flown,
        stage5=highest(a),
        new=highest(b, asked),
        by_group=groups,
        passes=all(v["use"] <= 1 for v in highest(b, asked).values()),
        passes_reversal=all(v["use"] <= 1 for v in groups["flown roll reversal"].values()),
        root_range=dict(stage5=span(a), new=span(b, asked), reversal=span(b, lambda v: not asked(v))),
        cases=b,
        stage5_cases={
            n: {k: v[k] for k in ("net_bending_ft_lb", "net_twist_ft_lb", "use", "upper_skin_panel")}
            for n, v in a.items()
        },
        solver=stats,
    )
    if buckling:  # same mesh for both, so only the ratio is used
        i = max((n for n in range(len(new)) if asked(b[new[n].name])), key=lambda n: b[new[n].name]["upper_skin_panel"])
        j = max(range(len(old)), key=lambda n: a[old[n].name]["upper_skin_panel"])
        w = max(
            (n for n in range(len(new)) if not asked(b[new[n].name])), key=lambda n: b[new[n].name]["upper_skin_panel"]
        )
        q = V.patient(lambda: V.critical(m, [fa[j], fb[i], fb[w]], WORK, 2))
        out["whole_wing_buckling"] = dict(
            needed=S.SF,
            note="design mesh, which reads high; for the larger wing stage 5 estimated 1.59 on an endlessly fine mesh where this mesh gave 2.12",
            **{
                t: dict(case=n, factor=float(x[0][0]), modes_missed=x[2])
                for t, n, x in zip(("stage5", "new", "reversal"), (old[j].name, new[i].name, new[w].name), q)
            },
        )
    return out


def main(argv=()):
    out = dict(
        about="Use of each limit, 1.00 = at the limit: yield and durability at limit load, the rest at 1.5 times. Loads: limit, net of weight, buttline 41.5 in, ft-lb.",
        mach=MACH,
        alt_ft=ALT,
    )
    for n in DESIGNS:
        out[n] = check(n, "--no-buckling" not in argv)
        OUT.write_text(json.dumps(out, indent=1), encoding="utf8")
        show(n, out[n])
    shutil.rmtree(WORK, ignore_errors=True)
    return out


def show(n, o):
    t = o["twist_check"]
    print(
        f"\n{n}: plant twist {t['twist_ft_lb']:.0f} = {t['ratio']:.2f} x stage 5 nose-up",
        {k: round(v) for k, v in t["parts"].items()},
        "gap",
        round(t["largest_gap_plant_to_stage5_ft_lb"]),
        "\n",
        json.dumps(o["flown"]),
    )
    for k, v in o["cases"].items():
        print(
            f"{k:62s} a {v['alpha_deg']:5.2f} p {v['p_dps']:5.0f} fl {v['flaperon_deg']:6.1f} k {v['damping_factor']:.2f} M {v['net_bending_ft_lb']:8.0f} T {v['net_twist_ft_lb']:8.0f} worst {v['worst']:.3f} {v['check']}, {v['place']['zone']}"
        )
    for k in o["new"]:
        print(
            f"{k:12s} stage 5 {o['stage5'][k]['use']:.3f}  new {o['new'][k]['use']:.3f} ({o['new'][k]['case']})  reversal {o['by_group']['flown roll reversal'][k]['use']:.3f}"
        )
    print(
        "passes",
        o["passes"],
        "reversal",
        o["passes_reversal"],
        o["root_range"],
        o.get("whole_wing_buckling"),
        flush=True,
    )


if __name__ == "__main__":
    main(sys.argv[1:])
