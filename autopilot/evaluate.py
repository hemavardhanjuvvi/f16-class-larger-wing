"""Closed-loop flight tests: gusts, gusts in hard turns, turbulence, manoeuvres and missions, both aircraft, load relief on and off.

Run: python -m autopilot.evaluate [gusts|turn_gusts|turbulence|manoeuvres|missions] [--fresh]      no name = everything. Up to 8 processes, keeping 1.5 GB free.
Each run is kept in runs/autopilot/<key>.json with a hash of the control modules and their data, and is flown again when any of them changes.
All results go to data/stage6_results.json, with the hashes, a list of any out-of-date runs, and the gust tables ("gust_tables"). Control runs at 80 Hz, the aircraft at 160 Hz.

Load check: the net root bending and twist of every run (air load less wing weight x load factor, buttline 41.5 in) against the largest stage 5
limit values at the same buttline. The nose vane meets each gust before the wing does; law.py gets that reading (alpha_vane) with relief on and off alike.
Runs named "novane" repeat some gusts with the plain angle of attack only. Stage 5 lists air loads, so each case has the same wing-weight relief taken off before comparing.
"""

import ast
import hashlib
import json
import math
import os
import sys
import time
from copy import deepcopy
from functools import lru_cache
from pathlib import Path
from types import FunctionType
import numpy as np
from . import guide as G

ROOT = Path(__file__).parents[1]
RUNS = ROOT / "runs/autopilot"
OUT = ROOT / "data/stage6_results.json"
RATE, SUB, WORKERS = 80, 2, 8
AIRCRAFT = ("baseline", "larger")
BL = 41.5 / 12
KEYS = (
    "t",
    "V",
    "mach",
    "qbar",
    "alt",
    "alpha",
    "beta",
    "p",
    "q",
    "r",
    "nz",
    "nz_pilot",
    "phi",
    "theta",
    "gamma",
    "course",
    "north",
    "east",
    "hdot",
    "thrust",
    "power",
    "tail",
    "flap",
    "aileron",
    "rudder",
    "lef",
    "bend_r",
    "bend_l",
    "twist_r",
    "twist_l",
)
GUST_POINTS = ((0.6, 1000), (0.8, 1000), (0.9, 10000), (0.85, 35000), (1.4, 40000))
GUST_H = (30, 50, 75, 100, 150, 200, 250, 300, 350)  # ft; 14 CFR 25.341 asks for 30 to 350
TURN_POINTS, TURN_G, TURN_H, TURN_GUST_AT = (
    ((0.9, 10000), (0.9, 1000)),
    (5.0, 7.2),
    (30, 100, 200, 350),
    4.0,
)  # gust 4 s into the turn: about 2 s for the flaperons' turn setting to settle, then 2 s steady
SEEDS = (1, 2, 3, 4, 5)
TURB_POINTS = ((0.8, 1000), (0.85, 35000))


# ---- one run ----
def moved(o, dt):
    """Time and place dt seconds further along the present path: what a gust function needs to give the air met there."""
    d, c = o["V"] * math.cos(math.radians(o["gamma"])) * dt, math.radians(o["course"])
    return o["t"] + dt, dict(o, north=o["north"] + d * math.cos(c), east=o["east"] + d * math.sin(c))


def lift_axis(o):
    """Direction of lift (north, east, up): square to the flight path in the aircraft's own plane of symmetry."""
    f, t, y, a = (math.radians(o.get(k, 0.0)) for k in ("phi", "theta", "psi", "alpha"))
    cf, sf, ct, st, cy, sy, ca, sa = (
        math.cos(f),
        math.sin(f),
        math.cos(t),
        math.sin(t),
        math.cos(y),
        math.sin(y),
        math.cos(a),
        math.sin(a),
    )
    return (
        sa * ct * cy - ca * (cf * st * cy + sf * sy),
        sa * ct * sy - ca * (cf * st * sy - sf * cy),
        sa * st + ca * cf * ct,
    )


def with_vane(o, gust, nose):
    """Outputs with relief.add_vane's alpha_vane. add_vane takes the vertical part of the gust, which is right with the wings level; in a turn the vane feels
    the part along the lift axis, so that part is handed over as "vertical" with the attitude set to level. nose: a copy of gust for asking ahead in time."""
    from .relief import add_vane

    if gust is None:
        return add_vane(o, None)
    ax = lift_axis(o)

    def seen(t, y):
        return 0.0, 0.0, sum(a * b for a, b in zip((nose if t > o["t"] else gust)(t, y), ax))

    return dict(o, alpha_vane=add_vane(dict(o, phi=0.0, theta=0.0), seen)["alpha_vane"])


def run(plant, law, pilot, gust, seconds, trim, stop=None, vane=True):
    """Flies one closed loop and returns arrays at 80 Hz. pilot(outputs) -> commands; gust(t, outputs) -> (ug, vg, wg) or None for still air.
    Each plant step gets the gust at the end of the step, so the outputs at time t contain gust(t) and relief.add_vane adds exactly what the nose meets
    20 ft ahead. The vane reading goes to the law whether relief is on or not. vane=False: the law sees only the angle of attack at the wing.
    Extra arrays: wg, gust along the lift axis (ft/s); uprig, what relief sets for the turn itself (deg, trailing edge up +); nz_limit, the law's own g limit."""
    nose = gust if isinstance(gust, (FunctionType, type(None))) else deepcopy(gust)
    extra = []
    o = plant.reset(trim) or trim.outputs
    law.reset(trim, trim.cmd)
    dt = 1 / (RATE * SUB)
    rows, cmds = [], []
    w = gust(o["t"], o) if gust else (0.0, 0.0, 0.0)
    for _ in range(int(round(seconds * RATE))):
        u = pilot(o)
        c = law.step(with_vane(o, gust, nose) if vane else o, u)
        extra.append(
            (
                sum(a * b for a, b in zip(w, lift_axis(o))),
                getattr(getattr(law, "relief", None), "up", 0.0),
                getattr(law, "info", {}).get("nz_limit", 9.0),
            )
        )
        rows.append([o[k] for k in KEYS])
        cmds.append((u["nz"], u["roll_rate"], u["throttle"]))
        for _ in range(SUB):
            w = gust(*moved(o, dt)) if gust else w
            o = plant.step(c, w, dt)
        if stop and stop(o):
            break
        if not (math.isfinite(o["nz"]) and abs(o["alpha"]) < 90):
            raise FloatingPointError(f"left flyable range at t = {o['t']:.2f} s, alpha {o['alpha']:.1f}")
    A = np.array(rows, float).T
    C = np.array(cmds, float).T
    return dict(
        zip(KEYS, A),
        cmd_nz=C[0],
        cmd_roll_rate=C[1],
        cmd_throttle=C[2],
        **dict(zip(("wg", "uprig", "nz_limit"), np.array(extra, float).T)),
    )


@lru_cache(maxsize=8)
def _plant(name, fuel):
    from .plant import Aircraft, Plant

    a = Aircraft(name, fuel=fuel)
    return a, Plant(a)


def closed_loop(job, seconds, pilot=None, gust=None, stop=None):
    """Real plant and law. pilot(outputs, trim) -> commands; default: guide holding height, speed and course."""
    from .law import Law

    a, p = _plant(job["aircraft"], job.get("fuel", 0.5))
    tr = p.trim(job["alt"], job["mach"], job.get("g", 1.0))
    law = Law(a, relief=job["relief"], rate=RATE)
    if pilot is None:
        g = G.Guide(a, RATE)
        target = dict(alt=job["alt"], mach=job["mach"])
        fresh = [True]

        def pilot(o, _):
            if fresh:
                fresh.clear()
                g.reset(o, tr.cmd["throttle"])
            return g.step(o, target)

    return run(p, law, lambda o: pilot(o, tr), gust, seconds, tr, stop, job.get("vane", True)), a


# ---- stage 5 limits ----
@lru_cache
def limits(name):
    """Largest and smallest net bending and twist of the 24 stage 5 limit cases at buttline 41.5 in: air load less the wing's own weight and fuel times nz,
    with the plant model's wing weight, so both sides of the comparison are the same quantity."""
    from .plant import Aircraft

    d = json.loads((ROOT / "data/stage5_loads.json").read_text(encoding="utf8"))
    c = d["curves"][name]
    y = np.array(c["y_ft"])
    m, t, air = [], [], []
    tanks = {f: Aircraft(name, fuel=f) for f in (0.0, 1.0)}
    for k in d["cases"][name]:
        a = tanks[1.0 if k["wing_fuel_lb"] > 0 else 0.0]
        M, T = (float(np.interp(BL, y, c[k["name"]][q])) for q in "MT")
        air.append(M)
        m.append(M - a.wing_weight * a.wing_arm * k["nz"])
        t.append(T + 0.5 * a.wing_weight * k["nz"])
    return dict(bend_max=max(m), bend_min=min(m), twist_max=max(t), twist_min=min(t), air_bend_max=max(air))


def summary(r, name):
    L = limits(name)
    b = np.r_[r["bend_r"], r["bend_l"]]
    w = np.r_[r["twist_r"], r["twist_l"]]
    b0 = r["bend_r"][0]
    # twist_share compares nose-up with the nose-up limit and nose-down with the nose-down one; twist_size_share compares size alone with the larger of the two
    share = lambda v, hi, lo: float(max(v.max() / hi, v.min() / lo, 0))
    f = lambda v: float(f"{v:.5g}")
    return dict(
        nz_max=f(r["nz"].max()),
        nz_min=f(r["nz"].min()),
        nz_pilot_max=f(r["nz_pilot"].max()),
        alpha_max=f(r["alpha"].max()),
        alpha_min=f(r["alpha"].min()),
        beta_max=f(abs(r["beta"]).max()),
        p_max=f(abs(r["p"]).max()),
        bend_max=f(b.max()),
        bend_min=f(b.min()),
        bend_start=f(b0),
        dbend_up=f(b.max() - b0),
        dbend_down=f(b.min() - b0),
        twist_max=f(w.max()),
        twist_min=f(w.min()),
        bend_share=f(share(b, L["bend_max"], L["bend_min"])),
        twist_share=f(share(w, L["twist_max"], L["twist_min"])),
        twist_size_share=f(abs(w).max() / max(L["twist_max"], -L["twist_min"])),
        tail_rate=f(abs(np.diff(r["tail"])).max() * RATE),
        flap_rate=f(abs(np.diff(r["flap"])).max() * RATE),
        flap_max=f(abs(r["flap"]).max()),
        keas_max=f(G.keas_of(r["qbar"].max())),
    )


def thin(r, keys, n=240):
    """About n points of the chosen arrays, four significant figures, for the figures."""
    s = max(1, math.ceil(len(r["t"]) / n))
    return {
        k: [
            float(f"{v:.4g}") if k not in ("north", "east", "alt", "t") else round(float(v), 2 if k == "t" else 0)
            for v in r[k][::s]
        ]
        for k in keys
    }


# ---- test cases ----
def jobs():
    J = []
    for a in AIRCRAFT:
        for rel in (True, False):
            tag = f"{a}_{'on' if rel else 'off'}"
            base = dict(aircraft=a, relief=rel)
            for m, h in GUST_POINTS:
                for H in GUST_H:
                    for s in (1, -1):
                        J.append(
                            dict(
                                base,
                                group="gusts",
                                key=f"gust_{tag}_M{m}_{h}_H{H}_{'up' if s > 0 else 'down'}",
                                mach=m,
                                alt=h,
                                H=H,
                                sign=s,
                                fuel=0.5,
                            )
                        )
            if rel:
                for m, h in ((0.8, 1000), (0.85, 35000)):
                    for H in (30, 100, 200, 350):
                        J.append(
                            dict(
                                base,
                                group="gusts",
                                key=f"gust_{a}_novane_M{m}_{h}_H{H}_up",
                                mach=m,
                                alt=h,
                                H=H,
                                sign=1,
                                fuel=0.5,
                                vane=False,
                            )
                        )
            for m, h in TURN_POINTS:
                for g in TURN_G:
                    for H in TURN_H:
                        J.append(
                            dict(
                                base,
                                group="turn_gusts",
                                key=f"turn_{tag}_M{m}_{h}_{g}g_H{H}",
                                mach=m,
                                alt=h,
                                g=g,
                                H=H,
                                sign=1,
                                fuel=1.0,
                                axis="wing",
                            )
                        )
                    J.append(
                        dict(
                            base,
                            group="turn_gusts",
                            key=f"turn_{tag}_M{m}_{h}_{g}g_H100_vertical",
                            mach=m,
                            alt=h,
                            g=g,
                            H=100,
                            sign=1,
                            fuel=1.0,
                            axis="vertical",
                        )
                    )
            for m, h in TURB_POINTS:
                for s in SEEDS:
                    J.append(
                        dict(base, group="turbulence", key=f"turb_{tag}_M{m}_{h}_s{s}", mach=m, alt=h, seed=s, fuel=0.5)
                    )
            for n, (m, h, fuel) in MANOEUVRES.items():
                J.append(dict(base, group="manoeuvres", key=f"man_{tag}_{n}", test=n, mach=m, alt=h, fuel=fuel))
            for n in ("cruise", "dash", "turns", "low"):
                J.append(dict(base, group="missions", key=f"mis_{tag}_{n}", mission=n)) if rel or n == "low" else None
    return J


# name: Mach, height, fuel share. Full fuel where stage 5 set its limits.
MANOEUVRES = dict(
    pull_9g=(0.9, 1000, 1.0),
    pull_9g_supersonic=(1.2, 20000, 1.0),
    push=(0.9, 10000, 1.0),
    roll_360=(0.9, 10000, 1.0),
    bank_to_bank=(0.9, 10000, 1.0),
    rolling_pull=(0.9, 1000, 1.0),
    limiter=(0.45, 15000, 0.5),
    limiter_roll=(0.45, 15000, 0.5),
    approach_pull=(None, 500, 0.1),
)


def approach_mach(name):
    """Stage 3 approach speed (13 deg angle of attack, 10% fuel) as a Mach number at 500 ft."""
    from wings.aircraft import fleet
    from f16sim.atmosphere import atmosphere

    v = fleet()[name].approach_kt(0.1) / G.KT
    rho, a, *_ = atmosphere(500)
    return float(v * math.sqrt(G.RHO0 / rho) / a)


def script(test, tr):
    """Pilot stick for each manoeuvre: (pilot(outputs, trim), seconds). Commands are steps; the law shapes them."""
    thr = tr["throttle"]
    st = dict(angle=0.0, t=0.0)
    P = lambda nz=1.0, p=0.0, thr=thr: dict(nz=nz, roll_rate=p, sideslip=0.0, throttle=thr)
    level = lambda o: math.cos(math.radians(o["gamma"])) / max(math.cos(math.radians(o["phi"])), 0.2)

    def rolled(o):
        st["angle"] += o["p"] * (o["t"] - st["t"])
        st["t"] = o["t"]
        return st["angle"]

    def pull(g, on=3.0):
        return lambda o, _: P(g if 0.5 <= o["t"] < 0.5 + on else 1.0, thr=100.0 if g > 1 else thr)

    def roll360(o, _):
        a = rolled(o)
        return P(
            1.0, 0.0 if o["t"] < 0.5 else G.clip(4.0 * (360 - a - 0.25 * o["p"]), -308, 308)
        )  # full stick, then eased off to stop at 360

    def bank(o, _):
        goal = 0 if o["t"] < 0.5 else 60 if o["t"] < 4 else -60 if o["t"] < 8 else 0
        return P(
            clip_level(level(o)), G.clip(3.0 * (goal - o["phi"] - 0.3 * o["p"]), -308, 308)
        )  # leads with the roll rate, as a pilot does

    clip_level = lambda n: G.clip(n, 0, 2.5)

    def rolling(o, _):
        t = o["t"]
        return P(7.2 if 0.5 <= t < 4 else 1.0, 308.0 if 2 <= t < 3 else 0.0, 100.0)

    full = lambda p: lambda o, _: P(9.0 if 0.5 <= o["t"] < 6 else 1.0, p if 2 <= o["t"] < 5 else 0.0, 100.0)
    return dict(
        pull_9g=(pull(9.0), 6),
        pull_9g_supersonic=(pull(9.0), 6),
        push=(pull(-3.0, 2.0), 5),
        roll_360=(roll360, 6),
        bank_to_bank=(bank, 12),
        rolling_pull=(rolling, 6),
        limiter=(full(0.0), 9),
        limiter_roll=(full(308.0), 9),
        approach_pull=(lambda o, _: P(9.0 if 0.5 <= o["t"] < 5 else 1.0, 0.0, 100.0), 8),
    )[test]


def _rms(x):
    return float(f"{np.std(x):.5g}")


def one(job):
    """Runs one test and returns its record."""
    from . import gust as W

    g, n = job["group"], job["aircraft"]
    rec = dict(job)
    if g == "gusts":
        r, _ = closed_loop(job, 4.0, gust=gust_profile(W, job))
        rec |= summary(r, n)
        s = job["sign"]
        if job["H"] in (30, 100, 350) and s > 0:
            rec["series"] = thin(r, ("t", "wg", "nz", "bend_r", "flap", "tail"), 330)
    elif g == "turn_gusts":
        rec |= turn_gust(job, W)
    elif g == "turbulence":
        r, _ = closed_loop(job, 60.0, gust=turbulence(W, job["seed"]))
        k = r["t"] > 2
        rec |= summary(r, n) | dict(
            nz_rms=_rms(r["nz"][k]),
            nz_pilot_rms=_rms(r["nz_pilot"][k]),
            bend_rms=_rms(r["bend_r"][k]),
            twist_rms=_rms(r["twist_r"][k]),
            wg_rms=_rms(r["wg"][k]),
            flap_rms=_rms(r["flap"][k]),
        )
        if job["seed"] == 1:
            q = (r["t"] >= 10) & (r["t"] < 20)
            rec["series"] = thin({a: v[q] for a, v in r.items()}, ("t", "wg", "nz", "bend_r", "flap"), 400)
    elif g == "manoeuvres":
        if job["mach"] is None:
            job = dict(job, mach=approach_mach(n))
            rec["mach"] = job["mach"]
        _, p = _plant(n, job["fuel"])
        f, sec = script(job["test"], p.trim(job["alt"], job["mach"]).cmd)
        r, _ = closed_loop(job, sec, f)
        rec |= summary(r, n) | response(job["test"], r)
        rec["series"] = thin(r, ("t", "nz", "cmd_nz", "alpha", "p", "phi", "bend_r", "bend_l", "flap", "tail"), 200)
    else:
        rec |= mission(job, W)
    return rec


def gust_profile(W, job, start=0.25):
    """14 CFR 25.341(a) gust with its peak from gust.design_gust (flight-profile factor 1), met after a quarter of a second."""
    return W.one_minus_cosine(
        job["H"], W.design_gust(job["H"], job["alt"]), "up" if job["sign"] > 0 else "down", start=start
    )


def turbulence(W, seed):
    return W.Dryden(seed=seed, level="moderate")


def along_lift(gust):
    """The same gust turned to blow along the aircraft's lift axis as it enters, then fixed in space: in a level turn at 5 g the wings are banked 78 deg, and an
    earth-vertical gust would reach them mostly from the side."""
    axis = None

    def turned(t, o):
        nonlocal axis
        w = gust(t, o)[2]
        if not w:
            axis = None
            return 0.0, 0.0, 0.0
        axis = axis or lift_axis(o)
        return w * axis[0], w * axis[1], w * axis[2]

    return turned


def turn_gust(job, W):
    """Up gust in a steady level turn at full fuel. The pilot holds the g, the bank and the power the turn needs. Says what became of the flaperon travel."""
    from .plant import Plant

    n, at = job["aircraft"], TURN_GUST_AT
    g = gust_profile(W, job, at)
    f = lambda v: float(f"{v:.5g}")

    def hold(o, tr):
        return dict(
            nz=job["g"],
            roll_rate=G.clip(1.6 * G.wrap(tr.outputs["phi"] - o["phi"]), -60, 60),
            sideslip=0.0,
            throttle=tr.cmd["throttle"],
        )

    r, _ = closed_loop(job, at + 3.0, hold, along_lift(g) if job["axis"] == "wing" else g)
    t = r["t"]
    before, after = (t > at - 0.5) & (t < at - 0.02), t >= at - 0.02
    out = summary({k: v[after] for k, v in r.items()}, n)
    full = float(Plant.flap_limit(r["qbar"][before].mean()))
    share = _relief("SHARE", 1.0)
    up = r["uprig"][before].mean()
    used = -r["flap"][after].min()
    steady = r["bend_r"][before].mean()
    stop = used >= 0.97 * share * full
    kt = lambda i, j: f((r["V"][i] - r["V"][j]) * G.KT)
    i = int(np.flatnonzero(after)[0])
    return out | dict(
        bend_start=f(steady),
        dbend_up=f(out["bend_max"] - steady),
        dbend_down=f(out["bend_min"] - steady),
        nz_before=f(r["nz"][before].mean()),
        nz_drift_2s=f(np.ptp(r["nz"][(t > at - 2) & (t < at - 0.02)])),
        flap_limit=f(full),
        turn_setting=f(up),
        flap_used=f(used),
        travel_left_for_gust=f(share * full - up),
        travel="not used"
        if used < 0.02 * full
        else "not used up"
        if not stop
        else "used up: gust response on top of the turn setting"
        if up > 0.05 * full
        else "used up: gust response alone",
        g_limiter_cut_command=bool((r["cmd_nz"] > r["nz_limit"]).any()),
        nz_over_9=bool(r["nz"].max() > 9.0),
        speed_lost_before_gust_kt=kt(0, i),
        speed_lost_kt=kt(0, -1),
        **(
            {
                "series": thin(
                    {k: v[t > at - 0.5] for k, v in r.items()},
                    ("t", "wg", "nz", "bend_r", "flap", "uprig", "tail"),
                    300,
                )
            }
            if job["H"] == 100 and job["axis"] == "wing"
            else {}
        ),
    )


def _relief(name, default):
    from . import relief

    return getattr(relief, name, default)


def response(test, r):
    t, out = r["t"], {}
    if test.startswith("pull") or test == "rolling_pull":
        g = 7.2 if test == "rolling_pull" else 9.0
        hit = np.flatnonzero(r["nz"] >= 1 + 0.9 * (g - 1))
        out["seconds_to_90pc_g"] = float(round(t[hit[0]] - 0.5, 3)) if len(hit) else None
    if test == "bank_to_bank":
        out |= dict(bank_max=float(round(r["phi"].max(), 1)), bank_min=float(round(r["phi"].min(), 1)))
    if test == "roll_360":
        a = np.cumsum(r["p"]) / RATE
        out |= dict(rolled_end=float(round(a[-1], 1)), rolled_max=float(round(a.max(), 1)))
    if test == "roll_360":
        hit = np.flatnonzero(a >= 90)
        out["seconds_to_90deg"] = float(round(t[hit[0]] - 0.5, 3)) if len(hit) else None
        hit = np.flatnonzero(a >= 355)
        out["seconds_to_360deg"] = float(round(t[hit[0]] - 0.5, 3)) if len(hit) else None
    return out


def mission(job, W):
    """Flies one mission. The weight, balance of masses and wing weight follow the fuel left, updated every 30 s."""
    from .law import Law
    from .plant import Aircraft, Plant

    n = job["aircraft"]
    m = G.missions(sustained(n))[job["mission"]]
    job = dict(job, alt=m.alt, mach=m.mach, fuel=m.fuel)
    a = Aircraft(n, fuel=m.fuel)
    p = Plant(a)
    tr = p.trim(m.alt, m.mach)
    law = Law(a, relief=job["relief"], rate=RATE)
    g = G.Guide(a, RATE)
    f = G.Pilot(m, g)
    gust = turbulence(W, 1) if m.gust else None
    tank = tank_lb(n)
    burned, history = [0.0], []

    def pilot(o):
        burned[0] += G.fuel_flow(o["thrust"], o["power"]) / RATE
        history.append(burned[0])
        if len(history) % (30 * RATE) == 0:
            Plant.__init__(p, Aircraft(n, fuel=m.fuel - burned[0] / tank))  # changes the masses only; the state is kept
        return f.step(o)

    r = run(p, law, pilot, gust, 2400, tr, stop=lambda o: f.done or burned[0] > 0.95 * m.fuel * tank)
    r["fuel"] = np.array(history)
    mid = r["t"] > 5
    dist = float(np.hypot(np.diff(r["north"]), np.diff(r["east"])).sum() / 6076.12)
    return summary(r, n) | dict(
        alt=m.alt,
        mach=m.mach,
        title=m.name,
        finished=bool(f.done),
        minutes=round(float(r["t"][-1]) / 60, 2),
        distance_nm=round(dist, 1),
        fuel_lb=round(burned[0]),
        start_fuel_lb=round(m.fuel * tank),
        mach_max=round(float(r["mach"].max()), 3),
        alt_error_end=round(float(r["alt"][-1] - m.legs[-1].target.get("alt", m.alt))),
        legs=f.log,
        flags=sorted(g.flags),
        nz_rms=_rms(r["nz"][mid]),
        bend_rms=_rms(r["bend_r"][mid]),
        full_power_share=round(float((r["cmd_throttle"] > 99).mean()), 3),
        series=thin(r, ("t", "north", "east", "alt", "mach", "nz", "phi", "power", "fuel", "bend_r"), 500),
    )


def tank_lb(name):
    from wings.aircraft import fleet

    return fleet()[name].fuel


@lru_cache
def sustained(name):
    """Turn g for the circuit: 95% of what stage 3's drag and full thrust sustain at Mach 0.9 and 15,000 ft, and a hard turn 2 g above it."""
    from wings.aircraft import fleet

    s = 0.95 * fleet()[name].sustained_g(0.9, 15000, 0.5)
    return float(round(s, 1)), min(round(s + 2, 1), 9.0)


# ---- batch ----
FILES = (
    "autopilot/plant.py",
    "autopilot/law.py",
    "autopilot/relief.py",
    "autopilot/gust.py",
    "autopilot/guide.py",
    "autopilot/evaluate.py",
    "data/autopilot.yaml",
    "data/stage6_gains.json",
    "data/stage6_aero.npz",
    "data/stage5_loads.json",
)


def _content(f):
    """What a file means: for code the parsed program without its layout or comments, so reformatting does not void results."""
    b = (ROOT / f).read_bytes()
    return ast.dump(ast.parse(b.split(b"# ---- " + b"batch")[0])).encode() if f.endswith(".py") else b


def hashes():
    """One hash for each file a result depends on. Of this file only the part above "batch" counts: the rest sorts and prints."""
    return {f: hashlib.sha1(_content(f)).hexdigest()[:10] if (ROOT / f).exists() else None for f in FILES}


def signature():
    return hashlib.sha1(json.dumps(hashes()).encode()).hexdigest()[:12]


def free_gb():
    """Free physical memory (Windows); 99 elsewhere."""
    try:
        import ctypes

        class S(ctypes.Structure):
            _fields_ = [("n", ctypes.c_ulong), ("load", ctypes.c_ulong)] + [(k, ctypes.c_ulonglong) for k in "abcdefg"]

        s = S()
        s.n = ctypes.sizeof(S)
        ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(s))
        return s.b / 2**30
    except (AttributeError, OSError):
        return 99.0


def _work(args):
    job, sig = args
    f = RUNS / f"{job['key']}.json"
    t = time.time()
    try:
        rec = one(job)
    except Exception as e:
        rec = dict(job, error=f"{type(e).__name__}: {e}")
    f.write_text(json.dumps(dict(sig=sig, rec=rec), default=float), encoding="utf8")
    return rec, time.time() - t


def collect():
    out = dict(
        rate_hz=dict(control=RATE, aircraft=RATE * SUB),
        limits={n: limits(n) for n in AIRCRAFT},
        tsfc=dict(G.TSFC, status="assumed"),
        signature=signature(),
        files=hashes(),
        stale=[],
        missing=[],
    )
    for j in jobs():
        f = RUNS / f"{j['key']}.json"
        if f.exists():
            d = json.loads(f.read_text(encoding="utf8"))
            out.setdefault(j["group"], {})[j["key"]] = d["rec"]
            out["stale"] += [j["key"]] * (d["sig"] != out["signature"])
        else:
            out["missing"].append(j["key"])
    if out["stale"] or out["missing"]:
        print(f"{len(out['stale'])} results are out of date and {len(out['missing'])} missing; run again to redo them")
    out["gust_tables"] = gust_tables(out)
    out["over_limit"] = [
        f"{k}: {q.split('_')[0]} {r[q]:.2f}"
        for g in ("gusts", "turn_gusts", "turbulence", "manoeuvres", "missions")
        for k, r in out.get(g, {}).items()
        for q in ("bend_share", "twist_share")
        if r.get(q, 0) > 1
    ]
    out["errors"] = {
        k: r["error"]
        for g in ("gusts", "turn_gusts", "turbulence", "manoeuvres", "missions")
        for k, r in out.get(g, {}).items()
        if "error" in r
    }
    OUT.write_text(json.dumps(out, separators=(",", ":")), encoding="utf8")
    return out


def gust_tables(out):
    """For each aircraft, flight point and gust direction: how much relief takes off the peak root bending, percent.
    total: the whole peak, 1 g or turn part included (what PLAN.md's 15% target is about; up gusts only). increment: the part the gust adds.
    design: largest peak over all gust lengths with relief on against the largest with relief off, which is what sizes a wing."""
    T = []
    cut = lambda on, off: round(100 * (1 - on / off), 1)
    for g in ("gusts", "turn_gusts"):
        sets = {}
        for r in out.get(g, {}).values():
            if "error" not in r and r.get("axis") != "vertical":
                sets.setdefault((r["aircraft"], r["mach"], r["alt"], r.get("g", 1.0), r["sign"]), {}).setdefault(
                    "novane" if not r.get("vane", True) else r["relief"], {}
                )[r["H"]] = r
        for (n, m, h, load, sign), q in sets.items():
            up = sign > 0
            inc = "dbend_up" if up else "dbend_down"
            base = dict(group=g, aircraft=n, mach=m, alt=h, g=load, gust="up" if up else "down")
            for mode in (True, "novane"):
                H = sorted(set(q.get(mode, {})) & set(q.get(False, {})))
                if not H:
                    continue
                on, off = q[mode], q[False]
                row = dict(base, vane=mode is True, H=H, increment={k: cut(on[k][inc], off[k][inc]) for k in H})
                top = lambda x, key: max(abs(x[k][key]) for k in H)
                row["design_increment"] = cut(top(on, inc), top(off, inc))
                keys = ["increment"]
                if up:
                    row["total"] = {k: cut(on[k]["bend_max"], off[k]["bend_max"]) for k in H}
                    keys.append("total")
                    row |= dict(
                        design_total=cut(top(on, "bend_max"), top(off, "bend_max")),
                        peak_on=top(on, "bend_max"),
                        peak_off=top(off, "bend_max"),
                        share_on=top(on, "bend_share"),
                        share_off=top(off, "bend_share"),
                    )
                for k in keys:
                    v = row[k]
                    row[f"worst_{k}"], row[f"best_{k}"] = ([p, v[p]] for p in (min(v, key=v.get), max(v, key=v.get)))
                T.append(row)
    return T


def main(argv):
    from concurrent.futures import ProcessPoolExecutor

    want = [a for a in argv if not a.startswith("-")]
    sig = signature()
    RUNS.mkdir(parents=True, exist_ok=True)
    todo = []
    for j in jobs():
        if want and j["group"] not in want:
            continue
        f = RUNS / f"{j['key']}.json"
        if "--fresh" not in argv and f.exists():
            d = json.loads(f.read_text(encoding="utf8"))
            if d["sig"] == sig and "error" not in d["rec"]:
                continue
        todo.append(j)
    todo.sort(key=lambda j: j["group"] != "missions")
    print(len(todo), "runs to do", flush=True)
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    n = max(2, min(WORKERS, int((free_gb() - 1.5) / 0.1)))
    print(n, "processes", flush=True)
    with ProcessPoolExecutor(n) as ex:
        for i, (r, s) in enumerate(ex.map(_work, [(j, sig) for j in todo], chunksize=1)):
            if "error" in r or r["group"] == "missions" or i % 50 == 0:
                print(f"{i + 1}/{len(todo)} {r['key']} {s:.1f} s {r.get('error', '')}", flush=True)
    return collect()


if __name__ == "__main__":
    main(sys.argv[1:])
