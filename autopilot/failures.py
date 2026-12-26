"""What happens when part of load relief fails, and does the aileron yaw term that NASA's equations leave out matter?

Run: python -m autopilot.failures -> data/stage6_failures.json

Failures (relief on, 14 CFR 25.341 up gust 350 ft long, or a 9 g pull in still air):
  vane_jump    the relief's own nose vane jumps by +10 deg and stays there. The angle of attack used for stability is assumed to come from voted, separate
               sensors, as on a fly-by-wire aircraft, and stays good
  vane_drop    the same, -10 deg
  vane_frozen  the vane stops moving, so the relief mistakes the aircraft's own motion for gusts
  cut_off      relief's flap and tail commands go to zero at the peak of the gust
  flap_jam     the right flaperon jams where it is at the peak of the gust; the left one still works
Aileron yaw term (TP-1538 Table III, Aircraft(cn_da=True)): lateral margins and sideslip in rolls with and without it.
"""

import functools
import json
import math
import sys
from pathlib import Path
import numpy as np
from . import evaluate as E, gust as W, margins as M, plant as PL
from .law import Law
from .relief import add_vane

OUT = Path(__file__).parents[1] / "data/stage6_failures.json"
POINTS = ((0.8, 1000), (0.6, 10000), (0.85, 35000))
FAILS = ("none", "vane_jump", "vane_drop", "vane_frozen", "cut_off", "flap_jam")
JUMP, T0 = 10.0, 1.0  # deg; s, start of the gust and of the vane failures


def fly(name, mach, alt, fail, test, relief=True, seconds=6.0, fuel=1.0):
    """One closed loop at 80 / 160 Hz. test: "gust" (wings level, 1 g command) or "pull" (9 g for 3 s)."""
    p = PL.Plant(PL.Aircraft(name, fuel=fuel))
    tr = p.trim(alt, mach)
    law = Law(p.ac, relief=relief)
    o = p.reset(tr)
    law.reset(tr, tr.cmd)
    H, V = 350.0, tr.outputs["V"]
    air = W.one_minus_cosine(H, W.design_gust(H, alt), "up", start=T0) if test == "gust" else None
    rows, frozen, jam, dt = [], None, None, 1 / (E.RATE * E.SUB)
    when = T0 + H / V if test == "gust" else T0
    for _ in range(int(seconds * E.RATE)):
        t = o["t"]
        y = add_vane(o, air)
        if fail == "vane_jump" and t >= T0:
            y = dict(y, alpha_vane=y["alpha_vane"] + JUMP)
        if fail == "vane_drop" and t >= T0:
            y = dict(y, alpha_vane=y["alpha_vane"] - JUMP)
        if fail == "vane_frozen":
            frozen = y["alpha_vane"] if frozen is None else frozen
            y = dict(y, alpha_vane=frozen)
        if fail == "cut_off" and t >= when:
            law.relief = None
        g = 9.0 if test == "pull" and T0 <= t < T0 + 3 else 1.0
        bank = -o["phi"] * 2 - o["p"] * 0.3 if abs(o["phi"]) > 0.05 else 0.0  # the pilot levels the wings gently
        c = law.step(y, dict(nz=g, roll_rate=bank, throttle=100.0 if g > 1 else tr.cmd["throttle"]))
        if fail == "flap_jam" and t >= when:
            jam = p.fr if jam is None else jam
            left = c["flap"] - c["aileron"]
            c = dict(c, flap=(jam + left) / 2, aileron=(jam - left) / 2)
        for _ in range(E.SUB):
            o = p.step(c, air(*E.moved(o, dt)) if air else (0.0, 0.0, 0.0), dt)
        rows.append([o[k] for k in E.KEYS])
        if not math.isfinite(o["nz"]) or abs(o["alpha"]) > 60:
            return dict(lost=True, t=o["t"])
    r = dict(zip(E.KEYS, np.array(rows).T))
    L = E.limits(name)
    b = np.r_[r["bend_r"], r["bend_l"]]
    s = np.r_[r["twist_r"], r["twist_l"]]
    return dict(
        lost=False,
        bend_max=b.max(),
        bend_min=b.min(),
        bend_share=max(b.max() / L["bend_max"], b.min() / L["bend_min"]),
        twist_share=max(s.max() / L["twist_max"], s.min() / L["twist_min"]),
        nz_max=r["nz"].max(),
        nz_min=r["nz"].min(),
        phi_max=abs(r["phi"]).max(),
        p_max=abs(r["p"]).max(),
        flap_max=abs(r["flap"]).max(),
        jam=jam,
        end=dict(nz=r["nz"][-1], phi=r["phi"][-1], p=r["p"][-1]),
    )


def yaw_term(name):
    """Lateral margins and the 360 deg roll with and without the unused aileron yaw term."""
    out = {}
    plain = PL.Aircraft
    for on in (False, True):
        PL.Aircraft = functools.partial(plain, cn_da=True) if on else plain
        M.rigid.cache_clear()
        E._plant.cache_clear()
        try:
            rows = {}
            for alt, mach, nz in (
                (5000, 0.3, 1.0),
                (15000, 0.45, 1.0),
                (10000, 0.6, 1.0),
                (10000, 0.6, 4.0),
                (10000, 0.9, 1.0),
            ):
                r = M.rigid(name, alt, mach, nz=nz)
                if r is None:
                    continue
                m = M.margins(r, name, alt, mach, relief=True)
                q = M.qualities(r, name, alt, mach)
                rows[f"M{mach} {alt} ft {nz:g} g"] = dict(
                    alpha=r["y"]["alpha"],
                    stable=bool(m["stable"]),
                    dutch_roll_damping=q["dr_zeta"],
                    **{
                        f"{s}_{k}": m[s][k] for s in ("aileron", "rudder") if s in m for k in ("gm_up", "gm_down", "pm")
                    },
                )
            rolls = {}
            for t in ("roll_360", "limiter_roll"):
                mach, alt, fuel = E.MANOEUVRES[t]
                job = dict(aircraft=name, relief=True, mach=mach, alt=alt, fuel=fuel, test=t)
                f, sec = E.script(t, E._plant(name, fuel)[1].trim(alt, mach).cmd)
                r, _ = E.closed_loop(job, sec, f)
                rolls[t] = dict(beta_max=abs(r["beta"]).max(), p_max=abs(r["p"]).max(), alpha_max=r["alpha"].max())
            out["with" if on else "without"] = dict(margins=rows, rolls=rolls)
        finally:
            PL.Aircraft = plain
            M.rigid.cache_clear()
            E._plant.cache_clear()
    return out


def main():
    res = dict(signature=E.signature(), jump_deg=JUMP, failures={}, yaw_term={})
    for n in E.AIRCRAFT:
        for m, h in POINTS:
            for test in ("gust", "pull"):
                for f in FAILS:
                    if test == "pull" and f in ("cut_off", "flap_jam"):
                        continue
                    res["failures"][f"{n} M{m} {h} ft {test} {f}"] = fly(n, m, h, f, test)
                res["failures"][f"{n} M{m} {h} ft {test} relief_off"] = fly(n, m, h, "none", test, relief=False)
        res["yaw_term"][n] = yaw_term(n)
    OUT.write_text(json.dumps(res, indent=1, default=float), encoding="utf8")
    return res


if __name__ == "__main__":
    r = main()
    f = lambda v: (
        "LOST CONTROL"
        if v["lost"]
        else f"bending {v['bend_max']:8.0f} ({v['bend_share']:.2f} of limit) twist {v['twist_share']:.2f} g {v['nz_min']:5.2f}..{v['nz_max']:5.2f} bank {v['phi_max']:5.1f} flap {v['flap_max']:4.1f}"
    )
    for k, v in r["failures"].items():
        print(f"{k:48} {f(v)}")
    json.dump(r["yaw_term"], sys.stdout, indent=1, default=lambda x: round(float(x), 2))
