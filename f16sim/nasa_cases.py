"""Fly NASA check cases 11, 12 (hands-off) and 13.1, 13.3 (autopilot) and compare with NASA's recorded trajectories."""

import csv
import math
import numpy as np
from .atmosphere import atmosphere
from .daveml import DaveModel
from .dynamics import RotatingEarth, simulate
from .models import ROOT, Controls, nasa_checkcase_vehicle
from .trim import trim_rotating

LAT, LON = 36.01916667, -75.67444444
CASES = {
    11: dict(alt=10013.0, v=400.0, guess=(3.0, -3.0, 14.0)),
    12: dict(alt=30013.0, v=1414.213562, guess=(-0.7, -1.5, 60.0)),
}


def fly(case, dt=0.01, t_end=180.0, every=None):
    k, veh = CASES[case], nasa_checkcase_vehicle()
    tr = trim_rotating(veh, LAT, LON, k["alt"], (k["v"], k["v"], 0.0), 45.0, k["guess"])
    t, xs = simulate(RotatingEarth(veh), tr.state, tr.controls, t_end, dt, every or int(round(1 / dt)))
    return tr, t, [RotatingEarth.outputs(x) for x in xs]


MANOEUVRES = {
    "13p1": dict(step_at=5.0, t_end=60.0, dalt=100.0, dcourse=0.0),
    "13p3": dict(step_at=15.0, t_end=239.9, dalt=0.0, dcourse=15.0),
}


def fly_manoeuvre(case, dt=0.01):
    """NASA cases 13.1 (climb 100 ft) and 13.3 (turn 15 deg right) with NASA's autopilot, using SIM 5's reference values."""
    k, veh = MANOEUVRES[case], nasa_checkcase_vehicle()
    tr = trim_rotating(veh, LAT, LON, 10013.0, (400.0, 400.0, 0.0), 45.0)
    ap = DaveModel(ROOT / "refs/nesc/f16_model/F16_package/F16_S119_source/F16_control.dml")
    rho0 = atmosphere(0.0)[0]
    keas = lambda alt, v: v * math.sqrt(atmosphere(alt)[0] / rho0) * 3600 / (1852 / 0.3048)
    v0 = keas(10013.0, math.hypot(400, 400))

    def controller(alt_cmd, course):
        def f(t, x):
            o = RotatingEarth.outputs(x)
            V = float(np.linalg.norm(x[3:6]))
            u, v, w = _body_velocity(x)
            c = ap.evaluate(
                throttle=0.0,
                longStk=0.0,
                latStk=0.0,
                pedal=0.0,
                sasOn=1.0,
                apOn=1.0,
                keasCmd=v0,
                altCmd=alt_cmd,
                latOffset=0.0,
                baseChiCmd=course,
                altMsl=o["alt"],
                Vequiv=keas(o["alt"], V),
                alpha=math.degrees(math.atan2(w, u)),
                beta=math.degrees(math.asin(v / V)),
                phi=o["roll"],
                theta=o["pitch"],
                psi=o["yaw"],
                pb=x[10],
                qb=x[11],
                rb=x[12],
                throttleTrim=tr.controls.throttle / 100,
                longStkTrim=tr.controls.tail / -25.0,
                trimmedAlpha=tr.alpha,
                trimmedTheta=tr.alpha,
                trimmedKEAS=v0,
            )
            return Controls(throttle=c["PWR"], tail=c["el"], aileron=c["ail"], rudder=c["rdr"])

        return f

    model, n = RotatingEarth(veh), int(round(0.1 / dt))
    t1, x1 = simulate(model, tr.state, controller(10013.0, 45.0), k["step_at"], dt, n)
    t2, x2 = simulate(
        model, x1[-1], controller(10013.0 + k["dalt"], 45.0 + k["dcourse"]), k["t_end"] - k["step_at"], dt, n
    )
    return tr, np.concatenate((t1, t2[1:] + t1[-1])), [RotatingEarth.outputs(x) for x in np.vstack((x1, x2[1:]))]


def _body_velocity(x):
    from .dynamics import quat_to_dcm

    return quat_to_dcm(x[6:10]) @ x[3:6]


def reference(case, sim):
    p = next((ROOT / f"refs/nesc/case{case}").rglob(f"Atmos_{case}_sim_0{sim}.csv"))
    rows = list(csv.DictReader(p.open()))
    col = lambda n: np.array([float(r[n]) for r in rows])
    return dict(
        t=col("time"),
        lat=col("latitude_deg"),
        lon=col("longitude_deg"),
        alt=col("altitudeMsl_ft"),
        pitch=col("eulerAngle_deg_Pitch"),
        roll=col("eulerAngle_deg_Roll"),
        yaw=col("eulerAngle_deg_Yaw"),
        vd=col("feVelocity_ft_s_Z"),
    )


def offset_ft(lat1, lon1, lat2, lon2):
    """Horizontal distance between nearby points, ft."""
    return math.hypot((lat1 - lat2) * 364_800, (lon1 - lon2) * 364_800 * math.cos(math.radians(lat1)) * 1.0045)


def _max_differences(t, a, b):
    """Largest differences between two histories already sampled at times t."""
    gap = lambda n: round(float(np.max(np.abs(a[n] - b[n]))), 6)
    return dict(
        until_s=round(float(t[-1]), 1),
        horizontal_ft=max(offset_ft(*q) for q in zip(a["lat"], a["lon"], b["lat"], b["lon"])),
        altitude_ft=gap("alt"),
        pitch_deg=gap("pitch"),
        roll_deg=gap("roll"),
        yaw_deg=gap("yaw"),
    )


def compare(case, **kw):
    """Compare with NASA SIM 4 and SIM 5, each over the time its file covers (SIM 4 stops early in cases 13.x)."""
    names = ("lat", "lon", "alt", "pitch", "roll", "yaw")
    tr, t, o = (fly_manoeuvre if case in MANOEUVRES else fly)(case, **kw)
    ours = dict(t=t, **{n: np.array([x[n] for x in o]) for n in names})
    runs = {4: reference(case, 4), 5: reference(case, 5)}

    def pair(a, b):
        T = t[t <= min(a["t"][-1], b["t"][-1]) + 1e-6]
        at = lambda r: {n: np.interp(T, r["t"], r[n]) for n in names}
        return _max_differences(T, at(a), at(b))

    return tr, (t, o), {4: pair(ours, runs[4]), 5: pair(ours, runs[5]), "sim4_vs_sim5": pair(runs[4], runs[5])}


if __name__ == "__main__":
    for case in (*CASES, *MANOEUVRES):
        tr, (t, o), res = compare(case)
        print(
            f"Case {case}: trim pitch {tr.alpha:.5f} deg, tail {tr.controls.tail:.4f} deg, throttle {tr.controls.throttle:.4f} %, residual {tr.residual:.1e}"
        )
        for k, v in res.items():
            print(
                "  max difference",
                k if isinstance(k, str) else f"vs NASA SIM {k}",
                {a: round(b, 4) for a, b in v.items()},
            )
        print(
            "  final",
            {
                k: (round(v, 6) if isinstance(v, float) else v)
                for k, v in o[-1].items()
                if k in ("lat", "lon", "alt", "pitch", "roll", "yaw")
            },
        )
