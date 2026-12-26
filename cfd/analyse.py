"""Turn the CFD points into slopes, compare them with NASA and stage 3, and restate the larger wing's performance.

Run: python -m cfd.analyse       Writes data/stage4_results.json.
"""

import json
import numpy as np
from cad import dimensions as d
from .run import ZREF
from wings import aircraft as ac, compare, drag, tp3355
from wings.aircraft import PLANFORMS, f16, fleet, theory

AREA = {n: PLANFORMS[n].sref for n in ("baseline", "larger")}


def load(path="data/cfd_points.json"):
    return json.loads((d.ROOT / path).read_text(encoding="utf8"))


def slopes(rows, name, mach):
    """Straight-line lift and moment slopes from the first two angles; drag due to lift from zero up to the second and third angle."""
    r = sorted((q for q in rows if q["aircraft"] == name and q["mach"] == mach), key=lambda q: q["alpha"])
    a, cl, cd, cm = (np.array([q[k] for q in r]) for k in ("alpha", "CL", "CD", "CMy"))
    t = np.radians(a)
    cm = (
        cm
        - (cd * np.cos(t) - cl * np.sin(t))
        * (d.load()["outer_shape"]["wl_reference_in"] * 15 / 12 - ZREF)
        / PLANFORMS[name].cref
    )  # to the reference waterline
    cla = (cl[1] - cl[0]) / (a[1] - a[0])
    k = lambda i: (
        float((cd[i] - cd[0]) / (cl[i] ** 2 - cl[0] ** 2)) if len(r) > i else float("nan")
    )  # drag due to lift: CD = CD0 + k CL^2
    return dict(
        alpha=a.tolist(),
        cl=cl.tolist(),
        cd=cd.tolist(),
        cm=cm.tolist(),
        cla_per_deg=float(cla),
        neutral_point_pct=float(35 - 100 * (cm[1] - cm[0]) / (cl[1] - cl[0])),
        induced_factor=k(2),
        induced_factor_low=k(1),
        dq_min=float((cd[0] - k(1) * cl[0] ** 2) * AREA[name]),
    )


def with_cfd(S):
    """The larger wing restated: the F-16's own (tunnel-based) drag and lift, multiplied or shifted by what CFD says the wing change does."""
    F = fleet()
    base, big = F["baseline"], F["larger"]
    M = sorted(m for m in S["baseline"] if np.isfinite(S["baseline"][m]["induced_factor"]))
    at = lambda f: lambda m: float(np.interp(m, M, [f(S["baseline"][q], S["larger"][q]) for q in M]))
    lift = at(lambda b, l: l["cla_per_deg"] / b["cla_per_deg"])
    ind = at(lambda b, l: l["induced_factor"] / b["induced_factor"])
    extra = at(lambda b, l: l["dq_min"] - b["dq_min"])

    class Cfd(ac.Aircraft):
        def induced(self, cl, mach):
            return base.induced(cl, mach) * ind(mach)

        def dq0(self, mach, alt):
            f = lambda n: drag.friction(PLANFORMS[n], drag.re_per_ft(alt, mach), mach, form=mach < 1)
            k = ac.DRAG_LEVEL if mach < 1 else 1.0
            return (
                base.dq0(mach, alt) + k * (f("larger") - f("baseline")) + (extra(mach) if mach > 0.75 else 0.0)
            )  # below that, the inviscid difference is numerical noise

        def cl(self, alpha):
            return base.cl(alpha) * lift(0.3)

    return Cfd("larger", big.empty, big.fuel), dict(lift=lift, induced=ind, extra=extra)


def main():
    rows = load()
    machs = sorted({r["mach"] for r in rows})
    S = {n: {m: slopes(rows, n, m) for m in machs} for n in AREA}
    out = {"slopes": {n: {str(m): v for m, v in s.items()} for n, s in S.items()}}
    lo = S["baseline"][0.3]
    t = [f16(a, 0, lef=0) for a in lo["alpha"]]
    out["nasa_low_speed"] = dict(alpha=lo["alpha"], cl=[float(q[0]) for q in t], cm=[float(q[2]) for q in t])
    s16 = S["baseline"][1.6]
    out["checks"] = dict(
        low_speed_lift_slope=[lo["cla_per_deg"], float((t[1][0] - t[0][0]) / 5)],
        low_speed_neutral_point=[lo["neutral_point_pct"], float(35 - 100 * (t[1][2] - t[0][2]) / (t[1][0] - t[0][0]))],
        supersonic_lift_slope=[s16["cla_per_deg"], tp3355.F16C["cla_per_deg"][0]],
        supersonic_neutral_point=[s16["neutral_point_pct"], 35 - 100 * tp3355.F16C["cm_cl_m16"]],
        supersonic_induced=[s16["induced_factor"], 1 / (4 * tp3355.F16C["cdmin"][0] * tp3355.F16C["ld_max"][0] ** 2)],
    )
    kt = lambda i: float((t[i][1] - t[0][1]) / (t[i][0] ** 2 - t[0][0] ** 2))
    out["checks"] |= dict(
        low_speed_induced_5deg=[lo["induced_factor_low"], kt(1)], low_speed_induced_10deg=[lo["induced_factor"], kt(2)]
    )
    fr = float(drag.friction(PLANFORMS["baseline"], 2e6 / 15, 1.6, form=False) / AREA["baseline"])
    out["checks"]["supersonic_min_drag"] = [s16["dq_min"] / 300 + fr, tp3355.F16C["cdmin"][0]]
    out["friction_cd_m16"] = fr
    out["ratios"] = {
        str(m): dict(
            lift_cfd=S["larger"][m]["cla_per_deg"] / S["baseline"][m]["cla_per_deg"],
            lift_stage3=float(theory("larger", m)[0] / theory("baseline", m)[0]),
            lift_slope_stage3=float(theory("baseline", m)[0] / 57.2958),
            induced_cfd=S["larger"][m]["induced_factor"] / S["baseline"][m]["induced_factor"],
            extra_dq=S["larger"][m]["dq_min"] - S["baseline"][m]["dq_min"],
            extra_wave_stage3=float(drag.wave(PLANFORMS["larger"], m) - drag.wave(PLANFORMS["baseline"], m))
            if m > 1
            else None,
            np_shift_ft=(S["larger"][m]["neutral_point_pct"] - 35) / 100 * PLANFORMS["larger"].cref
            - (S["baseline"][m]["neutral_point_pct"] - 35) / 100 * PLANFORMS["baseline"].cref,
        )
        for m in machs
    }
    co = load("data/cfd_coarse.json")
    C = {n: {m: slopes(co, n, m) for m in (0.9, 1.6)} for n in AREA}
    out["mesh_check"] = {
        str(m): {
            k: [f(C, m), f(S, m)]
            for k, f in dict(
                lift_ratio=lambda q, m: q["larger"][m]["cla_per_deg"] / q["baseline"][m]["cla_per_deg"],
                induced_ratio=lambda q, m: q["larger"][m]["induced_factor"] / q["baseline"][m]["induced_factor"],
                extra_dq=lambda q, m: q["larger"][m]["dq_min"] - q["baseline"][m]["dq_min"],
            ).items()
        }
        for m in (0.9, 1.6)
    }
    F = fleet()
    out["performance"] = dict(
        baseline=compare.measures(F["baseline"]),
        stage3=compare.measures(F["larger"]),
        stage4=compare.measures(with_cfd(S)[0]),
        stage4_coarse=compare.measures(with_cfd(C)[0]),
    )
    # Low-speed margin of the larger wing: NASA's F-16 neutral point, moved by the distance CFD says the new wing moves it.
    b, l = PLANFORMS["baseline"], PLANFORMS["larger"]
    nasa = (out["checks"]["low_speed_neutral_point"][1] - 35) / 100 * b.cref
    out["low_speed_margin_pct"] = dict(
        baseline_nasa=100 * nasa / b.cref,
        larger_stage3=out["performance"]["stage3"]["margin_low"],
        larger_stage4=100 * (nasa + out["ratios"]["0.3"]["np_shift_ft"]) / l.cref,
    )
    (d.ROOT / "data/stage4_results.json").write_text(json.dumps(out, indent=1), encoding="utf8")
    return out


if __name__ == "__main__":
    r = main()
    print(json.dumps({k: r[k] for k in ("checks", "ratios", "mesh_check")}, indent=1))
    p = r["performance"]
    [
        print(f"{k:28s}", *(f"{p[a][k]:10.3f}" for a in p), f"{100 * (p['stage4'][k] / p['baseline'][k] - 1):+6.1f}%")
        for k in p["baseline"]
    ]
