"""Score both wings against the F-16 baseline. Every measure is a ratio to the baseline, written so that more than 1 is better.

Run: python -m wings.compare       Writes data/stage3_results.json.
"""

import json
from dataclasses import replace
import numpy as np
from . import stability, weight
from .aircraft import (
    DRAG_LEVEL,
    INDUCED_SUPERSONIC,
    ROOT,
    SPEC,
    SUPERSONIC_FACTOR,
    SUPERSONIC_REST,
    XL_GAP,
    fleet,
    turn_rate,
)

D = SPEC["wing_study"]
GROUPS = ("lift", "drag", "turning", "range", "stability", "weight")
SUSTAINED = ((0.6, 10000), (0.9, 30000))
DASH = (1.4, 40000)
PRIORITIES = {
    "balanced": (1, 1, 1, 1, 1, 1),
    "turning first": (1, 1, 5, 1, 1, 1),
    "range first": (1, 1, 1, 5, 1, 1),
    "drag first": (1, 5, 1, 1, 1, 1),
    "lift and landing first": (5, 1, 1, 1, 1, 1),
    "stability first": (1, 1, 1, 1, 5, 1),
    "low weight first": (1, 1, 1, 1, 1, 5),
}


def measures(ac):
    """Physical results of one aircraft, half fuel unless noted."""
    W = ac.mass()
    ld, alt, rng = ac.cruise()
    dld, drng = ac.dash(*DASH)
    st = stability.summary(ac)
    out = dict(
        empty_lb=ac.empty,
        fuel_lb=ac.fuel,
        half_fuel_weight_lb=W,
        wing_loading=W / ac.pf.sref,
        max_lift_g_m06_20k=ac.max_lift(0.6, 20000) / W,
        approach_kt=ac.approach_kt(),
        cruise_ld=ld,
        cruise_alt_ft=alt,
        cruise_drag_lb=W / ld,
        dash_ld=dld,
        dash_drag_lb=W / dld,
        best_ld_m14=ac.best_ld(*DASH),
        range_index=rng,
        dash_range_index=drng,
        gust_g=ac.gust_g(),
        instant_turn_m09_30k=turn_rate(ac.instant_g(0.9, 30000), 0.9, 30000),
        climb_m09_30k=ac.excess_power(0.9, 30000),
    )
    for m, h in SUSTAINED:
        g = ac.sustained_g(m, h)
        out[f"sustained_g_m{m}_{h}"] = g
        out[f"sustained_turn_m{m}_{h}"] = turn_rate(g, m, h)
    out.update(
        {k: v for k, v in st.items() if k != "margins"}, margin_low=st["margins"][0], margin_m14=st["margins"][2]
    )
    return {k: float(v) for k, v in out.items()}


def ratios(m, b):
    """Two to four measures per heading; the heading's value is their geometric mean."""
    up = lambda k: m[k] / b[k]
    down = lambda k: b[k] / m[k]
    a, c = (f"sustained_turn_m{x}_{h}" for x, h in SUSTAINED)
    return dict(
        lift=dict(max_lift=up("max_lift_g_m06_20k"), approach=down("approach_kt")),
        drag=dict(cruise=down("cruise_drag_lb"), dash=down("dash_drag_lb")),
        turning=dict(sustained_low=up(a), sustained_high=up(c), instantaneous=up("instant_turn_m09_30k")),
        range=dict(cruise=up("range_index"), dash=up("dash_range_index")),
        stability=dict(nose_down=up("nose_down_25"), yaw_low=up("yaw_5"), yaw_high=up("yaw_20")),
        weight=dict(empty=down("empty_lb")),
    )


def group(r):
    return {k: float(np.exp(np.mean(np.log(list(r[k].values()))))) for k in GROUPS}


def score(g, w=(1,) * 6):
    w = np.array(w, float)
    return float(100 * np.exp((w * np.log([g[k] for k in GROUPS])).sum() / w.sum()))


def tie_weight(a, b):
    """For each heading: the share of the total weight at which wing b catches wing a, with the rest shared equally. None = never or always."""
    d, out = np.array([np.log(a[q] / b[q]) for q in GROUPS]), {}
    for i, k in enumerate(GROUPS):
        rest = np.delete(d, i).mean()
        out[k] = float(rest / (rest - d[i])) if rest * d[i] < 0 else None
    return out


def flight_test_case(r):
    """F-16XL ratios with the published flight-test comparisons put in place of ours where they exist."""
    p, r = D["published_checks"], {k: dict(v) for k, v in r.items()}
    r["turning"].update(sustained_high=p["sustained_turn_m09_30k"], instantaneous=p["instantaneous_turn_30k"])
    r["range"]["cruise"] = p["range_internal_fuel"]
    return r


def samples(n=1500, seed=3):
    """Vary every assumed or weakly known input. The baseline is the yardstick, so it stays fixed."""
    g = np.random.default_rng(seed)
    base = fleet()
    b = measures(base["baseline"])
    out = {"larger": [], "cranked": []}
    w = np.array([weight.build(k)["larger"] for k in (1.0, 2.5)])
    for _ in range(n):
        t = g.uniform()
        L = replace(
            base["larger"],
            empty=w[0, 0] + t * (w[1, 0] - w[0, 0]),
            lift_k=g.normal(1, 0.03),
            drag_k=g.normal(1, 0.04),
            drag_k_fast=g.normal(1, 0.04),
            suction_add=g.uniform(-0.05, 0.05),
        )
        X = replace(
            base["cranked"],
            empty=base["cranked"].empty * g.uniform(0.88, 1),
            lift_k=g.normal(1, 0.02),
            drag_k=g.uniform(2 / (2 + XL_GAP), (2 + 2 * XL_GAP) / (2 + XL_GAP)),
            drag_k_fast=g.normal(1, 0.04),
            suction_add=g.uniform(-0.1, 0.1),
            warp_gain=g.uniform(0, 0.3),
            alpha_limit=g.uniform(25, 27.5),
        )
        for a in (L, X):
            r = group(ratios(measures(a), b))
            r["stability"] *= g.normal(1, 0.08)
            out[a.name].append([r[k] for k in GROUPS])
    return {k: np.array(v) for k, v in out.items()}


def main(n=1500):
    F = fleet()
    m = {k: measures(a) for k, a in F.items()}
    r = {k: ratios(m[k], m["baseline"]) for k in ("larger", "cranked")}
    G = {k: group(v) for k, v in r.items()}
    test = group(flight_test_case(r["cranked"]))
    s = samples(n)
    logs = {k: np.log(v) for k, v in s.items()}
    rng = np.random.default_rng(4)
    mix = rng.dirichlet(np.ones(6), n)
    win = lambda W: float(np.mean((logs["larger"] * W).sum(1) > (logs["cranked"] * W).sum(1)))
    res = dict(
        measures=m,
        ratios=r,
        groups=G,
        flight_test_groups=test,
        scores={
            p: dict(
                larger=score(G["larger"], w),
                cranked=score(G["cranked"], w),
                cranked_flight_test=score(test, w),
                larger_wins=win(np.array(w) / sum(w)),
            )
            for p, w in PRIORITIES.items()
        },
        larger_wins_any_priorities=win(mix),
        spread={
            k: {g: np.percentile(v[:, i], (5, 50, 95)).tolist() for i, g in enumerate(GROUPS)} for k, v in s.items()
        },
        score_spread={k: np.percentile(100 * np.exp(v.mean(1)), (5, 50, 95)).tolist() for k, v in logs.items()},
        calibration=dict(
            supersonic_lift_factor=SUPERSONIC_FACTOR,
            supersonic_rest_ft2=SUPERSONIC_REST,
            induced_supersonic=INDUCED_SUPERSONIC,
            drag_level=DRAG_LEVEL,
            xl_drag_gap=float(XL_GAP),
            xl_handbook_extra_lb=float(sum(weight.cranked_handbook())),
        ),
        checks=dict(
            sustained=m["cranked"]["sustained_turn_m0.9_30000"] / m["baseline"]["sustained_turn_m0.9_30000"],
            instantaneous=m["cranked"]["instant_turn_m09_30k"] / m["baseline"]["instant_turn_m09_30k"],
            ld_m14=m["cranked"]["best_ld_m14"] / m["baseline"]["best_ld_m14"],
            range=m["cranked"]["range_index"] / m["baseline"]["range_index"],
            subsonic_ld=m["cranked"]["cruise_ld"] / m["baseline"]["cruise_ld"],
        ),
        break_even={k: tie_weight(G["larger"], v) for k, v in dict(model=G["cranked"], flight_test=test).items()},
    )
    (ROOT / "data/stage3_results.json").write_text(json.dumps(res, indent=1), encoding="utf8")
    return res


if __name__ == "__main__":
    q = main()
    print(json.dumps({k: v for k, v in q.items() if k != "measures"}, indent=None, default=float)[:6000])
    [
        print(k, *(f"{q['measures'][a][k]:10.3f}" for a in ("baseline", "larger", "cranked")))
        for k in q["measures"]["baseline"]
    ]
