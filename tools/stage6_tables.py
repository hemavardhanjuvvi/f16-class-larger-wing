"""Markdown tables and single numbers for docs/stage6_report.md, straight from the stage 6 result files.

python -m tools.stage6_tables                 print every table and value that can be made
python -m tools.stage6_tables --fill          put them in the report in place of @@NAME@@ and list what is left
python -m tools.stage6_tables --allow-stale   print out-of-date results too, marked as such; never combined with --fill

Out-of-date results are refused. stage6_results.json and stage6_failures.json carry a signature of the code and data they came from; the other files do
not, so they must be newer than every file they depend on. stage6_crosscheck.json is rewritten part by part, so for it that is necessary but not proof.
"""

import json
import re
import sys
from pathlib import Path
from autopilot import evaluate as E

ROOT = Path(__file__).parents[1]
REPORT = ROOT / "docs/stage6_report.md"
N = dict(baseline="F-16", larger="Larger wing")
NAMES = tuple(N)
SURF = ("tail", "flap", "aileron", "rudder")
TARGET = 15.0
CONTROL = (
    "autopilot/plant.py",
    "autopilot/law.py",
    "autopilot/relief.py",
    "data/autopilot.yaml",
    "data/stage6_gains.json",
    "data/stage6_aero.npz",
)
ALLOW = "--allow-stale" in sys.argv
NOTES = []


# ---- reading, with the checks on age ----
def stale(what, why):
    NOTES.append(f"{what}: {'OUT OF DATE, shown anyway' if ALLOW else 'refused'}, {why}")
    return not ALLOW


def read(name, depends=None):
    f = ROOT / "data" / name
    if not f.exists():
        NOTES.append(f"{name}: does not exist yet")
        return None
    if depends:
        late = [d for d in depends if (ROOT / d).exists() and (ROOT / d).stat().st_mtime > f.stat().st_mtime]
        if late and stale(name, "older than " + ", ".join(late)):
            return None
    return json.loads(f.read_text(encoding="utf8"))


def results():
    """Groups of stage6_results.json with only up-to-date, error-free runs."""
    R = read("stage6_results.json")
    if not R:
        return {}
    if R["signature"] != E.signature():
        now = E.hashes()
        changed = [k for k, v in now.items() if R["files"].get(k) != v]
        if stale("stage6_results.json", "made before a change in " + ", ".join(changed)):
            return {}
    old, out = set(R["stale"]), dict(limits=R["limits"])
    want = {}
    for j in E.jobs():
        want.setdefault(j["group"], []).append(j["key"])
    for g, keys in want.items():
        have = R.get(g, {})
        bad = [k for k in keys if k in have and k in old]
        err = [k for k in keys if "error" in have.get(k, {})]
        if bad:
            stale(g, f"{len(bad)} runs made with older code")
        if err:
            NOTES.append(f"{g}: {len(err)} runs failed: {', '.join(err[:5])}")
        out[g] = {k: have[k] for k in keys if k in have and k not in err and (ALLOW or k not in old)}
        if len(out[g]) < len(keys):
            NOTES.append(f"{g}: {len(out[g])} of {len(keys)} runs usable; rows that need the others are left out")
    return out


def failures():
    F = read("stage6_failures.json", ("autopilot/failures.py", "autopilot/margins.py"))
    if (
        F
        and F.get("signature") != E.signature()
        and stale("stage6_failures.json", "signature differs from the present code")
    ):
        return None
    return F


# ---- small helpers ----
def table(head, rows):
    return "\n".join(
        ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
        + ["| " + " | ".join(map(str, r)) + " |" for r in rows]
    )


def place(m, h):
    return f"Mach {m:g}, {h:,.0f} ft"


def where(r):
    return place(r["mach"], r["alt"]) + (f", {r['nz']:g} g" if r["nz"] != 1 else "")


def pct(v):
    return f"{v:.0f}%".replace("-", "−")


def share(v):
    return f"**{v:.2f}**" if v > 1 else f"{v:.2f}"


def span(v, f="{:.2f}"):
    a, b = f.format(min(v)), f.format(max(v))
    return a if a == b else f"{a} to {b}"


def num(v, d):
    return "over 90" if v > 90 else f"{v:.{d}f}"


# ---- margins ----
def margin_tables(M, T, V):
    rows = [r for r in M["rows"] if r["trimmed"]]
    gm = lambda m: min(min(m[s]["gm_up"], m[s]["gm_down"]) for s in SURF if s in m)
    pm = lambda m: min(m[s]["pm"] for s in SURF if s in m)
    out, need = [], M["need"]
    fails = lambda m: not m["stable"] or gm(m) < need["gain_db"] or pm(m) < need["phase_deg"]
    for n in NAMES:
        for what, turn in (("level flight", False), ("turns, 2 to 7 g", True)):
            R = [r for r in rows if r["aircraft"] == n and (r["nz"] > 1) == turn]
            for case, name in (("nominal", "off"), ("relief", "on")):
                S = [r for r in R if case in r and r[case]["stable"]]
                k = [r for r in R if case in r]
                if not S:
                    continue
                a, b = min(S, key=lambda r: gm(r[case])), min(S, key=lambda r: pm(r[case]))
                out.append(
                    (
                        f"{N[n]}, {what}",
                        name,
                        f"{gm(a[case]):.1f} dB ({where(a)})",
                        f"{pm(b[case]):.0f}° ({where(b)})",
                        f"{sum(fails(r[case]) for r in k)} of {len(k)}",
                    )
                )
                if case == "relief":
                    V[f"{'TURN' if turn else 'LEVEL'}_BELOW_{n.upper()}"] = (
                        f"{sum(fails(r[case]) for r in k)} of {len(k)}"
                    )
    T["MARGINS"] = table(
        ("", "Load relief", "Lowest gain margin", "Lowest phase margin", "Points under 6 dB or 45°"), out
    )
    level = [r["relief"] for r in rows if r["nz"] == 1 and "relief" in r and r["relief"]["stable"]]
    if level:
        V["GM_LEVEL"], V["PM_LEVEL"] = f"{min(map(gm, level)):.1f}", f"{min(map(pm, level)):.0f}"
    V["UNSTABLE_NOMINAL"] = str(sum(not r[c]["stable"] for r in rows for c in ("nominal", "relief") if c in r))
    out = []
    for n in NAMES:
        for what, turn in (("level flight", False), ("turns", True)):
            C = [
                (c, r)
                for r in rows
                if r["aircraft"] == n and (r["nz"] > 1) == turn
                for c in r["corners"]
                if c["trimmed"]
            ]
            ok = [c for c in C if c[0]["stable"]]
            if ok:
                a, b = min(ok, key=lambda x: x[0]["gm"]), min(ok, key=lambda x: x[0]["pm"])
                aim = M["corner_aim"]
                out.append(
                    (
                        f"{N[n]}, {what}",
                        len(C),
                        len(C) - len(ok),
                        f"{a[0]['gm']:.1f} dB ({where(a[1])})",
                        f"{b[0]['pm']:.0f}° ({where(b[1])})",
                        sum(c["gm"] < aim["gain_db"] or c["pm"] < aim["phase_deg"] for c, _ in C),
                    )
                )
    T["CORNERS"] = table(
        (
            "",
            "Runs",
            "Unstable",
            "Lowest gain margin",
            "Lowest phase margin",
            f"Under {M['corner_aim']['gain_db']:g} dB or {M['corner_aim']['phase_deg']:g}°",
        ),
        out,
    )
    # loop gain at the assumed bending frequency: positive = below 1
    out = []
    for n in NAMES:
        for s in SURF:
            q = [(r["relief"][s]["flex"], r) for r in rows if r["aircraft"] == n and s in r.get("relief", {})]
            if q:
                a = min(q, key=lambda x: x[0])
                out.append(
                    (
                        N[n],
                        dict(flap="flaperons together (load relief)").get(s, s),
                        f"{a[0]:.0f} dB ({where(a[1])})".replace("-", "−"),
                        f"{sum(v < 8 for v, _ in q)} of {len(q)}",
                    )
                )
    T["BENDING_LOOP"] = table(("", "Loop", "Least clearance below a gain of 1", "Points under 8 dB"), out)
    q = {
        n: [r["relief"]["flap"]["flex"] for r in rows if r["aircraft"] == n and "flap" in r.get("relief", {})]
        for n in NAMES
    }
    if q["larger"]:
        V["FLEX_FLAP_LARGER"] = f"{min(q['larger']):.0f}".replace("-", "−")
        V["FLEX_BELOW_LARGER"] = f"{sum(v < 8 for v in q['larger'])} of {len(q['larger'])}"
    # flying qualities
    Q = {n: [r for r in rows if r["aircraft"] == n and r["nz"] == 1 and r["qualities"]] for n in NAMES}
    F = (
        E.__dict__.get("FQ")
        or __import__("yaml").safe_load((ROOT / "data/autopilot.yaml").read_text(encoding="utf8"))["flying_qualities"]
    )
    lim = lambda k: F[k]["value"]
    out = []

    def row(what, key, lo, hi, text, f="{:.2f}"):
        c = [what]
        for n in NAMES:
            v = [r["qualities"][key] for r in Q[n]]
            c.append(f"{span(v, f)}; {sum(lo <= x <= hi for x in v)} of {len(v)} inside" if v else "")
        out.append((*c, text))

    row("Pitch quickness (CAP), rad/s² per g", "CAP", *lim("CAP"), "{:g} to {:g}".format(*lim("CAP")))
    row(
        "Pitch damping ratio", "zeta", *lim("short_period_damping"), "{:g} to {:g}".format(*lim("short_period_damping"))
    )
    row("Pitch delay, s (fitted)", "delay", 0, lim("response_delay_max"), f"{lim('response_delay_max'):g} at most")
    row("Roll time constant, s", "roll_tau", 0, lim("roll_mode_tau_max"), f"{lim('roll_mode_tau_max'):g} at most")
    row(
        "Sideways damping ratio (Dutch roll)",
        "dr_zeta",
        lim("dutch_roll")["zeta_min_combat"],
        9,
        f"{lim('dutch_roll')['zeta_min_combat']:g} at least in combat, {lim('dutch_roll')['zeta_min']:g} otherwise",
    )
    for n in NAMES:
        v = [r["qualities"]["CAP"] for r in Q[n]]
        V[f"CAP_OUT_{n.upper()}"] = f"{sum(not lim('CAP')[0] <= x <= lim('CAP')[1] for x in v)} of {len(v)}"
    P = {
        n: [r["pull"] for r in Q[n] if r.get("pull") and r["pull"]["g_end"] >= 8.5 and r["pull"]["t90"]] for n in NAMES
    }  # only where 9 g is held: elsewhere speed falls and "overshoot" has no steady value to refer to
    if all(P.values()):
        out.append(
            (
                "Time to 90% of a 9 g command, s, where 9 g is held",
                *(f"{span([p['t90'] for p in P[n]])}; {len(P[n])} points" for n in NAMES),
                "",
            )
        )
        out.append(
            ("Highest g in those pulls", *(f"{max(p['g_max'] for p in P[n]):.2f}" for n in NAMES), "9 commanded")
        )
        V["T90"] = span([p["t90"] for n in NAMES for p in P[n]])
    T["QUALITIES"] = table(("Level flight, relief off", *N.values(), "Aim (level 1)"), out)


# ---- flights ----
def gust_table(R, T, V, group, name):
    G = R.get(group)
    if not G:
        return
    H = E.GUST_H if group == "gusts" else E.TURN_H
    rows = [r for r in E.gust_tables({group: G}) if tuple(r["H"]) == tuple(H) and r["vane"]]
    up = {(r["aircraft"], r["mach"], r["alt"], r["g"]): r for r in rows if r["gust"] == "up"}
    down = {(r["aircraft"], r["mach"], r["alt"], r["g"]): r for r in rows if r["gust"] == "down"}
    if not up:
        NOTES.append(f"{group}: no condition has all gust lengths yet")
        return
    out = []
    for n in NAMES:
        for k, r in up.items():
            if k[0] != n:
                continue
            a, b = r["worst_total"], r["worst_increment"]
            row = [
                N[n],
                place(k[1], k[2]) + (f", {k[3]:g} g turn" if k[3] > 1 else ""),
                pct(r["design_total"]),
                pct(r["design_increment"]),
                f"{pct(a[1])} ({a[0]} ft)",
                f"{pct(b[1])} ({b[0]} ft)",
            ]
            if group == "gusts":
                row.append(pct(down[k]["design_increment"]) if k in down else "")
            else:
                row += [share(r["share_off"]), share(r["share_on"])]
            out.append(row)
    T[name] = table(
        (
            "",
            "Flight condition",
            "Largest peak, whole load",
            "Largest peak, gust part",
            "Worst single length, whole load",
            "Worst single length, gust part",
            *(("Down gusts, gust part",) if group == "gusts" else ("Share of stage 5 limit, off", "on")),
        ),
        out,
    )
    if group != "gusts":
        V["TURN_CUT"] = " to ".join(pct(f(r["design_total"] for r in up.values())) for f in (min, max))
        return
    sub = [r for r in up.values() if r["mach"] < 1]
    sup = [r for r in up.values() if r["mach"] > 1]
    V["GUST_MET"] = f"{sum(r['design_total'] >= TARGET for r in up.values())} of {len(up)}"
    V["GUST_MET_EVERY_LENGTH"] = f"{sum(r['worst_total'][1] >= TARGET for r in up.values())} of {len(up)}"
    for n in NAMES:
        for tag, q in (("SUB", sub), ("SUPER", sup)):
            v = [r["design_total"] for r in q if r["aircraft"] == n]
            if v:
                V[f"GUST_{tag}_{n.upper()}"] = pct(v[0]) if len(v) == 1 else f"{pct(min(v))} to {pct(max(v))}"
    for on, tag in ((True, "ON"), (False, "OFF")):
        q = min(
            (r for r in G.values() if r["sign"] > 0 and r["relief"] == on and r.get("vane", True)),
            key=lambda r: r["nz_min"],
        )
        V[f"REBOUND_{tag}"] = (
            f"{q['nz_min']:.1f} g ({N[q['aircraft']]}, {place(q['mach'], q['alt'])}, {q['H']} ft gust)".replace(
                "-", "−"
            )
        )
    half = [r for r in E.gust_tables({group: G}) if not r["vane"] and r["gust"] == "up"]
    out = []
    for r in half:
        w = up.get((r["aircraft"], r["mach"], r["alt"], r["g"]))
        if w:
            out.append(
                (
                    N[r["aircraft"]],
                    place(r["mach"], r["alt"]),
                    *(f"{pct(w['total'][h])} / {pct(r['total'][h])}" for h in r["H"]),
                )
            )
    if out:
        T["NOVANE"] = table(
            ("Cut in whole peak load, nose vane / no nose vane", "", *(f"{h} ft gust" for h in half[0]["H"])), out
        )


def turbulence_table(R, T, V):
    G = list(R.get("turbulence", {}).values())
    out = []
    cuts = []
    for n in NAMES:
        for m, h in E.TURB_POINTS:
            q = {
                on: [r for r in G if (r["aircraft"], r["mach"], r["alt"], r["relief"]) == (n, m, h, on)]
                for on in (True, False)
            }
            if any(len(v) < len(E.SEEDS) for v in q.values()):
                continue
            a = lambda k, on: sum(r[k] for r in q[on]) / len(q[on])
            c = lambda k: 100 * (1 - a(k, True) / a(k, False))
            cuts.append(c("bend_rms"))
            out.append(
                (
                    N[n],
                    place(m, h),
                    f"{a('bend_rms', False):,.0f}",
                    f"{a('bend_rms', True):,.0f}",
                    pct(c("bend_rms")),
                    f"{a('nz_rms', False):.2f} / {a('nz_rms', True):.2f} g",
                    f"{a('flap_rms', True):.1f}°",
                )
            )
    if out:
        T["TURBULENCE"] = table(
            (
                "",
                "Flight condition",
                "Bending, relief off, ft-lb rms",
                "Relief on",
                "Cut",
                "Load factor off / on, rms",
                "Flaperon movement, rms",
            ),
            out,
        )
        V["TURB_CUT"] = f"{pct(min(cuts))} to {pct(max(cuts))}"


MAN = dict(
    pull_9g="9 g pull, Mach 0.9, 1,000 ft",
    pull_9g_supersonic="9 g pull, Mach 1.2, 20,000 ft",
    push="−3 g push, Mach 0.9, 10,000 ft",
    roll_360="360° roll, Mach 0.9, 10,000 ft",
    bank_to_bank="Bank 60° to 60°, Mach 0.9, 10,000 ft",
    rolling_pull="7.2 g pull with full roll, Mach 0.9, 1,000 ft",
    limiter="Full aft stick, Mach 0.45, 15,000 ft",
    limiter_roll="The same with full roll",
    approach_pull="Full aft stick at approach speed, 500 ft",
)


def manoeuvre_table(R, T, V):
    G = R.get("manoeuvres", {})
    out = []
    rolls = []
    over = []
    for k, title in MAN.items():
        for n in NAMES:
            a, b = (G.get(f"man_{n}_{s}_{k}") for s in ("on", "off"))
            if not a or not b:
                continue
            out.append(
                (
                    title,
                    N[n],
                    f"{a['nz_min']:.1f} to {a['nz_max']:.1f} g".replace("-", "−"),
                    f"{a['alpha_max'] + 0:.1f}°".replace("-", "−"),
                    share(a["bend_share"]),
                    share(b["bend_share"]),
                    share(a["twist_share"]),
                    f"{a['twist_size_share']:.2f}",
                )
            )
            over += [(r[q], f"{title}, {N[n]}") for r in (a, b) for q in ("bend_share",) if r[q] > 1]
            if k == "roll_360":
                rolls.append(
                    (
                        N[n],
                        f"{a['p_max']:.0f}°/s",
                        f"{a['seconds_to_90deg']:.2f} s",
                        f"{a['seconds_to_360deg']:.2f} s" if a["seconds_to_360deg"] else "stops short of 355°",
                        f"{a['beta_max']:.1f}°",
                    )
                )
    if out:
        T["MANOEUVRES"] = table(
            (
                "Manoeuvre",
                "",
                "Load factor",
                "Highest angle of attack",
                "Bending, relief on",
                "Bending, relief off",
                "Twist, same direction",
                "Twist, size only",
            ),
            out,
        )
    if len(out) == 2 * len(MAN):
        g = [r for r in G.values() if r["relief"]]
        V["MAN_BEND_WORST"] = f"{max(r['bend_share'] for r in g):.2f}"
        V["MAN_TWIST_WORST"] = f"{max(r['twist_share'] for r in g):.2f}"
        V["MAN_TWIST_SIZE_WORST"] = f"{max(r['twist_size_share'] for r in g):.2f}"
        V["MAN_BEND_OVER"] = str(len(over))
        V["ALPHA_WORST"] = f"{max(r['alpha_max'] for r in G.values()):.0f}"
        d = max(
            (r["bend_share"] - G[k.replace("_on_", "_off_")]["bend_share"], r["test"], r["aircraft"])
            for k, r in G.items()
            if "_on_" in k
        )
        V["RELIEF_ADDS"] = f"{100 * d[0]:.0f}% of the limit ({MAN[d[1]]}, {N[d[2]]})"
    if rolls:
        T["ROLL"] = table(("360° roll, full fuel", "Peak roll rate", "First 90°", "360°", "Largest sideslip"), rolls)


def mission_table(R, T, V):
    G = R.get("missions", {})
    out = []
    for m in ("cruise", "dash", "turns", "low"):
        for n in NAMES:
            r = G.get(f"mis_{n}_on_{m}")
            if r:
                out.append(
                    (
                        r["title"],
                        N[n],
                        "yes" if r["finished"] else "**no**",
                        f"{r['minutes']:.1f} min",
                        f"{r['distance_nm']:.0f} nm",
                        f"{r['fuel_lb']:,} lb",
                        f"{r['mach_max']:.2f}",
                        f"{abs(r['alt_error_end']):.0f} ft",
                        share(r["bend_share"]),
                        "; ".join(r["flags"]) or "none",
                    )
                )
    if out:
        T["MISSIONS"] = table(
            (
                "Mission",
                "",
                "Finished",
                "Time",
                "Distance",
                "Fuel burned",
                "Top Mach",
                "Height error at the end",
                "Bending, share of limit",
                "Protection used",
            ),
            out,
        )
    if len(out) == 8:
        V["MISSIONS_DONE"] = f"{sum(r[2] == 'yes' for r in out)} of 8"


FAIL = dict(
    none="Nothing fails, relief on",
    relief_off="Relief switched off",
    vane_jump="Nose vane jumps up 10°",
    vane_drop="Nose vane jumps down 10°",
    vane_frozen="Nose vane stuck",
    cut_off="Relief stops at the gust peak",
    flap_jam="One flaperon jams at the gust peak",
)


def failure_table(F, T, V):
    f = F["failures"]
    out = []

    def cell(n, test, k):
        q = [v for key, v in f.items() if key.startswith(n + " ") and key.endswith(f" {test} {k}")]
        return (
            ""
            if not q
            else "**control lost**"
            if any(v["lost"] for v in q)
            else f"{share(max(v['bend_share'] for v in q))}; {max(v['phi_max'] for v in q):.0f}°"
        )

    for k, title in FAIL.items():
        out.append((title, *(cell(n, t, k) for t in ("gust", "pull") for n in NAMES)))
    T["FAILURES"] = table(
        (
            "Worst of three flight conditions: bending share of limit; bank",
            *(f"{N[n]}, {t}" for t in ("350 ft gust", "9 g pull") for n in NAMES),
        ),
        out,
    )
    V["FAIL_LOST"] = str(sum(v["lost"] for v in f.values()))
    V["FAIL_RUNS"] = str(len(f))
    out = []
    for n, y in F["yaw_term"].items():
        for t, title in (("roll_360", "360° roll"), ("limiter_roll", "Full aft stick with full roll")):
            out.append((N[n], title, *(f"{y[w]['rolls'][t]['beta_max']:.1f}°" for w in ("without", "with"))))
        q = [y[w]["margins"] for w in ("without", "with")]
        low = [
            min(min(v[f"{s}_{k}"] for s in ("aileron", "rudder") if f"{s}_{k}" in v) for v in a.values() if v["stable"])
            for a in q
            for k in ("pm",)
        ]
        out.append((N[n], "Lowest sideways phase margin, five points", *(f"{v:.0f}°" for v in low)))
    T["YAW_TERM"] = table(("", "Aileron yaw term of NASA's Table III", "Left out, as NASA does", "Included"), out)


def cross_tables(C, T, V):
    r = C.get("random")
    if r:
        x = r["exceeded"]
        name = dict(
            lost="Control lost",
            g="g outside −3.3 to 9.45",
            alpha="Angle of attack over 27°",
            sideslip="Sideslip over 10°",
            bending="Bending over the stage 5 limit",
            twist="Twist over the stage 5 limit in its direction",
            oscillation="g still moving by more than 1 in the last second",
        )
        T["RANDOM"] = table(
            (f"{r['flown']} random flights", "Flights"),
            [(name[k], v) for k, v in x.items()]
            + [
                ("Highest bending, share of limit", f"{r['worst_bending'][0]['bend_share']:.2f}"),
                ("Largest sideslip", f"{r['worst_sideslip'][0]['beta_max']:.1f}°"),
            ],
        )
        V["RANDOM_FLOWN"], V["RANDOM_LOST"] = str(r["flown"]), str(x["lost"])
        if r["not_trimmed"]:
            NOTES.append(f"random: {r['not_trimmed']} cases had no steady flight and were not flown")
    s = C.get("margins", {}).get("summary")
    if s:
        T["MARGIN_CHECK"] = table(
            (
                "Margins against the separate time-domain check",
                "Compared",
                "Median gap",
                "Largest gap",
                "Over 1 dB or 5°",
            ),
            [
                (
                    re.sub(
                        r"^(gm_up|gm_down|pm)",
                        lambda m: dict(gm_up="Gain up, dB", gm_down="Gain down, dB", pm="Phase, deg")[m[1]],
                        k,
                    ),
                    v["compared"],
                    f"{v['median']:.2f}",
                    f"{v['largest']:.2f}",
                    v["over"],
                )
                for k, v in s.items()
            ],
        )
    q = C.get("relief", {})
    if "peak_over_lengths" in q:
        T["GUST_CHECK"] = table(
            ("Separate flight loop: cut in the largest peak", "Whole load", "Gust part"),
            [
                (
                    k.replace("baseline", "F-16").replace("larger", "Larger wing"),
                    pct(100 * v["cut_of_peak"]),
                    pct(100 * v["cut_of_gust_part"]),
                )
                for k, v in q["peak_over_lengths"].items()
            ],
        )
    if "monitor" in q:
        k = q["monitor"]["kinds"]
        T["MONITOR"] = table(
            ("Healthy vane, relief monitor", "Flights", "Minutes", "False alarms", "Control lost"),
            [(a, v["runs"], f"{v['minutes']:.0f}", v["false_trips"], v["lost"]) for a, v in k.items()],
        )
        V["FALSE_TRIPS"] = f"{sum(v['false_trips'] for v in k.values())} of {sum(v['runs'] for v in k.values())}"


CHECKS = dict(
    yield_="Yield, limit load",
    tension="Tension, 1.5 × limit",
    compression="Compression, 1.5 × limit",
    shear="Shear, 1.5 × limit",
    buckling="Panel buckling, 1.5 × limit",
    durability="Durability, limit load",
)


def roll_table(D, T, V):
    """The wing under the loads stage 5 left out, from stage6_roll_check.json. 1.00 = at the limit."""
    out, worst = [], []
    groups = []
    for n in NAMES:
        groups += [g for g in D.get(n, {}).get("by_group", {}) if g not in groups]
    for n in NAMES:
        if "stage5" not in D.get(n, {}):
            continue
        for k, title in CHECKS.items():
            k = k.strip("_")
            u = [D[n]["by_group"].get(g, {}).get(k, {}).get("use") for g in groups]
            out.append((N[n], title, share(D[n]["stage5"][k]["use"]), *("" if v is None else share(v) for v in u)))
            worst += [(v, f"{title}, {g}, {N[n]}") for v, g in zip(u, groups) if v is not None]
    if not out:
        NOTES.append("stage6_roll_check.json: no wing checks in it yet")
        return
    T["ROLL_CHECK"] = table(("", "Check", "Stage 5 cases", *groups), out)
    w = max(worst)
    V["ROLL_CHECK_WORST"] = f"{w[0]:.2f} ({w[1]})"
    V["ROLL_CHECK_OVER"] = f"{sum(v > 1 for v, _ in worst)} of {len(worst)}"


def build():
    T, V = {}, {}
    R = results()
    M = read("stage6_margins.json", (*CONTROL, "autopilot/margins.py"))
    if M:
        margin_tables(M, T, V)
    from autopilot import relief as RL

    cut = []
    for n in NAMES:
        s = RL.steady_turn(n, 0.9, 1200.0, 9.0, flap=-RL.SHARE * RL.flap_limit(1200.0))
        cut.append(-100 * s["dbending"] / s["bending"])  # 1,200 psf: Mach 0.9 at sea level
    V["STEADY_TURN_CUT"] = " to ".join(pct(f(cut)) for f in (min, max))
    gust_table(R, T, V, "gusts", "GUSTS")
    gust_table(R, T, V, "turn_gusts", "TURN_GUSTS")
    turbulence_table(R, T, V)
    manoeuvre_table(R, T, V)
    mission_table(R, T, V)
    F = failures()
    if F:
        failure_table(F, T, V)
    C = read("stage6_crosscheck.json", (*CONTROL, "autopilot/crosscheck.py"))
    if C:
        cross_tables(C, T, V)
    D = read("stage6_roll_check.json", (*CONTROL, "data/stage5_loads.json"))
    if D:
        roll_table(D, T, V)

    def verdict(name, keys, good):
        """yes, no or partly, from the "a of b" values; good: True if a counts successes."""
        q = [tuple(map(int, V[k].split(" of "))) for k in keys if k in V]
        if len(q) == len(keys):
            a, b = map(sum, zip(*q))
            a = a if good else b - a
            V[name] = "Yes" if a == b else "**No**" if a == 0 else "**Partly**"

    verdict("VERDICT_GUST", ["GUST_MET"], True)
    verdict("VERDICT_EVERY_LENGTH", ["GUST_MET_EVERY_LENGTH"], True)
    for k in ("LEVEL", "TURN"):
        verdict(f"VERDICT_{k}", [f"{k}_BELOW_{n.upper()}" for n in NAMES], False)
    return T, V


def fill(T, V):
    s = REPORT.read_text(encoding="utf8")
    have = {f"TABLE_{k}": v for k, v in T.items()} | V
    s = re.sub(r"@@(\w+)@@", lambda m: have.get(m[1], m[0]), s)
    REPORT.write_text(s, encoding="utf8", newline="\n")
    return sorted(set(re.findall(r"@@(\w+)@@", s)))


def main():
    if ALLOW and "--fill" in sys.argv:
        raise SystemExit("--allow-stale and --fill do not go together")
    sys.stdout.reconfigure(encoding="utf8")
    T, V = build()
    if "--fill" in sys.argv:
        left = fill(T, V)
        print("Still open:", ", ".join(left) or "nothing")
    else:
        for k, t in T.items():
            print(f"\n@@TABLE_{k}@@{' OUT OF DATE?' if ALLOW else ''}\n{t}")
        print("\nValues")
        [print(f"@@{k}@@ = {v}") for k, v in V.items()]
    print("\nNotes")
    [print("-", n) for n in NOTES]


if __name__ == "__main__":
    main()
