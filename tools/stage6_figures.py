"""Figures for the stage 6 report. Run: python -m tools.stage6_figures (after autopilot.evaluate and autopilot.margins).

Draws every figure whose data exists and prints a note for the rest. Blue is the F-16, orange the larger wing; grey is the same aircraft without load relief.
"""

import json
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from tools.stage1_plots import BLUE, INK, MUTED, ORANGE, ROOT, plt, save

C = dict(baseline=BLUE, larger=ORANGE)
N = dict(baseline="F-16", larger="Larger wing")
NAMES = ("baseline", "larger")
OFF = "#a6a6a6"
ZERO = "#bdbdbd"


def read(name):
    f = ROOT / "data" / name
    return json.loads(f.read_text(encoding="utf8")) if f.exists() else None


def tag(n, on):
    return f"{n}_{'on' if on else 'off'}"


def ok(r):
    return r is not None and "error" not in r


def arr(s, k):
    return np.array(s[k], float)


def key(labels, **k):
    return [Line2D([], [], color=c, lw=2, label=t, **k) for t, c in labels]


RELIEF = [("F-16, relief on", BLUE), ("Larger wing, relief on", ORANGE), ("Relief off", OFF)]


def group(R, g):
    if not R or g not in R:
        print(f"no {g} results: figure skipped")
        return None
    return R[g]


def gust(R, H=100, point="M0.8_1000"):
    G = group(R, "gusts")
    if not G:
        return
    fig, ax = plt.subplots(3, 2, figsize=(10, 7.4), sharex=True, sharey="row", layout="constrained")
    for j, n in enumerate(NAMES):
        for on in (False, True):
            r = G.get(f"gust_{tag(n, on)}_{point}_H{H}_up")
            if not ok(r) or "series" not in r:
                continue
            s = r["series"]
            t = arr(s, "t") - 0.25
            k = (t > -0.25) & (t < 2.0)
            for i, y in enumerate((arr(s, "bend_r") / 1e3, arr(s, "nz"), arr(s, "flap"))):
                ax[i, j].plot(t[k], y[k], color=C[n] if on else OFF, zorder=3 if on else 2)
        for i, title in enumerate(
            ("wing-root bending, thousand ft-lb", "load factor, g", "both flaperons, deg, trailing edge down +")
        ):
            ax[i, j].set_title(f"{N[n]}: {title}")
        ax[2, j].set_xlabel("Time since the gust began, s")
    v = f"{H}"
    fig.suptitle(f"Upward gust, {v} ft to its peak, Mach 0.8 at 1,000 ft", x=0.01, ha="left", fontsize=12)
    fig.legend(handles=key(RELIEF), loc="outside lower center", ncols=3, frameon=False)
    save(fig, "ap_gust.png")


STYLE = [
    Line2D([], [], color=MUTED, marker="o", ms=6, mec="white", label="Relief on"),
    Line2D([], [], color=MUTED, ls=(0, (4, 2)), label="Relief off"),
]


def length_curves(a, G, pick, value):
    for n in NAMES:
        for on in (False, True):
            q = sorted(
                (r["H"], value(r))
                for r in G.values()
                if ok(r)
                and r["relief"] == on
                and r["aircraft"] == n
                and r["sign"] > 0
                and r.get("vane", True)
                and pick(r)
            )
            if q:
                a.plot(
                    *zip(*q),
                    color=C[n],
                    ls="-" if on else (0, (4, 2)),
                    marker="o" if on else None,
                    ms=6,
                    mec="white",
                    mew=1.2,
                )
    a.set_xlabel("Distance to the gust's peak, ft")
    a.set_xticks((0, 100, 200, 300))


def gust_length(R):
    G = group(R, "gusts")
    if not G:
        return
    pts = ((0.8, 1000), (0.9, 10000), (0.85, 35000), (1.4, 40000))
    fig, ax = plt.subplots(1, 4, figsize=(14, 4.3), sharey=True, layout="constrained")
    for a, (m, h) in zip(ax, pts):
        here = lambda r: r["mach"] == m and r["alt"] == h
        length_curves(a, G, here, lambda r: r["bend_max"] / 1e3)
        for n in NAMES:
            v = [r["bend_start"] / 1e3 for r in G.values() if ok(r) and here(r) and r["aircraft"] == n]
            if v:
                a.axhline(v[0], color=C[n], lw=1, zorder=1)
        a.set_title(f"Mach {m:g}, {h:,} ft")
        a.set_ylim(0)
    ax[0].set_ylabel("Peak root bending, thousand ft-lb")
    fig.legend(
        handles=key([("F-16", BLUE), ("Larger wing", ORANGE)])
        + STYLE
        + [Line2D([], [], color=MUTED, lw=1, label="Level flight before the gust")],
        loc="outside lower center",
        ncols=5,
        frameon=False,
    )
    save(fig, "ap_gust_length.png")


def turn_gusts(R):
    G = group(R, "turn_gusts")
    if not G:
        return
    cases = [(h, g) for h in (1000, 10000) for g in (5.0, 7.2)]
    fig, ax = plt.subplots(1, 4, figsize=(14, 4.3), sharey=True, layout="constrained")
    for a, (h, g) in zip(ax, cases):
        length_curves(
            a,
            G,
            lambda r: r["alt"] == h and r["g"] == g and r["axis"] == "wing",
            lambda r: 100 * r["bend_max"] / R["limits"][r["aircraft"]]["bend_max"],
        )
        a.axhline(100, color=INK, lw=1)
        a.set_title(f"{g:g} g turn, {h:,} ft")
        a.set_ylim(0, 118)
    ax[0].text(4, 101.5, "Stage 5 limit", fontsize=9, color=MUTED, va="bottom")
    ax[0].set_ylabel("Peak root bending, % of the stage 5 limit")
    fig.legend(
        handles=key([("F-16", BLUE), ("Larger wing", ORANGE)]) + STYLE,
        loc="outside lower center",
        ncols=4,
        frameon=False,
    )
    save(fig, "ap_turn_gusts.png")


def turbulence(R):
    G = group(R, "turbulence")
    if not G:
        return
    fig = plt.figure(figsize=(12, 6.6), layout="constrained")
    gs = fig.add_gridspec(2, 3)
    top = fig.add_subplot(gs[0, :])
    for on in (False, True):
        r = G.get(f"turb_{tag('larger', on)}_M0.8_1000_s1")
        if ok(r):
            s = r["series"]
            top.plot(arr(s, "t"), arr(s, "bend_r") / 1e3, color=ORANGE if on else OFF, lw=1.6, zorder=3 if on else 2)
    top.set_title("Larger wing in moderate turbulence, Mach 0.8 at 1,000 ft: wing-root bending, thousand ft-lb")
    top.set_xlabel("Time, s")
    top.margins(x=0.01)
    rows = [("baseline", True), ("baseline", False), ("larger", True), ("larger", False)]
    for j, (k, title, u) in enumerate(
        (
            ("bend_rms", "Root bending, spread (rms), thousand ft-lb", 1e3),
            ("nz_rms", "Load factor, spread (rms), g", 1),
            ("flap_rms", "Flaperon movement, spread (rms), deg", 1),
        )
    ):
        a = fig.add_subplot(gs[1, j])
        hi = 0
        for y, (n, on) in enumerate(rows):
            v = (
                np.array(
                    [
                        r[k]
                        for r in G.values()
                        if ok(r) and r["aircraft"] == n and r["relief"] == on and r["alt"] == 1000
                    ]
                )
                / u
            )
            if not len(v):
                continue
            y = y + (0.35 if y > 1 else 0)
            a.barh(y, v.mean(), height=0.62, color=C[n] if on else OFF, zorder=2)
            a.plot(v, [y] * len(v), "o", ms=4, color=INK, mec="white", mew=0.6, zorder=3)
            a.text(v.max(), y, f"   {v.mean():.3g}", va="center", fontsize=9)
            hi = max(hi, v.max())
        a.set_yticks(
            [0, 1, 2.35, 3.35], [f"{N[n]}, relief {'on' if o else 'off'}" for n, o in rows] if j == 0 else [""] * 4
        )
        a.invert_yaxis()
        a.grid(axis="y", visible=False)
        a.set_xlim(0, hi * 1.25 or 1)
        a.set_title(title)
    fig.legend(
        handles=key(RELIEF) + [Line2D([], [], ls="", marker="o", ms=5, color=INK, label="Each of 5 random seeds")],
        loc="outside lower center",
        ncols=4,
        frameon=False,
    )
    save(fig, "ap_turbulence.png")


def manoeuvres(R):
    G = group(R, "manoeuvres")
    if not G:
        return
    L = R["limits"]
    fig, ax = plt.subplots(2, 3, figsize=(13, 6.8), layout="constrained")
    for n in NAMES:
        a, r = ax[0], G.get(f"man_{tag(n, True)}_pull_9g")
        if ok(r):
            s = r["series"]
            t = arr(s, "t") - 0.5
            for q, y in zip(a, (arr(s, "nz"), arr(s, "alpha"), arr(s, "bend_r") / 1e3)):
                q.plot(t, y, color=C[n])
            a[2].axhline(L[n]["bend_max"] / 1e3, color=C[n], lw=1)
            a[2].text(
                5.4, L[n]["bend_max"] / 1e3 + 8, f"{N[n]} limit", ha="right", va="bottom", fontsize=9, color=MUTED
            )
            if n == "baseline":
                a[0].plot(t, arr(s, "cmd_nz"), color=OFF, lw=1.2, zorder=1)
                a[0].text(0.05, 9.15, "Stick command", fontsize=9, color=MUTED, ha="left", va="bottom")
        a, r = ax[1], G.get(f"man_{tag(n, True)}_roll_360")
        if ok(r):
            s = r["series"]
            t = arr(s, "t") - 0.5
            ph = np.unwrap(arr(s, "phi"), period=360)
            d = (arr(s, "bend_r") - arr(s, "bend_l")) / 1e3
            for q, y in zip(a, (arr(s, "p"), ph - ph[0], d)):
                q.plot(t, y, color=C[n])
    ax[0, 0].set_ylim(None, 10.4)
    ax[0, 2].set_ylim(None, 680)
    ax[1, 1].set_yticks((0, 90, 180, 270, 360))
    for a, title in zip(
        ax.flat,
        (
            "9 g pull: load factor, g",
            "9 g pull: angle of attack, deg",
            "9 g pull: root bending, thousand ft-lb",
            "360° roll: roll rate, deg/s",
            "360° roll: angle rolled, deg",
            "360° roll: right less left root bending,\nthousand ft-lb",
        ),
    ):
        a.set_title(title)
        a.set_xlabel("Time since the stick moved, s")
    fig.suptitle("Pull at Mach 0.9, 1,000 ft; roll at Mach 0.9, 10,000 ft; full fuel", x=0.01, ha="left", fontsize=12)
    fig.legend(
        handles=key([("F-16", BLUE), ("Larger wing", ORANGE)]), loc="outside lower center", ncols=2, frameon=False
    )
    save(fig, "ap_manoeuvres.png")


def missions(R):
    G = group(R, "missions")
    if not G:
        return
    M = [m for m in ("cruise", "dash", "turns", "low") if any(ok(G.get(f"mis_{n}_on_{m}")) for n in NAMES)]
    short = dict(cruise="Climb and cruise", dash="Supersonic dash", turns="Turning circuit", low="Low leg, turbulence")
    if not M:
        return
    fig, ax = plt.subplots(4, len(M), figsize=(3.6 * len(M), 10.5), layout="constrained", squeeze=False)
    for j, m in enumerate(M):
        for n in NAMES:
            r = G.get(f"mis_{n}_on_{m}")
            if not ok(r):
                continue
            s = r["series"]
            t = arr(s, "t") / 60
            nm = 6076.12
            w = dict(color=C[n], lw=2.6 if n == "baseline" else 1.4)
            ax[0, j].plot(arr(s, "east") / nm, arr(s, "north") / nm, **w)
            ax[1, j].plot(t, arr(s, "alt") / 1e3, **w)
            ax[2, j].plot(t, arr(s, "mach"), **w)
            ax[3, j].plot(t, arr(s, "nz"), **(w | (dict(lw=1) if m == "low" else {})))
        a = ax[0, j]
        a.set_aspect("equal", adjustable="datalim")
        a.set_xlabel("East, nautical miles")
        ax[3, j].set_xlabel("Time, minutes")
        a.set_title(short[m])
        lo, hi = ax[1, j].get_ylim()
        mid = (lo + hi) / 2
        ax[1, j].set_ylim(mid - max(hi - mid, 0.6), mid + max(hi - mid, 0.6))
        lo, hi = ax[3, j].get_ylim()
        ax[3, j].set_ylim(min(lo, 0.5), max(hi, 1.5))
    for i, title in enumerate(("North, nautical miles", "Height, thousand ft", "Mach number", "Load factor, g")):
        ax[i, 0].set_ylabel(title)
    fig.legend(
        handles=key([("F-16", BLUE), ("Larger wing", ORANGE)]), loc="outside lower center", ncols=2, frameon=False
    )
    save(fig, "ap_missions.png")


def margins(M):
    """Worst margin over the four actuators at each level-flight point, load relief on. Loops broken one at a time."""
    rows = [r for r in M["rows"] if r["nz"] == 1]
    X, Y = sorted({r["mach"] for r in rows}), sorted({r["alt"] for r in rows})
    ramp = LinearSegmentedColormap.from_list("blue", ["#cce3fd", "#84b9f3", "#338ced", "#2370cd", "#1757ac"])
    need = M["need"]
    fig, ax = plt.subplots(2, 2, figsize=(12, 6.6), sharex=True, sharey=True, layout="constrained")
    for j, (title, top, low) in enumerate(
        (("worst gain margin, dB", 16, need["gain_db"]), ("worst phase margin, deg", 80, need["phase_deg"]))
    ):
        for i, n in enumerate(NAMES):
            a = ax[i, j]
            for r in rows:
                if r["aircraft"] != n:
                    continue
                x, y = X.index(r["mach"]), Y.index(r["alt"])
                if not r["trimmed"]:
                    a.text(x, y, "no trim", ha="center", va="center", fontsize=8, color=MUTED)
                    continue
                m = r.get("relief") or r["nominal"]
                v = (
                    0
                    if not m["stable"]
                    else min(
                        (min(m[k]["gm_up"], m[k]["gm_down"]) if j == 0 else m[k]["pm"])
                        for k in ("tail", "flap", "aileron", "rudder")
                        if k in m
                    )
                )
                c = np.clip((v - low * 0.6) / (top - low * 0.6), 0, 1)
                bad = v < low - (0.05 if j == 0 else 0.5)
                a.add_patch(plt.Rectangle((x - 0.47, y - 0.46), 0.94, 0.92, fc=ramp(c), ec="none"))
                a.text(
                    x,
                    y,
                    ("unstable" if not m["stable"] else f"{v:.0f}" if j else f"{v:.1f}") + (" ▼" if bad else ""),
                    ha="center",
                    va="center",
                    fontsize=9,
                    fontweight="bold" if bad else "normal",
                    color="white" if c > 0.5 else INK,
                )
            a.set_title(f"{N[n]}: {title}")
            a.set_xlim(-0.6, len(X) - 0.4)
            a.set_ylim(-0.6, len(Y) - 0.4)
            a.set_xticks(range(len(X)), [f"{x:g}" for x in X])
            a.set_yticks(range(len(Y)), [f"{y:,.0f}" for y in Y])
            a.grid(False)
            a.spines[["left", "bottom"]].set_visible(False)
            if j == 0:
                a.set_ylabel("Height, ft")
            if i == 1:
                a.set_xlabel("Mach number")
    fig.supxlabel(
        f"Darker is larger. ▼ marks points under the aim of {need['gain_db']:g} dB or {need['phase_deg']:g}°. Level flight, load relief on, wing-bending mode assumed. Blank: outside the speed range.",
        fontsize=9,
        color=MUTED,
        x=0.01,
        ha="left",
    )
    save(fig, "ap_margins.png")


def main():
    R = read("stage6_results.json")
    if R:
        gust(R)
        gust_length(R)
        turn_gusts(R)
        turbulence(R)
        manoeuvres(R)
        missions(R)
    else:
        print("no data/stage6_results.json")
    M = read("stage6_margins.json")
    margins(M) if M else print("no data/stage6_margins.json: margin figure skipped")


if __name__ == "__main__":
    main()
