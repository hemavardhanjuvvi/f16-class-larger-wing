"""Figures for docs/stage3_report.md. Run: python -m tools.stage3_figures (after python -m wings.compare)."""

import json
import numpy as np
from tools.stage1_plots import AQUA, BLUE, GRID, INK, MUTED, ORANGE, ROOT, plt, save
from wings import compare, tp3355
from wings.aircraft import PLANFORMS, SUPERSONIC_FACTOR, xl_runs, f16
from wings.lift import supersonic

R = json.loads((ROOT / "data/stage3_results.json").read_text())
NAMES = dict(larger="Larger wing", cranked="Cranked arrow")
COLOR = dict(larger=BLUE, cranked=ORANGE)
G = compare.GROUPS


def outline(ax, pf, **k):
    """Outer outline of the flat planform, nose up, both sides."""
    [(y, p[2](y), p[3](y)) for p in pf.parts for y in np.linspace(p[0] + 1e-6, p[1] - 1e-6, 40)]
    for i, p in enumerate(pf.parts):
        y = np.linspace(p[0] + 1e-6, p[1] - 1e-6, 60)
        le = np.array([float(p[2](v)) for v in y])
        te = np.array([float(p[3](v)) for v in y])
        for s in (1, -1):
            ax.fill(np.r_[s * y, s * y[::-1]], -np.r_[le, te[::-1]], lw=0, **k)


def planforms():
    fig, ax = plt.subplots(1, 3, figsize=(11, 5.4), layout="constrained", sharey=True)
    info = dict(
        baseline=("F-16 baseline", "300 ft², span 30.0 ft, 40° sweep"),
        larger=("Larger wing", "375 ft², span 33.5 ft, 40° sweep"),
        cranked=("Cranked arrow", "646 ft², span 32.4 ft, 70°/50° sweep, no tail"),
    )
    for a, (n, (t, sub)) in zip(ax, info.items()):
        outline(a, PLANFORMS["baseline"], color="#c9c9c9" if n != "baseline" else "#8c8c8c")
        if n != "baseline":
            outline(a, PLANFORMS[n], color=COLOR[n], alpha=0.55)
        a.set_aspect("equal")
        a.set_title(t)
        a.set_xlabel(sub)
        a.grid(False)
        a.set_xticks([])
        a.set_yticks([])
        a.spines[["left", "bottom"]].set_visible(False)
        a.set_xlim(-18.5, 18.5)
    ax[1].text(0, 1.2, "grey: baseline", color=MUTED, ha="center")
    ax[2].text(0, 1.2, "grey: baseline", color=MUTED, ha="center")
    save(fig, "wing_planforms.png")


def checks():
    fig, ax = plt.subplots(1, 3, figsize=(12, 4), layout="constrained")
    a = ax[0]
    al = np.linspace(-2, 10, 5)
    al_d = np.arange(-2.5, 10.1, 2.5)
    for n, c, lab, y in (("baseline", BLUE, "F-16", 0.72), ("cranked", ORANGE, "F-16XL", 0.24)):
        d = np.array([f16(v, lef=0)[0] for v in al_d]) if n == "baseline" else np.interp(al_d, *xl_runs()[190][:, :2].T)
        from wings.aircraft import _vlm

        a.plot(al_d, d, "o", ms=7, mfc="white", mec=c, mew=1.8)
        mid = np.interp(5, al_d, d)
        a.plot(al, mid + np.radians(al - 5) * _vlm[n], color=c)
        a.text(10.2, np.interp(10, al_d, d), lab, va="center")
    a.set_xlim(-3, 12.5)
    a.set_title("Low-speed lift coefficient")
    a.set_xlabel("Angle of attack, deg")
    a.text(-2.7, 0.74, "circles: NASA tunnel\nlines: this method's slope", color=MUTED, va="top")
    a = ax[1]
    M = np.array(tp3355.MACH)
    for n, d, c, lab in (("baseline", tp3355.F16C, BLUE, "F-16C"), ("falcon21", tp3355.FALCON21, AQUA, "Falcon 21")):
        a.plot(M, d["cla_per_deg"], "o", ms=7, mfc="white", mec=c, mew=1.8)
        y = [supersonic(PLANFORMS[n], m)[0] / 57.2958 / SUPERSONIC_FACTOR for m in M]
        a.plot(M, y, color=c)
        a.text(1.62, y[0] + 0.003, lab)
    a.set_title("Supersonic lift slope, per degree")
    a.set_xlabel("Mach number")
    a.set_ylim(0, 0.08)
    a.set_xlim(1.55, 2.2)
    a = ax[2]
    p = compare.D["published_checks"]
    q = R["checks"]
    rows = [
        ("Sustained turn\nMach 0.9, 30,000 ft", p["sustained_turn_m09_30k"], q["sustained"]),
        ("Instantaneous turn\n30,000 ft", p["instantaneous_turn_30k"], q["instantaneous"]),
        ("Best lift/drag\nMach 1.4", p["lift_drag_m14"], q["ld_m14"]),
        ("Range on\ninternal fuel", p["range_internal_fuel"], q["range"]),
    ]
    for i, (n, pub, us) in enumerate(rows):
        a.plot([pub, us], [i, i], color=GRID, lw=4, zorder=1)
        a.plot(pub, i, "o", ms=9, mfc="white", mec=INK, mew=1.8, label="Flight test" if not i else None)
        a.plot(us, i, "o", ms=9, color=ORANGE, label="This method" if not i else None)
    a.axvline(1, color=MUTED, lw=1)
    a.set_yticks(range(4), [r[0] for r in rows])
    a.invert_yaxis()
    a.set_ylim(3.5, -0.9)
    a.set_title("F-16XL relative to F-16 (= 1)")
    a.legend(frameon=False, loc="upper right", ncol=2, handletextpad=0.2)
    a.grid(axis="y", visible=False)
    save(fig, "wing_checks.png")


def headings():
    fig, a = plt.subplots(figsize=(9.5, 4.6), layout="constrained")
    for i, g in enumerate(G):
        for n, dy in (("larger", -0.16), ("cranked", 0.16)):
            lo, _, hi = R["spread"][n][g]
            v = R["groups"][n][g]
            a.plot([lo, hi], [i + dy] * 2, color=COLOR[n], lw=2.2, alpha=0.5, solid_capstyle="round")
            a.plot(v, i + dy, "o", ms=9, color=COLOR[n], label=NAMES[n] if not i else None)
            a.text(max(hi, v) + 0.012, i + dy, f"{(v - 1) * 100:+.0f}%", va="center", fontsize=9)
    a.axvline(1, color=INK, lw=1)
    a.text(1.003, -0.62, "F-16 baseline", color=MUTED, fontsize=9)
    a.set_yticks(range(6), ["Lift and landing", "Drag", "Turning", "Range", "Stability and control", "Empty weight"])
    a.set_ylim(5.6, -0.85)
    a.set_xlim(0.7, 1.45)
    a.set_xticks(
        np.arange(0.7, 1.41, 0.1),
        [f"{round((x - 1) * 100):+d}%" if abs(x - 1) > 0.01 else "0" for x in np.arange(0.7, 1.41, 0.1)],
    )
    a.set_xlabel("Better than the baseline to the right. Bars: 5% to 95% range of the uncertainty run")
    a.grid(axis="y", visible=False)
    a.legend(frameon=False, loc="lower right")
    save(fig, "wing_headings.png")


def priority():
    fig, a = plt.subplots(figsize=(8.5, 4.4), layout="constrained")
    w = np.linspace(0, 0.8, 81)
    i = G.index("range")

    def line(g):
        return [compare.score(g, np.where(np.arange(6) == i, x, (1 - x) / 5)) for x in w]

    a.plot(w * 100, line(R["groups"]["larger"]), color=BLUE)
    a.plot(w * 100, line(R["groups"]["cranked"]), color=ORANGE)
    a.plot(w * 100, line(R["flight_test_groups"]), color=ORANGE, ls=(0, (4, 2)))
    a.text(81, line(R["groups"]["larger"])[-1], "Larger wing", va="center")
    a.text(81, line(R["groups"]["cranked"])[-1], "Cranked arrow,\nthis method", va="center")
    a.text(81, line(R["flight_test_groups"])[-1], "Cranked arrow, with\nflight-test figures", va="center")
    for k in ("model", "flight_test"):
        x = R["break_even"][k]["range"]
        y = compare.score(R["groups"]["larger"], np.where(np.arange(6) == i, x, (1 - x) / 5))
        a.plot(x * 100, y, "o", ms=8, mfc="white", mec=INK, mew=1.6)
        a.annotate(f"{x * 100:.0f}%", (x * 100, y), (0, 9), textcoords="offset points", ha="center")
    a.axvline(100 / 6, color=MUTED, lw=1, ls=":")
    a.text(17.3, 82, "equal priorities", color=MUTED, fontsize=9)
    a.set_xlim(0, 100)
    a.set_xticks(range(0, 81, 20), [f"{x}%" for x in range(0, 81, 20)])
    a.set_xlabel("Share of the score given to range (the other five share the rest equally)")
    a.set_title("Overall score, F-16 baseline = 100")
    save(fig, "wing_priority.png")


if __name__ == "__main__":
    planforms()
    checks()
    headings()
    priority()
