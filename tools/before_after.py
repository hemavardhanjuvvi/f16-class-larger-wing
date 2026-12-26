"""Before and after: the F-16 baseline against the final aircraft. Run: python -m tools.before_after

Reads the recorded results of stages 3, 5, 6 and 7 and writes data/before_after.json, docs/img/before_after.png and docs/img/before_after_gust.png.
"""

import json
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).parents[1]
BLUE, RED, INK, MUTED, GRID = "#1f5fa8", "#b3261e", "#16181d", "#5f6570", "#e3e5e8"
# key, name, unit, digits, is more better?
ROWS = [
    ("max_lift_g_m06_20k", "Most lift, Mach 0.6 at 20,000 ft", "g", 1, True),
    ("instant_turn_m09_30k", "Instant turn, Mach 0.9 at 30,000 ft", "°/s", 1, True),
    ("approach_kt", "Approach speed", "kt", 0, False),
    ("range_index", "Range on internal fuel, relative", "", 2, True),
    ("sustained_turn_m0.6_10000", "Sustained turn, Mach 0.6 at 10,000 ft", "°/s", 1, True),
    ("sustained_turn_m0.9_30000", "Sustained turn, Mach 0.9 at 30,000 ft", "°/s", 2, True),
    ("dash_drag_lb", "Drag, Mach 1.4 at 40,000 ft", "lb", 0, False),
    ("empty_lb", "Empty weight", "lb", 0, False),
    ("climb_m09_30k", "Climb rate, Mach 0.9 at 30,000 ft", "ft/s", 0, True),
    ("gust_g", "Jolt from a sharp gust, no relief", "g", 2, False),
]


def read(name):
    return json.loads((ROOT / f"data/{name}.json").read_text(encoding="utf8"))


def performance():
    five, final = read("stage5_weight")["performance"], read("stage6_wing")["check"]["performance"]["stage5"]
    before, mid, out = five["baseline"], five["stage5"], []
    for key, name, unit, digits, more in ROWS:
        b, a = before[key], final[key]
        # the stage 5 weight range, moved to the final aircraft
        ends = sorted((five[k][key] - mid[key] + a) / b - 1 for k in ("stage5_low", "stage5_high"))
        scale = b if key == "range_index" else 1
        out.append(
            dict(key=key, name=name, unit=unit, digits=digits, before=b / scale, after=a / scale, change=a / b - 1)
            | dict(change_range=ends, better=(a > b) == more)
        )
    return out


def gusts():
    """Largest wing-root bending over all upward gust lengths, ft-lb."""
    peak = {}
    for r in read("stage6_results")["gusts"].values():
        if r["sign"] > 0 and "novane" not in r["key"]:
            k = (r["mach"], r["alt"], r["aircraft"], r["relief"])
            peak[k] = max(peak.get(k, 0), r["bend_max"])
    out = []
    for mach, alt in sorted({k[:2] for k in peak}):
        g = lambda name, relief: peak[mach, alt, name, relief]
        out.append(
            dict(mach=mach, altitude_ft=alt, f16=g("baseline", False), larger=g("larger", False))
            | dict(larger_relief=g("larger", True), f16_relief=g("baseline", True))
            | dict(
                cut=1 - g("larger", True) / g("larger", False), against_f16=g("larger", True) / g("baseline", False) - 1
            )
        )
    return out


def style(ax):
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(length=0, colors=MUTED)


def draw(perf, gust):
    plt.rcParams.update({"font.family": ["Segoe UI", "DejaVu Sans"], "font.size": 11, "text.color": INK})
    fig, ax = plt.subplots(figsize=(10, 5.2), dpi=150)
    for i, r in enumerate(perf):
        c = BLUE if r["better"] else RED
        ax.barh(-i, 100 * r["change"], height=0.5, color=c)
        ax.plot([100 * v for v in r["change_range"]], [-i, -i], color=INK, lw=1.2)
        end = max(100 * r["change_range"][1], 0) if r["change"] > 0 else 100 * r["change_range"][0]
        ax.annotate(
            f"{100 * r['change']:+.1f}%",
            (end, -i),
            (6 if r["change"] > 0 else -6, 0),
            textcoords="offset points",
            va="center",
            ha="left" if r["change"] > 0 else "right",
            fontweight="bold",
        )
    ax.axvline(0, color=INK, lw=1)
    ax.set_yticks([-i for i in range(len(perf))], [r["name"] for r in perf], color=INK)
    ax.set_xlim(-14, 22)
    ax.xaxis.set_major_formatter("{x:+.0f}%")
    ax.set_title(
        "Final aircraft against the F-16.  Blue is better, red is worse; black lines show the weight uncertainty",
        loc="left",
        fontsize=11,
    )
    style(ax)
    fig.tight_layout()
    fig.savefig(ROOT / "docs/img/before_after.png")
    fig, ax = plt.subplots(figsize=(10, 4.4), dpi=150)
    series = (
        ("f16", "F-16", "#9aa1ab"),
        ("larger", "Larger wing", RED),
        ("larger_relief", "Larger wing with relief", BLUE),
    )
    for k, (key, name, c) in enumerate(series):
        x = [i + (k - 1) * 0.27 for i in range(len(gust))]
        y = [r[key] / 1e3 for r in gust]
        ax.bar(x, y, width=0.24, color=c, label=name)
        for a, b in zip(x, y):
            ax.annotate(f"{b:.0f}", (a, b), (0, 3), textcoords="offset points", ha="center", fontsize=9)
    ax.set_xticks(range(len(gust)), [f"Mach {r['mach']:g}\n{r['altitude_ft']:,.0f} ft" for r in gust], color=INK)
    ax.set_yticks([])
    ax.legend(frameon=False, ncol=3, loc="upper left", bbox_to_anchor=(0, 1.12))
    ax.set_ylabel("Peak wing-root bending in a standard gust,\nthousand ft-lb", color=INK)
    style(ax)
    fig.tight_layout()
    fig.savefig(ROOT / "docs/img/before_after_gust.png")


def table(perf):
    """The rows of the table in docs/report.md; tests/test_report.py checks that the report has them."""
    v = lambda x, r: f"{x:,.{r['digits']}f}" + ("" if r["unit"].startswith("°") else " ") + r["unit"]
    row = lambda r: (
        r["name"],
        v(r["before"], r).strip(),
        f"**{v(r['after'], r).strip()}**",
        f"{100 * r['change']:+.1f}%",
    )
    ends = lambda r: f"{100 * r['change_range'][0]:+.1f}% to {100 * r['change_range'][1]:+.1f}%"
    return "\n".join("| " + " | ".join([*row(r), ends(r)]) + " |" for r in perf).replace("-", "−")


def main():
    perf, gust = performance(), gusts()
    parts = read("stage7_weights")
    out = dict(
        performance=perf,
        gusts=gust,
        empty_estimate_lb=parts["estimate_lb"],
        cad_weight_lb=parts["total_lb"],
    )
    (ROOT / "data/before_after.json").write_text(json.dumps(out, indent=1), encoding="utf8")
    draw(perf, gust)
    print(table(perf))
    for r in gust:
        print({k: round(v, 3) for k, v in r.items()})


if __name__ == "__main__":
    main()
