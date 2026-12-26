"""Figures for the stage 5 report. Run: python -m tools.stage5_figures (after structures.loads, structures.f16_check and the sizing runs).

Draws every figure whose data exists and prints a note for the rest.
"""

import json
import numpy as np
import yaml
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch
from structures.box import Box, Layout
from structures.loads import ordinates
from tools.stage1_plots import BLUE, INK, MUTED, ORANGE, ROOT, plt, save

C = dict(baseline=BLUE, larger=ORANGE)
N = dict(baseline="F-16", larger="Larger wing")
NAMES = ("baseline", "larger")
SEQ = LinearSegmentedColormap.from_list(
    "blue", ["#cce3fd", "#84b9f3", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
)  # one hue, light to dark
RULE = dict(
    durability=("Durability stress", "#6a4ce2", "white"),
    buckling=("Buckling", "#f2a600", INK),
    strength=("Strength at 1.5 × limit, or yield", "#008a17", "white"),
    gauge=("Thinnest allowed", "#d9d9d9", INK),
)  # colours not used for aircraft
SHORT = dict(durability="durability", buckling="buckling", strength="strength", gauge="minimum")


SAY = {
    "Roll, flaperon down M0.9": "Rolling pull-up, 7.2 g\nMach 0.9, sea level",
    "Roll, flaperon up M0.9": "rolling pull-up, flaperon up",
    "Corner M0.9 10 deg": "9 g pull-up at 10°",
    "Roll, flaperon down M1.4": "Rolling pull-up, 7.2 g\nMach 1.4, 800 knots",
    "Push-over M1.4 800 kt": "Push-over, −3 g, Mach 1.4",
}  # load cases in plain words


def read(name):
    f = ROOT / "data" / name
    return json.loads(f.read_text(encoding="utf8")) if f.exists() else None


def sizing(tag):
    """One sizing result: from the collected file if it has it, else from the run itself."""
    all_ = read("stage5_sizing.json") or {}
    if tag in all_:
        return all_[tag]
    f = ROOT / f"runs/structures/{tag}.json"
    return json.loads(f.read_text(encoding="utf8")) if f.exists() else None


# ---- plan view: feet, span to the right, nose up ----
def patch(L, s0, s1, y0, y1):
    c = lambda s, y: (y / 12, -(L.le(y) + s * L.chord(y)) / 12)
    return np.array([c(s0, y0), c(s0, y1), c(s1, y1), c(s1, y0)])


def line(a, L, s, y, **k):
    p = np.array(
        [(v / 12, -(L.le(v) + q * L.chord(v)) / 12) for q, v in zip(np.broadcast_to(s, 2), np.broadcast_to(y, 2))]
    )
    a.plot(*p.T, solid_capstyle="round", **k)


def fill(a, p, **k):
    a.add_collection(PolyCollection(p if isinstance(p, list) else [p], **k))


def plan_axes(a, L):
    fill(a, patch(L, 0, 1, L.root * 12, ordinates(L.aircraft)["tip_y"] * 12), fc="none", ec=MUTED, lw=1, zorder=3)
    a.set_aspect("equal")
    a.axis("off")


def layout():
    fig, ax = plt.subplots(1, 2, figsize=(11, 6), sharey=True, layout="constrained")
    for a, n in zip(ax, NAMES):
        L = Layout(n)
        o = ordinates(n)
        y0, yt = L.root * 12, L.tip * 12
        yr = L.y_rib()
        fill(
            a,
            [patch(L, 0, L.front, y0, yt), patch(L, o["hinge"], 1, *(12 * np.array(o["flap_y"])))],
            fc="#e9e9e9",
            ec="none",
        )
        plan_axes(a, L)
        for y in yr:
            line(a, L, [L.front, L.rear], y, color=MUTED, lw=1.3)
        for b in range(L.bays + 1):
            end = yr[L.half_from] if b % 2 else yr[-1]
            line(
                a,
                L,
                L.front + (L.rear - L.front) * b / L.bays,
                [yr[0], end],
                color=C[n],
                lw=2.4 if b in (0, L.bays) else 1.3,
            )
        J = np.array([patch(L, s, s, y0, y0)[0] for s in L.front + (L.rear - L.front) * np.array(L.joints) / L.bays])
        a.plot(*J.T, "s", ms=9, color=INK, mec="white", mew=1.5, clip_on=False, zorder=5)
        at = lambda s, f: patch(L, s, s, y0 + f * (yt - y0), yt)[0]
        note = lambda t, p, q, **k: a.annotate(
            t,
            p,
            q,
            color=INK,
            fontsize=9,
            arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8, shrinkA=2, shrinkB=0),
            **k,
        )
        p, q = at(0.08, 0.1), at(0.08, 0.5)
        a.text(
            *(p + q) / 2,
            "Leading-edge flap",
            rotation=np.degrees(np.arctan2(*(q - p)[::-1])),
            ha="center",
            va="center",
            fontsize=9,
        )
        note("Front spar", at(L.front, 0.62), at(0, 0.62) + [0.9, 1.9], ha="left", va="center")
        p = at(0.89, 0.33)
        a.text(*p, "Flaperon", ha="center", va="center", fontsize=9)
        note("Rear spar", at(L.rear, 0.86), at(1, 0.86) + [0, -1.2], ha="center", va="center")
        note(f"{len(J)} bolted joints\nto the body", J[2] + [-0.15, 0], J[2] + [-1.0, 0], ha="right", va="center")
        note(
            "Every second\nspar stops here",
            at(L.front + (L.rear - L.front) * 5 / L.bays, L.ribs[L.half_from]),
            at(0, 0.86) + [1.0, 1.3],
            ha="left",
            va="center",
        ) if n == "larger" else None
        area = (
            2
            * float(np.trapezoid(L.chord(np.linspace(0, o["tip_y"] * 12, 50)), np.linspace(0, o["tip_y"] * 12, 50)))
            / 144
        )
        a.set_title(f"{N[n]}: {area:.0f} ft², {2 * o['tip_y']:.1f} ft span", loc="center")
        a.set_xlim(-0.6, 18.2)
        a.set_ylim(-39.4, -21.4)
    a = ax[0]
    a.plot([5, 10], [-38.9] * 2, color=INK, lw=1.5)
    a.text(7.5, -38.75, "5 ft", ha="center", va="bottom", fontsize=9)
    fig.legend(
        handles=[
            plt.Line2D([], [], color=MUTED, lw=1.3, label="Ribs"),
            plt.Line2D([], [], color=BLUE, lw=1.6, label="Spars, F-16"),
            plt.Line2D([], [], color=ORANGE, lw=1.6, label="Spars, larger wing"),
        ],
        loc="outside lower center",
        ncols=3,
        frameon=False,
    )
    save(fig, "wing_struct_layout.png")


def loads():
    D = read("stage5_loads.json")
    if not D:
        return print("no data/stage5_loads.json: loads figure skipped")
    v = D["vn"]
    V = np.array(v["speed_keas"])
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.3), layout="constrained")
    a = ax[0]
    up, dn = np.array(v["n_max"]), np.array(v["n_min"])
    a.fill_between(V, dn, up, color=ORANGE, alpha=0.1, lw=0)
    a.plot(np.r_[V, V[::-1]], np.r_[up, dn[::-1]], color=ORANGE)
    a.plot(V, v["gust_up"], color=MUTED, lw=1)
    a.plot(V, v["gust_down"], color=MUTED, lw=1)
    a.text(650, 1.0, "30 ft/s gusts", color=MUTED, fontsize=9, ha="center", va="center")
    a.plot(
        [p["keas"] for p in v["points"]],
        [p["nz"] for p in v["points"]],
        "o",
        ms=8,
        color=INK,
        mec="white",
        mew=1.5,
        clip_on=False,
        zorder=5,
    )
    for t, x, y in (
        ("Pull-ups, 9 g", 625, 8.3),
        ("Rolls, 7.2 g", 697, 7.2),
        ("Gust", 520, 3.55),
        ("Push-overs, −3 g", 690, -2.6),
    ):
        a.text(x, y, t, ha="center", va="center", fontsize=9)
    a.text(170, 4.3, "Lift limit", color=MUTED, fontsize=9, ha="right")
    a.set_xlim(0, 815)
    a.set_ylim(-4, 10)
    a.set_yticks(range(-3, 10, 3))
    a.set_title("Flight envelope, larger wing: load factor, g")
    a.set_xlabel("Equivalent airspeed, knots (sea level, full fuel)")
    G = D["governing"]
    say = lambda n, p: SAY.get(G[n][p].rsplit(", ", 1)[0], G[n][p])
    both = lambda p: (
        say("baseline", p)
        if say("baseline", p) == say("larger", p)
        else f"F-16: {say('baseline', p)}\nLarger wing: {say('larger', p)}"
    )
    for a, key, title, picks in (
        (ax[1], "M", "Limit bending moment, thousand ft-lb", ("bending_up", "bending_down")),
        (ax[2], "T", "Limit twisting moment, thousand ft-lb, nose up +", ("torsion_nose_up", "torsion_nose_down")),
    ):
        for n in NAMES:
            for p in picks:
                c = D["curves"][n]
                a.plot(
                    c["y_ft"],
                    np.array(c[D["governing"][n][p]][key]) / 1e3,
                    color=C[n],
                    label=N[n] if p == picks[0] else None,
                )
        a.axhline(0, color="#bdbdbd", lw=1, zorder=1)
        a.set_title(title)
        a.set_xlabel("Distance from the centreline, ft")
    a = ax[1]
    a.set_ylim(-190, 690)
    a.legend(frameon=False, loc="upper right")
    a.text(8.6, 330, both("bending_up"), fontsize=9)
    a.text(6.6, -150, both("bending_down"), fontsize=9)
    a = ax[2]
    a.set_ylim(-160, 40)
    a.text(16.7, 26, both("torsion_nose_up"), fontsize=9, ha="right", va="center")
    a.text(16.7, -120, both("torsion_nose_down"), fontsize=9, ha="right")
    save(fig, "wing_struct_loads.png")


def zones(r, aircraft="larger"):
    """Skin zones of one sizing result: name, plan-view corners and record, for each face."""
    L = Layout(**(r.get("layout") or dict(aircraft=aircraft)))
    B = Box(L)
    yr = L.y_rib()
    root = B.ye[1:][B.ye[1:] <= yr[0] + L.root_zone * (yr[-1] - yr[0]) + 0.1].max()
    pad = B.ye[1:][B.ye[1:] <= yr[0] + L.joint_zone + 0.1].max()
    s = L.front + (L.rear - L.front) * np.arange(L.chord_zones + 1) / L.chord_zones
    out = dict(upper=[], lower=[])
    for name, z in r["zones"].items():
        if "skin" not in name:
            continue
        face, _, bay, c = name.split()
        c = int(c)
        a, b = (
            (yr[0], pad) if bay == "J" else (pad, root) if bay == "R" else (max(yr[int(bay)], root), yr[int(bay) + 1])
        )
        out[face].append((name, patch(L, s[c], s[c + 1], a, b), z))
    return L, out


def zone_map(a, L, Z, colour, text, ink):
    plan_axes(a, L)
    fill(a, [p for _, p, _ in Z], fc=[colour(z) for *_, z in Z], ec="white", lw=1.5)
    for _, p, z in Z:
        narrow = np.ptp(p[:, 0]) < 1.5
        m = p.mean(0)
        a.text(
            *m,
            text(z),
            ha="center",
            va="center",
            fontsize=8 if narrow else 9,
            color=ink(z),
            rotation=90 if narrow else 0,
        )
    a.set_xlim(L.root - 0.3, 17.2)
    a.set_ylim(-(ordinates(L.aircraft)["te"](L.tip)) - 0.5, -L.le(L.root * 12) / 12 + 0.4)


def thickness(tag="l_dur"):
    r = sizing(tag)
    if not r:
        return print(f"no sizing result {tag}: thickness figure skipped")
    L, Z = zones(r)
    top = np.ceil(max(z["t"] for f in Z.values() for *_, z in f) * 10) / 10
    norm = plt.Normalize(0, top)
    fig, ax = plt.subplots(1, 2, figsize=(12, 6.3), layout="constrained")
    for a, f in zip(ax, ("upper", "lower")):
        zone_map(
            a,
            L,
            Z[f],
            lambda z: SEQ(norm(z["t"])),
            lambda z: f"{z['t']:.3f}",
            lambda z: "white" if norm(z["t"]) > 0.45 else INK,
        )
        a.set_title(f"{f.capitalize()} skin thickness, larger wing, inches", loc="center")
    b = fig.colorbar(
        plt.cm.ScalarMappable(norm, SEQ),
        ax=ax,
        orientation="horizontal",
        shrink=0.35,
        aspect=30,
        pad=0.02,
        label="Skin thickness, inches",
    )
    b.outline.set_visible(False)
    save(fig, "wing_struct_thickness.png")


def rule(z):
    return "gauge" if not z["why"] or z["used"] < 0.9 else z["why"] if z["why"] in RULE else "strength"


def used(tag="l_dur"):
    """Worst load ratio of every skin element over all 24 cases (structures.verify); until that exists, the zone values of the sizing run
    (which keeps buckling as the cube root of the load ratio)."""
    r = sizing(tag)
    f = ROOT / "data/stage5_field.npz"
    if r and f.exists():
        return used_field(r, np.load(f))
    if not r:
        return print(f"no sizing result {tag}: used-limit figure skipped")
    L, Z = zones(r)
    fig, ax = plt.subplots(1, 2, figsize=(12, 6), layout="constrained")
    for a, f in zip(ax, ("upper", "lower")):
        zone_map(
            a,
            L,
            Z[f],
            lambda z: RULE[rule(z)][1],
            lambda z: f"{100 * z['used'] ** (3 if z['why'] == 'buckling' else 1):.0f}%",
            lambda z: RULE[rule(z)][2],
        )
        a.set_title(f"{f.capitalize()} skin, larger wing: share of the limit used", loc="center")
    seen = {rule(z) for f in Z.values() for *_, z in f}
    fig.legend(
        handles=[Patch(fc=c, label=t) for k, (t, c, _) in RULE.items() if k in seen],
        title="What set the thickness",
        loc="outside lower center",
        ncols=4,
        frameon=False,
    )
    save(fig, "wing_struct_used.png")


def used_field(r, F):
    L, Z = zones(r)
    P, Q = F["nodes"], F["quads"][:, :4]
    name = F["zone_names"][F["zone"]]
    w = F["worst"]
    ok = np.ones(len(w), bool)
    norm = plt.Normalize(0, 1)
    fig, ax = plt.subplots(1, 2, figsize=(12, 6.3), layout="constrained")
    over = 0
    for a, f in zip(ax, ("upper", "lower")):
        m = np.char.startswith(name, f + " skin")
        xy = np.stack([P[Q][..., 1], -P[Q][..., 0]], -1) / 12
        plan_axes(a, L)
        a.add_collection(PolyCollection(xy[m & ok], array=w[m & ok], cmap=SEQ, norm=norm, edgecolors="face", lw=0.3))
        hot = m & ok & (w > 1.005)
        over += hot.sum()
        fill(a, list(xy[hot]), fc="none", ec="#dc3c3d", lw=1.2, zorder=4) if hot.any() else None
        fill(a, [p for _, p, _ in Z[f]], fc="none", ec="white", lw=1.2)
        for k, p, z in [q for q in Z[f] if " J " not in q[0]]:
            narrow = np.ptp(p[:, 0]) < 1.5
            a.text(
                p[:, 0].mean(),
                p[:, 1].mean(),
                SHORT[rule(z)],
                ha="center",
                va="center",
                fontsize=8 if narrow else 9,
                color=INK,
                rotation=90 if narrow else 0,
                zorder=5,
                bbox=dict(fc="white", ec="none", alpha=0.85, boxstyle="round,pad=.25"),
            )
        a.set_xlim(L.root - 0.3, 17.2)
        a.set_ylim(-(ordinates(L.aircraft)["te"](L.tip)) - 0.5, -L.le(L.root * 12) / 12 + 0.4)
        a.set_title(f"{f.capitalize()} skin, larger wing: share of the limit used", loc="center")
    b = fig.colorbar(
        plt.cm.ScalarMappable(norm, SEQ),
        ax=ax,
        orientation="horizontal",
        shrink=0.35,
        aspect=30,
        pad=0.02,
        label="Worst of all load cases and checks, 1 = at the limit",
    )
    b.outline.set_visible(False)
    top = w[ok & (np.char.find(name, "skin") >= 0)].max()
    fig.supxlabel(
        f"Labels: the rule that set each zone's thickness. The strip beside the joint is sized by durability. Highest value on the map: {top:.3f}."
        + (" Red outline: over the limit." if over else ""),
        fontsize=9,
        color=MUTED,
    )
    print(f"field map: largest skin ratio {top:.3f}, {over} elements over 1.005")
    save(fig, "wing_struct_used.png")


def f16():
    D = read("stage5_f16_check.json")
    if not D:
        return print("no data/stage5_f16_check.json: F-16 check skipped")
    ref = yaml.safe_load((ROOT / "data/aircraft.yaml").read_text(encoding="utf8"))["structure"]["f16_check"]
    T = ref["test_load"]
    runs = [v for k, v in D.items() if k != "limit_stress"]
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.9), layout="constrained")
    for a, title, get, gd, test in (
        (ax[0], "Wing box weight, one side, lb", lambda r: r["ideal_lb"], ref["torque_box_lb"], None),
        (
            ax[1],
            f"Deflection under {T['pounds']:,} lb, inches",
            lambda r: r["deflection_in"],
            T["model_deflection_in"],
            T["measured_deflection_in"],
        ),
        (ax[2], "First bending frequency, Hz", lambda r: r["frequency_hz"][0], ref["first_bending_hz"], None),
    ):
        v = [get(D["model"]), gd] + ([test] if test else [])
        lab = ["This\nproject", "General\nDynamics model"] + (["Measured\nin test"] if test else [])
        a.bar(range(len(v)), v, width=0.09 * (len(v) + 0.2), color=[BLUE, "#a3a3a3", INK][: len(v)])
        q = [get(r) for r in runs]
        a.plot([0, 0], [min(q), max(q)], color=INK, lw=1.5)
        for i, x in enumerate(v):
            a.annotate(
                f"{x:,.0f}" if x > 100 else f"{x:.1f}",
                (i, x),
                (4 if i == 0 else 0, 4),
                textcoords="offset points",
                ha="left" if i == 0 else "center",
                fontsize=10,
                color=INK,
            )
        a.set_xticks(range(len(v)), lab)
        a.set_xlim(-0.6, len(v) - 0.4)
        a.grid(axis="x", visible=False)
        a.set_title(title)
        a.margins(y=0.12)
    fig.supxlabel(
        "Black line: range when web thickness is halved or doubled, or the whole root edge is held. This project's weight is the bare shell, without fasteners, fittings or sealant.",
        fontsize=9,
        color=MUTED,
    )
    save(fig, "wing_struct_f16.png")


def weight():
    D = read("stage5_weight.json")
    if not D:
        return print("no data/stage5_weight.json yet: weight figure skipped")
    B = D["weight"]
    R = B["rules"][D["design_rule"]]
    S = {n: sizing(t) for n, t in zip(NAMES, D["tags"][D["design_rule"]])}
    rows = {
        t: [2 * S[n]["weight_lb"][k] for n in NAMES] for t, k in (("Skins", "skin"), ("Spars", "spar"), ("Ribs", "rib"))
    }
    rows["Fasteners, fittings,\nother box parts"] = [2 * (R["box"][n] - R["ideal"][n]) for n in NAMES]
    rows["Flaps and edges"] = [2 * B["flaps_one_wing"][n] for n in NAMES]
    rows["Both wings, total"] = [R["both_wings"][n] for n in NAMES]
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained", width_ratios=(1.45, 1))
    a = ax[0]
    y = np.arange(len(rows)) + 0.35 * (np.arange(len(rows)) == len(rows) - 1)
    for i, n in enumerate(NAMES):
        v = [q[i] for q in rows.values()]
        a.barh(y + (i - 0.5) * 0.36, v, height=0.32, color=C[n], label=N[n])
        for p, x in zip(y, v):
            a.annotate(
                f"{x:,.0f}",
                (x, p + (i - 0.5) * 0.36),
                (4, 0),
                textcoords="offset points",
                va="center",
                fontsize=9,
                color=INK,
            )
    a.set_yticks(y, rows)
    a.invert_yaxis()
    a.grid(axis="y", visible=False)
    a.margins(x=0.1)
    a.set_title("Wing weight, both sides, lb")
    a.legend(frameon=False, loc="lower right", bbox_to_anchor=(1, 0.22))
    a = ax[1]
    bars = (("Wings", "extra_wing"), ("Body frames\n(allowance)", "extra_frames"), ("Total", "extra_total"))
    a.bar(range(3), [B[k]["central"] for _, k in bars], width=0.36, color=ORANGE)
    a.bar(3, D["stage3_extra_lb"], width=0.36, color="#a3a3a3")
    for i, (_, k) in enumerate(bars):
        a.plot([i, i], [B[k]["low"], B[k]["high"]], color=INK, lw=1.5)
    for i, x in enumerate([B[k]["central"] for _, k in bars] + [D["stage3_extra_lb"]]):
        a.annotate(
            f"{x:+,.0f}",
            (i, x),
            (5 if i < 3 else 0, 4),
            textcoords="offset points",
            ha="left" if i < 3 else "center",
            fontsize=10,
            color=INK,
        )
    a.set_xticks(range(4), [t for t, _ in bars] + ["Total, stage 3\nestimate"])
    a.grid(axis="x", visible=False)
    a.set_xlim(-0.6, 3.6)
    a.set_title("Added to the F-16's empty weight, lb")
    a.set_xlabel("Black line: every assumption at its low or high end", fontsize=9)
    ax[0].xaxis.set_major_formatter("{x:,.0f}")
    a.yaxis.set_major_formatter("{x:,.0f}")
    save(fig, "wing_struct_weight.png")


if __name__ == "__main__":
    for f in (layout, loads, thickness, used, f16, weight):
        f()
