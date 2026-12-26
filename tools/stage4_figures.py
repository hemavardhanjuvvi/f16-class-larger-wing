"""Figures for docs/stage4_report.md. Run: python -m tools.stage4_figures (after python -m cfd.analyse; the pressure maps also need runs/)."""

import csv
import json
import numpy as np
from matplotlib.collections import PolyCollection
from cfd.run import RUNS
from tools.stage1_plots import AQUA, BLUE, INK, MUTED, ORANGE, ROOT, plt, save

R = json.loads((ROOT / "data/stage4_results.json").read_text())
C = dict(baseline=BLUE, larger=ORANGE)
N = dict(baseline="F-16 baseline", larger="Larger wing")


def surface(name, case):
    """Triangles of the airframe seen from above and their pressure coefficients."""
    f = RUNS / f"{name}_medium" / case / "surface.csv"
    rows = csv.reader(open(f))
    h = [c.strip().strip('"') for c in next(rows)]
    A = np.array([[float(x) for x in r] for r in rows])
    ids = A[:, h.index("PointID")].astype(int)
    P = A[:, [h.index(k) for k in "xyz"]]
    rho, mx, my, mz, E = (A[:, h.index(k)] for k in ("Density", "Momentum_x", "Momentum_y", "Momentum_z", "Energy"))
    mach = float(case[1:].split("_")[0])
    cp = (0.4 * (E - 0.5 * (mx**2 + my**2 + mz**2) / rho) / 101325 - 1) / (0.7 * mach**2)
    m = np.full(ids.max() + 1, -1)
    m[ids] = np.arange(len(ids))
    tri, on = [], False
    for line in open(RUNS / f"mesh/{name}_medium.su2"):
        if line.startswith("MARKER_TAG"):
            on = "airframe" in line
            continue
        if on and line.startswith("5 "):
            tri.append(line.split()[1:4])
    T = m[np.array(tri, int)]
    n = np.cross(P[T[:, 1]] - P[T[:, 0]], P[T[:, 2]] - P[T[:, 0]])
    return P, T, cp, n


def pressure():
    cases = [("M0.9_a4", "Mach 0.9, 4°", 1.0), ("M1.6_a4", "Mach 1.6, 4°", 0.5)]
    fig, ax = plt.subplots(1, 4, figsize=(12, 5.7), layout="constrained")
    for j, (case, title, lim) in enumerate(cases):
        for i, name in enumerate(("baseline", "larger")):
            a = ax[2 * j + i]
            P, T, cp, n = surface(name, case)
            z = P[T][:, :, 2].mean(1)
            np.sign((n[:, 2] * np.sign(z - 0)))
            o = np.argsort(z)
            for s in (1, -1):
                c = PolyCollection(
                    np.stack([s * P[T[o]][:, :, 1], -P[T[o]][:, :, 0]], -1),
                    array=cp[T[o]].mean(1),
                    cmap="RdBu_r",
                    norm=plt.Normalize(-lim, lim),
                    edgecolors="face",
                    lw=0.15,
                    rasterized=True,
                )
                a.add_collection(c)
            a.set_xlim(-17.3, 17.3)
            a.set_ylim(-52, 0.5)
            a.set_aspect("equal")
            a.axis("off")
            a.set_title(N[name] + "\n" + title, fontsize=10)
        fig.colorbar(
            c,
            ax=ax[2 * j : 2 * j + 2],
            orientation="horizontal",
            shrink=0.7,
            pad=0.01,
            label="Pressure coefficient (blue: suction)",
        )
    save(fig, "cfd_pressure.png")


def checks():
    fig, ax = plt.subplots(1, 3, figsize=(12, 4), layout="constrained")
    a = ax[0]
    lo, t = R["slopes"]["baseline"]["0.3"], R["nasa_low_speed"]
    a.plot(lo["alpha"], lo["cl"], color=BLUE, marker="o", ms=6, label="CFD")
    a.plot(t["alpha"], t["cl"], "o", ms=8, mfc="white", mec=INK, mew=1.7, label="NASA tunnel")
    a.set_title("F-16 lift coefficient, low speed")
    a.set_xlabel("Angle of attack, deg")
    a.legend(frameon=False)
    M = sorted(float(m) for m in R["ratios"])
    a = ax[1]
    a.plot(M, [R["slopes"]["baseline"][str(m)]["cla_per_deg"] for m in M], color=BLUE, marker="o", ms=6, label="CFD")
    a.plot(
        M, [R["ratios"][str(m)]["lift_slope_stage3"] for m in M], color=AQUA, marker="s", ms=5, label="Stage 3 method"
    )
    a.plot(
        [0.15, 1.6],
        [R["checks"]["low_speed_lift_slope"][1], R["checks"]["supersonic_lift_slope"][1]],
        "o",
        ms=8,
        mfc="white",
        mec=INK,
        mew=1.7,
        label="NASA tunnel",
    )
    a.set_ylim(0, 0.1)
    a.set_title("F-16 lift slope, per degree")
    a.set_xlabel("Mach number")
    a.legend(frameon=False, loc="lower left")
    a = ax[2]
    for n in ("baseline", "larger"):
        a.plot(M, [R["slopes"][n][str(m)]["neutral_point_pct"] for m in M], color=C[n], marker="o", ms=6, label=N[n])
    a.plot(
        [0.15, 1.6],
        [R["checks"]["low_speed_neutral_point"][1], R["checks"]["supersonic_neutral_point"][1]],
        "o",
        ms=8,
        mfc="white",
        mec=INK,
        mew=1.7,
        label="NASA tunnel, F-16",
    )
    a.axhline(35, color=MUTED, lw=1, ls=":")
    a.text(1.6, 35.8, "centre of gravity", color=MUTED, ha="right", fontsize=9)
    a.set_title("Neutral point, % of own mean chord")
    a.set_xlabel("Mach number")
    a.legend(frameon=False, loc="upper left")
    save(fig, "cfd_checks.png")


def polars():
    fig, ax = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    for a, m in zip(ax, ("0.9", "1.6")):
        for n in ("baseline", "larger"):
            s = R["slopes"][n][m]
            k = 375 / 300 if n == "larger" else 1
            q = np.array(s["cd"]) * k * 300
            L = np.array(s["cl"]) * k * 300
            c = np.polyfit(L, q, 2)
            x = np.linspace(L[0], 220, 60)
            a.plot(
                np.polyval(c, x)
                - (
                    np.polyval(
                        np.polyfit(
                            np.array(R["slopes"]["baseline"][m]["cl"]) * 300,
                            np.array(R["slopes"]["baseline"][m]["cd"]) * 300,
                            2,
                        ),
                        0,
                    )
                ),
                x,
                color=C[n],
                label=N[n],
            )
        a.set_title(f"Mach {m}")
        a.set_xlabel("Pressure drag / q above the F-16 at zero lift, ft²")
        a.set_ylabel("Lift / q, ft²")
        a.legend(frameon=False, loc="lower right")
    save(fig, "cfd_polars.png")


if __name__ == "__main__":
    checks()
    polars()
    pressure()
