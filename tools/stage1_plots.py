"""Figures for docs/stage1_report.md. Run: python -m tools.stage1_plots (or as a script from the project root)."""

import sys
from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).parents[1]
sys.path.insert(0, str(ROOT))
from f16sim.jsbsim_check import our_coefficients, sweep
from f16sim.models import Controls, NescAero
from f16sim.nasa_cases import compare, reference

BLUE, ORANGE, AQUA, INK, MUTED, GRID = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#e6e6e6"
plt.rcParams.update(
    {
        "font.family": "Segoe UI",
        "font.size": 10,
        "text.color": INK,
        "axes.labelcolor": MUTED,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "axes.edgecolor": GRID,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 0.8,
        "axes.axisbelow": True,
        "lines.linewidth": 2,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "xtick.major.size": 0,
        "ytick.major.size": 0,
    }
)
OUT = ROOT / "docs/img"


def save(fig, name):
    fig.savefig(OUT / name, dpi=160, facecolor="white")
    plt.close(fig)


def turn():
    _, (t, o), _ = compare("13p3")
    r = reference("13p3", 5)
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
    k = t <= 60
    for a, n, title in ((ax[0], "roll", "Bank angle, deg"), (ax[1], "yaw", "Heading, deg")):
        a.plot(
            r["t"][r["t"] <= 60],
            r[n][r["t"] <= 60],
            color=ORANGE,
            lw=6,
            alpha=0.45,
            label="NASA simulator 5",
            solid_capstyle="round",
        )
        a.plot(t[k], np.array([x[n] for x in o])[k], color=BLUE, label="This project")
        a.set_title(title)
        a.set_xlabel("Time, s")
    ax[0].legend(frameon=False, loc="upper right")
    save(fig, "turn.png")


def jsbsim():
    rows = sweep(speeds=range(300, 651, 25))
    V = [r[0] for r in rows]
    fig, ax = plt.subplots(1, 3, figsize=(11, 3.8), layout="constrained")
    for a, n, title in zip(
        ax, ("alpha", "tail", "thrust"), ("Angle of attack, deg", "Tail angle, deg", "Thrust needed, lb")
    ):
        a.plot(V, [r[2][n] for r in rows], color=BLUE, label="This project")
        a.plot(V, [r[1][n] for r in rows], color=ORANGE, label="JSBSim F-16")
        a.set_title(title)
        a.set_xlabel("True airspeed, ft/s")
    ax[2].set_ylim(0)
    ax[0].legend(frameon=False)
    save(fig, "jsbsim.png")


def drag():
    """Same angle, tail and flap for the two NASA databases; JSBSim points come from its own trims at flap 0."""
    al = np.linspace(0, 8, 33)
    m = NescAero()

    def nesc(a):
        c = m.coefficients(650, a, 0, 0, 0, 0, Controls(tail=-1))
        t = np.radians(a)
        return -c[0] * np.cos(t) - c[2] * np.sin(t)

    j = [r[1] for r in sweep(speeds=(450, 475, 502, 550, 600, 650)) if r[1]["lef"] == 0]
    fig, a = plt.subplots(figsize=(6.4, 4), layout="constrained")
    a.plot(
        al,
        [our_coefficients(10000, 650, x, -1, 0, 0.35)["CD"] for x in al],
        color=BLUE,
        label="This project (NASA TP-1538), flap 0°",
    )
    a.plot(al, [nesc(x) for x in al], color=AQUA, label="NASA check-case model")
    a.plot(
        [x["alpha"] for x in j],
        [x["CD"] for x in j],
        "o",
        ms=8,
        color=ORANGE,
        mec="white",
        mew=2,
        label="JSBSim F-16, trimmed, flap 0°",
    )
    a.set_ylim(0)
    a.set_title("Drag coefficient")
    a.set_xlabel("Angle of attack, deg")
    a.legend(frameon=False, loc="upper left")
    save(fig, "drag.png")


if __name__ == "__main__":
    turn()
    jsbsim()
    drag()
