"""Run SU2 (Euler, half aircraft) and collect the forces.

Run: python -m cfd.run baseline medium 0.9 4        one point: aircraft, mesh, Mach, angle of attack
Forces are on the outer skin only. The inlet swallows air at a set rate and the nozzle blows a jet that leaves at outside pressure.
"""

import csv
import json
import os
import subprocess
import sys
import time
import numpy as np
from scipy.optimize import brentq
from cad import dimensions as d
from wings.aircraft import PLANFORMS

ZREF = (
    91.0 / 12
)  # ft; height of the moment axis in the runs. cfd/analyse.py moves the moments to the wing's reference waterline
SU2 = d.ROOT / "solvers/su2/bin/SU2_CFD.exe"
RUNS = d.ROOT / "runs"
THREADS = int(os.environ.get("CFD_THREADS", 8))
G, P0, T0 = 1.4, 101325.0, 288.15
R = 287.058
pt = lambda m: (1 + 0.2 * m * m) ** 3.5
tt = lambda m: 1 + 0.2 * m * m
area_ratio = lambda m: (tt(m) / 1.2) ** 3 / m
INLET, ENGINE, EXIT_RATIO = 5.77, 6.26, (19.5 / 16.5) ** 2  # ft2; nozzle exit / nozzle face


def shock_loss(m):
    return 1.0 if m <= 1 else (6 * m * m / (m * m + 5)) ** 3.5 * (6 / (7 * m * m - 1)) ** 2.5


def engine(mach):
    """Static pressure at the engine face for a sensible airflow, and the nozzle-face state (Mach 1.1) for a jet matched to outside pressure."""
    ratio = 1.0 if mach < 0.5 else 0.85 if mach < 1 else 0.92  # stream-tube area / inlet area
    mf = brentq(lambda m: area_ratio(m) - ENGINE / (ratio * INLET) * area_ratio(mach) * shock_loss(mach), 0.05, 0.999)
    face = P0 * pt(mach) * shock_loss(mach) / pt(mf)
    me = brentq(lambda m: area_ratio(m) - area_ratio(1.1) * EXIT_RATIO, 1.01, 3)
    total = P0 * pt(me)
    T = T0 * tt(mach) / tt(1.1)
    return face, T, total / pt(1.1), 1.1 * np.sqrt(G * R * T)


TEMPLATE = """SOLVER= EULER
MATH_PROBLEM= DIRECT
RESTART_SOL= {restart}
MACH_NUMBER= {mach}
AOA= {alpha}
SIDESLIP_ANGLE= 0.0
FREESTREAM_PRESSURE= 101325.0
FREESTREAM_TEMPERATURE= 288.15
REF_DIMENSIONALIZATION= DIMENSIONAL
NUM_METHOD_GRAD= GREEN_GAUSS
CONV_NUM_METHOD_FLOW= {scheme}
MUSCL_FLOW= {muscl}
SLOPE_LIMITER_FLOW= VENKATAKRISHNAN_WANG
VENKAT_LIMITER_COEFF= 0.05
ENTROPY_FIX_COEFF= 0.05
TIME_DISCRE_FLOW= EULER_IMPLICIT
CFL_NUMBER= {cfl}
CFL_ADAPT= YES
CFL_ADAPT_PARAM= ( 0.1, 1.2, {cfl}, {cflmax} )
LINEAR_SOLVER= FGMRES
LINEAR_SOLVER_PREC= ILU
LINEAR_SOLVER_ERROR= 0.05
LINEAR_SOLVER_ITER= 8
ITER= {iters}
CONV_FIELD= ( DRAG, LIFT )
CONV_CAUCHY_ELEMS= 100
CONV_CAUCHY_EPS= {eps}
CONV_STARTITER= 150
MESH_FORMAT= SU2
MESH_FILENAME= {mesh}
OUTPUT_FILES= ( RESTART, SURFACE_CSV )
OUTPUT_WRT_FREQ= 100000
SCREEN_WRT_FREQ_INNER= 50
SCREEN_OUTPUT= ( INNER_ITER, WALL_TIME, RMS_DENSITY, LIFT, DRAG, MOMENT_Y, AVG_CFL )
HISTORY_OUTPUT= ( ITER, RMS_RES, AERO_COEFF, AERO_COEFF_SURF )
"""


class _Base:
    """The solver settings shared by every case; only the upwind scheme takes the second-order reconstruction switch."""

    def format(self, scheme, **k):
        return TEMPLATE.format(scheme=scheme, muscl="NO" if scheme == "JST" else "YES", **k)


BASE = _Base()


def solve(folder, text, threads=THREADS, timeout=3500):
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "case.cfg").write_text(text)
    t = time.time()
    with open(folder / "log.txt", "w") as f:
        r = subprocess.run(
            [str(SU2), "-t", str(threads), "case.cfg"], cwd=folder, stdout=f, stderr=subprocess.STDOUT, timeout=timeout
        )
    if r.returncode:
        raise RuntimeError(
            f"SU2 stopped with code {r.returncode}: " + (folder / "log.txt").read_text(errors="ignore")[-700:]
        )
    return history(folder) | {"seconds": round(time.time() - t)}


def history(folder):
    rows = list(csv.reader(open(folder / "history.csv")))
    h = [c.strip().strip('"') for c in rows[0]]
    A = np.array([[float(x) for x in r] for r in rows[1:]])
    tail = A[-min(100, len(A) // 3) :]
    out = {
        k: float(tail[:, h.index(k)].mean())
        for k in h
        if k in ("CL", "CD", "CMy", "CMz") or "[" not in k and k in ("CSF",)
    }
    return out | {
        "wobble": {k: float(np.ptp(tail[:, h.index(k)])) for k in ("CL", "CD")},
        "iterations": len(A),
        "residual_drop": float(A[:5, h.index("rms[Rho]")].max() - A[-1, h.index("rms[Rho]")]),
    }


def point(name, level, mach, alpha, iters=1500, start=None, **kw):
    """One flight point. Coefficients use each aircraft's own wing area and mean chord; moments are about 35% mean chord."""
    pf = PLANFORMS[name]
    folder = RUNS / f"{name}_{level}{kw.get('tag', '')}" / f"M{mach:g}_a{alpha:g}"
    face, T, p, V = engine(mach)
    xref = (pf.xref * 12 + d.SHIFT) / 12
    zref = ZREF
    text = BASE.format(
        mach=mach,
        alpha=alpha,
        scheme=kw.get("scheme", "ROE"),
        cfl=kw.get("cfl", 5),
        cflmax=kw.get("cflmax", 60),
        iters=iters,
        eps=kw.get("eps", "2E-5"),
        mesh=os.path.relpath(RUNS / "mesh" / f"{name}_{level}.su2", folder).replace("\\", "/"),
        restart="YES" if start else "NO",
    )
    text += f"REF_ORIGIN_MOMENT_X= {xref}\nREF_ORIGIN_MOMENT_Y= 0\nREF_ORIGIN_MOMENT_Z= {zref}\nREF_LENGTH= {pf.cref}\nREF_AREA= {pf.sref / 2}\n"
    text += f"MARKER_EULER= ( airframe, duct, base )\nMARKER_SYM= ( symmetry )\nMARKER_FAR= ( farfield )\nMARKER_OUTLET= ( engine_face, {face:.1f} )\nMARKER_SUPERSONIC_INLET= ( nozzle_face, {T:.2f}, {p:.1f}, {V:.2f}, 0.0, 0.0 )\nMARKER_PLOTTING= ( airframe )\nMARKER_MONITORING= ( airframe )\n"
    if kw.get("flow_through"):
        text = text.replace(
            next(q for q in text.splitlines() if q.startswith("MARKER_SUPERSONIC_INLET")),
            f"MARKER_INLET= ( nozzle_face, {T0 * tt(mach):.2f}, {P0 * pt(mach):.1f}, 1.0, 0.0, 0.0 )",
        )  # no engine: air leaves with outside total pressure
    if kw.get("monitor"):
        text = text.replace("MARKER_MONITORING= ( airframe )", f"MARKER_MONITORING= ( {kw['monitor']} )")
    if start:
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "solution.dat").write_bytes((RUNS / f"{name}_{level}" / start / "restart.dat").read_bytes())
    r = solve(folder, text) | dict(aircraft=name, level=level, mach=mach, alpha=alpha)
    (folder / "result.json").write_text(json.dumps(r, indent=1))
    return r


if __name__ == "__main__":
    a = sys.argv
    print(json.dumps(point(a[1], a[2], float(a[3]), float(a[4]))))
