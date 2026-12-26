"""Gain and phase margins with the loop broken at one actuator at a time, the other loops closed. Run: python -m autopilot.margins

The aircraft (rigid body from plant.linear, first-order actuators, wing bending) is sampled exactly at 80 Hz with held commands; the controller is the
discrete one from Law.linear, which contains the sensor lags, the notches and the one-frame computing delay, plus Relief.linear when relief is on.
Stability is checked first from the eigenvalues of the complete closed loop; the margins are then the distances to the nearest crossing on either side.

Wing bending (assumed, no aeroelastic model exists): one symmetric mode and one 1.3 times higher for roll, damping 0.01 (data/autopilot.yaml).
The frequency is uncertain, so 5 to 14 Hz is swept: the larger wing with full fuel is 9.4 Hz in the stage 5 model, and the F-16 comparison (deflection 2.0 in
calculated, about 5.0 in measured) scales that to 5.9 Hz. At the peak the loop gain should be 8 dB below 1 whatever its phase ("flex" = dB below 1).
  A force on the body (tail) moves the body mass alone above the mode: extra = +MU s2/(s2+2zws+w2) of the rigid acceleration.
  A force on the wing (flaps, ailerons) no longer reaches the body above the mode: extra = -K s2/(s2+2zws+w2).
"""

import json
import math
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import product
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from scipy.signal import cont2discrete
from .law import CFG, IN, OUT, Law, RATE

ROOT = Path(__file__).parents[1]
FILE = ROOT / "data/stage6_margins.json"
TAU = {s: CFG["actuators"][s]["tau"]["value"] for s in OUT}
BEND_HZ, BEND_SWEEP, ZETA, MU, ANTI = (
    dict(baseline=10.5, larger=8.0),
    (5.0, 6.0, 7.5, 9.0, 11.0, 14.0),
    CFG["structure"]["damping_ratio"]["value"],
    dict(nz=0.08, q=0.03),
    1.3,
)
K_WING = dict(
    flap=0.6, aileron=1.0
)  # share of the flap force and of the aileron moment that goes through the flexible part
NEED, CORNER = (6.0, 45.0), (4.5, 30.0)
CORNERS = [
    dict(np_shift=n, lift_scale=l, control_scale=c) for n, l, c in product((-0.04, 0.08), (0.9, 1.1), (0.85, 1.15))
]
MACHS, ALTS, QLIM = (
    (0.3, 0.45, 0.6, 0.75, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.4, 1.6),
    (0, 5000, 10000, 20000, 30000, 40000),
    (85.0, 2130.0),
)  # psf; the upper one is 800 kt


def atmos(alt, mach):
    from f16sim.atmosphere import atmosphere

    rho, a, *_ = atmosphere(alt)
    return dict(V=a * mach, mach=mach, qbar=0.5 * rho * (a * mach) ** 2)


def grid(machs=MACHS, alts=ALTS):
    return [(h, m) for m in machs for h in alts if QLIM[0] <= atmos(h, m)["qbar"] <= QLIM[1]]


LEF_TAU, LEF_LEAD, LEF_A, LEF_Q, LEF_0 = (
    CFG["actuators"]["lef"]["tau"]["value"],
    7.25,
    1.38,
    9.05,
    1.45,
)  # TP-1538: lef = 1.38 (2s+7.25)/(s+7.25) alpha - 9.05 qbar/ps + 1.45
SPREAD = ((-1.5, -1.5), (-0.75, 1.5), (0.0, 0.0), (0.75, -1.5), (1.5, 1.5))  # deg of angle of attack and of tail


@lru_cache(4000)
def rigid(name, alt, mach, np_shift=0.0, lift_scale=1.0, control_scale=1.0, nz=1.0, mode="turn", da=None, lef=True):
    """Linear aircraft with its leading-edge flap schedule closed, and the trim outputs. None if it cannot be trimmed there.
    The slopes are averages over +-1.5 deg of angle of attack and tail, since TP-1538's 5 deg tables make them jump. da: the local slopes that far from trim instead.
    lef=False freezes the leading-edge flap, only to show what its loop does."""
    from dataclasses import replace
    from .plant import Aircraft, Plant

    p = Plant(Aircraft(name, np_shift=np_shift, lift_scale=lift_scale, control_scale=control_scale))
    t = p.trim(alt, mach, nz=nz, mode=mode)
    if not t.ok:
        return None
    mats, on, q_ps = [], [], 0.7 * mach * mach
    for a, d in SPREAD if da is None else ((da, 0.0),):
        o = dict(t.outputs)
        o["alpha"], o["theta"], o["tail"] = o["alpha"] + a, o["theta"] + a, o["tail"] + d
        s = p.linear(replace(t, outputs=o))
        mats.append([np.asarray(s[k], float) for k in "ABCD"])
        on.append(lef and 0 < LEF_A * o["alpha"] - LEF_Q * q_ps + LEF_0 < 25)  # against a stop the flap does not move
    A, B, C, D = (np.mean([m[i] for m in mats], 0) for i in range(4))
    ui, yi, x, l = (
        [list(s["inputs"]).index(u) for u in OUT],
        [list(s["outputs"]).index(y) for y in IN],
        list(s["states"]),
        list(s["inputs"]).index("lef"),
    )
    n, V, k = len(x), t.outputs["V"], float(np.mean(on))
    F = np.zeros((n + 2, n + 2))  # two more states: the lead filter and the flap
    F[:n, :n], F[:n, n + 1] = A, B[:, l]
    F[n, x.index("alpha")], F[n, n], F[n + 1, n + 1] = LEF_LEAD, -LEF_LEAD, -1 / LEF_TAU
    F[n + 1, x.index("alpha")], F[n + 1, n], F[n + 1, x.index("V")] = (
        2 * k * LEF_A / LEF_TAU,
        -k * LEF_A / LEF_TAU,
        -k * LEF_Q * 2 * q_ps / V / LEF_TAU,
    )
    return dict(
        A=F,
        B=np.vstack([B[:, ui], np.zeros((2, 4))]),
        C=np.column_stack([C[yi], np.zeros(len(yi)), D[yi, l]]),
        D=D[np.ix_(yi, ui)],
        y={k_: float(v) for k_, v in t.outputs.items()},
        states=x + ["lef_lead", "lef"],
        lef_active=k,
        vdot=float(t.vdot),
    )


def aircraft(r, hz, zeta=ZETA, T=1 / RATE, bend=True):
    """Commands to sensors, sampled: rigid + actuators + bending. x = rigid, 4 actuators, bending filters (2 states for each surface)."""
    n, m, p = r["A"].shape[0], 4, r["C"].shape[0]
    N = n + m + (2 * m if bend else 0)
    A, B, C = np.zeros((N, N)), np.zeros((N, m)), np.zeros((p, N))
    a = slice(n, n + m)
    A[:n, :n], A[:n, a], A[a, a], B[a] = (
        r["A"],
        r["B"],
        np.diag([-1 / TAU[s] for s in OUT]),
        np.diag([1 / TAU[s] for s in OUT]),
    )
    C[:, :n], C[:, a] = r["C"], r["D"]
    if bend:
        inz, iq, ip = (IN.index(k) for k in ("nz", "q", "p"))
        # rate gyros: the extra ANGULAR ACCELERATION is integrated, so s2/(..) of the acceleration becomes s/(..) of it for the rate
        dq, dp = r["C"][iq] @ r["B"], r["C"][ip] @ r["B"]
        for j, s in enumerate(OUT):
            w = 2 * math.pi * hz * (1.0 if j < 2 else ANTI)
            i = n + m + 2 * j  # v'' + 2zw v' + w2 v = surface position; states v, v'
            A[i, i + 1], A[i + 1, i], A[i + 1, i + 1], A[i + 1, n + j] = 1.0, -w * w, -2 * zeta * w, 1.0
            k = {"tail": MU["nz"], "flap": -K_WING["flap"], "aileron": -K_WING["aileron"], "rudder": 0.0}[s]
            if j < 2:  # s2 v = u - 2zw v' - w2 v
                C[inz, n + j] += k * r["D"][inz, j]
                C[inz, i] -= k * r["D"][inz, j] * w * w
                C[inz, i + 1] -= k * r["D"][inz, j] * 2 * zeta * w
                C[iq, i + 1] += (MU["q"] if s == "tail" else k) * dq[j]
            else:
                C[ip, i + 1] += k * dp[j]
    F = expm(np.block([[A, B], [np.zeros((m, N + m))]]) * T)
    return dict(A=F[:N, :N], B=F[:N, N:], C=C)


def freq(s, z, B=None):
    """C (zI - A)^-1 B at each z."""
    n = s["A"].shape[0]
    B = s["B"] if B is None else B
    return s["C"] @ np.linalg.solve(
        z[:, None, None] * np.eye(n) - s["A"], np.broadcast_to(B, (len(z), *B.shape)).astype(complex)
    )


def controller(name, alt, mach, y, relief=False, gains=None, law=None):
    """Law (and relief) as one discrete system from IN to OUT, strictly proper because of the frame of delay."""
    law = law or Law(name, relief=False, gains=gains)
    c = law.linear(outputs=y, gains=gains)
    A, B, C = c["A"], c["B"][:, : len(IN)], c["C"]
    if relief:
        from .relief import Relief

        r = Relief(name).linear(alt, mach)
        a, b, cc, d, _ = cont2discrete((r["A"], r["B"], r["C"], r["D"]), c["dt"], "bilinear")
        pick = np.zeros((len(r["inputs"]), len(IN)))
        for i, k in enumerate(r["inputs"]):
            pick[i, IN.index(k)] = 1.0
        into = np.column_stack(
            [c["B"][:, c["inputs"].index({"tail": "r_tail", "flap": "r_flap"}[k])] for k in r["outputs"]]
        )
        A = np.block([[A, into @ cc], [np.zeros((a.shape[0], A.shape[0])), a]])
        B, C = np.vstack([B + into @ d @ pick, b @ pick]), np.hstack([C, np.zeros((4, a.shape[0]))])
    return dict(A=A, B=B, C=C)


SLOW = 0.15  # rad/s
W = np.unique(np.concatenate([np.geomspace(0.01, math.pi * RATE * 0.999, 2000), np.geomspace(29, 118, 700)]))


def siso(L, w=W):
    """Margins of a loop that is known to be stable when closed (1 + L): dict of gain margin up and down (dB), phase margin (deg), crossover (rad/s)."""
    if np.abs(L).max() < 1e-3:
        return dict(gm_up=99.0, gm_down=99.0, pm=180.0, wc=0.0)
    db, ph = 20 * np.log10(np.abs(L) + 1e-300), np.angle(-L)  # ph = 0 at the critical point
    s = np.where((ph[:-1] * ph[1:] <= 0) & (np.abs(ph[:-1] - ph[1:]) < math.pi))[0]
    f = ph[s] / (ph[s] - ph[s + 1] + 1e-300)
    g = db[s] + f * (db[s + 1] - db[s])
    c = np.where(db[:-1] * db[1:] <= 0)[0]
    f = db[c] / (db[c] - db[c + 1] + 1e-300)
    un = np.unwrap(ph)
    p = np.abs(np.degrees((un[c] + f * (un[c + 1] - un[c]) + math.pi) % (2 * math.pi) - math.pi))
    up, dn = -g[g < 0], g[g >= 0]
    j = int(np.argmin(p)) if len(p) else 0
    return dict(
        gm_up=float(min(up, default=99.0)),
        gm_down=float(min(dn, default=99.0)),
        pm=float(p[j]) if len(p) else 180.0,
        wc=float(w[c[j]] + f[j] * (w[c[j] + 1] - w[c[j]])) if len(p) else 0.0,
    )


def margins(r, name, alt, mach, relief=False, hz=None, gains=None, y=None, law=None):
    """All margins at one point. y: outputs the law is scheduled with (default the trim of this aircraft)."""
    hz = hz or BEND_HZ[name]
    P, K = aircraft(r, hz), controller(name, alt, mach, y or r["y"], relief, gains, law)
    Acl = np.block([[P["A"], P["B"] @ K["C"]], [K["B"] @ P["C"], K["A"]]])
    e = np.linalg.eigvals(Acl)
    s = np.log(e[np.abs(e) > 1e-6].astype(complex)) * RATE
    grow = float(s.real.max())
    # Slow drifts of speed, height and bank (slower than 0.5 rad/s and growing less than SLOW) are left to the pilot or guide loops and reported as growth; anything faster has to be stable
    fast = float(s.real[np.abs(s) > 0.5].max(initial=-9.0))
    out = dict(stable=fast < 0 and grow < SLOW, growth=grow)
    if not out["stable"]:
        return out
    z = np.exp(1j * W / RATE)
    L = -freq(K, z) @ freq(P, z)
    I = np.eye(4)
    full = np.linalg.det(I + L)
    for j, name_ in enumerate(OUT):
        if name_ == "flap" and not relief:
            continue
        o = [i for i in range(4) if i != j]
        l = full / np.linalg.det((I + L)[:, o][:, :, o]) - 1
        near = np.abs(W / (2 * math.pi * hz * (1 if j < 2 else ANTI)) - 1) < 0.1
        out[name_] = siso(l) | dict(flex=float(-20 * np.log10(np.abs(l[near]).max() + 1e-6)))
    return out


def qualities(r, name, alt, mach, law=None):
    """Flying qualities of the linear closed loop. CAP is the largest pitch acceleration after a stick step, rad/s2, for each g reached;
    the g response is fitted with a delay and a second-order lag,
    the roll-rate response with a delay and a first-order lag; the Dutch roll is the oscillation that carries most of a sideslip upset."""
    from scipy.optimize import least_squares

    law = law or Law(name, relief=False)
    c, P, n, T = law.linear(outputs=r["y"]), aircraft(r, BEND_HZ[name], bend=False), 400, 1 / RATE
    A = np.block([[P["A"], P["B"] @ c["C"]], [c["B"][:, : len(IN)] @ P["C"], c["A"]]])
    a0, na, out = r["y"]["alpha"] / 57.29578, P["A"].shape[0], {}

    def step(name_):
        x, y, b = np.zeros(A.shape[0]), [], np.r_[np.zeros(na), c["B"][:, c["inputs"].index(name_)]]
        for _ in range(n):
            y.append(P["C"] @ x[:na])
            x = A @ x + b
        return np.array(y)

    t = np.arange(n) * T
    g, p = step("c_nz"), step("c_p")
    qdot = np.diff(g[:, IN.index("q")])[:80].max() / T / 57.29578
    g = g[:, IN.index("nz")]
    p = p[:, IN.index("p")] * math.cos(a0) + p[:, IN.index("r")] * math.sin(a0)

    def second(v):
        w, z, d, k = v
        q = np.sqrt(complex(z * z - 1) + 1e-9)
        s1, s2, u = w * (-z + q), w * (-z - q), np.maximum(t - d, 0)
        return k * (1 + (s2 * np.exp(s1 * u) - s1 * np.exp(s2 * u)) / (s1 - s2)).real

    f = least_squares(lambda v: second(v) - g, (3.0, 0.8, 0.08, 1.0), bounds=([0.3, 0.2, 0, 0.5], [30, 1.5, 0.4, 1.5]))
    ff = least_squares(
        lambda v: v[2] * (1 - np.exp(-np.maximum(t - v[1], 0) / v[0])) - p,
        (0.4, 0.1, 1.0),
        bounds=([0.05, 0, 0.3], [4, 0.5, 2]),
    )
    slope = r["C"][IN.index("nz"), r["states"].index("alpha")] * 57.29578  # g per rad
    out.update(
        omega=f.x[0],
        zeta=f.x[1],
        delay=f.x[2],
        n_alpha=slope,
        CAP=qdot,
        overshoot=100 * (g.max() - 1),
        roll_tau=ff.x[0],
        roll_delay=ff.x[1],
    )
    e, V = np.linalg.eig(A)
    res = np.abs(V[r["states"].index("beta")] * np.linalg.inv(V)[:, r["states"].index("beta")])
    sp = np.log(e + 1e-300) * RATE
    ok = (sp.imag > 0.3) & (sp.imag < 25)
    i = int(np.argmax(np.where(ok, res, 0)))
    out.update(dr_omega=float(abs(sp[i])), dr_zeta=float(-sp[i].real / abs(sp[i])))
    return {k: round(float(v), 3) for k, v in out.items()}


def pull(name, alt, mach, g=9.0, seconds=4.0, relief=False, fuel=0.5, **errors):
    """Full aft stick in the nonlinear simulation: highest g, overshoot of the steady value the command and limits allow, time to 90% of the g step."""
    from .plant import Aircraft, Plant

    a = Aircraft(name, fuel=fuel, **errors)
    p = Plant(a)
    t, law = p.trim(alt, mach), Law(a, relief=relief)
    p.reset(t)
    law.reset(t, t.cmd)
    o, z, al, lim = dict(t.outputs), [], [], []
    for _ in range(int(seconds * RATE)):
        c = law.step(o, dict(nz=g, roll_rate=0.0, throttle=100.0))
        for _ in range(2):
            o = p.step(c, (0.0, 0.0, 0.0), 0.5 / RATE)
        z.append(o["nz"]), al.append(o["alpha"]), lim.append(law.info["nz_limit"])
    z = np.array(z)
    top = min(
        g, float(z[-1]) if z[-1] < 0.95 * g else g
    )  # what is reached when alpha, tail or speed stop the pull short of the command
    hit = np.nonzero(z >= 1 + 0.9 * (top - 1))[0]
    return dict(
        g_max=round(float(z.max()), 2),
        g_end=round(float(z[-1]), 2),
        alpha_max=round(max(al), 1),
        t90=round(float(hit[0] + 1) / RATE, 2) if len(hit) else None,
        overshoot=round(100 * float(z.max() - top) / (top - 1), 1),
    )


def worst(m):
    """Smallest gain and phase margin over the actuators."""
    if not m["stable"]:
        return 0.0, 0.0
    v = [m[s] for s in OUT if s in m]
    return min(min(a["gm_up"], a["gm_down"]) for a in v), min(a["pm"] for a in v)


def point(job):
    """Nominal (relief off and on), a bending-frequency sweep, and the uncertainty corners at one flight point."""
    name, alt, mach, nz = job
    law, r = Law(name, relief=False), rigid(name, alt, mach, nz=nz)
    row = dict(aircraft=name, alt=alt, mach=mach, nz=nz, qbar=round(atmos(alt, mach)["qbar"], 1))
    if r is None:
        return dict(row, trimmed=False)
    row.update(trimmed=True, alpha=r["y"]["alpha"], nominal=margins(r, name, alt, mach, law=law))
    try:
        row["relief"] = margins(r, name, alt, mach, relief=True, law=law)
    except ImportError:
        pass
    row["qualities"] = qualities(r, name, alt, mach, law) if row["nominal"]["stable"] else {}
    if nz == 1:
        row["pull"] = pull(name, alt, mach)
    row["bending"] = {}
    for hz in BEND_SWEEP:
        m = margins(r, name, alt, mach, relief="relief" in row, hz=hz, law=law)
        row["bending"][str(hz)] = [
            round(x, 2) for x in (*worst(m), min([m[s]["flex"] for s in OUT if s in m], default=-99.0))
        ]
    row["corners"] = []
    for c in CORNERS:
        q = rigid(name, alt, mach, nz=nz, **c)
        if q is None:
            row["corners"].append(dict(c, trimmed=False))
            continue
        m = margins(q, name, alt, mach, relief="relief" in row, law=law)
        g, p = worst(m)
        row["corners"].append(
            dict(c, trimmed=True, stable=m["stable"], growth=round(m["growth"], 3), gm=round(g, 2), pm=round(p, 1))
        )
    return row


def summary(rows):
    out = {}
    for name in dict.fromkeys(r["aircraft"] for r in rows):
        R = [r for r in rows if r["aircraft"] == name and r["trimmed"]]
        o = out[name] = dict(points=len(R))
        at = lambda r: f"M{r['mach']:g} {r['alt']:g} ft" + (f" {r['nz']:g} g" if r["nz"] != 1 else "")
        for case in ("nominal", "relief"):
            rr = [r for r in R if case in r]
            if not rr:
                continue
            o[case] = dict(unstable=[at(r) for r in rr if not r[case]["stable"]])
            rr = [r for r in rr if r[case]["stable"]]
            for s in OUT:
                if s in rr[0][case]:
                    for k in ("gm_up", "gm_down", "pm"):
                        b = min(rr, key=lambda r: r[case][s][k])
                        o[case][f"{s} {k}"] = [round(b[case][s][k], 2), at(b)]
            o[case]["below 6 dB / 45 deg"] = [
                f"{at(r)}: {worst(r[case])[0]:.1f} dB {worst(r[case])[1]:.0f} deg"
                for r in rr
                if worst(r[case])[0] < NEED[0] - 0.05 or worst(r[case])[1] < NEED[1] - 0.5
            ]
        co = [(c, r) for r in R for c in r["corners"] if c["trimmed"]]
        o["corners"] = dict(
            runs=len(co),
            unstable=[
                f"{at(r)} np {c['np_shift']:+} lift {c['lift_scale']} control {c['control_scale']}"
                for c, r in co
                if not c["stable"]
            ],
        )
        for k in ("gm", "pm"):
            c, r = min(co, key=lambda x: x[0][k])
            o["corners"][k] = [c[k], at(r), {i: c[i] for i in ("np_shift", "lift_scale", "control_scale")}]
        o["corners"]["below 4.5 dB / 30 deg"] = sum(c["gm"] < CORNER[0] or c["pm"] < CORNER[1] for c, _ in co)
        q = [r["qualities"] for r in R if r["nz"] == 1 and r["qualities"]]
        o["qualities at 1 g, lowest and highest"] = {k: [min(x[k] for x in q), max(x[k] for x in q)] for k in q[0]}
        o["bending"] = {hz: [min(r["bending"][hz][i] for r in R) for i in (0, 1, 2)] for hz in R[0]["bending"]}
    return out


def run(names=("baseline", "larger"), points=None, workers=8):
    pts = points or [(h, m, 1.0) for h, m in grid()] + [
        (h, m, n)
        for h, m, n in (
            (10000, 0.6, 3.0),
            (10000, 0.9, 5.0),
            (10000, 0.9, 7.0),
            (20000, 1.2, 5.0),
            (30000, 0.9, 3.0),
            (0, 0.45, 2.0),
        )
    ]
    jobs = [(n, *p) for n in names for p in pts]
    with ProcessPoolExecutor(workers) as ex:
        return list(ex.map(point, jobs, chunksize=2))


def main():
    rows = run()
    s = summary(rows)
    FILE.write_text(
        json.dumps(
            dict(
                need=dict(gain_db=NEED[0], phase_deg=NEED[1]),
                corner_aim=dict(gain_db=CORNER[0], phase_deg=CORNER[1]),
                bending=dict(
                    hz=BEND_HZ, damping=ZETA, body_share=MU, wing_share=K_WING, roll_factor=ANTI, status="assumed"
                ),
                summary=s,
                rows=rows,
            ),
            indent=1,
        )
    )
    print(
        "aircraft  Mach    ft   g | tail dB up/down deg | aileron up/down deg | rudder up/down deg | relief worst | corners worst"
    )
    f = lambda m: f"{m['gm_up']:5.1f}/{m['gm_down']:4.1f} {m['pm']:4.0f}"
    for r in rows:
        if not r["trimmed"]:
            print(f"{r['aircraft']:8} {r['mach']:5} {r['alt']:6} {r['nz']:3.0f} | cannot be trimmed")
            continue
        n, c = r["nominal"], [c for c in r["corners"] if c["trimmed"]]
        rel = "%4.1f %3.0f" % worst(r["relief"]) if "relief" in r else "-"
        body = (
            f"{f(n['tail'])} | {f(n['aileron'])} | {f(n['rudder'])}" if n["stable"] else f"UNSTABLE {n['growth']:.2f}"
        )
        print(
            f"{r['aircraft']:8} {r['mach']:5} {r['alt']:6} {r['nz']:3.0f} | {body} | {rel} | {min(x['gm'] for x in c):4.1f} {min(x['pm'] for x in c):3.0f}"
        )
    print(json.dumps(s, indent=1))


if __name__ == "__main__":
    main()
