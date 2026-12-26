"""Build data/stage6_aero.npz, the only aerodynamic data plant.py reads. Run: python -m autopilot.build_aero (about 1 minute).

MEASURED  Low speed: all TP-1538 tables, alpha -20 to 45 deg.
COMPUTED  Mach trends, as CHANGES from Mach 0.3 in the stage 4 CFD (Mach 0.3, 0.6, 0.9, 1.4, 1.6): lift slope, zero-lift lift and moment, neutral
          point, drag due to lift; wing-root loads against normal force from the stage 4 pressures. Zero-lift drag: stages 3 and 4.
          Neutral point: CFD is 8.3% chord too far aft at low speed and 2.2% at Mach 1.6. The low-speed error is taken off up to Mach 0.9 and the
          Mach 1.6 error from Mach 1.2 up, so the curve meets NASA at both ends. Larger wing: F-16 value plus the mean of the CFD and stage 3 shifts.
          Below Mach 0.3 nothing changes with Mach. Between 0.9 and 1.2 (no data) every quantity follows one smooth step to its Mach 1.4 value: ASSUMED.
ASSUMED   Tail and fin lift slope: Helmbold with Prandtl-Glauert below Mach 1; thin finite wing, times 0.9 for the wake, above. Rudder and flaperon
          lose their carry-over ahead of the hinge above Mach 1 (the rule in structures/loads.py). Pitch damping follows the tail, yaw damping the fin,
          roll damping and cross terms the lift slope. Larger wing: tail and fin forces unchanged in lb, roll terms scaled with the wing.
"""

import json
import numpy as np
from cad import dimensions as d
from cfd import analyse as an
from f16sim.models import ROOT
from structures import loads as L
from wings import aircraft as ac

MACH = np.round(np.arange(0.2, 1.6001, 0.05), 2)
NODES = (0.3, 0.6, 0.9, 1.4, 1.6)
Y0 = 41.5 / 12
S0, C0, B0 = 300.0, 11.32, 30.0
SV, AR_FIN, LV, ZV, RUD_HINGE = (
    0.243 * 225,
    2.0,
    14.0,
    6.0,
    0.70,
)  # fin area is data; effective aspect ratio, arm, height and rudder hinge are assumed
AR_TAIL = 2.1  # both exposed halves together
LS_COLS = "dCz0 dCz1 dCz2 dCz3 dCz4 dCx0 dCx1 dCx2 dCx3 dCx4 dCm0 dCm1 dCm2 dCm3 dCm4 dCl0 dCl1 dCl2 dCn0 dCn1 dCn2 Cz Cx Cm Cl Cn Cy aCl aCn aCy rCl rCn rCy Czq Cxq Cmq Clp Clr Cnp Cnr Cyp Cyr Cnda".split()


def step(m):
    t = np.clip((np.asarray(m, float) - 0.9) / 0.3, 0, 1)
    return t * t * (3 - 2 * t)


def spread(v):
    """Values at the five CFD Mach numbers -> values on MACH (first axis)."""
    v = np.asarray(v, float)
    lin = lambda m, i, j: (v[i].T + (v[j] - v[i]).T * np.clip((m - NODES[i]) / (NODES[j] - NODES[i]), 0, 1)).T
    out = []
    for m in MACH:
        out.append(
            lin(m, 0, 1)
            if m <= 0.6
            else lin(m, 1, 2)
            if m <= 0.9
            else v[2] + (v[3] - v[2]) * step(m)
            if m <= 1.4
            else lin(m, 3, 4)
        )
    return np.array(out)


def slope3d(ar, m, wake=0.9):
    """Lift slope over its low-speed value; the gap between Mach 0.9 and 1.2 is bridged by the same smooth step."""
    sub = lambda q: 2 * np.pi * ar / (2 + np.sqrt(4 + ar * ar * (1 - q * q)))
    sup = lambda q: wake * 4 / np.sqrt(q * q - 1) * (1 - 1 / (2 * ar * np.sqrt(q * q - 1)))
    m = float(m)
    hi = sup(max(m, 1.4))
    return float((sub(min(m, 0.9)) * (1 - step(m)) + hi * step(m)) / sub(0.1))


def low_speed(name, rL, flap_share):
    """(alpha, beta, 2, column): value with the leading edge up, then the increment per unit L = 1 - lef/25. Own reference area, chord and span."""
    t = np.load(ROOT / "data/tp1538_aero.npz")
    a = t["alpha2"]
    b = t["beta1"]
    n = len(a)
    out = np.zeros((n, len(b), 2, len(LS_COLS)))
    c = {k: i for i, k in enumerate(LS_COLS)}
    pf = L.PF[name]
    s = S0 / pf.sref
    sc = s * C0 / pf.cref
    sb = s * B0 / pf.span
    big = name == "larger"
    one = np.ones(len(b))
    g = lambda k: t[k][:n]
    row = lambda k: np.outer(t[k][:n], one)

    def put(k, v, lef=None):
        out[:, :, 0, c[k]] = v
        out[:, :, 1, c[k]] = 0 if lef is None else lef

    for i in range(5):
        put(f"dCz{i}", (g("Cz")[..., i] - g("Cz")[..., 2]) * s)
        put(f"dCx{i}", (g("Cx")[..., i] - g("Cx")[..., 2]) * s)
        put(f"dCm{i}", (g("Cm")[..., i] * t["eta_el"][i] - g("Cm")[..., 2]) * sc)
    for i in range(3):
        put(f"dCl{i}", (g("Cl")[..., i] - g("Cl")[..., 1]) * sb)
        put(f"dCn{i}", (g("Cn")[..., i] - g("Cn")[..., 1]) * sb)
    put("Cz", g("Cz")[..., 2], t["Cz_lef"] - g("Cz")[..., 2])
    put("Cx", g("Cx")[..., 2], t["Cx_lef"] - g("Cx")[..., 2])
    k = C0 / pf.cref if big else 1
    put("Cm", (g("Cm")[..., 2] + row("deltaCm")) * k, (t["Cm_lef"] - g("Cm")[..., 2]) * k)
    put("Cl", (g("Cl")[..., 1] + row("deltaClbeta") * b) * rL, (t["Cl_lef"] - g("Cl")[..., 1]) * rL)
    put("Cn", (g("Cn")[..., 1] + row("deltaCnbeta") * b) * sb, (t["Cn_lef"] - g("Cn")[..., 1]) * sb)
    put("Cy", g("Cy") * s, (t["Cy_lef"] - g("Cy")) * s)
    for q, f, z in (("Cl", flap_share, g("Cl")[..., 1]), ("Cn", flap_share, g("Cn")[..., 1]), ("Cy", s, g("Cy"))):
        ail = g(q + "_a20") - z
        put("a" + q, ail / 20 * f, (t[q + "_a20_lef"] - t[q + "_lef"] - ail) / 20 * f)
    for q, f, z in (("Cl", sb, g("Cl")[..., 1]), ("Cn", sb, g("Cn")[..., 1]), ("Cy", s, g("Cy"))):
        put("r" + q, (g(q + "_r30") - z) / 30 * f)
    F = dict(Czq=sc, Cxq=sc, Cmq=sc * C0 / pf.cref, Clp=rL, Clr=rL, Cnp=rL, Cyp=rL, Cnr=sb * B0 / pf.span, Cyr=sb)
    for q, f in F.items():
        put(q, row(q) * f, row(f"delta{q}_lef") * f)
    put("Cnda", np.outer(np.array([0, 0, 0, 0, 0.0001, 0.00008, 0.00016, 0.0001, 0, 0, 0, 0, 0, 0]), one))
    return a, b, out  # TP-1538 Table III aileron yaw term; taken as per degree of aileron


def root_loads(name, X, F):
    """Shear, bending and twist about the 40% chord line at buttline 41.5 in, as structures.loads.shear_moment_torsion."""
    x40 = L.ordinates(name)["axis"]
    on = X[:, 1] > Y0
    X, F = X[on], F[on]
    e = np.array([x40(1.0) - x40(0.0), 1.0, 0])
    e /= np.linalg.norm(e)
    R = F.sum(0)
    m = np.cross(X, F).sum(0) - np.cross([x40(Y0), Y0, L.ZWING], R)
    return R[2], m[0], m @ e


def wing_tables(name):
    """Per unit q at each CFD Mach: normal force coefficient (tail 0) at 0, 4, 8 deg; root shear, bending, twist there (ft2, ft3); roll and flaperon ratios."""
    _, X, n, wing, tail = L.skin(name)
    S = L.PF[name].sref
    o = L.ordinates(name)
    cn, B, T, V, roll, flap = [], [], [], [], [], []
    x, y, _ = X.T
    for m in NODES:
        r = [root_loads(name, X[wing], L.cp(name, m, a)[wing, None] * n[wing]) for a in (0, 4, 8)]
        V.append([q[0] for q in r])
        B.append([q[1] for q in r])
        T.append([q[2] for q in r])
        cn.append([L.body(name, m, a)[0] / S for a in (0, 4, 8)])
        dF = (L._cp(name, m, L.ANGLES[m][1]) - L._cp(name, m, 0))[:, None] * n * y[:, None]
        q = root_loads(name, X[wing], dF[wing])
        tot = 2 * (dF[~tail, 2] * y[~tail]).sum()
        roll.append([q[1] / tot, q[2] / tot])
        on = wing & (y > o["flap_y"][0]) & (y < o["flap_y"][1])
        f = np.zeros(len(X))
        f[on] = L.flap_shape((x[on] - o["le"](y[on])) / (o["te"](y[on]) - o["le"](y[on])), m) * np.sign(n[on, 2])
        fF = f[:, None] * n * [0, 0, 1]
        q = root_loads(name, X[wing], fF[wing])
        tot = 2 * (fF[:, 2] * y).sum()
        flap.append([q[1] / tot, q[2] / tot, tot / 2 / fF[:, 2].sum(), (fF[:, 2] * x).sum() / fF[:, 2].sum() - L.XCG])
    return [np.array(q) for q in (cn, B, T, V, roll, flap)]


def main():
    rows = an.load()
    sl = {n: {m: an.slopes(rows, n, m) for m in NODES} for n in an.AREA}
    perf = dict(baseline=ac.fleet()["baseline"], larger=an.with_cfd(sl)[0])
    W = json.loads((d.ROOT / "data/stage5_weight.json").read_text(encoding="utf8"))["mass"]
    chk = json.loads((d.ROOT / "data/stage4_results.json").read_text(encoding="utf8"))["checks"]
    err = [chk[k][0] - chk[k][1] for k in ("low_speed_neutral_point", "supersonic_neutral_point")]
    b = sl["baseline"]
    out = {"mach": MACH, "ls_cols": np.array(LS_COLS)}
    np_ft = {"baseline": np.array([(b[m]["neutral_point_pct"] - err[m > 1] - 35) / 100 * C0 for m in NODES])}
    move = lambda m: (
        0.5
        * (
            (sl["larger"][m]["neutral_point_pct"] - 35) / 100 * L.PF["larger"].cref
            - (b[m]["neutral_point_pct"] - 35) / 100 * C0
        )
        + 0.5 * float(ac.theory("larger", m)[1] - ac.theory("baseline", m)[1])
    )
    np_ft["larger"] = np_ft["baseline"] + [move(m) for m in NODES]
    k_low = chk["low_speed_induced_10deg"][1]
    k_err = chk["supersonic_induced"][1] / chk["supersonic_induced"][0]
    h = np.arccos(1 - 2 * L.HINGE)
    drop = (1 - L.HINGE) / (1 - (h - np.sin(h)) / np.pi)
    hr = np.arccos(1 - 2 * RUD_HINGE)
    drop_r = (1 - RUD_HINGE) / (1 - (hr - np.sin(hr)) / np.pi)
    w = step(MACH)
    share = lambda n: (lambda o, y: np.trapezoid((o["te"](y) - o["le"](y)) * y, y) / L.PF[n].sref / L.PF[n].span)(
        L.ordinates(n), np.linspace(*L.ordinates(n)["flap_y"], 100)
    )
    cncfd = np.array(
        [(L.body("baseline", m, L.ANGLES[m][1])[0] - L.body("baseline", m, 0)[0]) / L.ANGLES[m][1] for m in NODES]
    )
    for name in ("baseline", "larger"):
        s, pf = sl[name], L.PF[name]
        rL = s[0.3]["cla_per_deg"] / b[0.3]["cla_per_deg"]
        a, be, T = low_speed(name, rL, share(name) / share("baseline"))
        i0, i5, j = 4, 5, 9
        full = T[:, j, 0] + T[:, j, 1]
        z, m_ = full[:, 21], full[:, 23]
        cx = full[:, 22]
        cl = lambda i: -z[i] * np.cos(np.radians(a[i])) + cx[i] * np.sin(np.radians(a[i]))
        target = spread(np_ft[name]) / pf.cref  # neutral point aft of the 35% point, own chords
        dx = (-target * (cl(i5) - cl(i0)) - (m_[i5] - m_[i0])) / (z[i5] - z[i0])
        cn, B, Tw, V, roll, flap = wing_tables(name)
        M = {}
        M["kL"] = spread([s[q]["cla_per_deg"] / s[0.3]["cla_per_deg"] for q in NODES])
        M["rL"] = np.full(len(MACH), rL)
        M["dx"] = dx
        M["Cz0"] = -spread([s[q]["cl"][0] - s[0.3]["cl"][0] for q in NODES])
        M["Cm0"] = spread([s[q]["cm"][0] - s[0.3]["cm"][0] for q in NODES])
        e = (chk["low_speed_induced_10deg"][1] / chk["low_speed_induced_10deg"][0], k_err)
        M["kD"] = spread([s[q]["induced_factor"] * e[q > 1] / k_low for q in NODES])
        dq = lambda q: float(perf[name].dq0(q, 30000)) / pf.sref
        M["CD0"] = np.array([(dq(0.8) * (1 - v) + dq(max(q, 1.2)) * v) for q, v in zip(MACH, w)])
        kt = np.array([slope3d(AR_TAIL, q) for q in MACH])
        arm = L.tail_arm(name, 0.3)
        M["kt"] = kt
        M["ktm"] = kt * (1 + (L.tail_arm(name, 1.4) / arm - 1) * w)
        M["kf"] = np.array([slope3d(AR_FIN, q) for q in MACH])
        M["kr"] = M["kf"] * (1 + (drop_r - 1) * w)
        M["ka"] = spread(cncfd / cncfd[0]) * (1 + (drop - 1) * w)
        M["eps"] = 0.45 - 0.25 * w
        for k, v in (("cn", cn), ("B", B), ("T", Tw), ("V", V)):
            for i in range(3):
                M[f"{k}{i}"] = spread(v[:, i])
        for i, k in enumerate(("rollB", "rollT")):
            M[k] = spread(roll[:, i])
        for i, k in enumerate(("flapB", "flapT", "flapY", "flapX")):
            M[k] = spread(flap[:, i])
        out[f"{name}_ls"] = T
        out[f"{name}_mach"] = np.array(list(M.values())).T
        out["mach_cols"] = np.array(list(M))
        out["alpha"], out["beta"] = a, be
        a_fin = 2 * np.pi * AR_FIN / (2 + np.sqrt(4 + AR_FIN**2)) / 57.2958 * SV
        q = W["central"]
        w1 = q["wing"][name]
        g = dict(
            S=pf.sref,
            b=pf.span,
            c=pf.cref,
            tail_arm=arm,
            cyb_fin=-a_fin / pf.sref,
            cnb_fin=a_fin * LV / pf.sref / pf.span,
            clb_fin=-a_fin * ZV / pf.sref / pf.span,
            cz_zero=z[i0],
            cm_zero=m_[i0],
            cd_zero=float(ac.TUNNEL_CD0["baseline"]),
            internal_fuel=float(perf[name].fuel),
            wing_y=w1["y_ft"],
            wing_k=w1["radius_of_gyration_y_ft"],
            wing_half=w1["one_wing_lb"],
            wing_fuel=L.weights(name)[0][2],
        )
        g |= (
            dict(W=20500.0, ixx=9496.0, iyy=55814.0, izz=63100.0, ixz=982.0, cg=0.35)
            if name == "baseline"
            else dict(
                W=q["weight_lb"],
                ixx=q["ixx"],
                iyy=q["iyy"],
                izz=q["izz"],
                ixz=q["ixz"],
                cg=0.35 + q["cg_aft_pct_chord"] / 100,
            )
        )
        out[f"{name}_geo"] = np.array(list(g.values()), float)
        out["geo_cols"] = np.array(list(g))
    np.savez_compressed(ROOT / "data/stage6_aero.npz", **out)
    return out


if __name__ == "__main__":
    o = main()
    np.set_printoptions(linewidth=200, precision=3, suppress=True)
    c = list(o["mach_cols"])
    for n in ("baseline", "larger"):
        print(n)
        print(" " * 6, *(f"{k:>7s}" for k in c))
        [print(f"{m:5.2f} ", *(f"{v:7.3f}" for v in r)) for m, r in zip(MACH[::2], o[f"{n}_mach"][::2])]
