"""Independent comparison with JSBSim's stock F-16. Run: python -m f16sim.jsbsim_check

JSBSim is executed as a separate program. None of its (GPL) tables are copied. Its F-16 is a different build of
partly the same wind-tunnel data, with Mach corrections, trailing-edge flaps and its own control system.
"""

import math
import numpy as np
from .atmosphere import atmosphere
from .dynamics import FlatEarth
from .models import CBAR, S, XREF, Controls, Mass, Tp1538Aero, Tp1538Engine, Vehicle
from .trim import _solve


def jsbsim_trim(alt, V):
    """Trim JSBSim's F-16 in level flight and return what it settled on."""
    import jsbsim

    f = jsbsim.FGFDMExec(None)
    f.set_debug_level(0)
    f.load_model("f16")
    f["ic/h-sl-ft"], f["ic/vt-fps"], f["ic/gamma-deg"] = alt, V, 0
    f["gear/gear-cmd-norm"] = f["gear/gear-pos-norm"] = 0
    f["propulsion/set-running"] = -1
    f.run_ic()
    try:
        f["simulation/do_simple_trim"] = 1
        ok = True
    except Exception:
        ok = False
    a = math.radians(f["aero/alpha-deg"])
    qS = f["aero/qbar-psf"] * S
    X, Z = f["forces/fbx-aero-lbs"], f["forces/fbz-aero-lbs"]
    return dict(
        ok=ok,
        V=f["velocities/vt-fps"],
        alpha=math.degrees(a),
        tail=math.degrees(f["fcs/elevator-pos-rad"]),
        lef=f["fcs/lef-pos-deg"],
        flaperon=f["fcs/flap-pos-deg"],
        gear=f["gear/gear-pos-norm"],
        weight=f["inertia/weight-lbs"],
        xcg=XREF + (f["inertia/cg-x-in"] - f["metrics/aero-rp-x-in"]) / 12 / CBAR,
        thrust=f["forces/fbx-prop-lbs"],
        CL=(-Z * math.cos(a) + X * math.sin(a)) / qS,
        CD=(-X * math.cos(a) - Z * math.sin(a)) / qS,
        Cm=f["moments/m-aero-lbsft"] / (qS * CBAR),
        mach=f["velocities/mach"],
        qdot=f["accelerations/qdot-rad_sec2"],
        wdot=f["accelerations/wdot-ft_sec2"],
        udot=f["accelerations/udot-ft_sec2"],
        rho=f["atmosphere/rho-slugs_ft3"],
    )


def our_trim(alt, V, weight, xcg, lef):
    v = Vehicle(Tp1538Aero(), Tp1538Engine(), Mass(weight=weight, xcg=xcg))
    m = FlatEarth(v)
    st = lambda a: m.state(alt, V, math.radians(a), theta=math.radians(a))
    con = lambda z: Controls(throttle=float(z[2]), tail=float(z[1]), lef=lef)
    z, res = _solve(lambda z: m.derivative(st(z[0]), con(z))[[3, 5, 11]], (5.0, -2.0, 20.0))
    x = st(z[0])
    return dict(
        alpha=z[0], tail=z[1], thrust=v.loads(alt, atmosphere(alt), x[3:6], np.zeros(3), con(z))[2], residual=res
    )


def our_coefficients(alt, V, alpha, tail, lef, xcg):
    cx, cy, cz, cl, cm, cn = Tp1538Aero().coefficients(V, alpha, 0.0, 0, 0, 0, Controls(tail=tail, lef=lef))
    a = math.radians(alpha)
    return dict(
        CL=-cz * math.cos(a) + cx * math.sin(a), CD=-cx * math.cos(a) - cz * math.sin(a), Cm=cm + cz * (XREF - xcg)
    )


def sweep(alt=10000.0, speeds=(300, 350, 400, 450, 502, 550, 600, 650)):
    rows = []
    for V in speeds:
        j = jsbsim_trim(alt, float(V))
        rows.append(
            (
                V,
                j,
                our_trim(alt, V, j["weight"], j["xcg"], j["lef"]),
                our_coefficients(alt, V, j["alpha"], j["tail"], j["lef"], j["xcg"]),
            )
        )
    return rows


if __name__ == "__main__":
    for V, j, o, c in sweep():
        print(
            f"V {V} M {j['mach']:.2f} ok {j['ok']} W {j['weight']:.0f} xcg {j['xcg']:.3f} lef {j['lef']:.1f} flaperon {j['flaperon']:.1f} gear {j['gear']:.0f} res {j['udot']:.1e} {j['wdot']:.1e} {j['qdot']:.1e}"
        )
        print(
            f"   trim  alpha {j['alpha']:.2f} / {o['alpha']:.2f}   tail {j['tail']:.2f} / {o['tail']:.2f}   thrust {j['thrust']:.0f} / {o['thrust']:.0f}   residual {o['residual']:.0e}"
        )
        print(
            f"   same condition  CL {j['CL']:.3f} / {c['CL']:.3f}   CD {j['CD']:.4f} / {c['CD']:.4f}   Cm {j['Cm']:.4f} / {c['Cm']:.4f}"
        )
