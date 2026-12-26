"""Does each tool give a known answer on this machine?"""

import csv
import math
from pathlib import Path
import numpy as np
import pytest
import yaml

ROOT = Path(__file__).parents[1]
TRIM = yaml.safe_load((ROOT / "data/aircraft.yaml").read_text(encoding="utf8"))["trim_reference"]


def test_scipy_integrator():
    from scipy.integrate import solve_ivp

    s = solve_ivp(lambda t, y: [y[1], -y[0]], (0, 2 * math.pi), [1, 0], rtol=1e-10, atol=1e-12)
    assert s.y[0, -1] == pytest.approx(1, abs=1e-7)


def test_control_margin():
    import control

    gm, pm, *_ = control.margin(control.tf([1], [1, 2, 1, 0]))  # exact gain margin is 2
    assert gm == pytest.approx(2, rel=1e-4)


def test_gmsh_meshes_a_sphere():
    import gmsh

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    try:
        gmsh.model.occ.addSphere(0, 0, 0, 1)
        gmsh.model.occ.synchronize()
        gmsh.option.setNumber("Mesh.MeshSizeMax", 0.15)
        gmsh.model.mesh.generate(3)
        gmsh.plugin.setNumber("MeshVolume", "Dimension", 3)
        gmsh.plugin.run("MeshVolume")
        _, _, data = gmsh.view.getListData(gmsh.view.getTags()[-1])
        assert data[0][-1] == pytest.approx(4 / 3 * math.pi, rel=0.02)
    finally:
        gmsh.finalize()


def test_jsbsim_f16_trims_at_nasa_condition():
    """Smoke test only: JSBSim's F-16 is a different aero model, so expect similar, not equal, trim."""
    import jsbsim

    f = jsbsim.FGFDMExec(None)
    f.set_debug_level(0)
    assert f.load_model("f16")
    f["ic/h-sl-ft"] = TRIM["altitude_ft"]
    f["ic/vt-fps"] = TRIM["true_airspeed_ft_s"]
    f["ic/gamma-deg"] = 0
    f["propulsion/set-running"] = -1
    assert f.run_ic()
    f["simulation/do_simple_trim"] = 1
    a = f["aero/alpha-deg"]
    print("JSBSim trim alpha", a, "weight", f["inertia/weight-lbs"])
    assert 0 < a < 6


def test_nasa_trajectory_starts_at_trim():
    p = next((ROOT / "refs/nesc/case11").rglob("Atmos_11_sim_02.csv"))
    r = next(csv.DictReader(p.open()))
    v = math.hypot(*(float(r[f"feVelocity_ft_s_{k}"]) for k in "XYZ"))
    assert v == pytest.approx(TRIM["true_airspeed_ft_s"], rel=1e-6)
    assert float(r["altitudeMsl_ft"]) == TRIM["altitude_ft"]
    assert float(r["eulerAngle_deg_Pitch"]) == pytest.approx(TRIM["pitch_deg"], abs=0.02)


def test_aerosandbox_wing_lift_slope():
    """Vortex-lattice lift slope of the bare baseline wing against the DATCOM low-speed formula."""
    import aerosandbox as asb

    w = yaml.safe_load((ROOT / "data/aircraft.yaml").read_text(encoding="utf8"))["baseline"]["wing"]
    S, b, t, AR = w["area_ft2"], w["span_ft"], w["taper"], w["aspect_ratio"]
    cr = 2 * S / (b * (1 + t))
    tan_le = math.tan(math.radians(w["le_sweep_deg"]))
    flat = asb.Airfoil("naca0004")
    wing = asb.Wing(
        symmetric=True,
        xsecs=[
            asb.WingXSec([0, 0, 0], chord=cr, airfoil=flat),
            asb.WingXSec([b / 2 * tan_le, b / 2, 0], chord=cr * t, airfoil=flat),
        ],
    )
    plane = asb.Airplane(wings=[wing], s_ref=S, b_ref=b, c_ref=w["mac_ft"])
    cl = [
        asb.VortexLatticeMethod(
            plane, asb.OperatingPoint(velocity=50, alpha=a), spanwise_resolution=16, chordwise_resolution=8
        ).run()["CL"]
        for a in (0.0, 2.0)
    ]
    slope = float(np.squeeze(cl[1] - cl[0])) / math.radians(2)
    tan_half = tan_le - 2 / AR * (1 - t) / (1 + t)
    datcom = 2 * math.pi * AR / (2 + math.sqrt(4 + AR**2 * (1 + tan_half**2)))
    print(f"lift slope per rad: VLM {slope:.3f}, DATCOM {datcom:.3f}")
    assert slope == pytest.approx(datcom, rel=0.05)
