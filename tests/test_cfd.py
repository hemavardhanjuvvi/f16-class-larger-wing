"""Stage 4: checks on the saved CFD results (no solver needed), plus the parts of the set-up that have exact answers."""

import json
import numpy as np
import pytest
from cad import dimensions as d
from cfd.analyse import load, slopes
from cfd.run import BASE, engine, shock_loss
from wings.aircraft import PLANFORMS

R = json.loads((d.ROOT / "data/stage4_results.json").read_text())
MESH = load("data/cfd_meshes.json")
C = R["checks"]


def test_every_planned_point_ran_and_settled():
    rows = load()
    assert {(r["aircraft"], r["mach"]) for r in rows} == {
        (n, m) for n in ("baseline", "larger") for m in (0.3, 0.6, 0.9, 1.4, 1.6)
    }
    assert len(rows) == 30
    for r in rows:
        assert (
            r["iterations"] < 1200
            and r["residual_drop"] > 2.5
            and r["wobble"]["CL"] < 1.5e-3
            and r["wobble"]["CD"] < 3e-4
        )


def test_solver_matches_exact_wedge_drag_and_zero_drag_of_a_subsonic_aerofoil():
    k = load("data/cfd_known_cases.json")
    for s in ("JST", "ROE"):
        assert k[s]["wedge"]["cd"] == pytest.approx(k[s]["wedge"]["exact_cd"], rel=0.03)
    assert abs(k["JST"]["naca0012"]["cd"]) < 5e-4


def test_shock_loss_matches_normal_shock_table():
    assert shock_loss(2.0) == pytest.approx(0.7209, abs=1e-4)
    assert shock_loss(0.9) == 1


@pytest.mark.parametrize("mach", [0.3, 0.6, 0.9, 1.4, 1.6])
def test_engine_state_is_physical(mach):
    face, T, p, V = engine(mach)
    assert face > 101325 and 200 < T < 500 and p > 101325 and V / np.sqrt(1.4 * 287.058 * T) == pytest.approx(1.1)


def test_jst_never_gets_the_reconstruction_switch():
    k = dict(restart="NO", mach=1, alpha=0, cfl=1, cflmax=2, iters=1, eps=1, mesh="x")
    assert "MUSCL_FLOW= NO" in BASE.format("JST", **k)
    assert "MUSCL_FLOW= YES" in BASE.format("ROE", **k)


def test_mesh_skin_area_matches_the_cad_and_grows_by_the_wing():
    a = {n: MESH[f"{n}_medium"]["half_area_ft2"]["airframe"] for n in ("baseline", "larger")}
    assert MESH["baseline_coarse"]["half_area_ft2"]["airframe"] == pytest.approx(
        MESH["baseline_fine"]["half_area_ft2"]["airframe"], rel=0.005
    )
    assert 50 < a["larger"] - a["baseline"] < 75  # half of 75 ft2 more wing, two sides, less what the body hides


def test_lift_slope_meets_the_plan_target_of_10_percent():
    for k in ("low_speed_lift_slope", "supersonic_lift_slope"):
        assert C[k][0] == pytest.approx(C[k][1], rel=0.10)


def test_known_gaps_are_still_the_ones_in_the_report():
    assert C["supersonic_neutral_point"][0] - C["supersonic_neutral_point"][1] == pytest.approx(2.2, abs=0.3)
    assert C["low_speed_neutral_point"][0] - C["low_speed_neutral_point"][1] == pytest.approx(8.3, abs=0.3)
    assert C["supersonic_induced"][0] / C["supersonic_induced"][1] == pytest.approx(1.08, abs=0.02)
    assert C["low_speed_induced_5deg"][0] / C["low_speed_induced_5deg"][1] == pytest.approx(1.49, abs=0.03)


def test_wing_change_agrees_with_stage_3():
    for m, r in R["ratios"].items():
        assert r["lift_cfd"] == pytest.approx(r["lift_stage3"], abs=0.015)


def test_slopes_recover_a_made_up_aircraft():
    rows = [
        dict(aircraft="baseline", mach=0.5, alpha=a, CL=0.07 * a, CD=0.01 + 0.15 * (0.07 * a) ** 2, CMy=0)
        for a in (0, 4, 8)
    ]
    s = slopes(rows, "baseline", 0.5)
    assert s["cla_per_deg"] == pytest.approx(0.07)
    assert s["induced_factor"] == pytest.approx(0.15)
    assert s["dq_min"] == pytest.approx(3.0)


def test_larger_wing_cad_is_clean():
    m = json.loads((d.ROOT / "cad/measured_larger_wing.json").read_text())
    assert m["bodies"] == 1 and not m["problems"] and not m["mismatches"]
    assert m["span_in"] == pytest.approx(PLANFORMS["larger"].span * 12, abs=0.1)
