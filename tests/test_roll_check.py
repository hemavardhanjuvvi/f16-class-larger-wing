"""Roll-rate load cases: against the stage 5 loads without roll, the plant's damping, simple theory, and the saved results."""

import json
import numpy as np
import pytest
from structures import loads as L, roll_check as R

W, FUEL = L.weights("larger")[0][1:]


def case(**k):
    return R.ready(R.RollCase("t", "larger", 7.2, 0.9, 1000.0, 1157.0, W, FUEL, 0.0, 0.0, **k))


def total(c):
    return R.root_loads(c.aircraft, *R.facets(c))


def test_no_roll_is_stage5():
    """Same trim and same root loads as structures.loads, flaperon included."""
    old = next(c for c in L.cases("larger") if c.name == "Roll, flaperon up M0.9, full fuel")
    c = R.ready(
        R.RollCase(
            "t",
            "larger",
            old.nz,
            0.9,
            0.0,
            old.q_psf,
            old.weight_lb,
            old.wing_fuel_lb,
            0.0,
            0.0,
            flaperon_deg=old.flaperon_deg,
        )
    )
    assert c.alpha_deg == pytest.approx(old.alpha_deg, abs=1e-5) and c.tail_lb == pytest.approx(old.tail_lb, abs=1)
    np.testing.assert_allclose(total(c), [v[0] for v in L.shear_moment_torsion(old, R.BL)], rtol=1e-6)


@pytest.mark.parametrize("spread", ("local", "plant"))
def test_roll_rate_gives_the_plants_damping(spread):
    down, up, still = case(p_dps=200.0, spread=spread), case(p_dps=-200.0, spread=spread), case()
    assert 0.5 < down.damping < 1.1 and down.damping == pytest.approx(
        up.damping, rel=0.02
    )  # below 1: strip theory leaves out the rest of the wing
    _, X, n, _, tail = L.skin("larger")
    on = ~tail
    roll = sum(
        s * (c.damping * R.strip_cp(c, c.p_dps)[on] * n[on, 2] * X[on, 1]).sum() for s, c in ((1, down), (-1, up))
    )
    assert roll == pytest.approx(R.plant_damping(down), rel=0.02)
    from autopilot.plant import Aircraft

    a, b, c = total(down), total(up), total(still)
    M = Aircraft("larger").at_mach(0.9)
    ro = R.plant_damping(down) * 1157
    assert a[1] > c[1] > b[1] and a[2] > c[2] > b[2]  # going down: more lift, ahead of the 40% line, so nose up
    assert (a[1] - b[1]) / 2 == pytest.approx(ro * M[25], rel=0.1)
    part = (a[2] - c[2]) / (ro * M[26])
    assert (
        part == pytest.approx(1, rel=0.15) if spread == "plant" else 0.1 < part < 0.8
    )  # the plant's twist from roll is the upper of the two


def test_flaperons_both_up_keep_the_trim():
    c = case(flaperon_deg=-11.0, flap_both_deg=-11.0)
    N, M = R.flap_sums(c)
    b = L.body("larger", 0.9, c.alpha_deg)
    t = c.tail_lb / c.q_psf - b[2]
    assert N < 0 and c.alpha_deg > case().alpha_deg
    assert b[0] + N + t == pytest.approx(c.nz * W / c.q_psf, rel=1e-6)
    assert b[1] + M == pytest.approx(t * L.tail_arm("larger", 0.9), abs=1e-3)
    assert total(c)[1] < total(case())[1]


def test_gust_case_has_the_bending_it_was_given():
    from autopilot.plant import Aircraft

    a = Aircraft("larger", fuel=1.0)
    c = R.match_bending(case(flaperon_deg=-5.0), 4e5)
    assert total(c)[1] == pytest.approx(4e5 + 7.2 * a.wing_weight * a.wing_arm, rel=1e-5)


def test_inertia_by_hand():
    f = R.inertia(np.array([386.09]), np.array([100.0]), np.array([0.0]), np.degrees(2.0), np.degrees(3.0))
    np.testing.assert_allclose(
        f[0], [0, 400, 300]
    )  # one unit of mass: outward p^2 y; up when the wing accelerates downward


def test_worst_moments_are_read_from_the_right_wing():
    t = np.linspace(0, 4, 5)
    z = np.zeros(5)
    r = dict(
        t=t,
        p=np.array([0, 0, 0, 90.0, 0]),
        pdot=z,
        flap=z - 1,
        aileron=np.array([0, 0, 0, -9.0, 0]),
        bend_r=np.array([9e9, 0, 1, 2, 1]),
        bend_l=z,
        twist_r=np.array([0, 0, 1, 5.0, 1]),
        twist_l=np.array([0, 0, 0, -7.0, 1]),
    )
    m = R.moments(r)
    assert m == {"largest nose-up twist": ("r", 3), "largest nose-down twist": ("l", 3), "largest bending": ("r", 3)}
    assert [v[3] for v in R.wing_of(r, "l")[:3]] == [-90.0, 0.0, 8.0] and R.wing_of(r, "r")[2][3] == -10.0


@pytest.mark.parametrize("name", R.DESIGNS)
def test_saved_results(name):
    if not R.OUT.exists() or name not in (s := json.loads(R.OUT.read_text(encoding="utf8"))):
        pytest.skip("not run yet")
    o = s[name]
    assert o["twist_check"]["largest_gap_plant_to_stage5_ft_lb"] < 1000 and o["solver"]["energy_gap"] < 1e-4
    asked = [v for v in o["cases"].values() if v["group"] != "flown roll reversal"]
    assert any(v["group"] == "flown turn with gust" for v in asked)
    for k, v in o["new"].items():
        assert v["use"] == pytest.approx(max(c["use"][k] for c in asked))
    assert o["passes"] == all(v["use"] <= 1 for v in o["new"].values())
    assert sum(o["twist_check"]["parts"].values()) == pytest.approx(o["twist_check"]["twist_ft_lb"])
