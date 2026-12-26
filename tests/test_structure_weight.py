"""Stage 5: weight build-up, frame allowance, fuel room and mass properties, on made-up sizing results. No solver runs."""

import json
import numpy as np
import pytest
from structures import weight as W

AREA = dict(baseline=(15.0, 20.0), larger=(19.0, 26.0))
MOMENT = dict(baseline=4e5, larger=5.2e5)


def built(b=700.0, l=950.0, bs=480.0, ls=650.0):
    return W.buildup(dict(durability=(b, l), static=(bs, ls)), AREA, MOMENT)


def test_f16_wing_comes_out_at_the_published_weight_by_either_rule():
    for q in built()["rules"].values():
        assert q["one_wing"]["baseline"] == pytest.approx(1038)
        assert q["box"]["baseline"] == pytest.approx(840)


def test_no_change_gives_no_added_weight():
    B = W.buildup(
        dict(durability=(700, 700), static=(480, 480)),
        dict(baseline=AREA["baseline"], larger=AREA["baseline"]),
        dict(baseline=4e5, larger=4e5),
    )
    assert all(abs(v) < 1e-9 for v in B["extra_total"].values())
    assert B["empty"]["central"] == pytest.approx(15586)


def test_added_weight_by_hand():
    B = built()
    flaps = 2 * 198 * (45 / 35 - 1)
    assert B["extra_wing"]["central"] == pytest.approx(2 * 840 / 700 * 250 + flaps)
    assert B["extra_wing"]["low"] == pytest.approx(2 * 170 + flaps)
    assert B["extra_wing"]["high"] == pytest.approx(4 * 250 + flaps)
    for q in (B["extra_wing"], B["extra_frames"], B["extra_total"]):
        assert q["low"] < q["central"] < q["high"]
    assert (
        B["extra_total"]["low"]
        <= B["extra_likely"][0]
        < B["extra_total"]["central"]
        < B["extra_likely"][1]
        <= B["extra_total"]["high"]
    )


def test_ring_against_a_direct_stiffness_solution():
    """Quarter ring of straight beam elements: half the couple at the side; no sideways movement at the crown (left-right symmetry) or at the side (up-down antisymmetry)."""
    n, R, EI, EA = 200, 1.0, 1.0, 1e7
    a = np.linspace(0, np.pi / 2, n + 1)
    X = np.c_[R * np.sin(a), R * np.cos(a)]
    K = np.zeros((3 * n + 3,) * 2)
    for i in range(n):
        dx, dy = X[i + 1] - X[i]
        L = np.hypot(dx, dy)
        c, s = dx / L, dy / L
        b = 12 * EI / L**3
        T = np.kron(np.eye(2), [[c, s, 0], [-s, c, 0], [0, 0, 1]])
        k = np.array(
            [
                [EA / L, 0, 0, -EA / L, 0, 0],
                [0, b, b * L / 2, 0, -b, b * L / 2],
                [0, b * L / 2, b * L * L / 3, 0, -b * L / 2, b * L * L / 6],
                [-EA / L, 0, 0, EA / L, 0, 0],
                [0, -b, -b * L / 2, 0, b, -b * L / 2],
                [0, b * L / 2, b * L * L / 6, 0, -b * L / 2, b * L * L / 3],
            ]
        )
        q = np.arange(3 * i, 3 * i + 6)
        K[np.ix_(q, q)] += T.T @ k @ T
    free = np.setdiff1d(np.arange(3 * n + 3), [0, 2, 3 * n, 3 * n + 1])
    f = np.zeros(3 * n + 3)
    f[-1] = 0.5
    u = np.zeros_like(f)
    u[free] = np.linalg.solve(K[np.ix_(free, free)], f[free])
    react = K @ u
    (_, peak), (_, end) = W.ring()
    assert abs(react[0]) == pytest.approx(end, rel=2e-3)
    assert abs(react[2]) == pytest.approx(2 / np.pi - 0.5, rel=5e-3)
    assert peak == pytest.approx(0.5)


def test_frames_scale_with_moment_stress_and_depth():
    f = W.frames(1e5)
    assert W.frames(2e5) == pytest.approx(2 * f)
    assert W.frames(1e5, stress=60) == pytest.approx(f / 2)
    assert W.frames(1e5, depth=8) < f
    assert W.frames(1e5, taper=1) < f < W.frames(1e5, taper=0)
    assert 28 < W.body_radius() < 34


def test_root_moment_uses_the_worst_case_at_the_joint():
    L = json.loads((W.d.ROOT / "data/stage5_loads.json").read_text())
    m = W.root_moment(L)
    for n in W.BOTH:
        top = max(c["M"] for c in L["cases"][n])
        assert 0.85 * top < m[n] < top
    assert 1.2 < m["larger"] / m["baseline"] < 1.5


def test_fuel_check_by_hand():
    q = W.fuel_check(40000.0, 5000.0, "baseline")
    assert q["needed_gal"] == pytest.approx(575 / 6.5)
    assert q["room_lb"] == pytest.approx(35000 * W.USABLE / 231 * 6.5)
    assert q["fits"]
    assert not W.fuel_check(20000.0, 5000.0, "larger")["fits"]
    assert W.wing_fuel("larger") == pytest.approx(1150 * 1.25**1.5)


def test_inertia_of_added_points_about_the_new_centre():
    """A 3,217.4 lb body plus one pair of points, against a direct sum over everything."""
    m0, w, p = 3217.4, np.array([100.0]), np.array([[12.0, 5.0, 1.0]])
    q = W.add_inertia([0, 0, 0], m0, [(1, w, p)], 10.0, 0.0)
    M = np.array([m0, 100, 100]) / W.G
    X = np.array([[10, 0, 0], [12, 5, 1], [12, -5, 1.0]])
    c = M @ X / M.sum()
    r = (X - c) ** 2
    assert q["cg_aft_ft"] == pytest.approx(c[0] - 10)
    assert [q["ixx"], q["iyy"], q["izz"]] == pytest.approx(
        [M @ (r[:, 1] + r[:, 2]), M @ (r[:, 0] + r[:, 2]), M @ (r[:, 0] + r[:, 1])]
    )


# ---- with the real box geometry; imports the aircraft model once ----
@pytest.fixture(scope="module")
def mock():
    from structures.box import Box, Layout

    def one(name, t):
        b = Box(Layout(name))
        b.t = np.where(b.kind == "skin", t, 0.08)
        b.place()
        return dict(
            zones={n: dict(t=float(v), used=1.0) for n, v in zip(b.names, b.t)},
            weight_lb=b.weight(W.ALLOY["density_lb_in3"]),
        )

    return dict(
        b_dur=one("baseline", 0.30),
        l_dur=one("larger", 0.33),
        b_joint=one("baseline", 0.22),
        l_static=one("larger", 0.24),
    )


def test_whole_chain_without_performance(mock):
    o = W.main(mock, write=False, perform=False)
    B, m = o["weight"], o["mass"]["central"]
    assert o["design_rule"] == "durability"
    assert B["flap_psf"] == pytest.approx([5.4, 5.4], abs=0.1)  # the value in aircraft.yaml
    assert m["added_lb"] == pytest.approx(
        B["extra_total"]["central"] + (W.wing_fuel("larger") - W.wing_fuel("baseline")) / 2
    )
    assert abs(m["cg_aft_ft"]) < 0.3
    assert m["izz"] - 63100 == pytest.approx((m["ixx"] - 9496) + (m["iyy"] - 55814), rel=0.02)
    assert o["mass"]["low"]["ixx"] < m["ixx"] < o["mass"]["high"]["ixx"]  # a flat wing: Izz = Ixx + Iyy
    y = m["wing"]["larger"]["y_ft"]
    assert 5 < y < 10 and y > m["wing"]["baseline"]["y_ft"]
    json.dumps(o)
    W.show(o)


def test_points_carry_all_the_weight(mock):
    b = W.sized_box(mock["l_dur"], "larger")
    w, p = W.points(b, 1000.0, 250.0, 400.0)
    assert w.sum() == pytest.approx(1650) and (w >= 0).all()
    assert p[:, 1].min() >= 41.5 / 12 - 1e-6 and p[:, 1].max() < b.lay.pf.span / 2


def test_only_static_results_still_work(mock):
    o = W.main({k: mock[k] for k in ("b_joint", "l_static")}, write=False, perform=False)
    assert o["design_rule"] == "static"
    with pytest.raises(SystemExit):
        W.main(dict(b_joint=mock["b_joint"]), write=False)
