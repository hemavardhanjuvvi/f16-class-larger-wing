"""Wing box geometry, load transfer, sizing rules and the saved designs. No solver runs."""

import json
import numpy as np
import pytest
from cad import dimensions as d
from structures import size as S
from structures.box import ZWING, Box, Layout, panel_reserve

DATA = d.ROOT / "data"


@pytest.fixture(scope="module", params=["baseline", "larger"])
def box(request):
    return Box(Layout(request.param))


def test_loads_keep_their_force_and_moment(box):
    L = box.lay
    r = np.random.default_rng(1)
    y = r.uniform(box.ye[0], box.ye[-1], 400)
    s = r.uniform(0, 1, 400)
    p = np.column_stack([L.le(y) + s * L.chord(y), y, ZWING + r.uniform(-4, 4, 400)])
    F = r.normal(size=(400, 3)) * [5, 5, 100]
    f = box.spread(p, F)
    np.testing.assert_allclose(f.sum(0), F.sum(0), atol=1e-6)
    lift = F * [0, 0, 1]
    np.testing.assert_allclose(
        np.cross(box.nodes, box.spread(p, lift)).sum(0)[:2], np.cross(p, lift).sum(0)[:2], rtol=1e-6
    )


def test_mesh_is_whole(box):
    assert set(box.quads.ravel()) == set(range(len(box.nodes))) and (box.area > 0.1).all() and (box.depth > 0).all()
    L = box.lay
    assert box.ye[0] == pytest.approx(41.5)
    pads = {n for n in box.names if " J" in n}
    assert len(pads) == 9
    at = box.fixed()[0][0]
    assert np.allclose(box.nodes[at, 1], 41.5)
    s = (box.nodes[at, 0] - L.le(41.5)) / L.chord(41.5)
    assert len(np.unique(np.round((s - L.front) / (L.rear - L.front) * L.bays))) == 4  # four separate fittings


def test_weight_by_hand(box):
    w = box.weight(0.1)
    n = box.kind[box.zone] == "skin"
    assert w["skin"] == pytest.approx((box.area * box.t[box.zone])[n].sum() * 0.1)
    assert box.structure_mass(0.1).sum() == pytest.approx(sum(w.values()))
    assert box.fluid(500).sum() == pytest.approx(500)


def test_panel_rule_against_known_limits():
    E, t, b = 10.6e6, 0.2, 8.0
    k = E * (t / b) ** 2
    assert panel_reserve(E, t, b, 3.62 * k, 0) == pytest.approx(1, rel=1e-4)
    assert panel_reserve(E, t, b, 0, 4.83 * k) == pytest.approx(1, rel=1e-4)
    assert panel_reserve(E, t, b, -1e4, 0) > 1e3
    assert panel_reserve(E, t, b, 1.81 * k, 4.83 * k * np.sqrt(0.5)) == pytest.approx(1, rel=1e-4)


def test_stress_rules_by_hand():
    box = Box(Layout(bays=6, joints=(2, 3, 4), size=20, per_bay=1, deep=1))
    mat = S.material()
    s = np.zeros((1, len(box.quads), 3))
    s[..., 1] = 3e4
    D = S.demands(box, dict(s=s, vm_top=np.abs(s[..., 1]), vm_bottom=np.abs(s[..., 1])), mat)
    skin = box.kind[box.zone] == "skin"
    assert D["yield_"].max() == pytest.approx(30 / 62)
    np.testing.assert_allclose(D["tension"][0, skin], 1.5 * 30 / (0.8 * 72))
    np.testing.assert_allclose(D["durability"][0, skin], 1)
    assert (D["durability"][0, ~skin] == 0).all()
    assert D["buckling"].max() < 1e-3  # in tension


SIZED = json.loads((DATA / "stage5_sizing.json").read_text(encoding="utf8"))


@pytest.mark.parametrize("tag", list(SIZED))
def test_saved_designs_meet_every_rule(tag):
    r = SIZED[tag]
    m = r.get("margin", 1)
    assert max(z["used"] for z in r["zones"].values()) <= 1 / m + 0.004
    for n, z in r["zones"].items():
        assert z["t"] >= (0.080 if "skin" in n else 0.060) - 1e-9 and round(z["t"] / 0.005, 6) == pytest.approx(
            round(z["t"] / 0.005)
        )
    L = Layout(**{k: tuple(v) if isinstance(v, list) else v for k, v in r["layout"].items()})
    b = Box(L, [z["t"] for z in r["zones"].values()])
    assert b.names == list(r["zones"])
    assert b.weight(S.material()["rho"])["skin"] == pytest.approx(r["weight_lb"]["skin"], rel=1e-3)


def test_same_rules_for_both_aircraft():
    a, b = SIZED["b_dur"]["layout"], SIZED["l_dur"]["layout"]
    assert {k for k in a if a[k] != b[k]} == {"aircraft"}
    assert (
        SIZED["b_joint"]["weight_lb"]["skin"] < SIZED["b_dur"]["weight_lb"]["skin"]
        and SIZED["l_static"]["weight_lb"]["skin"] < SIZED["l_dur"]["weight_lb"]["skin"]
    )
