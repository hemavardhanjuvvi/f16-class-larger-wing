"""Checks of the sized wing box: a tiny live model, the lug sum by hand, and the saved results."""

import json
import shutil
import numpy as np
import pytest
from structures import ccx, size as S, verify as V
from structures.box import Box, Layout


@pytest.fixture(scope="module")
def tiny():
    box = Box(Layout(bays=6, joints=(2, 3, 4), size=20, per_bay=1, deep=1))
    m = S.model(box, S.material())
    p = np.array([[400.0, 60.0, 100.0], [420.0, 120.0, 101.0], [430.0, 160.0, 95.0], [350.0, 100.0, 99.0]])
    F = np.array([[100.0, 50.0, 9000.0], [-50.0, 20.0, 7000.0], [0.0, 0.0, 4000.0], [30.0, 0.0, 2000.0]])
    f = [box.spread(p, F), box.spread(p, -F * [[1], [2], [0], [1]])]
    folder = V.WORK / "test"
    yield box, m, f, folder, ccx.static(m, f, folder), p, F
    shutil.rmtree(folder, ignore_errors=True)


def test_reactions_balance_the_loads(tiny):
    box, m, f, folder, R, p, F = tiny
    near, held, b = V.reactions(box, m, f, folder)
    assert b["node"] < 1e-3 and b["force"] < 1e-3 and b["moment"] < 1e-3
    J = V.at_joints(box, held, near)
    np.testing.assert_allclose(J.sum((1, 2))[0], -F.sum(0), atol=20)
    assert (np.abs(J[0, :, 0, 1]) > 0).all()
    y, z = box.nodes[held, 1], box.nodes[held, 2]
    bend = (F[:, 2] * (p[:, 1] - y[0])).sum() - (F[:, 1] * (p[:, 2] - z.mean())).sum()
    assert (-near[0, :, 1] * (z - z.mean())).sum() == pytest.approx(
        -bend, rel=2e-3
    )  # bending carried as a couple between the skins
    assert (
        J[0, :, 0, 1].sum() > 0 > J[0, :, 1, 1].sum()
    )  # bent up: the body pushes on the upper skin and pulls on the lower


def test_buckling_agrees_with_calculix_on_a_small_mesh(tiny):
    box, m, f, folder, *_ = tiny
    own, shape, missed = V.critical(m, f[:1], folder / "own", 3)[0]
    lam, other = ccx.buckle(m, f[0], folder / "ccx", 3)
    assert missed == 0 and own[0] == pytest.approx(lam[0], rel=2e-3)
    a, b = shape[0].ravel(), other[0].ravel()
    assert abs(a @ b) / np.linalg.norm(a) / np.linalg.norm(b) > 0.999


def test_section_reads_a_rigid_turn(tiny):
    box = tiny[0]
    u = np.zeros((1, len(box.nodes), 3))
    u[0, :, 2] = 2 - np.tan(np.radians(1.5)) * (box.nodes[:, 0] - 400)
    z, t = V.section(box, u, 4)
    assert t[0] == pytest.approx(1.5)


def test_mesh_sampling_reads_the_same_stress_field(tiny):
    box = tiny[0]
    c = box.nodes[box.corner].mean(1)
    s = np.zeros((1, len(c), 3))
    s[0, :, 1] = 1000 * c[:, 1]
    at = np.array([[0.4, 90.0], [0.6, 150.0]])
    v, y = V.sample(box, dict(s=s), 0, at)
    np.testing.assert_allclose(v["upper skin"], at[:, 1] * 1000, rtol=1e-6)


def test_averaging_and_panels_keep_a_constant_and_the_load(tiny):
    box = tiny[0]
    fine = Box(Layout(bays=6, joints=(2, 3, 4), size=8, per_bay=2, deep=3))
    W = V.averaging(box, fine)
    np.testing.assert_allclose(W.sum(1), 1)
    np.testing.assert_allclose(V.panels(box).sum(1), 1)
    y = lambda b: b.nodes[b.corner].mean(1)[:, 1]
    np.testing.assert_allclose(W @ y(fine), y(box), atol=1e-6)


def test_limit_finds_an_exact_power_law():
    f = lambda a, b: dict(factors=[1.6 + 0.5 * a**-2.5 + 0.1 * b**-2.0])
    out = dict(zip("abcdef", (f(1, 1), f(2, 1), f(1, 2), f(2, 2), f(3, 2), f(2, 3))))
    assert V.limit(out, f(2, 2)["factors"][0])["estimate"] == pytest.approx(1.6, abs=1e-6)


def test_lug_by_hand():
    q = V.titanium(1.0)
    r = V.lug(1e5, q)
    D, t = r["bolt_in"], r["lug_in"]
    assert q["Fsu"] == 79e3 and q["bearing"][1.5][0] == 206e3 and r["ultimate_lb"] == pytest.approx(172500)
    assert r["margins"]["bearing"] == pytest.approx(D * t * q["bearing"][r["edge_over_d"]][0] / 172500 - 1)
    assert min(r["margins"].values()) >= -1e-9 and 172500 / 2 / (np.pi * D * D / 4) < V.BOLT["Fsu"]


def test_restart_keeps_finished_steps(monkeypatch):
    out = V.WORK / "test/v.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.unlink(missing_ok=True)
    z = dict(zones={"a": dict(t=0.1)}, layout={})
    calls = []
    monkeypatch.setattr(V, "OUT", out)
    monkeypatch.setattr(V, "WORK", out.parent)
    n = len(V.STEPS)
    monkeypatch.setattr(V, "sizing", lambda tag: z)
    for s in V.STEPS:
        monkeypatch.setattr(V, s, lambda z, d, s=s: calls.append(s) or {})
    V.run()
    V.run()
    assert calls == list(V.STEPS)
    V.run(redo=("mesh",))
    assert calls[-1] == "mesh" and len(calls) == n + 1
    z["zones"]["a"]["t"] = 0.2
    V.run()
    assert len(calls) == 2 * n + 1
    shutil.rmtree(out.parent, ignore_errors=True)


@pytest.fixture(scope="module")
def saved():
    if not V.OUT.exists():
        pytest.skip("not run yet")
    r = json.loads(V.OUT.read_text(encoding="utf8"))
    if not all(s in r for s in V.STEPS):
        pytest.skip("not finished")
    return r


def test_saved_results_agree_with_each_other(saved):
    c = saved["cases"]
    assert len(c["by_case"]) == 24 and max(c["balance"].values()) < 1e-4
    assert all(v["modes_missed"] == 0 for v in saved["buckling"]["cases"].values())
    assert all(v["ok"] == (v["ratio"] <= 1) for v in c["checks"].values())
    assert (
        saved["buckling"]["ok"] == (saved["buckling"]["lowest"] >= 1.5)
        and saved["finer"]["limit"]["estimate"] < saved["finer"]["limit"]["lowest_computed"]
    )
    assert {"three_pins_each", "three_pins_fit"} <= set(
        saved["joints"]["fittings"]["spar 10 lower"]
    ) and "patch" in saved["mesh"]
    f = [
        saved["frequency"][k]["hz"][0]
        for k in ("ideal structure", "structure", "structure and flaps", "structure, flaps and full wing fuel")
    ]
    assert f == sorted(f, reverse=True)
    assert sum(saved["joints"]["vertical_share"]) == pytest.approx(1)
    assert "FLUTTER IS NOT CHECKED" in saved["twist"]["note"]


def test_saved_field_matches_the_table(saved):
    with np.load(V.FIELD) as a:
        assert (
            a["worst"].max() == pytest.approx(max(v["ratio"] for v in saved["cases"]["checks"].values()), rel=1e-5)
            and len(a["quads"]) == len(a["thickness"]) == len(a["worst"])
            and a["mode"].shape == a["nodes"].shape
        )
