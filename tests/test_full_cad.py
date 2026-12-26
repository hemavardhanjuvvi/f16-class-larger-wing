"""Stage 7: the layout behind the full CAD, and the recorded results of building it. None of these need SolidWorks."""

import json
import pytest
from cad import assemble as B, dimensions as d, full as A, layout as L

A.setup()
read = lambda n: json.loads((d.ROOT / f"data/{n}.json").read_text(encoding="utf8"))
PARTS, ASM = read("stage7_parts"), read("stage7_assembly")


def test_gear_folds_to_its_bay():
    up, _ = B.gear_moves()
    g = L.gear()
    for tag, s in (("right", 1), ("left", -1)):
        R, t = B.matrix(up[f"main_wheel_{tag}"])
        assert R @ (g["main_down"] * [s, 1, 1]) + t == pytest.approx(g["main_stowed"] * [s, 1, 1], abs=1e-6)
    R, t = B.matrix(up["nose_wheel"])
    assert R @ g["nose_down"] + t == pytest.approx(g["nose_stowed"], abs=1e-6)


def test_stowed_wheels_clear_the_belly_and_the_duct():
    for w in L.clearances().values():
        assert w["outside"] == 0 and w["to_belly"] > 0.2 and w["to_duct"] > 0.12  # the duct wall is 0.12


def test_lugs_fit_in_the_wing_and_carry_the_load():
    for j in A.JOINTS:
        assert j["room"] >= 0.1 and all(m >= 0 for f in ("upper", "lower") for m in j[f]["margins"].values())


def test_hinges_mirror_left_to_right():
    H = B.hinges()
    for n in ("flaperon", "leading_edge_flap", "horizontal_tail"):
        assert H[n + "_left"][0] == pytest.approx(H[n + "_right"][0] * [-1, 1, 1]) and H[n + "_left"][
            1
        ] == pytest.approx(H[n + "_right"][1] * [1, -1, -1])


def test_every_part_was_built_without_a_fault():
    assert set(A.PARTS) <= set(PARTS) and not [n for n in A.PARTS if PARTS[n]["problems"]]


def test_no_parts_overlap():
    assert not {k: v["clashes"] for k, v in ASM.items() if v["clashes"]}


def test_surfaces_reach_their_limits():
    assert not [v["wrong_angles"] for v in ASM.values() if v["wrong_angles"]]


def test_drawn_skins_weigh_what_stage_6_sized():
    want = read("stage6_wing")["l_roll"]["weight_lb"]["skin"]
    for s in ("right", "left"):
        assert PARTS[f"wing_upper_skin_{s}"]["weight_lb"] + PARTS[f"wing_lower_skin_{s}"]["weight_lb"] == pytest.approx(
            want, rel=0.01
        )


def test_neutral_file_agrees():
    s = read("stage7_step_check")
    assert s["bodies"] == s["bodies_solidworks"] and abs(s["difference"]) < 0.002


def test_fuel_fits():
    assert (
        sum(PARTS[n]["volume_in3"] for n in PARTS if n.startswith("space_fuel")) / 1728 * 0.85 > 119
    )  # 15% kept for tank walls, pumps and air
