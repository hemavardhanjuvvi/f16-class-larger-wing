"""The wing sized again for stage 6 loads: the saved result is complete and passes."""

import json
import pytest
from cad import dimensions as d

F = d.ROOT / "data/stage6_wing.json"
pytestmark = pytest.mark.skipif(not F.exists(), reason="run python -m structures.resize first")


def data():
    return json.loads(F.read_text(encoding="utf8"))


def test_larger_wing_passes_with_room_for_its_own_weight():
    r = data()["check"]
    ratio = r["weight"]["loads_weight_ratio"]
    assert r["larger"]["cases"] >= 60 and any("240 deg/s" in n for n in r["larger"]["by_case"])
    assert max(v["use"] for v in r["larger"]["highest"].values()) * ratio <= 1


def test_whole_wing_buckling_on_the_finer_meshes():
    w = data()["check"]["whole_wing_buckling"]
    assert all(v["factor"] >= w["needed"] and not v["modes_missed"] for k, v in w.items() if "a bay" in k)


def test_stage5_web_fixes_are_kept():
    z = data()["l_roll"]["zones"]
    fix = json.loads((d.ROOT / "data/stage5_local_fix.json").read_text(encoding="utf8"))["thickness_in"]
    assert all(z[k]["t"] >= t - 1e-9 for k, t in fix.items())
