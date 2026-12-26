"""Stage 6, independent checks of the plant, the margins, the nose vane and the closed loop. The long runs are in autopilot/crosscheck.py."""

import numpy as np
import pytest
from autopilot import crosscheck as C

BOTH = ("baseline", "larger")


def test_forces_match_the_nasa_checked_model_at_low_speed():
    assert max(C.check_forces(80)["largest_share"]) < 0.04


@pytest.mark.parametrize("name", BOTH)
def test_reported_g_angles_and_energy_follow_from_the_path(name):
    r = C.check_motion(name, 20000, 0.9)
    assert (
        r["nz_error"] < 0.02
        and r["ny_error"] < 0.01
        and r["alpha_error"] < 0.001
        and r["beta_error"] < 0.001
        and r["rate_error"] < 0.01
        and r["power_error_g"] < 1e-3
    )


@pytest.mark.parametrize("name", BOTH)
def test_signs(name):
    assert all(C.check_signs(name).values()), C.check_signs(name)


@pytest.mark.parametrize("name", BOTH)
def test_linear_model_follows_small_steps(name):
    assert C.check_linear(name, 10000, 0.9)["worst"] < 0.10


@pytest.mark.parametrize("name", BOTH)
def test_static_margin(name):
    r = C.check_margin_static(name)
    assert all(x["own"] == pytest.approx(x["plant"], abs=1e-6) for x in r)
    assert (
        -0.065 < r[0]["own"] < -0.035 and r[-1]["own"] > 0.15
    )  # unstable at low speed as NASA measured, stable above Mach 1


@pytest.mark.parametrize("name", BOTH)
def test_sharp_gust_against_the_hand_formula(name):
    for mach, alt in ((0.8, 1000), (0.6, 10000), (1.4, 40000)):
        r = C.check_gust(name, 30.0, mach, alt)
        assert r["plant_sharp_peak"] == pytest.approx(r["formula_sharp"], rel=0.12)


@pytest.mark.parametrize("name", BOTH)
def test_bending_against_stage_5(name):
    """The plant's tail carries more of the lift (NASA's neutral point), so its wing carries up to about 12% less."""
    r = [x for x in C.check_bending(name) if "Pull" in x["case"] or "Corner" in x["case"]]
    assert len(r) == 6 and all(0.88 < x["ratio"] < 1.0 for x in r)


def test_nose_vane_reads_the_air_at_the_nose():
    r = C.check_vane()
    assert r["none"]["largest_error"] < 0.01 and r["none"]["largest_pitch_rate_part"] > 0.2
    a, b = r["time: sine"], r["distance: one minus cosine"]
    assert (
        all(v["rms_error"] < 0.1 for v in r.values())
        and a["rms_error"] < 0.03 * a["rms_preview"]
        and b["rms_error"] < 0.1 * b["rms_preview"]
    )


def test_law_uses_only_measurable_signals():
    assert C.check_information()["not_measurable"] == []


def test_pole_fit_and_extra_delay():
    t = np.arange(300) / C.RATE
    s, a = C.poles(np.array([np.exp(0.3 * t) * np.cos(7 * t) + 0.5 * np.exp(-2 * t), np.exp(0.3 * t) * np.sin(7 * t)]))
    assert np.abs(s - (0.3 + 7j)).min() < 1e-4
    zero = dict.fromkeys(C.SURF, 0.0)
    h = C.Commands(zero, "tail", delay=0.01)
    for v in (0.0, 1.0):
        h.new(dict(zero, tail=v))
    assert [h.at(k / 320, 1 / 320)["tail"] for k in range(4)] == pytest.approx(
        [0, 0, 0, 0.8]
    )  # 10 ms late: on for the last 2.5 of the 12.5 ms


@pytest.mark.parametrize("name", BOTH)
def test_gain_margin_in_the_time_domain(name):
    """Just inside the tail margin of margins.py the nonlinear loop settles, just outside it oscillates."""
    m = C.linear_margins(name, 10000, 0.9, False, False)["tail"]["gm_up"]
    inside, outside = (
        C.growth(name, 10000, 0.9, False, channel="tail", gain=10 ** ((m + d) / 20)) for d in (-0.6, 0.6)
    )
    assert inside[0] < 0 < outside[0]


def test_random_aircraft_stay_in_control():
    for i in range(6):
        r = C.random_job(C.random_case(i))
        assert r["trimmed"] and "lost" not in r["over"] and "bending" not in r["over"]


def test_vane_monitor_keeps_quiet_in_severe_air_and_hard_moves_and_finds_a_jump():
    for a in (("larger", 1000, 0.8, "9 g pull", 1), ("baseline", 30000, 0.6, "rolling pull", 1)):
        r = C.monitor_job(a)
        assert r["trip"] is None and r["in_control"]
    assert C.check_vane_faults()["jump +5 deg"]["found"]
