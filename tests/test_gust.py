import math
import numpy as np
import pytest
import yaml
from autopilot import gust as G

FLY = lambda V, alt=10000.0, course=0.0: (
    lambda t: dict(
        V=V,
        alt=alt,
        north=V * t * math.cos(math.radians(course)),
        east=V * t * math.sin(math.radians(course)),
        course=course,
    )
)


def record(g, V, n, dt=1 / 160, alt=10000.0, course=0.0):
    o = FLY(V, alt, course)
    return np.array([g(i * dt, o(i * dt)) for i in range(n)])


def test_every_entry_has_a_status_and_source():
    d = yaml.safe_load((G.Path(G.__file__).parents[1] / "data/autopilot.yaml").read_text(encoding="utf-8"))
    seen = []

    def walk(x, at):
        if "value" in x:
            seen.append(at)
            assert x["status"] in ("verified", "secondary", "assumed") and x["source"] and "page" in x, at
        else:
            for k, v in x.items():
                assert isinstance(v, dict), (at, k)
                walk(v, f"{at}.{k}")

    walk(d, "")
    assert len(seen) > 60
    a = d["actuators"]
    assert [a[s]["rate"]["value"] for s in ("tail", "aileron", "rudder", "lef")] == [60, 80, 120, 25] and a["tail"][
        "tau"
    ]["value"] == pytest.approx(1 / 20.2, rel=0.001)


@pytest.mark.parametrize("course", [0.0, 130.0])
def test_one_minus_cosine_shape_peak_and_length(course):
    V, H, U = 800.0, 100.0, 40.0
    w = record(G.one_minus_cosine(H, U), V, 400, 1 / 160, course=course)[:, 2]
    s = V * (np.arange(400) / 160 - 1.0)
    want = np.where((s >= 0) & (s < 2 * H), U / 2 * (1 - np.cos(np.pi * s / H)), 0)
    assert np.allclose(w, want, atol=1e-9)
    assert (
        w.max() == pytest.approx(U)
        and s[w.argmax()] == pytest.approx(H)
        and np.ptp(s[w > 0]) == pytest.approx(2 * H, abs=2.1 * V / 160)
    )


def test_gust_follows_distance_not_time_and_resets():
    g = G.one_minus_cosine(200.0, 30.0, "down", start=0.5)
    a = record(g, 400.0, 400)
    assert np.allclose(a, record(g, 400.0, 400))
    assert a[:, 2].min() == pytest.approx(-30, abs=0.01) and not a[:, :2].any()
    b = record(g, 800.0, 400)
    assert (b[:, 2] < 0).sum() == pytest.approx((a[:, 2] < 0).sum() / 2, abs=2)
    nopos = np.array([g(i / 160, dict(V=400.0))[2] for i in range(400)])
    assert np.allclose(nopos, a[:, 2])


def test_design_gust_values():
    assert G.design_gust(350, 0) == pytest.approx(56.0) and G.design_gust(30, 0) == pytest.approx(
        56 * (30 / 350) ** (1 / 6)
    )
    assert G.design_gust(350, 15000) == pytest.approx(
        44 / math.sqrt(0.6292), rel=0.002
    )  # equivalent to true airspeed, standard atmosphere


def test_step_and_sine():
    s = G.step(10, "east", 1.0)
    assert s(0.99) == (0, 0, 0) and s(1.0) == (0, 10, 0)
    assert G.sine(5, 2.0)(1 / 8)[2] == pytest.approx(5)
    t = np.arange(0, 21, 1 / 400)
    y = np.array([G.sine_sweep(3, 0.5, 10, 20, start=0)(x)[2] for x in t])
    up = t[1:][(y[:-1] <= 0) & (y[1:] > 0)]
    assert (
        abs(y).max() == pytest.approx(3, rel=0.01)
        and 1 / (up[1] - up[0]) == pytest.approx(0.6, abs=0.1)
        and 1 / (up[-1] - up[-2]) == pytest.approx(10, rel=0.05)
    )


def test_turbulence_repeats_and_is_shared_between_aircraft():
    a, b = (record(G.dryden(7, "moderate"), 800.0, 3000) for _ in range(2))
    assert np.array_equal(a, b) and not np.allclose(a, record(G.dryden(8, "moderate"), 800.0, 3000))
    g = G.Dryden(7)
    record(g, 500.0, 999)
    assert np.array_equal(a, record(g, 800.0, 3000))  # one object used for two runs
    c = record(G.Dryden(7), 820.0, 3000)
    assert np.corrcoef(a[:, 2], c[:, 2])[0, 1] > 0.99  # slightly faster aircraft, same gusts
    half = np.array([G_(i / 80, FLY(800.0)(i / 80)) for G_ in [G.Dryden(7)] for i in range(1500)])
    assert np.allclose(half, a[::2])  # step size of the caller does not matter


def test_turbulence_rms_and_spectrum_match_dryden():
    V, L, S, dt, n = 800.0, 1750.0, 5.0, 1 / 40, 2**16
    x = np.concatenate([record(G.Dryden(s, sigma=S, dt=dt), V, n, dt) for s in range(1, 9)])
    assert x.std(0) == pytest.approx([S] * 3, rel=0.03)  # 8 x 27 min: with 3 seeds one band was 13% off by chance
    seg = 2048
    win = np.hanning(seg)
    f = np.fft.rfftfreq(seg, dt)
    sig = x[: len(x) // seg * seg].reshape(-1, seg, 3)
    P = 2 * dt * (abs(np.fft.rfft(sig * win[None, :, None], axis=1)) ** 2).mean(0) / (win**2).sum()
    for lo, hi in ((0.1, 0.2), (0.2, 0.5), (0.5, 1), (1, 2), (2, 4)):
        k = (f >= lo) & (f < hi)
        for i, ax in enumerate("uvw"):
            assert P[k, i].mean() == pytest.approx(G.spectrum(f[k], S, L, V, ax).mean(), rel=0.12), (ax, lo)
    q = np.linspace(0, 400, 400001)
    assert [float(np.trapezoid(G.spectrum(q, S, L, V, a), q)) for a in "uw"] == pytest.approx([S * S] * 2, rel=0.01)


def test_scales_and_intensity():
    assert (
        G.scales(1000) == pytest.approx((1000, 1000))
        and G.scales(5000) == (1750, 1750)
        and G.scales(200)[1] == 200
        and G.scales(200)[0] > 200
    )
    su, sw = G.intensity("moderate", 200)
    assert sw == pytest.approx(3 * G.KT) and su > sw
    assert G.intensity("moderate", 7500) == pytest.approx((10.1, 10.1))
    for h in (1000, 2000):
        assert G.intensity("light", h - 0.01) == pytest.approx(G.intensity("light", h + 0.01), rel=1e-3)
    assert [G.intensity(l, 15000)[0] for l in ("light", "moderate", "severe")] == [4.6, 8.0, 22.1]


def test_turbulence_turns_with_the_flight_path():
    a, b = (record(G.Dryden(3, sigma=4), 600.0, 500, course=c) for c in (0.0, 90.0))
    assert np.allclose(b[:, 1], a[:, 0]) and np.allclose(b[:, 0], -a[:, 1]) and np.allclose(b[:, 2], a[:, 2])
