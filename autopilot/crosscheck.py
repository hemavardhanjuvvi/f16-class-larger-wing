"""Independent check of stage 6 with its own flight loop, pole fit, aerodynamic sums and sensor model. Run: python -m autopilot.crosscheck [part ...]

margins   extra gain or delay in the nonlinear closed loop until it stops being stable, against margins.py
physics   energy, forces, trim, linear model, neutral point, signs, wing bending, open-loop gust response, time step
relief    what the load relief is told, the nose vane, relief on against off, larger gusts
random    200 random aircraft, sensor and delay errors, each with a doublet and a gust
Results go to data/stage6_crosscheck.json. At most 4 processes.
"""

import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace
import numpy as np

ROOT = Path(__file__).parents[1]
FILE = ROOT / "data/stage6_crosscheck.json"
G0, DEG, RATE, WORKERS = 32.174, 180 / math.pi, 80, 4
SURF = ("tail", "flap", "aileron", "rudder")
X_NOSE = 20.7  # ft from the centre of gravity to the vane, the place relief.py assumes


@lru_cache(16)
def plant(name, fuel=0.5, **kw):
    from .plant import Aircraft, Plant

    return Plant(Aircraft(name, fuel=fuel, **kw))


def law(name, relief=False, small=False, weight=None):
    """small: for tiny signals, take away the two parts of the relief that are zero without a gust (the ignored band and the limit on the own-motion part),
    so that the loop is the one that is closed while the aircraft flies through a gust."""
    from .law import Law

    k = Law(
        SimpleNamespace(name=name, weight=weight) if weight else name, relief=relief
    )  # weight = fuel gauge; nothing else about the aircraft is passed on
    if small and k.relief:
        k.relief.s["fade"], step = 0.0, k.relief.step

        def active(*a):
            k.relief.hold = 1e6
            return step(*a)

        k.relief.step = active
    return k


def nose_angle(o, dw=0.0, x=X_NOSE):
    """Angle of attack (deg) of the air at the nose from the velocity there: body velocity + omega x r, dw = extra upward air speed at the nose."""
    a, q = o["alpha"] / DEG, o["q"] / DEG
    down = dw * math.cos(o["theta"] / DEG) * math.cos(o["phi"] / DEG)
    return DEG * math.atan2(o["V"] * math.sin(a) - q * x + down, o["V"] * math.cos(a) - dw * math.sin(o["theta"] / DEG))


class Commands:
    """Extra gain about trim and extra delay in one channel. The delayed staircase is averaged over each plant step, so any delay can be given."""

    def __init__(self, cmd0, channel=None, gain=1.0, delay=0.0, all_delay=0.0):
        self.c0, self.ch, self.k, self.d, self.all, self.old = cmd0, channel, gain, delay, all_delay, []

    def new(self, c):
        if self.ch:
            c = dict(c, **{self.ch: self.c0.get(self.ch, 0.0) + self.k * (c[self.ch] - self.c0.get(self.ch, 0.0))})
        self.old = (self.old + [c])[-60:]

    def at(self, t0, dt):
        """Command held between t0 and t0 + dt, seconds since the newest frame."""
        c = dict(self.old[-1])
        for s in SURF:
            d = self.all + (self.d if s == self.ch else 0.0)
            if d > 0:
                a, b, T, tot = t0 - d, t0 + dt - d, 1 / RATE, 0.0
                while a < b - 1e-12:  # frame -n covers -n T to (1 - n) T
                    n = math.floor(a / T + 1e-9)
                    e = min((n + 1) * T, b)
                    i = len(self.old) - 1 + min(n, 0)
                    tot += (e - a) * (self.old[i][s] if i >= 0 else self.c0.get(s, 0.0))
                    a = e
                c[s] = tot / dt
        return c


def fly(p, k, tr, seconds, pilot=None, gust=None, nose=True, sub=2, sense=None, commands=None, stop=60.0):
    """Own closed loop. pilot(t, o) -> dict; gust(s, t) -> upward air speed at distance s along the path from the start, ft (the nose is ahead of the wing).
    nose: give the law a nose vane. sense(o) changes what the law sees. Returns arrays at 80 Hz and whether it stayed in the flyable range."""
    o = p.reset(tr) or tr.outputs
    k.reset(tr, tr.cmd)
    h = commands or Commands(tr.cmd)
    dt, s, w, rows = 1 / RATE / sub, 0.0, 0.0, []
    ok = True
    for i in range(int(round(seconds * RATE))):
        t = i / RATE
        y = dict(o)
        if nose:
            y["alpha_vane"] = nose_angle(o, gust(s + X_NOSE, t) - w if gust else 0.0)
        if sense:
            y = sense(y)
        u = dict(nz=tr.outputs["nz"], roll_rate=0.0, sideslip=0.0, throttle=tr.cmd["throttle"]) | (
            pilot(t, o) if pilot else {}
        )
        c = k.step(y, u)
        h.new(c)
        rows.append([o[n] for n in KEYS] + [c[n] for n in SURF] + [w, y.get("alpha_vane", o["alpha"])])
        for j in range(sub):
            w = (
                gust(s + o["V"] * dt / 2, t + (j + 0.5) * dt) if gust else 0.0
            )  # the middle of the step stands for the whole step
            o = p.step(h.at(j * dt, dt), (0.0, 0.0, w), dt)
            s += o["V"] * dt
        if (
            not all(math.isfinite(o[n]) for n in ("nz", "alpha", "beta", "p"))
            or abs(o["alpha"]) > stop
            or abs(o["beta"]) > 40
        ):
            ok = False
            break
    A = np.array(rows).T
    return dict(zip(KEYS + tuple("c_" + s for s in SURF) + ("wg", "vane"), A), ok=ok)


KEYS = (
    "t",
    "V",
    "mach",
    "qbar",
    "alt",
    "alpha",
    "beta",
    "p",
    "q",
    "r",
    "nz",
    "ny",
    "nz_pilot",
    "phi",
    "theta",
    "gamma",
    "thrust",
    *SURF,
    "bend_r",
    "bend_l",
    "twist_r",
    "twist_l",
)


# ---- 1. margins in the time domain ----
def poles(Y, T=1 / RATE, tol=1e-6, most=36):
    """Poles of a decaying or growing record by the matrix pencil method. Y: (channels, samples). Returns (s, size of each at the end of the record)."""
    Y = Y / (np.abs(Y).max(1, keepdims=True) + 1e-300)
    m, n = Y.shape
    L = n // 3
    H = np.vstack([np.lib.stride_tricks.sliding_window_view(y, n - L) for y in Y]).astype(
        float
    )  # each block (L + 1) x (n - L), rows are shifts
    H0 = np.vstack([H[i * (L + 1) : (i + 1) * (L + 1) - 1] for i in range(m)])
    H1 = np.vstack([H[i * (L + 1) + 1 : (i + 1) * (L + 1)] for i in range(m)])
    U, S, Vt = np.linalg.svd(H0, full_matrices=False)
    r = min(int((S > tol * S[0]).sum()), most)
    z = np.linalg.eigvals((U[:, :r].T @ H1 @ Vt[:r].T) / S[:r][:, None])
    z = z[np.abs(z) > 1e-3]
    V = z[None, :] ** np.arange(n)[:, None]
    amp = np.abs(np.linalg.lstsq(V, Y.T, rcond=None)[0]).max(1)
    return np.log(z.astype(complex)) / T, amp


PITCH, SIDE = (
    ("q", "nz"),
    ("c_aileron", "c_rudder", "p", "r", "beta"),
)  # not alpha and tail, which creep as the speed changes


def growth(name, alt, mach, relief, seconds=5.0, bend=False, **ch):
    """Fastest growing visible mode after a tiny pilot pulse, from the difference between a run with and a run without the pulse: (1/s, rad/s)."""
    p, k = plant(name), law(name, relief, small=True)
    tr = p.trim(alt, mach)
    pulse = lambda t, o: dict(nz=1 + 0.01 * (t < 0.1), roll_rate=0.2 * (t < 0.1))
    A, B = (
        fly(p, k, tr, seconds, f, sub=4, commands=Commands(tr.cmd, **ch), sense=Bending(name, p, tr) if bend else None)
        for f in (pulse, None)
    )
    n = min(len(A["t"]), len(B["t"]))
    if n < 100:
        return 99.0, 0.0
    D = np.array([A[s][:n] - B[s][:n] for s in (SIDE if ch.get("channel") in ("aileron", "rudder") else PITCH)])[
        :, 9:
    ]  # wings level, so the two do not mix
    D = (
        np.diff(D, axis=1) * RATE
    )  # rates of change: after the pulse the flight path keeps a small constant offset, which is no instability
    big = np.abs(D).max(1)
    D = D[big > 1e-8]
    s, a = poles(D)
    D = D / np.abs(D).max(1, keepdims=True)
    end = a * np.exp(np.clip(s.real, -50, 50) * D.shape[1] / RATE) > 0.3 * np.abs(D[:, -80:]).max()
    use = np.where(
        np.abs(s.imag) > 0.5, (a > 2e-3) | end & (a > 1e-4), end & (a > 1e-3)
    )  # slow ones count only if they rule the last second
    if not use.any():
        return -1.0, 0.0
    j = np.argmax(np.where(use, s.real, -np.inf))
    return float(s[j].real), float(abs(s[j].imag))


def surface_effect(p, tr):
    """Change of nz (g), pitch and roll acceleration (deg/s2) for one degree of each surface with the motion frozen, from the plant's own forces."""
    from f16sim.atmosphere import atmosphere

    x, atm = tr.x, atmosphere(float(tr.x[10]))
    s, base = tuple(map(float, x[:11])), [tr.outputs[n] for n in SURF] + [float(x[11]), float(x[12])]

    def f(act):
        o, F = p._rates(s, act, (0.0, 0.0, 0.0), atm, full=True)
        return np.array([-F[9] / p.ac.weight, o[4] * DEG, o[3] * DEG])

    return {
        n: (f([b + 0.5 * (i == j) for j, b in enumerate(base)]) - f([b - 0.5 * (i == j) for j, b in enumerate(base)]))
        for i, n in enumerate(SURF)
    }


class Bending:
    """Wing bending as margins.py describes it, added to the sensor signals: second-order filters driven by the surface movements."""

    def __init__(self, name, p, tr):
        from . import margins as M

        self.D, self.u0, self.old, self.v = surface_effect(p, tr), tr.outputs, None, {}
        z = M.ZETA
        self.share = dict(
            tail=(M.MU["nz"], M.MU["q"], 0),
            flap=(-M.K_WING["flap"], -M.K_WING["flap"], 0),
            aileron=(0, 0, -M.K_WING["aileron"]),
        )
        self.f = {}
        for n in self.share:
            w = 2 * math.pi * M.BEND_HZ[name] * (M.ANTI if n == "aileron" else 1.0)
            from scipy.signal import cont2discrete

            A = np.array([[0, 1.0], [-w * w, -2 * z * w]])
            Ad, Bd, C, D, _ = cont2discrete(
                (
                    A,
                    np.array([[0], [1.0]]),
                    np.vstack([np.eye(2), [[-w * w, -2 * z * w]]]),
                    np.array([[0], [0], [1.0]]),
                ),
                1 / RATE,
                "foh",
            )
            self.f[n], self.v[n] = (Ad, Bd, C, D), np.zeros((2, 1))

    def __call__(self, y):
        y = dict(y)
        for n, (kz, kq, kp) in self.share.items():
            A, B, C, D = self.f[n]
            u = y[n] - self.u0[n]
            rate, acc = (C @ self.v[n] + D * u)[1:, 0]
            self.v[n] = A @ self.v[n] + B * u
            d = self.D[n]
            y["nz"] += kz * d[0] * acc
            y["q"] += kq * d[1] * rate
            y["p"] += kp * d[2] * rate
        return y


def edge(f, inside, step, last, geometric=True):
    """First setting, going out from a stable one, where the growth rate passes zero, and the frequency there. None if still stable at the last."""
    move = (lambda v, d: v * d) if geometric else (lambda v, d: v + d)
    a, ga = inside, f(inside)[0]
    while True:
        b = move(a, step)
        if (b > last) if move(1.0, step) > 1 else (b < last):
            return None, 0.0
        g, w = f(b)
        if g > 0:
            break
        a, ga = b, g
    gb, wb = g, w
    for _ in range(7):
        m = a + (b - a) * min(max(-ga / (gb - ga), 0.1), 0.9) if gb < 20 and ga > -5 else (a + b) / 2
        g, w = f(m)
        if g > 0:
            b, gb, wb = m, g, w
        else:
            a, ga = m, g
        if abs(g) < 0.004:
            return m, w
        if abs(b - a) < 0.002 * abs(b):
            break
    return (a + b) / 2, wb


def own_linear(name, alt, mach, relief, bend):
    """Growth rate straight from the roots of the closed loop, with the slopes exactly at the trim point; margins.py averages them over +-1.5 deg because the
    5 deg tables make them jump. Returns f(channel, k): fastest growth (1/s) and its frequency for channel gain k (complex: a pure phase lag). Path, heading
    and spiral are left out."""
    from . import margins as M

    r = M.rigid(name, alt, mach, da=0.0)
    P, K = M.aircraft(r, M.BEND_HZ[name], bend=bend), M.controller(name, alt, mach, r["y"], relief)

    def f(ch, k):
        G = np.eye(4, dtype=complex)
        G[SURF.index(ch), SURF.index(ch)] = k
        e = np.linalg.eigvals(np.block([[P["A"], P["B"] @ G @ K["C"]], [K["B"] @ P["C"], K["A"]]]))
        e = np.log(e[np.abs(e) > 1e-6]) * RATE
        e = e[np.abs(e) > 0.12]
        j = np.argmax(e.real)
        return float(e[j].real), float(abs(e[j].imag))

    return f


def linear_margins(name, alt, mach, relief, bend):
    """margins.py's own numbers, with its bending mode on or off, and the lag-side phase crossings (deg, rad/s) that a pure delay can use up."""
    from . import margins as M

    r = M.rigid(name, alt, mach)
    keep = M.aircraft
    try:
        if not bend:
            M.aircraft = lambda *a, **k: keep(*a, **dict(k, bend=False))
        return M.margins(r, name, alt, mach, relief=relief)
    finally:
        M.aircraft = keep


POINTS = ((0, 0.45), (10000, 0.6), (10000, 0.9), (30000, 0.9), (20000, 1.2), (40000, 1.4))


def margin_job(a):
    name, alt, mach, relief, bend, ch = a
    L = linear_margins(name, alt, mach, relief, bend)
    row = dict(aircraft=name, alt=alt, mach=mach, relief=relief, bending=bend, channel=ch, stable=L["stable"])
    g0, _ = growth(name, alt, mach, relief, bend=bend)
    row["growth_nominal"] = g0
    if not L["stable"] or g0 > 0:
        return row
    m, F = L[ch], own_linear(name, alt, mach, relief, bend)
    G = lambda **k: growth(name, alt, mach, relief, bend=bend, channel=ch, **k)
    db = lambda v: v and abs(20 * math.log10(v))
    d10 = 10**0.1
    up, wu = edge(lambda v: G(gain=v), 1.0, d10, 14.0)
    dn, wd = edge(lambda v: G(gain=v), 1.0, 1 / d10, 0.03)
    d, w = edge(lambda v: G(delay=v), 0.0, 0.015, 0.2, False)
    u2, d2, p2 = (
        edge(lambda v: F(ch, v), 1.0, d10, 14.0),
        edge(lambda v: F(ch, v), 1.0, 1 / d10, 0.03),
        edge(lambda v: F(ch, np.exp(-1j * v / DEG)), 0.0, 4.0, 176.0, False),
    )
    row.update(
        gm_up=[m["gm_up"], db(up), db(u2[0])],
        gm_down=[m["gm_down"], db(dn), db(d2[0])],
        pm=[m["pm"], d and DEG * w * d, p2[0]],
        delay_ms=d and 1000 * d,
        w=dict(up=wu, down=wd, delay=w),
        linear_crossover=m["wc"],
        order="margins.py, time domain, roots with slopes at the trim point",
    )
    return row


def check_margins(points=POINTS, ex=None):
    jobs = [
        (n, h, m, rel, bend, ch)
        for n in ("baseline", "larger")
        for h, m in points
        for rel, bend in ((False, False), (True, False), (False, True))
        for ch in (("tail", "aileron", "rudder") if not rel else ("tail", "flap"))
    ]
    rows = list((ex.map if ex else map)(margin_job, jobs))
    ok = [r for r in rows if "pm" in r]
    top = dict(gm_up=22, gm_down=25, pm=170)
    s = {}
    for k in top:
        for i, what in ((0, "margins.py"), (2, "slopes at the trim point")):
            e = [abs(r[k][i] - r[k][1]) for r in ok if r[k][1] is not None and r[k][i] is not None and r[k][i] < top[k]]
            if e:
                s[f"{k}, {what}"] = dict(
                    compared=len(e),
                    median=float(np.median(e)),
                    largest=float(max(e)),
                    over=sum(x > (5 if k == "pm" else 1) for x in e),
                )
    return dict(rows=rows, summary=s, unstable=[r for r in rows if "pm" not in r])


def rough_air(seed, rms, alt, V):
    """Own turbulence: 60 sine waves in distance with random phases, weighted to the Dryden vertical spectrum (length 1,750 ft, or the height below it)."""
    g, L = np.random.default_rng(seed), max(min(alt, 1750.0), 200.0)
    k = np.geomspace(0.05 / L, 0.1, 61)  # rad/ft
    mid, dk = np.sqrt(k[1:] * k[:-1]), np.diff(k)
    amp = np.sqrt(2 * L / math.pi * (1 + 3 * (L * mid) ** 2) / (1 + (L * mid) ** 2) ** 2 * dk)
    amp, ph = rms * math.sqrt(2) * amp / math.sqrt((amp**2).sum()), g.uniform(0, 2 * math.pi, 60)
    return lambda s, t: float((amp * np.sin(mid * s + ph)).sum())


def growth_in_gust(name, alt, mach, relief=True, seconds=6.0, rms=10.0, seeds=(1, 2, 3), **ch):
    """Mean growth rate of a tiny upset while flying through rough air with the relief exactly as it is: two runs in the same air, one with a pilot pulse. (1/s, rad/s)"""
    p, out, freq = plant(name), [], []
    tr = p.trim(alt, mach)
    for seed in seeds:
        air = rough_air(seed, rms, alt, tr.outputs["V"])
        A, B = (
            fly(
                p,
                law(name, relief),
                tr,
                seconds,
                lambda t, o: dict(nz=1 + u * (0.8 < t < 0.9)),
                air,
                commands=Commands(tr.cmd, **ch),
            )
            for u in (0.02, 0.0)
        )
        n = min(len(A["t"]), len(B["t"]))
        if n < 160:
            return 99.0, 0.0
        D = np.array([A[s][:n] - B[s][:n] for s in ("q", "nz", "alpha", "c_tail")])[:, 80:]
        D = D / np.array([[1.0], [0.05], [0.1], [0.5]])
        size = np.sqrt((D**2).sum(0))
        half = size.reshape(-1)[: len(size) // 40 * 40].reshape(-1, 40)
        level = np.log(np.sqrt((half**2).mean(1)) + 1e-12)
        out.append(np.polyfit(np.arange(len(level))[1:] * 0.5, level[1:], 1)[0])
        tail = D[0][len(size) // 2 :] * np.hanning(len(size) - len(size) // 2)
        freq.append(2 * math.pi * RATE / 4096 * np.argmax(np.abs(np.fft.rfft(tail, 4096))))
    return float(np.mean(out)), float(np.median(freq))


def gust_margin_job(a):
    name, alt, mach, relief = a
    G = lambda **k: growth_in_gust(name, alt, mach, relief, channel="tail", **k)
    db = lambda v: v and abs(20 * math.log10(v))
    g0 = G(gain=1.0)[0]
    row = dict(aircraft=name, alt=alt, mach=mach, relief=relief, growth_nominal=g0)
    if g0 > 0:
        return row
    m = linear_margins(name, alt, mach, relief, False)
    d, w = edge(lambda v: G(delay=v), 0.0, 0.015, 0.2, False)
    return dict(
        row,
        gm_up=db(edge(lambda v: G(gain=v), 1.0, 10**0.1, 12.0)[0]),
        gm_down=db(edge(lambda v: G(gain=v), 1.0, 10**-0.1, 0.05)[0]),
        pm=d and DEG * w * d,
        delay_ms=d and 1000 * d,
        w=w,
        margins_py={k: m["tail"][k] for k in ("gm_up", "gm_down", "pm")} if m["stable"] else None,
    )


def check_gust_margins(ex=None):
    """Tail loop in rough air of 10 ft/s rms, relief on and off."""
    return list(
        (ex.map if ex else map)(
            gust_margin_job,
            [
                (n, h, m, r)
                for n in ("baseline", "larger")
                for h, m in ((10000, 0.6), (10000, 0.9), (1000, 0.8), (40000, 1.4))
                for r in (True, False)
            ],
        )
    )


# ---- 2. physics ----
def check_forces(n=300):
    """Accelerations of the F-16 at random states below Mach 0.3 against f16sim, which stage 1 checked against NASA. Largest difference over the typical size."""
    from f16sim.atmosphere import atmosphere
    from f16sim.dynamics import FlatEarth
    from f16sim.models import Controls, Mass, Tp1538Aero, Tp1538Engine, Vehicle

    p, ref, rng, D, R = (
        plant("baseline"),
        FlatEarth(Vehicle(Tp1538Aero(), Tp1538Engine(), Mass(heng=160.0))),
        np.random.default_rng(0),
        [],
        [],
    )
    for _ in range(n):
        a, b = np.radians(rng.uniform(-8, 35)), np.radians(rng.uniform(-15, 15))
        V, w, q = rng.uniform(0.2, 0.3) * atmosphere(5000)[1], rng.uniform(-1, 1, 3) * [2, 0.8, 0.8], rng.normal(size=4)
        q /= np.linalg.norm(q)
        u = V * np.array([math.cos(a) * math.cos(b), math.sin(b), math.sin(a) * math.cos(b)])
        tail, ail, rud, lef, thr = (
            float(rng.uniform(*r)) for r in ((-24, 24), (-21, 21), (-30, 30), (0, 25), (0, 100))
        )
        d1 = ref.derivative(np.r_[0, 0, 5000, u, q, w], Controls(thr, tail, ail, rud, lef))
        d2 = p._rates((*u, *w, *q, 5000.0), (tail, 0.0, ail, rud, lef, thr), (0, 0, 0), atmosphere(5000))
        D.append(np.r_[d1[3:6] - d2[:3], d1[10:13] - d2[3:6]])
        R.append(np.r_[d1[3:6], d1[10:13]])
    D, R = np.array(D), np.array(R)
    return dict(
        states=n,
        largest_share=[float(x) for x in np.abs(D).max(0) / np.std(R, 0)],
        rms_share=[float(x) for x in np.sqrt((D**2).mean(0)) / np.std(R, 0)],
        order="u v w (acceleration) p q r (acceleration)",
    )


def doublet(size=1.5, roll=60.0, start=0.3, nz0=1.0):
    return lambda t, o: dict(
        nz=nz0 + size * ((start <= t < start + 0.6) * 1.0 - (start + 0.6 <= t < start + 1.2) * 0.8),
        roll_rate=roll * ((start + 0.3 <= t < start + 0.9) * 1.0 - (start + 0.9 <= t < start + 1.5) * 1.0),
    )


def raw_run(p, tr, seconds, move, dt, wg=None):
    """Plant alone: move(t) gives command changes from trim."""
    o, rows = p.reset(tr) or tr.outputs, []
    for i in range(int(round(seconds / dt))):
        t = i * dt
        rows.append(dict(o))
        m = move(t) if move else {}
        o = p.step({k: v + m.get(k, 0.0) for k, v in tr.cmd.items()}, (0.0, 0.0, wg(t) if wg else 0.0), dt)
    return {k: np.array([r[k] for r in rows]) for k in o}


def check_motion(name, alt, mach):
    """Position, speed and attitude histories must give the reported g and energy change. Aerobatic open-loop inputs, no wind."""
    p, dt = plant(name), 1 / 160
    tr = p.trim(alt, mach)
    r = raw_run(
        p,
        tr,
        1.5,
        lambda t: dict(
            tail=-2.0 * (0.1 < t < 0.4) + 2.0 * (0.4 <= t < 0.8),
            aileron=-6.0 * (0.2 < t < 0.7),
            rudder=3.0 * (0.5 < t < 0.8),
            throttle=20.0 * (t > 0.3),
        ),
        dt,
    )
    P = np.array([r["north"], r["east"], -r["alt"]])
    v = np.gradient(P, dt, axis=1)
    a = np.gradient(v, dt, axis=1) - np.array([[0], [0], [G0]])
    ph, th, ps = (r[k] / DEG for k in ("phi", "theta", "psi"))
    down = np.array(
        [
            np.cos(ph) * np.sin(th) * np.cos(ps) + np.sin(ph) * np.sin(ps),
            np.cos(ph) * np.sin(th) * np.sin(ps) - np.sin(ph) * np.cos(ps),
            np.cos(ph) * np.cos(th),
        ]
    )
    right = np.array(
        [
            np.sin(ph) * np.sin(th) * np.cos(ps) - np.cos(ph) * np.sin(ps),
            np.sin(ph) * np.sin(th) * np.sin(ps) + np.cos(ph) * np.cos(ps),
            np.sin(ph) * np.cos(th),
        ]
    )
    fore = np.array([np.cos(th) * np.cos(ps), np.cos(th) * np.sin(ps), -np.sin(th)])
    c = slice(4, -4)
    nz, ny = -(a * down).sum(0) / G0, (a * right).sum(0) / G0
    al, be = (
        np.degrees(np.arctan2((v * down).sum(0), (v * fore).sum(0))),
        np.degrees(np.arcsin((v * right).sum(0) / np.linalg.norm(v, axis=0))),
    )
    # power balance: rate of (V^2/2 + g h) = specific force . velocity
    E = 0.5 * (v**2).sum(0) - G0 * P[2]
    power = np.gradient(E, dt)
    e = lambda x, y: float(np.abs(x - y)[c].max())
    return dict(
        aircraft=name,
        alt=alt,
        mach=mach,
        nz_range=[float(r["nz"].min()), float(r["nz"].max())],
        nz_error=e(nz, r["nz"]),
        ny_error=e(ny, r["ny"]),
        alpha_error=e(al, r["alpha"]),
        beta_error=e(be, r["beta"]),
        speed_error=e(np.linalg.norm(v, axis=0), r["V"]),
        power_error_g=float(np.abs(power - (a * v).sum(0) - G0 * 0)[c].max() / G0 / r["V"][0]),
        rate_error=e(np.gradient(th, dt) * DEG, r["q"] * np.cos(ph) - r["r"] * np.sin(ph)),
    )


def check_trim(name):
    """Residuals as reported, and the drift of a one-second unforced run (the F-16 is unstable, so a real error would grow)."""
    from f16sim.atmosphere import atmosphere

    p, rows = plant(name), []
    for alt in (0, 10000, 20000, 30000, 40000):
        for mach in (0.3, 0.45, 0.6, 0.8, 0.9, 1.05, 1.2, 1.4, 1.6):
            q = 0.5 * atmosphere(alt)[0] * (mach * atmosphere(alt)[1]) ** 2
            if not 85 <= q <= 2130:
                continue
            for nz in (1.0, 3.0, 6.0):
                t = p.trim(alt, mach, nz=nz)
                if t.residual > 1e-5:
                    rows.append([alt, mach, nz, t.residual, None])
                    continue
                r = raw_run(p, t, 1.0, None, 1 / 160)
                rows.append([alt, mach, nz, t.residual, float(np.abs(r["nz"] - t.outputs["nz"]).max())])
    fail = [r[:4] for r in rows if r[4] is None]
    ok = [r for r in rows if r[4] is not None]
    w = max(ok, key=lambda r: r[4])
    return dict(
        points=len(rows),
        solved=len(ok),
        largest_residual=max(r[3] for r in ok),
        largest_drift_g_in_1s=w[4],
        drift_at=w[:3],
        not_trimmed=fail,
    )


def check_linear(name, alt, mach, nz=1.0):
    """Linear model driven by the surface positions of a small nonlinear run, compared with that run. Errors as a share of each signal's own size."""
    from scipy.linalg import expm

    p, dt = plant(name), 1 / 320
    tr = p.trim(alt, mach, nz=nz)
    L = p.linear(tr)
    names, out = L["states"], {}
    for what, move, look in (
        ("tail", lambda t: dict(tail=0.02 * (t < 0.3)), ("alpha", "q", "nz", "bend_r")),
        ("flap", lambda t: dict(flap=0.05 * (t < 0.3)), ("alpha", "q", "nz", "bend_r")),
        ("aileron", lambda t: dict(aileron=0.03 * (t < 0.3)), ("p", "r", "beta", "bend_r - bend_l")),
        ("rudder", lambda t: dict(rudder=0.03 * (t < 0.3)), ("p", "r", "beta")),
    ):
        a, b = raw_run(p, tr, 1.2, move, dt), raw_run(p, tr, 1.2, None, dt)
        U = np.array(
            [a[k] - b[k] for k in ("tail", "flap", "aileron", "rudder", "power")] + [0 * a["t"], a["lef"] - b["lef"]]
        )
        n, m = len(names), len(U)
        F = expm(np.block([[L["A"], L["B"]], [np.zeros((m, n + m))]]) * dt)
        x, Y = np.zeros(n), []
        for i in range(U.shape[1]):
            Y.append(L["C"] @ x + L["D"] @ U[:, i])
            x = F[:n, :n] @ x + F[:n, n:] @ (U[:, i] + U[:, min(i + 1, U.shape[1] - 1)]) / 2
        Y = np.array(Y).T
        for k in look:
            s = k.split(
                " - "
            )  # the difference of the two wings, because pitch drifts away from the smallest sideslip in this unstable aircraft
            d, y = (
                (f(s[0]) - f(s[1]) if len(s) == 2 else f(k))
                for f in (lambda i: a[i] - b[i], lambda i: Y[L["outputs"].index(i)])
            )
            out[f"{what} to {k}"] = float(np.abs(y - d).max() / np.abs(d).max())
    return dict(aircraft=name, alt=alt, mach=mach, nz=nz, error_share=out, worst=max(out.values()))


def check_margin_static(name):
    """Static margin about the actual centre of gravity from pitching acceleration and normal force at two angles, against Plant.static_margin and the linear model."""
    from f16sim.atmosphere import atmosphere

    p, out = plant(name), []
    for mach, alt in ((0.3, 5000), (0.6, 10000), (0.9, 20000), (1.2, 30000), (1.4, 40000), (1.6, 40000)):
        atm = atmosphere(alt)
        V, g = mach * atm[1], []
        for a in (0.0, 5.0):
            o, F = p._rates(
                (V * math.cos(a / DEG), 0.0, V * math.sin(a / DEG), 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, float(alt)),
                (0.0, 0.0, 0.0, 0.0, 0.0, 30.0),
                (0, 0, 0),
                atm,
                full=True,
            )
            q = F[4]
            g.append((o[4] * p.ac.iyy / q, (F[7] * math.sin(a / DEG) - F[9] * math.cos(a / DEG)) / q))
        sm = -(g[1][0] - g[0][0]) / (g[1][1] - g[0][1]) / p.ac.c
        out.append(dict(mach=mach, own=sm, plant=p.ac.static_margin(mach)))
    return out


def check_signs(name="baseline"):
    p = plant(name)
    tr = p.trim(10000, 0.6)
    r = lambda **m: raw_run(p, tr, 0.25, lambda t: m, 1 / 160)
    up = raw_run(p, tr, 0.25, None, 1 / 160, wg=lambda t: 20.0)
    b = raw_run(p, tr, 0.25, None, 1 / 160)
    d = lambda a, k: float(a[k][-1] - b[k][-1])
    t, f, a, u = r(tail=2.0), r(flap=4.0), r(aileron=4.0), r(rudder=4.0)
    return {
        "tail down pitches nose down": d(t, "q") < 0,
        "tail down first lifts": float((t["nz"] - b["nz"])[4]) > 0,
        "flaps down lift": float((f["nz"] - b["nz"])[8]) > 0,
        "flaps down bend up": float((f["bend_r"] - b["bend_r"])[8]) > 0,
        "aileron + rolls left": d(a, "p") < 0,
        "aileron + bends right wing up": float((a["bend_r"] - a["bend_l"])[3]) > 0,
        "rudder + yaws left": d(u, "r") < 0,
        "up gust raises alpha and g": d(up, "alpha") > 0 and float((up["nz"] - b["nz"])[10]) > 0,
        "up gust bends up": float((up["bend_r"] - b["bend_r"])[10]) > 0,
    }


def stage5(name):
    """Net limits at buttline 41.5 in from the stage 5 air loads, with the wing's own weight taken off by the masses in stage5_weight.json."""
    d = json.loads((ROOT / "data/stage5_loads.json").read_text(encoding="utf8"))
    w = json.loads((ROOT / "data/stage5_weight.json").read_text(encoding="utf8"))["mass"]["central"]["wing"][name]
    y0, c, out = 41.5 / 12, d["curves"][name], []
    for k in d["cases"][name]:
        at = lambda s: float(np.interp(y0, c["y_ft"], c[k["name"]][s]))
        half = w["one_wing_lb"] + (
            k["wing_fuel_lb"] - max(q["wing_fuel_lb"] for q in d["cases"][name]) / 2
        )  # the masses hold half the wing fuel
        out.append(
            dict(
                k,
                air_M=at("M"),
                air_T=at("T"),
                net_M=at("M") - half * (w["y_ft"] - y0) * k["nz"],
                net_T=at("T") + 0.5 * half * k["nz"],
                wing_lb=half,
            )
        )
    return out


def check_bending(name):
    """Plant bending at the stage 5 pull-ups and rolls. Plant trims with NASA's neutral point and its own lift, so its tail carries more and its wing less."""
    p, rows = plant(name, fuel=1.0), []
    for k in stage5(name):
        if "full fuel" not in k["name"] or "Gust" in k["name"] or k["alt_ft"] < -100 or k["mach"] > 1.6:
            continue
        t = p.trim(k["alt_ft"], k["mach"], nz=k["nz"], mode="pullup")
        o = dict(t.outputs)
        if k["flaperon_deg"]:
            x = t.x
            from f16sim.atmosphere import atmosphere

            _, F = p._rates(
                tuple(map(float, x[:11])),
                (o["tail"], 0.0, k["flaperon_deg"], 0.0, float(x[11]), float(x[12])),
                (0, 0, 0),
                atmosphere(k["alt_ft"]),
                full=True,
            )
            _, F0 = p._rates(
                tuple(map(float, x[:11])),
                (o["tail"], 0.0, 0.0, 0.0, float(x[11]), float(x[12])),
                (0, 0, 0),
                atmosphere(k["alt_ft"]),
                full=True,
            )
            o["bend_r"], o["twist_r"] = (
                o[n] + F[4] * F[10][i] - F0[4] * F0[10][i] for n, i in (("bend_r", 6), ("twist_r", 8))
            )
        rows.append(
            dict(
                case=k["name"],
                plant=o["bend_r"],
                stage5=k["net_M"],
                ratio=o["bend_r"] / k["net_M"],
                twist_plant=o["twist_r"],
                twist_stage5=k["net_T"],
                alpha=[o["alpha"], k["alpha_deg"]],
                weight=[p.ac.weight, k["weight_lb"]],
                wing_lb=[p.ac.wing_weight, k["wing_lb"]],
                residual=t.residual,
            )
        )
    return rows


def check_gust(name, w=30.0, mach=0.8, alt=1000):
    """Open loop, sharp-edged gust: plant peak and quasi-steady jump against K rho V a w S / 2W, with a from stage 3 theory and Pratt's K."""
    from f16sim.atmosphere import atmosphere

    p, atm = plant(name), atmosphere(alt)
    tr, V = p.trim(alt, mach), mach * atm[1]
    sharp = raw_run(p, tr, 0.6, None, 1 / 320, wg=lambda t: w)
    S, c = p.ac.S, p.ac.c
    r = json.loads((ROOT / "data/stage4_results.json").read_text())[
        "ratios"
    ]  # stage 3 theory: F-16 slope per degree, and the larger wing's over it
    at = lambda k: float(np.interp(mach, [float(m) for m in r], [v[k] for v in r.values()]))
    slope = DEG * at("lift_slope_stage3") * (at("lift_stage3") if name == "larger" else 1.0)
    dn = atm[0] * V * slope * w * S / 2 / p.ac.weight
    mu = 2 * p.ac.weight / S / (atm[0] * c * slope * G0)
    K = 0.88 * mu / (5.3 + mu)
    s = 12.5 * c  # Pratt's K belongs to a one-minus-cosine gust 25 chords long
    pratt = raw_run(
        p, tr, 1.0, None, 1 / 320, wg=lambda t: w / 2 * (1 - math.cos(math.pi * V * t / s)) if V * t < 2 * s else 0.0
    )
    L = p.linear(tr)
    jump = float(L["D"][L["outputs"].index("nz"), L["inputs"].index("wg")]) * w
    n5 = (
        [k["nz"] - 1 for k in stage5(name) if "Gust" in k["name"] and "empty" not in k["name"]][0]
        if (w, mach, alt) == (30.0, 0.8, 1000)
        else None
    )
    first = int(320 * 0.15)
    return dict(
        aircraft=name,
        formula_sharp=dn,
        plant_quasi_steady=jump,
        plant_sharp_peak=float((sharp["nz"][:first] - tr.outputs["nz"]).max()),
        K=K,
        formula_with_K=K * dn,
        plant_25_chords=float((pratt["nz"] - tr.outputs["nz"]).max()),
        stage5_sharp_full_fuel=n5,
        slope_theory_per_deg=slope / DEG,
    )


def check_dt(name, alt, mach, relief=True):
    """Closed loop, doublet and gust, with 1, 2, 4 and 8 plant steps per frame; differences from the finest, as a share of the peak change."""
    R = {}
    for sub in (1, 2, 4, 8):
        p, k = plant(name), law(name, relief)
        R[sub] = fly(p, k, p.trim(alt, mach), 3.0, doublet(1.0, 40.0), bump(100, 40.0, 300.0), sub=sub)
    return {
        str(s): {k: float(np.abs(R[s][k] - R[8][k]).max() / np.ptp(R[8][k])) for k in ("nz", "alpha", "p", "bend_r")}
        for s in (1, 2, 4)
    }


# ---- 3. load relief ----
def bump(H, U, start=400.0):
    """One-minus-cosine gust in distance: U ft/s true at the peak, H ft from its start to the peak."""
    return lambda s, t: U / 2 * (1 - math.cos(math.pi * (s - start) / H)) if start <= s <= start + 2 * H else 0.0


def cfr_gust(H, alt):
    from f16sim.atmosphere import atmosphere

    return (
        float(np.interp(alt, (0, 15000, 60000), (56.0, 44.0, 20.86)))
        * (H / 350) ** (1 / 6)
        * math.sqrt(atmosphere(0)[0] / atmosphere(alt)[0])
    )


class Spy(dict):
    """Outputs that remember which entries were read."""

    seen = set()

    def __getitem__(self, k):
        Spy.seen.add(k)
        return dict.__getitem__(self, k)

    def get(self, k, d=None):
        Spy.seen.add(k)
        return dict.get(self, k, d)


def check_information(name="baseline"):
    """Every output the law and the relief read, and whether a sensor could supply it."""
    p, k = plant(name), law(name, True)
    Spy.seen = set()

    fly(p, k, p.trim(5000, 0.8), 2.0, doublet(), bump(100, 40.0), sense=lambda y: Spy(y))
    hidden = {"bend_r", "bend_l", "twist_r", "twist_l", "wg", "t", "thrust", "north", "east"}
    return dict(read=sorted(Spy.seen), not_measurable=sorted(Spy.seen & hidden))


def check_vane(name="baseline", alt=5000, mach=0.8, lead=20.0):
    """evaluate.run flown with a stand-in law that records what it is told and pitches the aircraft. alpha_vane must be the angle of the air at the nose,
    worked out here from the velocity there and the wind the wing itself met when it had flown the 20 ft; deg. pitch-rate part: what q alone does to the vane."""
    from . import evaluate as E, gust as W

    p, out = plant(name), {}
    tr = p.trim(alt, mach)

    class Recorder:
        def reset(self, *a):
            self.y = []

        def step(self, y, u):
            self.y.append(dict(y))
            return dict(tr.cmd, tail=tr.cmd["tail"] + 0.3 * math.sin(6 * y["t"]))

    makers = {
        "distance: one minus cosine": lambda: W.one_minus_cosine(50, 40.0, start=0.5),
        "time: step": lambda: W.step(30.0, start=0.5),
        "time: sine": lambda: W.sine(20.0, 3.0),
        "distance and time: Dryden": lambda: W.Dryden(seed=3, level="moderate"),
        "none": lambda: None,
    }
    for kind, make in makers.items():
        k = Recorder()
        r = E.run(p, k, lambda o: dict(nz=1.0, roll_rate=0.0, sideslip=0.0, throttle=0.0), make(), 1.6, tr)
        t, e, view, turn = r["t"], [], [], []
        for y in k.y[2:-6]:
            w = lambda s: float(np.interp(s, t, r["wg"]))
            true = nose_angle(y, w(y["t"] + lead / y["V"]) - w(y["t"]))
            e.append(y["alpha_vane"] - true)
            view.append(true - nose_angle(y))
            turn.append(y["q"] * X_NOSE / y["V"])
        rms = lambda v: float(np.sqrt(np.mean(np.square(v))))
        out[kind] = dict(
            rms_error=rms(e),
            largest_error=float(np.abs(e).max()),
            rms_preview=rms(view),
            largest_preview=float(np.abs(view).max()),
            largest_pitch_rate_part=float(np.abs(turn).max()),
        )
    return out


def numbers(r, lim=None):
    b, t = np.r_[r["bend_r"], r["bend_l"]], np.r_[r["twist_r"], r["twist_l"]]
    o = dict(
        bend_up=float(b.max()),
        bend_down=float(b.min()),
        dbend=float(np.abs(b - r["bend_r"][0]).max()),
        dtwist=float(np.abs(t - r["twist_r"][0]).max()),
        nz_max=float(r["nz"].max()),
        nz_min=float(r["nz"].min()),
        nz_pilot=float(np.abs(r["nz_pilot"] - r["nz_pilot"][0]).max()),
        tail=float(np.abs(r["tail"] - r["tail"][0]).max()),
        alpha=float(r["alpha"].max()),
        beta=float(np.abs(r["beta"]).max()),
        speed_loss=float(r["V"][0] - r["V"][-1]),
        flap=float(np.abs(r["flap"]).max()),
        tail_rate=float(np.abs(np.diff(r["c_tail"])).max() * RATE),
        flap_rate=float(np.abs(np.diff(r["c_flap"])).max() * RATE),
        q_after=float(np.abs(r["q"][-20:] - r["q"][0]).max()),
        ok=r["ok"],
    )
    return o


def relief_job(a):
    name, alt, mach, H, scale, nose, nz0, extra_lag = a
    p, out = plant(name), {}
    tr = p.trim(alt, mach, nz=nz0) if nz0 != 1 else p.trim(alt, mach)
    for rel in (False, True):
        k = law(name, rel)
        if k.relief and extra_lag:
            k.relief.s["vane_lag"] += extra_lag
        out["on" if rel else "off"] = numbers(fly(p, k, tr, 3.5, None, bump(H, scale * cfr_gust(H, alt)), nose=nose))
    return dict(
        aircraft=name,
        alt=alt,
        mach=mach,
        H=H,
        scale=scale,
        nose_vane=nose,
        nz=nz0,
        extra_lag=extra_lag,
        **out,
        dbend_ratio=out["on"]["dbend"] / out["off"]["dbend"],
    )


def check_relief(ex=None):
    P = ((1000, 0.6), (1000, 0.8), (10000, 0.9), (35000, 0.85), (40000, 1.4))
    jobs = [
        (n, h, m, H, s, True, 1.0, 0.0)
        for n in ("baseline", "larger")
        for h, m in P
        for H in (30, 50, 100, 200, 350)
        for s in (1, -1)
    ]
    jobs += [
        (n, h, m, H, s, True, 1.0, 0.0)
        for n in ("baseline", "larger")
        for h, m in P[1:3]
        for H in (100, 350)
        for s in (1.5, 2, -2)
    ]
    jobs += [
        (n, h, m, H, 1, v, z, l)
        for n in ("baseline", "larger")
        for h, m in P[1:3]
        for H in (30, 100, 350)
        for v, z, l in ((False, 1.0, 0.0), (True, 1.0, 0.03), (True, 4.0, 0.0))
    ]
    rows = list((ex.map if ex else map)(relief_job, jobs))
    worse = {}
    for k in ("dbend", "dtwist", "nz_pilot", "tail", "speed_loss", "tail_rate"):
        w = max(rows, key=lambda r: r["on"][k] / max(r["off"][k], 1e-6))
        base = [
            r["on"][k] / max(r["off"][k], 1e-6)
            for r in rows
            if r["scale"] in (1, -1) and r["nose_vane"] and r["nz"] == 1 and not r["extra_lag"]
        ]
        worse[k] = dict(
            median_ratio=float(np.median(base)),
            largest_ratio=float(max(base)),
            cases_worse=sum(x > 1.02 for x in base),
            cases=len(base),
            worst_of_all={i: w[i] for i in ("aircraft", "alt", "mach", "H", "scale", "nose_vane", "nz", "extra_lag")}
            | dict(off=w["off"][k], on=w["on"][k]),
        )
    pick = lambda f: [round(1 - r["dbend_ratio"], 3) for r in rows if f(r)]
    # peak over all gust lengths, the usual way to state gust loads
    peak = {}
    for n in ("baseline", "larger"):
        for h, m in P:
            rr = [
                r
                for r in rows
                if (r["aircraft"], r["alt"], r["mach"], r["scale"], r["nose_vane"], r["nz"], r["extra_lag"])
                == (n, h, m, 1, True, 1.0, 0.0)
            ]
            a, b = (max(r[k]["bend_up"] for r in rr) for k in ("off", "on"))
            c, d = (max(r[k]["dbend"] for r in rr) for k in ("off", "on"))
            peak[f"{n} M{m} {h} ft"] = dict(peak_off=a, peak_on=b, cut_of_peak=1 - b / a, cut_of_gust_part=1 - d / c)
    return dict(
        rows=rows,
        peak_over_lengths=peak,
        ratios=worse,
        no_vane=pick(lambda r: not r["nose_vane"]),
        more_lag=pick(lambda r: r["extra_lag"]),
        in_4g_turn=pick(lambda r: r["nz"] == 4),
        bigger_gusts=pick(lambda r: abs(r["scale"]) > 1),
        lost=[r for r in rows if not (r["on"]["ok"] and r["off"]["ok"])],
    )


def check_turns(name):
    """9 g pull with full power, relief on and off: bending, twist, tail, speed after 4 s."""
    out = {}
    for alt, mach in ((1000, 0.9), (10000, 0.9), (20000, 1.2)):
        p = plant(name, fuel=1.0)
        tr = p.trim(alt, mach)
        for rel in (False, True):
            r = fly(
                p,
                law(name, rel, weight=p.ac.weight),
                tr,
                4.0,
                lambda t, o: dict(nz=9.0 if t > 0.3 else 1.0, throttle=100.0),
            )
            k = r["t"] > 3
            out[f"M{mach} {alt} ft {'on' if rel else 'off'}"] = numbers(r) | dict(
                steady_bend=float(r["bend_r"][k].mean()),
                steady_nz=float(r["nz"][k].mean()),
                steady_twist=float(r["twist_r"][k].mean()),
                bend_per_g=float((r["bend_r"][k] / r["nz"][k]).mean()),
            )
    return out


def noisy(seed, scale=1.0):
    g = np.random.default_rng(seed)

    def sense(y):
        for k, v in NOISE.items():
            y[k] = y[k] + scale * v * float(g.standard_normal())
        return y

    return sense


MOVES = {
    "9 g pull": lambda t, o: dict(nz=9.0 if 0.5 < t < 4 else 1.0, throttle=100.0),
    "push -3 g": lambda t, o: dict(nz=-3.0 if 0.5 < t < 2.5 else 1.0),
    "full roll": lambda t, o: dict(nz=1.0, roll_rate=308.0 if 0.5 < t < 2 else -308.0 if 2 < t < 3.5 else 0.0),
    "rolling pull": lambda t, o: dict(
        nz=6.0 if 0.5 < t < 4 else 1.0,
        roll_rate=308.0 if 1.5 < t < 2.5 else -308.0 if 2.5 < t < 3.5 else 0.0,
        throttle=100.0,
    ),
    "stick pumping": lambda t, o: dict(
        nz=3.0 + 4.0 * math.copysign(1, math.sin(2 * math.pi * 0.8 * t)), throttle=100.0
    ),
}


def monitor_job(a):
    """One flight with a healthy vane (noise 0.15 deg rms). Returns why and when relief switched itself off, if it did."""
    name, alt, mach, what, seed = a
    import yaml

    p, k = plant(name), law(name, True)
    tr = p.trim(alt, mach)
    d = yaml.safe_load((ROOT / "data/autopilot.yaml").read_text(encoding="utf8"))["turbulence"]["sigma_high"]["value"]
    air, move, T = None, None, 5.0
    if what in ("severe", "moderate"):
        air, T = rough_air(seed, float(np.interp(max(alt, 2000), d["alt"], d[what])), alt, tr.outputs["V"]), 60.0
    elif what.startswith("gust"):
        air = bump(float(what.split()[1]), (-1) ** seed * cfr_gust(float(what.split()[1]), alt))
    else:
        move = MOVES[what]
        if seed % 2:
            air = rough_air(seed, float(np.interp(max(alt, 2000), d["alt"], d["severe"])), alt, tr.outputs["V"])
    when, step = [], k.relief.step

    def watch(o, *r):
        out = step(o, *r)
        if k.relief.failed and not when:
            when.append((k.relief.failed, float(o["t"])))
        return out

    k.relief.step = watch
    r = fly(p, k, tr, T, move, air, sense=noisy(seed + 50))
    return dict(
        aircraft=name,
        alt=alt,
        mach=mach,
        test=what,
        seed=seed,
        trip=when[0] if when else None,
        in_control=r["ok"],
        seconds=len(r["t"]) / RATE,
        nz=[float(r["nz"].min()), float(r["nz"].max())],
    )


def check_monitor(ex=None):
    J = [
        (n, h, m, w, s)
        for n in ("baseline", "larger")
        for h, m in ((1000, 0.45), (1000, 0.8), (10000, 0.9), (30000, 0.6), (35000, 0.85), (40000, 1.4))
        for w, seeds in (
            ("severe", range(4)),
            ("moderate", range(2)),
            ("gust 30", range(2)),
            ("gust 350", range(2)),
            *((m_, range(2)) for m_ in MOVES),
        )
        for s in seeds
    ]
    rows = list((ex.map if ex else map)(monitor_job, J))
    kinds = {}
    for r in rows:
        k = (
            "design gust"
            if r["test"].startswith("gust")
            else r["test"] + (" in severe turbulence" if r["test"] in MOVES and r["seed"] % 2 else "")
        )
        c = kinds.setdefault(k, dict(runs=0, minutes=0.0, false_trips=0, lost=0))
        c["runs"] += 1
        c["minutes"] += r["seconds"] / 60
        c["false_trips"] += r["trip"] is not None
        c["lost"] += not r["in_control"]
    return dict(kinds=kinds, trips=[r for r in rows if r["trip"]], lost=[r for r in rows if not r["in_control"]])


def check_vane_faults(name="larger", alt=10000, mach=0.9):
    """The same monitor with a bad vane from t = 1 s: does it notice, how late, and what does the bad reading do to the aircraft before that?"""
    p, out = plant(name), {}
    tr = p.trim(alt, mach)
    for kind, f in {
        "jump +5 deg": lambda v, t, h: v + 5,
        "jump +2 deg": lambda v, t, h: v + 2,
        "drift 1 deg/s": lambda v, t, h: v + t - 1,
        "drift 5 deg/s": lambda v, t, h: v + 5 * (t - 1),
        "stuck": lambda v, t, h: h,
        "stuck at zero": lambda v, t, h: 0.0,
    }.items():
        k, held, when = law(name, True), [0.0], []

        def sense(y):
            if y["t"] < 1:
                held[0] = y["alpha_vane"]
            else:
                y["alpha_vane"] = f(y["alpha_vane"], y["t"], held[0])
            if k.relief.failed and not when:
                when.append((k.relief.failed, float(y["t"]) - 1))
            return y

        r = fly(p, k, tr, 6.0, lambda t, o: dict(nz=1 + 3 * (3 < t < 4.5)), None, sense=sense)
        first = r["t"] < 2.9
        out[kind] = dict(
            found=when[0] if when else None,
            nz_upset=float(np.abs(r["nz"] - 1)[first].max()),
            bend_change=float(np.abs(r["bend_r"] - r["bend_r"][0])[first].max()),
            in_control=r["ok"],
        )
    return out


# ---- 4. random robustness ----
RANGES = dict(np_shift=(-0.03, 0.08), cg_shift=(-0.01, 0.01), lift_scale=(0.9, 1.1), control_scale=(0.85, 1.15))
NOISE = dict(alpha=0.15, alpha_vane=0.15, q=0.15, p=0.3, r=0.15, nz=0.02, ny=0.005)  # rms at 80 Hz, assumed
BIAS = dict(alpha=0.5, q=0.1, p=0.2, r=0.1, nz=0.03, ny=0.005)  # assumed
DELAY = 1 / RATE  # up to one more frame, assumed


def random_case(seed):
    from f16sim.atmosphere import atmosphere

    g = np.random.default_rng(1000 + seed)
    name, rel = ("baseline", "larger")[seed % 2], bool((seed // 2) % 4)  # relief on in three out of four
    while True:
        alt, mach = float(g.uniform(0, 40000)), float(g.uniform(0.35, 1.5))
        if 100 <= 0.5 * atmosphere(alt)[0] * (mach * atmosphere(alt)[1]) ** 2 <= 2000:
            break
    kw = {k: float(g.uniform(*v)) for k, v in RANGES.items()}
    return dict(
        seed=seed,
        aircraft=name,
        relief=rel,
        alt=alt,
        mach=mach,
        fuel=float(g.uniform(0.1, 1.0)),
        H=float(g.uniform(30, 350)),
        sign=int(g.choice([-1, 1])),
        nz_step=float(g.uniform(0.5, 3.0)),
        roll=float(g.uniform(20, 150)),
        delay=float(g.uniform(0, DELAY)),
        noise=float(g.uniform(0, 1.5)),
        gust_at=float(g.uniform(200, 1500)),
        **kw,
    )


@lru_cache
def limits(name):
    c = stage5(name)
    return dict(
        bend_up=max(k["net_M"] for k in c),
        bend_down=min(k["net_M"] for k in c),
        twist_up=max(k["net_T"] for k in c),
        twist_down=min(k["net_T"] for k in c),
    )


def random_job(c):
    from .plant import Aircraft, Plant

    p = Plant(Aircraft(c["aircraft"], fuel=c["fuel"], **{k: c[k] for k in RANGES}))
    tr = p.trim(c["alt"], c["mach"])
    if tr.residual > 1e-3:
        return dict(c, trimmed=False)
    g = np.random.default_rng(c["seed"])
    bias = {k: v * float(g.uniform(-1, 1)) for k, v in BIAS.items()}
    bias["alpha_vane"] = bias["alpha"]

    def sense(y):
        for k, s in NOISE.items():
            y[k] = y[k] + bias[k] + c["noise"] * s * float(g.standard_normal())
        return y

    r = fly(
        p,
        law(c["aircraft"], c["relief"], weight=p.ac.weight),
        tr,
        6.0,
        doublet(c["nz_step"], c["roll"], 0.5),
        bump(c["H"], c["sign"] * cfr_gust(c["H"], c["alt"]), c["gust_at"]),
        sense=sense,
        commands=Commands(tr.cmd, all_delay=c["delay"]),
    )
    n, lim = numbers(r), limits(c["aircraft"])
    tsize = lambda t: float(np.abs(t).max() / max(lim["twist_up"], -lim["twist_down"]))
    share = max(n["bend_up"] / lim["bend_up"], n["bend_down"] / lim["bend_down"])
    tw = np.r_[r["twist_r"], r["twist_l"]]
    end = r["t"] > 5
    calm = float(np.ptp(r["nz"][end])) if end.any() else 99.0
    over = [
        k
        for k, bad in dict(
            lost=not r["ok"],
            g=n["nz_max"] > 9.45 or n["nz_min"] < -3.3,
            alpha=n["alpha"] > 27,
            sideslip=n["beta"] > 10,
            bending=share > 1,
            twist=max(tw.max() / lim["twist_up"], tw.min() / lim["twist_down"]) > 1,
            oscillation=calm > 1.0,
        ).items()
        if bad
    ]
    return dict(
        c,
        trimmed=True,
        over=over,
        bend_share=share,
        twist_size_share=tsize(tw),
        twist_share=float(max(tw.max() / lim["twist_up"], tw.min() / lim["twist_down"])),
        nz_max=n["nz_max"],
        nz_min=n["nz_min"],
        alpha_max=n["alpha"],
        beta_max=n["beta"],
        nz_swing_last_second=calm,
    )


def check_random(n=200, ex=None):
    rows = list((ex.map if ex else map)(random_job, [random_case(i) for i in range(n)]))
    ok = [r for r in rows if r["trimmed"]]
    count = {
        k: sum(k in r["over"] for r in ok)
        for k in ("lost", "g", "alpha", "sideslip", "bending", "twist", "oscillation")
    }
    w = lambda k: [
        {i: (round(v, 3) if isinstance(v, float) else v) for i, v in r.items()}
        for r in sorted(ok, key=lambda r: -r[k])[:4]
    ]
    return dict(
        runs=n,
        flown=len(ok),
        not_trimmed=n - len(ok),
        ranges=RANGES,
        noise_rms=NOISE,
        bias=BIAS,
        extra_delay_s=DELAY,
        status="noise, bias, delay and cg range assumed here",
        exceeded=count,
        worst_bending=w("bend_share"),
        worst_twist=w("twist_share"),
        worst_oscillation=w("nz_swing_last_second"),
        worst_sideslip=w("beta_max"),
        flagged=[r for r in ok if r["over"]],
    )


# ---- run ----
def physics():
    B = ("baseline", "larger")
    return dict(
        forces=check_forces(),
        motion=[check_motion(n, h, m) for n in B for h, m in ((10000, 0.3), (10000, 0.9), (40000, 1.4))],
        trim={n: check_trim(n) for n in B},
        linear=[
            check_linear(n, h, m, z)
            for n in B
            for h, m, z in ((10000, 0.45, 1), (10000, 0.9, 1), (30000, 0.9, 1), (40000, 1.4, 1), (10000, 0.9, 4))
        ],
        static_margin={n: check_margin_static(n) for n in B},
        signs={n: check_signs(n) for n in B},
        bending={n: check_bending(n) for n in B},
        gust=[check_gust(n, *a) for n in B for a in ((30.0, 0.8, 1000), (30.0, 0.6, 10000), (30.0, 1.4, 40000))],
        time_step={f"{n} M{m} {h} ft": check_dt(n, h, m) for n in B for h, m in ((1000, 0.8), (40000, 1.4))},
    )


def load_relief(ex):
    return check_relief(ex) | dict(
        information=check_information(),
        vane=check_vane(),
        turns={n: check_turns(n) for n in ("baseline", "larger")},
        monitor=check_monitor(ex),
        vane_faults=check_vane_faults(),
    )


def main(argv):
    parts = argv or ["physics", "margins", "relief", "random"]
    out = json.loads(FILE.read_text()) if FILE.exists() else {}
    with ProcessPoolExecutor(WORKERS) as ex:
        for k in parts:
            out[k] = dict(
                physics=physics,
                margins=lambda: check_margins(ex=ex) | dict(in_rough_air=check_gust_margins(ex)),
                relief=lambda: load_relief(ex),
                random=lambda: check_random(ex=ex),
            )[k]()
            FILE.write_text(json.dumps(out, indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x)))
            print(k, "done", flush=True)
    return out


if __name__ == "__main__":
    main(sys.argv[1:])
