"""Stage 6: flight control for the F-16 and the larger wing. This file is the contract between the modules.

Units: ft, slug, s, lb; angles and surface positions in DEGREES, body rates p q r in DEG/S, load factor in g. Aircraft names: "baseline", "larger".
Signs as in f16sim/models.py: tail (symmetric) and flap (both flaperons together) trailing edge down +; aileron + rolls LEFT; rudder + is trailing edge left.
alpha seen by the wing includes gusts. nz is + up, 1 in level flight, at the centre of gravity (pilot station: nz_pilot).

plant.py    Aircraft(name, fuel=0.5, np_shift=0.0, cg_shift=0.0, lift_scale=1.0, control_scale=1.0)
                geometry, mass, inertia (data/stage5_weight.json for the larger wing), aero from Mach 0.2 to 1.6, engine; np_shift, cg_shift are fractions
                of mean chord, aft +, for uncertainty runs. Reads a prebuilt table (data/stage6_aero.npz), so importing is fast.
            Plant(aircraft)
                .trim(alt, mach, nz=1.0, gamma=0.0) -> Trim(x, cmd, outputs, residual)       nz above 1: steady level turn or pull-up, see docstring
                .linear(trim) -> dict(A, B, C, D, states, inputs, outputs)                   rigid body only, surface POSITIONS as inputs, plus gust input "wg" (ft/s, up +)
                .reset(trim);  .step(cmd, gust, dt) -> outputs                               cmd = dict(tail, flap, aileron, rudder, throttle) COMMANDS; actuators and engine lag inside
                                                                                             gust = (ug, vg, wg) ft/s in earth axes, wg up +
                outputs: dict(t, V, mach, qbar, qc, alt, alpha, beta, p, q, r, nz, ny, nz_pilot, phi, theta, psi, gamma, course, north, east, hdot, thrust,
                              tail, flap, aileron, rudder, lef, power,
                              bend_r, bend_l, twist_r, twist_l)       net wing-root bending (up +) and twist (nose up +), ft-lb, at buttline 41.5 in, air load less wing weight x nz
            ACT = dict(tail=dict(pos, rate, tau), ...)                limits from data/autopilot.yaml
gust.py     one_minus_cosine(H, Uds)(t, V); Dryden turbulence (seeded); step and sine; each is a function gust(t, outputs) -> (ug, vg, wg)
law.py      Law(aircraft, relief=True, rate=80)                        inner loops: one gain schedule for each aircraft
                .reset(trim_or_outputs, cmd);  .step(outputs, pilot) -> cmd
                pilot = dict(nz=g command, roll_rate=deg/s, sideslip=0, throttle=percent)
                .linear(alt, mach) -> controller matrices for margins; g and angle-of-attack limits; anti-windup
relief.py   Relief: symmetric flaperon (and tail) commands that cut wing-root bending in gusts and hard turns; used by Law when relief=True
margins.py  loop-at-a-time gain and phase margins at each actuator across the envelope, actuators, delay and wing bending mode included; uncertainty runs
guide.py    Guide(aircraft): height, speed, heading, waypoint and g-turn modes that produce pilot commands; missions
evaluate.py closed-loop runs and numbers for gust, manoeuvre and mission tests -> data/stage6_results.json
Data: data/autopilot.yaml holds every requirement, limit and assumption, each with a source or the word assumed.
"""
