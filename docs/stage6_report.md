# Stage 6: autopilot

**Result: load relief cuts the largest wing bending in a standard gust by 15% or more at 7 of 10 test conditions.** Below
Mach 1 the cut is 15% to 19% on the larger wing and 14% to 17% on the F-16. At Mach 1.4 it is only
6% and 6%, which misses the target.

**The stability target is met in most of level flight, not everywhere.** The target is 6 dB and 45°. With relief on, 2 of 62
level points fall short on the F-16 and 4 of 62 on the larger wing. The lowest values there are 6.4 dB and
43°. Hard turns are listed separately in section 2.

**The wing has been made thicker for fast rolls.** Stage 5 left out the load that rolling itself puts on the wing. The stage 5 wing went up to
1.37 times its buckling limit when rolling at 240° a second in a 7.2 g pull. You chose thicker skin and webs. The new larger wing passes all 61
load cases on the design mesh and adds 38 lb to the aircraft. Section 4 has the details. The F-16 wing in the tables is still the stage 5 one.

**Control was still lost in 2 flights of the separate check:** 1 of 200 with random errors in the aircraft data, and 1 of 12 with violent
stick pumping (−1 to 7 g, 0.8 times a second) in severe turbulence at 35,000 ft.

![A gust with and without load relief](img/ap_gust.png)

## 1. Against the target

PLAN.md asks for at least 15% lower peak wing-root bending in a standard gust, with margins of 6 dB and 45°. PLAN.md does not define the
standard gust. I used the civil transport rule 14 CFR 25.341: a smooth gust that takes 30 to 350 ft to reach its peak, 56 ft/s at sea
level and less higher up. It is a public yardstick here, not a legal requirement.

| Target | Result | Met? |
|---|---|---|
| 15% off the largest peak, over all gust lengths | 7 of 10 conditions | **Partly** |
| 15% at every single gust length | 0 of 10 conditions | **No** |
| 6 dB and 45°, level flight, points that fall short | F-16 2 of 62, larger wing 4 of 62 | **Partly** |
| 6 dB and 45°, turns of 2 to 7 g, points that fall short | F-16 4 of 6, larger wing 5 of 6 | **Partly** |

The first row is the usual way to state gust loads, because the largest peak is what sizes a wing. The second is harder. Very short gusts
pass before the flaperons can move far, so relief does little for them.

**What the autopilot does.** It runs 80 times a second, with NASA's published actuator and sensor lags.

- **Holds the aircraft steady.** Without it both aircraft are unstable in pitch below Mach 1. The pilot commands g and roll rate.
- **Keeps limits.** 9 g and −3 g (less at low speed), about 25° angle of attack, and less roll rate at high angle of attack.
- **Relieves gusts.** A vane at the nose feels a gust about 20 ft before the wing does. Both flaperons move up to spill lift, and the
  tail cancels part of the pitching this causes. Roll control takes priority over the same surfaces.
- **Flies missions.** Outer loops hold height, speed, course and turns, and keep the aircraft under 800 knots.

## 2. Can you trust it?

**Stability margins.** One loop is broken at a time, at 62 level-flight points and 6 turns for each aircraft.

|  | Load relief | Lowest gain margin | Lowest phase margin | Points under 6 dB or 45° |
|---|---|---|---|---|
| F-16, level flight | off | 6.4 dB (Mach 0.3, 0 ft) | 44° (Mach 1.6, 30,000 ft) | 2 of 62 |
| F-16, level flight | on | 6.4 dB (Mach 0.3, 0 ft) | 44° (Mach 1.6, 30,000 ft) | 2 of 62 |
| F-16, turns, 2 to 7 g | off | 0.5 dB (Mach 0.9, 10,000 ft, 7 g) | 2° (Mach 0.9, 10,000 ft, 7 g) | 3 of 6 |
| F-16, turns, 2 to 7 g | on | 2.0 dB (Mach 1.2, 20,000 ft, 5 g) | 13° (Mach 1.2, 20,000 ft, 5 g) | 4 of 6 |
| Larger wing, level flight | off | 6.4 dB (Mach 0.3, 5,000 ft) | 43° (Mach 1.6, 30,000 ft) | 4 of 62 |
| Larger wing, level flight | on | 6.4 dB (Mach 0.3, 5,000 ft) | 43° (Mach 1.6, 30,000 ft) | 4 of 62 |
| Larger wing, turns, 2 to 7 g | off | 1.2 dB (Mach 0.9, 10,000 ft, 7 g) | 8° (Mach 0.9, 10,000 ft, 7 g) | 3 of 6 |
| Larger wing, turns, 2 to 7 g | on | 0.6 dB (Mach 1.2, 20,000 ft, 5 g) | 4° (Mach 1.2, 20,000 ft, 5 g) | 5 of 6 |

Read the turn rows with care. Their lowest values belong to a slow drift in the turn, not to the fast motions, and they change with the
spacing of the frequencies tested.

![Margins across the flight range](img/ap_margins.png)

**With wrong data.** Neutral point from 4% forward to 8% aft, lift ±10%, control power ±15%, in every combination, relief on. The aim here
is lower, 4.5 dB and 30°.

|  | Runs | Unstable | Lowest gain margin | Lowest phase margin | Under 4.5 dB or 30° |
|---|---|---|---|---|---|
| F-16, level flight | 496 | 0 | 3.1 dB (Mach 0.9, 10,000 ft) | 38° (Mach 1, 5,000 ft) | 17 |
| F-16, turns | 48 | 0 | 0.0 dB (Mach 1.2, 20,000 ft, 5 g) | 0° (Mach 1.2, 20,000 ft, 5 g) | 24 |
| Larger wing, level flight | 496 | 0 | 1.8 dB (Mach 0.9, 0 ft) | 33° (Mach 1, 0 ft) | 34 |
| Larger wing, turns | 48 | 0 | 0.3 dB (Mach 1.2, 20,000 ft, 5 g) | 1° (Mach 1.2, 20,000 ft, 5 g) | 26 |

**Random errors.** 200 flights with random aircraft, sensor and delay errors, each with a sharp manoeuvre and a gust. Control
was lost in 1. The sensor noise and offsets are my assumptions.

| 200 random flights | Flights |
|---|---|
| Control lost | 1 |
| g outside −3.3 to 9.45 | 2 |
| Angle of attack over 27° | 1 |
| Sideslip over 10° | 0 |
| Bending over the stage 5 limit | 0 |
| Twist over the stage 5 limit in its direction | 4 |
| g still moving by more than 1 in the last second | 0 |
| Highest bending, share of limit | 0.72 |
| Largest sideslip | 8.9° |

**A separate check.** A second flight loop, with its own gust and sensor code, repeats the main results. It shares the aircraft model and
the control law, so it can find mistakes in the testing but not in the aerodynamic data.

| Margins against the separate time-domain check | Compared | Median gap | Largest gap | Over 1 dB or 5° |
|---|---|---|---|---|
| Gain up, dB, margins.py | 60 | 0.03 | 0.16 | 0 |
| Gain up, dB, slopes at the trim point | 60 | 0.00 | 0.14 | 0 |
| Gain down, dB, margins.py | 21 | 0.30 | 2.23 | 6 |
| Gain down, dB, slopes at the trim point | 21 | 0.04 | 0.19 | 0 |
| Phase, deg, margins.py | 60 | 0.12 | 60.17 | 2 |
| Phase, deg, slopes at the trim point | 60 | 0.04 | 59.86 | 2 |

| Separate flight loop: cut in the largest peak | Whole load | Gust part |
|---|---|---|
| F-16 M0.6 1000 ft | 16% | 43% |
| F-16 M0.8 1000 ft | 18% | 25% |
| F-16 M0.9 10000 ft | 19% | 31% |
| F-16 M0.85 35000 ft | 15% | 32% |
| F-16 M1.4 40000 ft | 5% | 20% |
| Larger wing M0.6 1000 ft | 18% | 41% |
| Larger wing M0.8 1000 ft | 20% | 30% |
| Larger wing M0.9 10000 ft | 21% | 34% |
| Larger wing M0.85 35000 ft | 16% | 32% |
| Larger wing M1.4 40000 ft | 5% | 19% |

**Wing bending in the loop.** There is no flexible aircraft model. I assumed one lightly damped bending mode, 8 Hz on the larger wing and
10.5 Hz on the F-16, and also moved it from 5 to 14 Hz. The aim is a loop gain 8 dB below 1 at that frequency.

|  | Loop | Least clearance below a gain of 1 | Points under 8 dB |
|---|---|---|---|
| F-16 | tail | 18 dB (Mach 0.9, 0 ft) | 0 of 68 |
| F-16 | flaperons together (load relief) | 15 dB (Mach 1.4, 10,000 ft) | 0 of 68 |
| F-16 | aileron | 29 dB (Mach 1.05, 30,000 ft) | 0 of 68 |
| F-16 | rudder | 26 dB (Mach 0.6, 40,000 ft) | 0 of 68 |
| Larger wing | tail | 11 dB (Mach 0.9, 0 ft) | 0 of 68 |
| Larger wing | flaperons together (load relief) | 8 dB (Mach 1.4, 10,000 ft) | 1 of 68 |
| Larger wing | aileron | 27 dB (Mach 0.9, 30,000 ft, 3 g) | 0 of 68 |
| Larger wing | rudder | 22 dB (Mach 0.45, 30,000 ft) | 0 of 68 |

The relief loop on the larger wing misses that aim at 1 of 68 points; the least clearance is 8 dB. A
negative number means the loop amplifies the bending motion and is stable only because of its timing. The filter that keeps this loop quiet is centred on
each wing's assumed frequency. **Measure the real frequency and reset the filter before flying this.** Off that frequency the clearance is smaller.

**Flying qualities.** The aims are the military level 1 limits for fighters, read in reports that quote MIL-F-8785C, not in the document
itself.

| Level flight, relief off | F-16 | Larger wing | Aim (level 1) |
|---|---|---|---|
| Pitch quickness (CAP), rad/s² per g | 0.04 to 0.62; 19 of 62 inside | 0.04 to 0.53; 19 of 62 inside | 0.28 to 3.6 |
| Pitch damping ratio | 0.68 to 1.16; 62 of 62 inside | 0.70 to 1.22; 62 of 62 inside | 0.35 to 1.3 |
| Pitch delay, s (fitted) | 0.05 to 0.20; 33 of 62 inside | 0.04 to 0.21; 37 of 62 inside | 0.1 at most |
| Roll time constant, s | 0.20 to 0.28; 62 of 62 inside | 0.21 to 0.29; 62 of 62 inside | 1 at most |
| Sideways damping ratio (Dutch roll) | 0.31 to 1.00; 39 of 62 inside | 0.31 to 1.00; 43 of 62 inside | 0.4 at least in combat, 0.19 otherwise |
| Time to 90% of a 9 g command, s, where 9 g is held | 1.15 to 1.35; 28 points | 1.05 to 1.34; 31 points |  |
| Highest g in those pulls | 9.19 | 9.18 | 9 commanded |

Pitch quickness misses its range at 43 of 62 level points on the F-16 and 43 of 62 on the larger wing. It is measured
as the largest pitch acceleration after a step of the stick, for each g commanded. Where 9 g is held, the aircraft still reaches 90% of the
command in 1.05 to 1.35 s.

| 360° roll, full fuel | Peak roll rate | First 90° | 360° | Largest sideslip |
|---|---|---|---|---|
| F-16 | 309°/s | 0.64 s | 1.89 s | 0.8° |
| Larger wing | 311°/s | 0.64 s | 1.85 s | 1.2° |

## 3. Load relief: what works and what does not

**Gusts in level flight**, half fuel. "Whole load" includes the load of level flight. "Gust part" is only what the gust adds.

|  | Flight condition | Largest peak, whole load | Largest peak, gust part | Worst single length, whole load | Worst single length, gust part | Down gusts, gust part |
|---|---|---|---|---|---|---|
| F-16 | Mach 0.6, 1,000 ft | 16% | 27% | 7% (30 ft) | 13% (30 ft) | 29% |
| F-16 | Mach 0.8, 1,000 ft | 17% | 28% | 6% (30 ft) | 11% (30 ft) | 29% |
| F-16 | Mach 0.9, 10,000 ft | 17% | 28% | 6% (50 ft) | 10% (50 ft) | 29% |
| F-16 | Mach 0.85, 35,000 ft | 14% | 30% | 4% (30 ft) | 10% (30 ft) | 33% |
| F-16 | Mach 1.4, 40,000 ft | 6% | 12% | 1% (30 ft) | 1% (30 ft) | 11% |
| Larger wing | Mach 0.6, 1,000 ft | 17% | 28% | 7% (30 ft) | 13% (30 ft) | 31% |
| Larger wing | Mach 0.8, 1,000 ft | 19% | 30% | 6% (30 ft) | 11% (30 ft) | 32% |
| Larger wing | Mach 0.9, 10,000 ft | 19% | 30% | 6% (30 ft) | 11% (30 ft) | 32% |
| Larger wing | Mach 0.85, 35,000 ft | 15% | 31% | 4% (30 ft) | 10% (30 ft) | 33% |
| Larger wing | Mach 1.4, 40,000 ft | 6% | 11% | 1% (30 ft) | 1% (30 ft) | 11% |

![Peak bending against gust length](img/ap_gust_length.png)

- **It works best below Mach 1 on medium and long gusts.**
- **It is weak above Mach 1.** The flaperons carry much less lift there and they twist the wing nose up.
- **It does little for 30 ft gusts.** The flaperons are limited to 80° a second.
- **The aircraft rebounds after an upward gust.** With relief off the load factor swings down as far as −2.9 g (Larger wing, Mach 0.8, 1,000 ft, 350 ft gust); with relief on,
  −2.1 g (Larger wing, Mach 0.8, 1,000 ft, 350 ft gust). The control law causes this by pushing the nose down against the gust.
- **It depends on a fast vane at the nose.** The filter assumed is 0.02 s. NASA's F-16 angle-of-attack signal has 0.1 s, which is fine for
  stability and too slow for this. The table shows what the same law does without the early warning.

| Cut in whole peak load, nose vane / no nose vane |  | 30 ft gust | 100 ft gust | 200 ft gust | 350 ft gust |
|---|---|---|---|---|---|
| F-16 | Mach 0.8, 1,000 ft | 6% / 1% | 20% / 13% | 37% / 31% | 36% / 34% |
| F-16 | Mach 0.85, 35,000 ft | 4% / 1% | 15% / 10% | 27% / 24% | 26% / 25% |
| Larger wing | Mach 0.8, 1,000 ft | 6% / 1% | 20% / 14% | 36% / 31% | 35% / 33% |
| Larger wing | Mach 0.85, 35,000 ft | 4% / 1% | 16% / 11% | 28% / 24% | 27% / 26% |

**Hard turns.** PLAN.md asked for relief in hard turns too. **In a steady turn it does almost nothing, so I left that part switched off.**
At constant g the wing must carry the same lift. Holding the flaperons up only moves some of it inboard: 5% to 6% less bending
at 9 g and Mach 0.9 at sea level, by hand calculation, for more drag and with no travel left for a gust. The relief therefore acts only on
gusts met during a turn, where the largest peak falls by 5% to 10%.

|  | Flight condition | Largest peak, whole load | Largest peak, gust part | Worst single length, whole load | Worst single length, gust part | Share of stage 5 limit, off | on |
|---|---|---|---|---|---|---|---|
| F-16 | Mach 0.9, 10,000 ft, 5 g turn | 8% | 25% | 0% (30 ft) | 2% (30 ft) | 0.68 | 0.63 |
| F-16 | Mach 0.9, 10,000 ft, 7.2 g turn | 5% | 22% | −0% (30 ft) | −0% (30 ft) | 0.87 | 0.82 |
| F-16 | Mach 0.9, 1,000 ft, 5 g turn | 8% | 24% | 1% (30 ft) | 2% (30 ft) | 0.77 | 0.71 |
| F-16 | Mach 0.9, 1,000 ft, 7.2 g turn | 6% | 21% | 0% (30 ft) | 1% (30 ft) | 0.96 | 0.90 |
| Larger wing | Mach 0.9, 10,000 ft, 5 g turn | 8% | 26% | 1% (30 ft) | 2% (30 ft) | 0.69 | 0.63 |
| Larger wing | Mach 0.9, 10,000 ft, 7.2 g turn | 6% | 23% | 0% (30 ft) | 1% (30 ft) | 0.86 | 0.81 |
| Larger wing | Mach 0.9, 1,000 ft, 5 g turn | 10% | 26% | 1% (30 ft) | 2% (30 ft) | 0.80 | 0.72 |
| Larger wing | Mach 0.9, 1,000 ft, 7.2 g turn | 7% | 24% | 0% (30 ft) | 1% (30 ft) | 0.96 | 0.89 |

![Gusts in hard turns](img/ap_turn_gusts.png)

**Turbulence.** Moderate, five random 60-second flights for each row. Bending varies 14% to 16% less with relief on.

|  | Flight condition | Bending, relief off, ft-lb rms | Relief on | Cut | Load factor off / on, rms | Flaperon movement, rms |
|---|---|---|---|---|---|---|
| F-16 | Mach 0.8, 1,000 ft | 9,194 | 7,723 | 16% | 0.34 / 0.29 g | 0.4° |
| F-16 | Mach 0.85, 35,000 ft | 2,628 | 2,234 | 15% | 0.10 / 0.09 g | 0.3° |
| Larger wing | Mach 0.8, 1,000 ft | 14,067 | 11,838 | 16% | 0.42 / 0.36 g | 0.4° |
| Larger wing | Mach 0.85, 35,000 ft | 3,989 | 3,410 | 14% | 0.12 / 0.11 g | 0.3° |

![Turbulence](img/ap_turbulence.png)

**What was tried and dropped.** An earlier version also fed back the aircraft's own motion. It cut long gusts further, but took up to 7 dB
and 18° from the margins.

**What it does not change:** the wing. Stage 5 sized it without load relief, and that should stay so. The relief can fail.

## 4. Manoeuvres and limits

Each run is compared with the largest stage 5 limit load on the same aircraft, both less the weight of the wing. 1.00 is the limit.

| Manoeuvre |  | Load factor | Highest angle of attack | Bending, relief on | Bending, relief off | Twist, same direction | Twist, size only |
|---|---|---|---|---|---|---|---|
| 9 g pull, Mach 0.9, 1,000 ft | F-16 | 1.0 to 9.0 g | 5.5° | 0.84 | 0.84 | 0.74 | 0.41 |
| 9 g pull, Mach 0.9, 1,000 ft | Larger wing | 1.0 to 9.0 g | 4.5° | 0.80 | 0.80 | 0.61 | 0.43 |
| 9 g pull, Mach 1.2, 20,000 ft | F-16 | 0.9 to 9.2 g | 12.1° | 0.88 | 0.88 | 0.39 | 0.39 |
| 9 g pull, Mach 1.2, 20,000 ft | Larger wing | 0.9 to 9.2 g | 10.4° | 0.84 | 0.84 | 0.36 | 0.36 |
| −3 g push, Mach 0.9, 10,000 ft | F-16 | −2.9 to 1.0 g | −0.0° | 0.77 | 0.77 | 0.67 | 0.67 |
| −3 g push, Mach 0.9, 10,000 ft | Larger wing | −2.8 to 1.0 g | −0.2° | 0.70 | 0.70 | 0.61 | 0.61 |
| 360° roll, Mach 0.9, 10,000 ft | F-16 | 0.5 to 1.7 g | 0.8° | 0.27 | 0.27 | 0.49 | 0.49 |
| 360° roll, Mach 0.9, 10,000 ft | Larger wing | 0.1 to 2.4 g | 1.1° | 0.33 | 0.33 | 0.64 | 0.49 |
| Bank 60° to 60°, Mach 0.9, 10,000 ft | F-16 | 1.0 to 2.0 g | 0.9° | 0.25 | 0.25 | 0.35 | 0.35 |
| Bank 60° to 60°, Mach 0.9, 10,000 ft | Larger wing | 1.0 to 2.0 g | 0.7° | 0.27 | 0.27 | 0.37 | 0.37 |
| 7.2 g pull with full roll, Mach 0.9, 1,000 ft | F-16 | 1.0 to 8.2 g | 4.6° | 0.78 | 0.78 | **1.63** | 0.46 |
| 7.2 g pull with full roll, Mach 0.9, 1,000 ft | Larger wing | 1.0 to 7.7 g | 3.4° | 0.72 | 0.72 | **1.56** | 0.46 |
| Full aft stick, Mach 0.45, 15,000 ft | F-16 | 0.9 to 3.7 g | 24.1° | 0.22 | 0.22 | 0.75 | 0.20 |
| Full aft stick, Mach 0.45, 15,000 ft | Larger wing | 0.9 to 4.2 g | 24.2° | 0.24 | 0.24 | 0.94 | 0.22 |
| The same with full roll | F-16 | 0.9 to 3.7 g | 22.2° | 0.23 | 0.23 | 0.79 | 0.21 |
| The same with full roll | Larger wing | 0.9 to 4.2 g | 22.4° | 0.24 | 0.24 | 0.97 | 0.23 |
| Full aft stick at approach speed, 500 ft | F-16 | 0.9 to 2.0 g | 23.8° | 0.11 | 0.10 | 0.26 | 0.07 |
| Full aft stick at approach speed, 500 ft | Larger wing | 0.9 to 1.9 g | 23.8° | 0.10 | 0.09 | 0.30 | 0.07 |

![Manoeuvres](img/ap_manoeuvres.png)

- **Bending:** the highest share is 0.88. Runs over the limit, relief on or off: 0.
- **Twist in a rolling pull:** up to 1.63 times the stage 5 value in the same direction, nose up. Stage 5 left out the
  twist that comes from the roll itself. Compared by size alone, against the much larger nose-down limit, the highest is
  0.67.
- **Relief can add load when nothing is wrong.** The largest increase in still air is 1% of the limit (Full aft stick at approach speed, 500 ft, F-16).
- **Angle of attack:** the highest reached is 24°.
- Air loads at high angle of attack leave out buffet, so the full-aft-stick rows say more about control than about load.

**The stage 5 wing under the new loads.** The same strength checks as in stage 5, for the loads it left out. 1.00 is at the limit.

|  | Check | Stage 5 cases | 7.2 g rolls | 9 g with relief | flown rolling pull-up | flown roll reversal | flown turn with gust |
|---|---|---|---|---|---|---|---|
| F-16 | Yield, limit load | 0.92 | 0.92 | 0.73 | 0.82 | 0.90 | 0.72 |
| F-16 | Tension, 1.5 × limit | 0.78 | 0.85 | 0.80 | 0.76 | 0.84 | 0.77 |
| F-16 | Compression, 1.5 × limit | 0.86 | 0.86 | 0.72 | 0.77 | 0.85 | 0.70 |
| F-16 | Shear, 1.5 × limit | **1.00** | **1.12** | 0.90 | **1.00** | **1.11** | 0.87 |
| F-16 | Panel buckling, 1.5 × limit | 0.99 | **1.26** | **1.12** | **1.12** | **1.23** | 0.99 |
| F-16 | Durability, limit load | 1.00 | **1.06** | **1.03** | 0.93 | **1.03** | 0.99 |
| Larger wing | Yield, limit load | 0.83 | **1.04** | 0.78 | 0.93 | **1.00** | 0.73 |
| Larger wing | Tension, 1.5 × limit | 0.78 | 0.96 | 0.79 | 0.86 | 0.93 | 0.79 |
| Larger wing | Compression, 1.5 × limit | 0.82 | 0.97 | 0.72 | 0.87 | 0.94 | 0.70 |
| Larger wing | Shear, 1.5 × limit | 0.98 | **1.27** | 0.95 | **1.14** | **1.23** | 0.89 |
| Larger wing | Panel buckling, 1.5 × limit | 0.95 | **1.37** | **1.14** | **1.23** | **1.32** | **1.04** |
| Larger wing | Durability, limit load | 0.99 | **1.13** | **1.01** | **1.02** | **1.08** | **1.01** |

Values over the limit: 25 of 60. The highest is 1.37 (Panel buckling, 1.5 × limit, 7.2 g rolls, Larger wing). Any value over 1.00 means that part of the skin or webs must
be made thicker before the wing can fly that case.

**The new wing.** `python -m structures.resize` sizes the box again with the stage 6 cases added to those of stage 5. The table above is the old
wing; this one is the larger wing after the change.

| Larger wing, highest share of the limit | Stage 5 wing | New wing |
|---|---|---|
| Yield, limit load | 1.04 | 0.83 |
| Tension, 1.5 × limit | 0.96 | 0.78 |
| Compression, 1.5 × limit | 0.97 | 0.82 |
| Shear, 1.5 × limit | 1.27 | 0.97 |
| Panel buckling, 1.5 × limit | 1.37 | 0.94 |
| Durability, limit load | 1.13 | 0.98 |

- **Where the metal goes:** mostly the outer 40% of the span. The upper skin there grows by up to 0.020 in, the lower skin near the front by up
  to 0.030 in, and the outermost front spar web from 0.060 to 0.080 in. A few inner skins change by 0.005 to 0.010 in, up or down.
- **Weight:** 38 lb for both wings, so the empty weight goes from 16,603 to 16,641 lb. Of that, 13 lb is the three thicker webs stage 5 had
  already found but not counted. The range given in stage 5, about −210 to +380 lb around the central value, still applies.
- **Performance:** every measure changes by 0.3% or less.
- **Whole-wing buckling:** 1.75 times limit load on the two finest meshes, against 1.5 needed.
- **Fine mesh:** averaged over one design-mesh element, everything passes except durability, which is 3% to 4% over at the wing root and 6% to 8% over
  beside the bolts. Stage 5 had the same (5% and 8%). Without averaging, small spots are higher, up to 1.5 beside the bolts and 1.6 for one
  panel edge near the tip. The joint details in stage 7 must deal with these.
- **Heavier aircraft:** the loads were worked out for an aircraft 1.3% lighter. The wing was sized with 2% in hand for this.
- **Not repeated:** the autopilot tests. They use the stage 5 weight, 0.2% lower.
- **F-16:** its wing, sized the same way for comparison, needs almost no extra weight: 3 lb a side before fasteners. It ends exactly at its shear limit.

## 5. Failures

The aircraft has full fuel. Each cell is the worst of three flight conditions.

| Worst of three flight conditions: bending share of limit; bank | F-16, 350 ft gust | Larger wing, 350 ft gust | F-16, 9 g pull | Larger wing, 9 g pull |
|---|---|---|---|---|
| Nothing fails, relief on | 0.23; 0° | 0.26; 0° | 0.78; 0° | 0.74; 0° |
| Relief switched off | 0.38; 0° | 0.40; 0° | 0.78; 0° | 0.74; 0° |
| Nose vane jumps up 10° | 0.38; 0° | 0.40; 0° | 0.78; 0° | 0.74; 0° |
| Nose vane jumps down 10° | 0.38; 0° | 0.40; 0° | 0.78; 0° | 0.74; 0° |
| Nose vane stuck | 0.38; 0° | 0.40; 0° | 0.77; 0° | 0.74; 0° |
| Relief stops at the gust peak | 0.25; 0° | 0.26; 0° |  |  |
| One flaperon jams at the gust peak | 0.31; 67° | 0.29; 69° |  |  |

Control was lost in 0 of 72 runs.

- **The vane has a monitor.** It compares the relief's vane with the angle of attack used for stability. On a jump, a mismatch or a stuck
  reading, relief fades out in 0.2 s and stays off.
- **False alarms:** 0 of 240 flights with a healthy vane, including severe turbulence.
- **Assumed, not tested:** the angle of attack used for stability comes from several voted sensors and stays good. Losing it, or a tail
  actuator, was not run.

| Healthy vane, relief monitor | Flights | Minutes | False alarms | Control lost |
|---|---|---|---|---|
| severe | 48 | 48 | 0 | 0 |
| moderate | 24 | 24 | 0 | 0 |
| design gust | 48 | 4 | 0 | 0 |
| 9 g pull | 12 | 1 | 0 | 0 |
| 9 g pull in severe turbulence | 12 | 1 | 0 | 0 |
| push -3 g | 12 | 1 | 0 | 0 |
| push -3 g in severe turbulence | 12 | 1 | 0 | 0 |
| full roll | 12 | 1 | 0 | 0 |
| full roll in severe turbulence | 12 | 1 | 0 | 0 |
| rolling pull | 12 | 1 | 0 | 0 |
| rolling pull in severe turbulence | 12 | 1 | 0 | 0 |
| stick pumping | 12 | 1 | 0 | 0 |
| stick pumping in severe turbulence | 12 | 1 | 0 | 1 |

**A question left from stage 1.** NASA's report lists a yaw effect of the ailerons that its own equations leave out.

|  | Aileron yaw term of NASA's Table III | Left out, as NASA does | Included |
|---|---|---|---|
| F-16 | 360° roll | 0.8° | 0.7° |
| F-16 | Full aft stick with full roll | 2.7° | 2.7° |
| F-16 | Lowest sideways phase margin, five points | 46° | 46° |
| Larger wing | 360° roll | 1.2° | 1.0° |
| Larger wing | Full aft stick with full roll | 3.3° | 3.3° |
| Larger wing | Lowest sideways phase margin, five points | 23° | 23° |

## 6. Missions

Four simulated flights, relief on. 8 of 8 were flown to the end.

| Mission |  | Finished | Time | Distance | Fuel burned | Top Mach | Height error at the end | Bending, share of limit | Protection used |
|---|---|---|---|---|---|---|---|---|---|
| Climb and cruise | F-16 | yes | 20.3 min | 160 nm | 861 lb | 0.91 | 0 ft | 0.15 | full power: climb cut back to keep speed |
| Climb and cruise | Larger wing | yes | 20.4 min | 161 nm | 921 lb | 0.91 | 0 ft | 0.16 | full power: climb cut back to keep speed |
| Supersonic dash | F-16 | yes | 5.3 min | 61 nm | 1,108 lb | 1.40 | 1 ft | 0.10 | none |
| Supersonic dash | Larger wing | yes | 6.3 min | 74 nm | 1,457 lb | 1.40 | 1 ft | 0.10 | none |
| Turning circuit | F-16 | yes | 2.0 min | 18 nm | 513 lb | 0.93 | 7 ft | 0.68 | full power: climb cut back to keep speed |
| Turning circuit | Larger wing | yes | 1.9 min | 18 nm | 484 lb | 0.93 | 6 ft | 0.65 | full power: climb cut back to keep speed |
| Low-altitude leg in moderate turbulence | F-16 | yes | 2.9 min | 26 nm | 239 lb | 0.81 | 6 ft | 0.23 | none |
| Low-altitude leg in moderate turbulence | Larger wing | yes | 2.9 min | 26 nm | 276 lb | 0.81 | 9 ft | 0.24 | none |

![Missions](img/ap_missions.png)

- **Fuel is for comparing the two aircraft only.** The project has no engine fuel data. I assumed typical values, good to about ±20%.
- **Do not read the supersonic dash as performance.** NASA's thrust table ends at Mach 1. Above that I hold its last value.

## 7. Not covered

- **A flexible wing and flutter.** Still the biggest gap. The stage 5 wing would twist at high g and shed load, and it would change what the
  flaperons do. None of that is here.
- **Buffet and shock stall.** Above 10° angle of attack the effect of Mach number fades out by assumption.
- **High-speed data.** NASA's tunnel data is for low speed. Higher speeds use changes from the stage 4 CFD, tied to NASA's values at
  both ends. Between Mach 0.9 and 1.2 there is no data, only a smooth curve.
- **Flaperon lift** is uncertain by −20% to +80%. The rate of 80° a second is NASA's for roll. Using both flaperons together at that rate
  is my assumption.
- **Assumed values:** delays, sensor noise, vane position and filter, and the bending mode.
- **Real computers:** software faults, spare channels and pilot-in-the-loop trials.

## 8. For you to review

1. **Is relief below Mach 1 enough?** I suggest yes. The target came from standard gusts, and gust loads are lower high up at Mach 1.4.
2. **Should relief stay out of the structural sizing?** I suggest yes, because it can fail and depends on one fast vane.
3. **Accept hard turns without relief?** I suggest yes. The gain is too small to pay for in drag.
4. **Fast rolls at high g:** settled, thicker skin and webs, 38 lb (section 4). Stage 7 uses `data/stage6_wing.json`, and should also leave
   room for a nose vane.
5. **Go on without a flutter analysis?** I suggest yes for a design study, as in stage 5, as long as every report says so.

Next is stage 7, the full CAD: inner structure, moving surfaces, engine and gear spaces, and drawings.

## 9. Files

| Run | Does |
|---|---|
| `python -m autopilot.build_aero` | Aerodynamic tables, about 1 minute, in `data/stage6_aero.npz` |
| `python -m autopilot.law` | Tunes the gains, in `data/stage6_gains.json` |
| `python -m autopilot.margins` | Margins, flying qualities and wrong-data runs, in `data/stage6_margins.json` |
| `python -m autopilot.evaluate` | Gusts, turns, turbulence, manoeuvres and missions, in `data/stage6_results.json`; repeats only what changed |
| `python -m autopilot.failures` | Failures and the aileron yaw term, in `data/stage6_failures.json` |
| `python -m autopilot.crosscheck` | The separate check, in `data/stage6_crosscheck.json` |
| `python -m structures.roll_check` | The stage 5 wings under the new loads, in `data/stage6_roll_check.json` |
| `python -m structures.resize larger`, then `baseline`, then `check` | The new wing, about 1 hour, in `data/stage6_wing.json` |
| `python -m tools.stage6_figures`, `python -m tools.stage6_tables` | Figures, and the tables here; out-of-date results are refused |

Run them in this order: each uses the results above it. Every limit and assumption is in `data/autopilot.yaml`, with its source or the word
"assumed".
