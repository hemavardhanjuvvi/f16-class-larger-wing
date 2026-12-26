# Stage 1: baseline flight model

**Result: pass.** The simulation reproduces NASA's F-16 trim to within 0.02% (the plan allowed 2%) and NASA's
recorded flight paths to within 1 ft. 56 automated tests pass.

## 1. What was built

| Part | What it does |
|---|---|
| `f16sim/dynamics.py` | Six-degree-of-freedom motion over a flat Earth (design work) or a rotating, ellipsoidal Earth (NASA comparison) |
| `f16sim/models.py` | Two aircraft: NASA's check-case model, used only for verification, and **our baseline**, built from the full NASA TP-1538 wind-tunnel tables |
| `f16sim/trim.py`, `modes.py` | Level-flight trim, linear model, stability modes |
| `f16sim/nasa_cases.py`, `jsbsim_check.py` | The comparisons below |

## 2. Check against NASA

Trim at 10,013 ft and 565.7 ft/s, with the centre of gravity (CG) at 25% of mean chord:

| | NASA | This project |
|---|---|---|
| Pitch angle | 2.6538° | 2.6542° |
| Tail angle | -3.2410° | -3.2412° |
| Throttle | 13.902% | 13.901% |

Largest path difference from NASA over the whole flight:

| Case | Length | Horizontal | Altitude | For scale: NASA's own simulators 4 and 5 differ by |
|---|---|---|---|---|
| 11: level, subsonic | 180 s | 0.002 ft | 0.001 ft | 4.0 ft |
| 12: level, supersonic | 180 s | 0.003 ft | 0.002 ft | 7.5 ft |
| 13.1: 100 ft climb on autopilot | 60 s | 0.17 ft | 0.11 ft | 2.3 ft in the first 20 s |
| 13.3: 15° turn on autopilot | 240 s | 0.84 ft | 0.03 ft | 5.4 ft in the first 30 s |

Differences are against NASA simulator 5. NASA's report sets simulator 2 aside for F-16 cases, so it is not used.
In cases 13.1 and 13.3 the autopilot uses our trim values as its reference, as simulator 5 does.

![Bank angle and heading in the 15 degree turn](img/turn.png)

NASA's 144 aerodynamic and 54 engine check values embedded in the model files are also met.
**What this proves:** the equations, atmosphere, gravity and solver are right. It does not test our own aero tables.

## 3. Checking our aero tables against the printed NASA report

The digital copy we started from (F16Model.jl, MIT licence) **does not match NASA's printed report**. I compared it
with the page scans and corrected it:

| Problem in the digital copy | Effect if left | Fix |
|---|---|---|
| Side-force, roll and yaw tables include the wind-tunnel model's left-right asymmetry; NASA's printed tables have it removed | Aircraft drifts sideways in straight flight | Removed, as NASA did |
| Roll, pitch and yaw damping (`Clp`, `Cmq`, `Cnp`, `Cnr`) differ, from 10° angle of attack upwards for `Cnp` | Wrong damping; roll damping even changes sign at 45° | Replaced with the printed values |

After the fix, 12,786 of 13,034 two-dimensional table values (98%) were read from the scans, and all of them agree.
A program read the digits and I judged 351 unclear ones by eye. The other 248 could not be read automatically.
All 21 damping and correction curves in use, and all 90 thrust values, also agree.

**Two open points in NASA's report itself**
- `Cm` with flap up at 25° angle of attack and -6° sideslip prints -0.1607 where its neighbours suggest about -0.06. It is
  probably a misprint. I kept it as printed: the flap is fully down at that angle, so the value is multiplied by zero.
- Table III lists an aileron-yaw correction (`ΔCn,δa`) that the report's equations never use. I followed the equations. If it
  should be included, yaw from aileron changes by up to about a third near 10° angle of attack. **Revisit in stage 6.**

## 4. Our baseline compared with other models

At the NASA condition our fuller tables give pitch 2.69°, tail -2.90° and throttle 13.84%. The tail angle is 11% smaller
than NASA's check case because that case uses a simplified version of the data.

**JSBSim**, an independent simulator, has its own F-16. Both were trimmed at the same weight, CG and flap angle:

![Trim angle of attack, tail angle and thrust against airspeed](img/jsbsim.png)

| | Agreement, 300 to 650 ft/s | Why it differs |
|---|---|---|
| Angle of attack | Within 0.7° | Lift within 10% |
| Tail angle | Within 1.2° | JSBSim has no pitching moment from the leading-edge flap. Ours jumps where JSBSim's flap moves from 15° to 0 |
| Thrust needed | JSBSim up to 37% higher | JSBSim has more drag at small angles (below) |

![Drag coefficient against angle of attack](img/drag.png)

Our drag agrees with NASA's check-case model up to 5°. JSBSim is the outlier, so I kept NASA's data. Above 5° the check-case
curve is lower, probably because it has the flap deflection built in while ours is shown with the flap up.

## 5. How the baseline flies

At 10,000 ft and 502 ft/s, with no flight computer:

| CG (% of mean chord) | Pitch behaviour |
|---|---|
| 30% | Stable: 4.6 s oscillation, well damped |
| **35% (design)** | Slightly unstable: a disturbance doubles in 11 s |
| 38% | Unstable: doubles in 1.1 s |

This is the F-16's known relaxed stability, and it is why stage 6 needs a stability controller. The sideways oscillation
has a 2.5 s period with light damping (0.13).

## 6. Limits

- Aero data is low-speed only, with no Mach effects. Do not use it for fast flight. Stage 4 addresses this.
- Valid for angles of attack from -20° to 45°. Speed brake and deep-stall terms are left out.
- The engine responds instantly and the control surfaces move instantly. Stage 6 adds both.
- A time step of 0.01 s is accurate to about 0.00001 ft over 10 s for smooth inputs. Sudden steps cost accuracy (0.8 ft in one
  test), so the autopilot must hold its command constant within each step.

## 7. Repeat the checks

| Command | What it does |
|---|---|
| `.venv/Scripts/python -m pytest` | All tests, about 1 minute |
| `.venv/Scripts/python -m f16sim.nasa_cases` | NASA comparison |
| `.venv/Scripts/python -m f16sim.jsbsim_check` | JSBSim comparison |
| `.venv/Scripts/python tools/check_tables.py docs` | Reads the NASA scans again; takes several minutes |
