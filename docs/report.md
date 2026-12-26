# An F-16-class jet with a larger wing and gust load relief

**Technical report by [Hemavardhan Juvvi](https://github.com/hemavardhanjuvvi), 2026.** Design study from public data. Unarmed research aircraft, not cleared to build or fly.

## Summary

This project modelled an F-16-class jet, gave it a 25% larger wing and an autopilot that softens gusts, and compared it with the original.

**The larger wing turns about 4% faster and flies about 6% farther on internal fuel. It costs 1,055 lb, or 7% more empty weight.** It also lands
slower and pulls more g at medium speed. It climbs 7% more slowly, has 5% more drag at Mach 1.4 and feels gusts more.

**The autopilot cuts the largest wing bending in a standard gust by 15% to 19% below Mach 1, and by 6% at Mach 1.4.** That does not fully cancel the
larger wing's extra gust load. Its peak bending stays 17% to 29% above the F-16 without relief, although the new wing is built for it.

**It is a design study with known gaps.** There is no flutter or fatigue analysis, the body frames are not sized, and the calculated low-speed
balance point disagrees with NASA's data by 8% of the wing chord.

![The final aircraft](stage7/flight.png)

## 1. Before and after

![Change from the F-16](img/before_after.png)

| | F-16 | Final aircraft | Change | Range from weight uncertainty |
|---|---|---|---|---|
| Most lift, Mach 0.6 at 20,000 ft | 5.6 g | **6.4 g** | +14.3% | +11.8% to +16.3% |
| Instant turn, Mach 0.9 at 30,000 ft | 16.7°/s | **18.4°/s** | +10.6% | not affected |
| Approach speed | 134 kt | **126 kt** | −6.5% | −7.4% to −5.3% |
| Range on internal fuel, relative | 1.00 | **1.06** | +5.8% | +3.7% to +7.5% |
| Sustained turn, Mach 0.6 at 10,000 ft | 15.7°/s | **16.5°/s** | +4.5% | +2.1% to +6.4% |
| Sustained turn, Mach 0.9 at 30,000 ft | 8.96°/s | **9.31°/s** | +4.0% | +1.6% to +5.9% |
| Drag, Mach 1.4 at 40,000 ft | 7,910 lb | **8,341 lb** | +5.4% | +5.2% to +5.7% |
| Empty weight | 15,586 lb | **16,641 lb** | +6.8% | +4.4% to +9.9% |
| Climb rate, Mach 0.9 at 30,000 ft | 429 ft/s | **397 ft/s** | −7.4% | −9.6% to −5.6% |
| Jolt from a sharp gust, no relief | 1.92 g | **2.22 g** | +15.4% | +12.9% to +17.4% |

All rows use half internal fuel, except empty weight and range. Nothing is carried under the wings. The last column puts every weight
assumption at its best or worst end together. Aerodynamic uncertainty comes on top and was not put into a number.

**The most-lift, instant-turn and gust rows rest on the simpler stage 3 method.** The sustained-turn, range, drag and climb rows use the change found
by CFD (computer simulation of the airflow).

![Peak bending in gusts](img/before_after_gust.png)

## 2. Was each target met?

The targets were set in `PLAN.md` before the work began.

| Target | Result | Met? |
|---|---|---|
| Simulation matches NASA's trim within 2% | Within 0.02%. Flight paths within 1 ft | **Yes** |
| Lift slope within 10% of NASA | 5% low, at low speed and at Mach 1.6 | **Yes** |
| Same method and conditions for both aircraft, uncertainty stated | Done. The gains come from small differences between large numbers | **Yes** |
| Wing: no yield at limit load, no failure at 1.5 times limit | All 61 load cases pass on the design mesh | **Yes** |
| Wing results do not depend on the mesh | True for overall stress, bending and buckling, not for local peaks | **Partly** |
| 15% less peak bending in a standard gust | 7 of 10 conditions; Mach 1.4 misses on both aircraft, Mach 0.85 on the F-16 | **Partly** |
| Stability margins of 6 dB and 45° | Level flight: 60 of 62 points on the F-16, 58 of 62 on the larger wing. Turns: 2 of 6 and 1 of 6 | **Partly** |
| CAD rebuilds without errors, nothing overlaps, weight within 5% | 0 errors, 0 overlaps, 4.3% under the estimate | **Yes** |

## 3. The baseline flight model

The simulation is a full six-degree-of-freedom model in Python. Its aerodynamics come from NASA's low-speed tunnel tests (TP-1538).

- **Against NASA's reference flights:** four cases of 1 to 4 minutes. The largest path difference is 0.84 ft.
- **Against the printed report:** the digital copy of the tables did not match NASA's printed values. I corrected it from the page scans.
- **Against JSBSim**, an independent simulator: trim angles agree within 0.7° in angle of attack.

![Trim compared with JSBSim](img/jsbsim.png)

## 4. Choosing the wing

Two wings were scored against the F-16: a 25% larger wing of the same shape, and a cranked arrow like the F-16XL's.

![The three wings](img/wing_planforms.png)

- **The larger wing scored 102 against the F-16's 100.** The cranked arrow scored 88, or 92 using flight-test figures. The uncertainty is about ±3.
- **The cranked arrow leads clearly only on range.** My method gives it 7% more range than the F-16, but flight tests found 53%, so it is
  probably undersold.

These scores used the weight known at that point, 736 lb extra. The final figure is 1,055 lb. The scores were not redone.

## 5. Aerodynamics

The CFD ran 30 points from Mach 0.3 to 1.6, without friction, on both aircraft. Friction was added separately. Only the difference
between the two aircraft was used, added to NASA's measured F-16 data.

![Pressure on both aircraft](img/cfd_pressure.png)

| Check against NASA tunnel data | CFD | NASA |
|---|---|---|
| Lift slope, low speed | 0.0618 per degree | 0.0652 |
| Lift slope, Mach 1.6 | 0.0645 per degree | 0.0680 |
| Neutral point (balance point), Mach 1.6 | 62.0% of chord | 59.8% |
| **Neutral point, low speed** | **39.0% of chord** | **30.7%** |

**The low-speed neutral point is an open problem.** I tested a finer mesh and removing the engine jet; neither explains it. The autopilot
therefore uses NASA's low-speed data. There is also no NASA check between Mach 0.6 and 1.4.

## 6. Structure

The wing box has 13 spars, 6 ribs and thick aluminium skins. It bolts to the body at four joints. CalculiX, an open-source stress solver, checked it.

![Wing layout](img/wing_struct_layout.png)

- **Weight:** the larger wing adds 1,055 lb. The likely range is about 840 to 1,430 lb, mostly because the body frames are only an allowance.
- **Buckling of the whole wing:** 1.75 times limit load; 1.5 is needed.
- **A late change:** the first sizing left out the load from rolling itself. In fast rolls at high g it reached 1.37 times the buckling limit, so the skin
  and webs were made thicker. That is 38 lb of the total.
- **Against a real F-16 wing:** my model bends 2.0 in where General Dynamics measured about 5.0 in. Real bending and twist would be larger than mine.
- **Local spots:** beside the joint bolts and at the root, stress is 3% to 8% over the durability limit on a fine mesh. These need thicker pads.

## 7. Autopilot and load relief

The aircraft is unstable in pitch below Mach 1 without a flight computer. The autopilot steadies it, keeps it within limits, and flies height, speed
and course. A vane at the nose feels a gust just before the wing does. The flaperons then move up to spill lift.

![One gust, with and without relief](img/ap_gust.png)

- **Works best** below Mach 1, in gusts that take 100 ft or more to reach their peak.
- **Does little** for the sharpest gusts, above Mach 1, or in steady hard turns. That part was left switched off.
- **Reliability:** control was lost in 1 of 200 flights with random errors in the aircraft data. It was also lost in 1 of 12 flights with violent stick
  movement in severe turbulence. It was never lost in 72 runs with a failed vane, jammed flaperon or relief switched off.
- **Handling:** pitch response misses the military level 1 range at 43 of 62 level-flight points, on both aircraft.
- **The wing does not rely on it.** The structure is sized without load relief, because relief can fail.

## 8. The CAD model

The SolidWorks model has 63 components and is built by script from one data file. All 11 moving surfaces reach their limits, and no parts overlap in the
four positions checked.

![Inside the aircraft](stage7/flight_inside.png)

**Weighed from the model, the empty aircraft is 15,931 lb against an estimate of 16,641 lb.** That agreement is partly luck. The body and tail are heavier
than the statistical estimates, and the fin and wing are lighter. Those estimates use equations written from memory and not checked against the book.

Six drawing sheets: [drawings.pdf](stage7/drawings.pdf).

## 9. What is missing

In order of importance:

1. **Flutter and wing flexibility.** The largest gap for a thin, larger wing.
2. **The wing's load path through the body.** Only 1 to 2 in of frame is left above the engine, and the wheel bays cut the frames that carry the wing.
3. **The low-speed neutral point.** It needs CFD with friction, which is heavy for a desktop PC.
4. **Fatigue.** Only an inferred stress limit is used.
5. **Data between Mach 0.9 and 1.2, and engine data above Mach 1.** Both are smooth assumptions.
6. **Landing gear, tail and actuators.** Drawn or outlined, not sized.

## 10. Repeat it

`README.md` explains the setup and the order to run things. Each stage has its own report with the full method, every check and every assumption:

| Stage | Report |
|---|---|
| 1. Flight model | [stage1_report.md](stage1_report.md) |
| 2. Outer shape | [stage2_report.md](stage2_report.md) |
| 3. Wing choice | [stage3_report.md](stage3_report.md) |
| 4. Aerodynamics | [stage4_report.md](stage4_report.md) |
| 5. Structure | [stage5_report.md](stage5_report.md) |
| 6. Autopilot | [stage6_report.md](stage6_report.md) |
| 7. Full CAD | [stage7_report.md](stage7_report.md) |

Sources, corrections and licences are in [SOURCES.md](../SOURCES.md). The main ones:

- [NASA TP-1538](https://ntrs.nasa.gov/citations/19800005879): F-16 low-speed tunnel data and simulation
- [NASA TP-3355](https://ntrs.nasa.gov/api/citations/19930022544/downloads/19930022544.pdf): F-16 shape and Mach 1.6 to 2.16 tunnel data
- [General Dynamics F-16 wing model and test](https://archive.org/stream/DTIC_ADA200289/DTIC_ADA200289_djvu.txt)
- [14 CFR 25.341](https://www.law.cornell.edu/cfr/text/14/25.341): the standard gust
