# Stage 3: which wing?

**Result: the 25% larger wing scores higher on five of the six headings. The cranked arrow is clearly ahead only on range.**
I recommend the larger wing unless long range or supersonic flight matters most to you. Its overall gain over the F-16 is small:
102 against 100, with an uncertainty of about ±3. **The choice is yours, and nothing in stage 4 has started.**

![Planforms](img/wing_planforms.png)

## 1. Results

Half internal fuel, no missiles or external tanks, maximum afterburner for turns and climb.

| | F-16 baseline | Larger wing | Cranked arrow |
|---|---|---|---|
| Empty weight | 15,586 lb | 16,322 lb (+5%) | 19,690 lb (+26%) |
| Internal fuel | 6,950 lb | 7,407 lb | 11,273 lb |
| **Lift:** most lift, Mach 0.6 at 20,000 ft | 5.6 g | **6.5 g** | 5.9 g |
| Approach speed at 13° angle of attack | 134 kt | **125 kt** | 152 kt |
| **Drag:** cruise, Mach 0.85 | 2,071 lb | **2,048 lb** | 3,135 lb |
| Mach 1.4 at 40,000 ft | **7,910 lb** | 8,256 lb | 8,971 lb |
| **Turning:** sustained, Mach 0.6 at 10,000 ft | 15.7°/s | **16.8°/s** | 10.6°/s |
| Sustained, Mach 0.9 at 30,000 ft | 9.0°/s | **9.5°/s** | 6.0°/s |
| Instantaneous, Mach 0.9 at 30,000 ft | 16.7°/s | **18.4°/s** | 17.5°/s |
| **Range:** cruise on internal fuel, relative | 1.00 | **1.08** | 1.07 (see section 3) |
| Mach 1.4 dash, relative | 1.00 | 1.02 | **1.43** |
| **Stability:** nose-down control at 25°, relative | 1.00 | 0.99 | **1.46** |
| Yaw stiffness at 5° / 20°, relative | **1.00 / 1.00** | 0.95 / 0.95 | 0.51 / 0.80 |
| Climb rate, Mach 0.9 at 30,000 ft | **429 ft/s** | 404 ft/s | 295 ft/s |
| Load from a sharp 30 ft/s gust, Mach 0.8, low level | 1.9 g | 2.3 g | **1.7 g** |

The last two rows are not scored. The gust row matters for the load relief autopilot: the larger wing feels gusts about 17% more.

![Six headings](img/wing_headings.png)

For the cranked arrow, the dot often sits at one end of its bar. That is because I varied its uncertain inputs mostly in its
favour, such as a lighter production structure and a higher angle-of-attack limit.

## 2. Does the answer depend on what you care about?

Each heading is a ratio to the baseline, and the score is their weighted average (geometric mean). "First" gives one heading half
the total. The last column is the share of 1,500 uncertainty runs in which the larger wing beat the cranked arrow.

| Priority | Larger wing | Cranked arrow | Cranked arrow, flight-test figures | Larger wing ahead |
|---|---|---|---|---|
| Balanced | **102** | 88 | 92 | 99.8% |
| Lift and landing first | **106** | 91 | 93 | 99.7% |
| Drag first | **101** | 83 | 85 | 100% |
| Turning first | **104** | 84 | 87 | 100% |
| Range first | 103 | 101 | **111** | 30% |
| Stability first | **100** | 87 | 89 | 94% |
| Low weight first | **99** | 85 | 86 | 100% |

With priorities drawn completely at random, the larger wing is ahead 92% of the time.

![Range priority](img/wing_priority.png)

The cranked arrow takes the lead once range is worth more than 37% of the score using flight-test figures, or 55% using my method.

## 3. Can you trust the method?

All aircraft go through the same method. The two ends are anchored to NASA tunnel tests: the F-16 (TP-1538) and the F-16XL
(TM-1999-209703). Only the larger wing relies on calculated changes.

| Check | Reference | This method | Difference |
|---|---|---|---|
| F-16 low-speed lift slope | NASA tunnel | | 3% low (limit was 10%) |
| F-16XL low-speed lift slope | NASA tunnel | | 3% low |
| F-16 neutral point | -4.3% chord | -4.3% chord | none |
| Supersonic lift, simple deltas | Exact theory | | within 2% |
| Supersonic lift, F-16C and Falcon 21 | NASA TP-3355 | | 9% high on both; corrected with one factor |
| Zero-lift drag of Falcon 21, Mach 1.6 to 2.16 | NASA TP-3355 | set using the F-16C, then predicted | within 5% |
| F-16XL sustained turn against F-16 | 30% lower, flight test | 33% lower | 3 points |
| F-16XL instantaneous turn | 14% higher, flight test | 5% higher | 9 points |
| F-16XL best lift/drag at Mach 1.4 | 25% higher, flight test | 8% higher | 17 points |
| F-16XL range on internal fuel | 53% higher, flight test | 7% higher | **46 points** |

![Checks](img/wing_checks.png)

**The range gap is the weak spot.** The flight tests compared an F-16XL and an F-16C, both carrying missiles. The F-16XL carried
them half-buried, with 70% less carriage drag. I compare clean aircraft and use the lighter F-16A. Those differences point the
right way, but I cannot show that they explain all of it, so my method probably undersells the cranked arrow's range. That is why
its score is also shown with the flight-test figures.

**One error was caught and fixed.** The compressibility correction was first applied twice, which made Mach 0.9 lift slope more
than twice too high. It showed up when a sensitivity run moved the wrong way. The scoring was rerun and a test now covers it.

## 4. Main estimates

| Estimate | Value used | Range tried |
|---|---|---|
| Larger wing's added weight | +736 lb: handbook formula × 1.6 | × 1.0 to 2.5. The real F-16XL gained 4,104 lb where the same formula gives 1,665 lb, a factor of 2.5 |
| F-16XL subsonic zero-lift drag | Mean of a friction estimate and the tunnel value, which is 38% higher | Both ends |
| F-16XL supersonic saving from its swept edge | 15% of drag due to lift | 0 to 30% |
| F-16XL angle-of-attack limit | 25°, same as the F-16 | 25° to 27.5° |
| Pilot, oil, trapped fuel and similar | 1,400 lb for all three | Not varied |
| Leading-edge suction of the larger wing | Same as the F-16 | ±5 points |

Not modelled:

- Extra trim drag of the larger wing, buffet, wing flexing, and the sharp drag rise near Mach 1.
- Top speed. NASA's engine table stops at Mach 1.0, so supersonic results compare drag only.
- Spin and deep stall.

## 5. What each choice means for the rest of the project

| | Larger wing | Cranked arrow |
|---|---|---|
| SolidWorks | Already rebuilds with new numbers, 0 errors | New wing feature, 56 in longer fuselage, no tail |
| Simulation | Correct the NASA F-16 tables | New tables from the F-16XL tests |
| Autopilot | Same controls; gust loads are higher, so load relief matters more | Elevons do pitch and roll together |
| CFD | Moderate | Harder: strong vortex flow |
| Portfolio appeal | Modest, well-proven gain | Bolder shape, larger trade-offs |

## 6. Files

| File | What it is |
|---|---|
| `wings/` | The method: planforms, lift, drag, weight, stability, scoring |
| `data/stage3_results.json` | Every number above. Rebuild with `python -m wings.compare` |
| `data/f16xl_static.csv` | 6,253 tunnel data rows read from TM-1999-209703. Another 149 rows were unreadable and left out; tests check the runs used here |
| `data/aircraft.yaml` | New sections: `cranked_arrow.planform`, `falcon21_model_scale`, `wing_study` |
| `tests/test_wings.py` | 23 new tests. All 100 project tests pass |

Sources are listed in `SOURCES.md`.
