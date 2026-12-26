# F-16-class research jet: requirements and build plan

Status: all stages, 0 to 8, are done. Start with `README.md` and `docs/report.md`. Wing chosen on 2026-12-25: the 25% larger wing (`docs/stage3_report.md`).

## 1. What we are building

An F-16-class jet, modelled from public data, then modified and compared with the original.

| Item | Decision |
|---|---|
| Purpose | Portfolio / research |
| Baseline | F-16-class fighter, built on NASA TP-1538 wind-tunnel data |
| Wing change | Compare a 25% larger wing with a cranked-arrow delta, then develop the winner |
| Second change | Load relief autopilot (gusts and hard turns) |
| Depth | CAD, aerodynamics, flight simulation and structures all in detail |
| Deadline | None; you review at the end of each stage |

**Limits.** Public data only. The aircraft is an unarmed research demonstrator: no weapons, stealth or
restricted data. It is a design study and is not cleared to build or fly.

## 2. Starting numbers

Checked in stage 0 against NASA reports. Full list, sources and corrections: `SOURCES.md` and `data/aircraft.yaml`.

| Quantity | Baseline | 25% larger wing | Cranked-arrow (F-16XL-like) |
|---|---|---|---|
| Wing area | 300 ft² (27.9 m²) | 375 ft² (34.8 m²) | 646 ft² (60.0 m²); 600 ft² used as reference |
| Span | 30 ft (9.14 m) | 33.5 ft (10.2 m) at the same aspect ratio | 32.4 ft (9.88 m) |
| Aspect ratio | 3.0 | 3.0 | 1.75 on reference area |
| Horizontal tail | Yes | Yes | No |
| Simulation mass | 20,500 lb (9,299 kg) | 21,700 lb at half fuel, from stage 5 | 26,700 lb estimate at half fuel; NASA lists 35,000 lb typical takeoff |

## 3. How we will judge success

| Area | Pass condition |
|---|---|
| Baseline simulation | Trim matches NASA check case 11 (pitch 2.654°, tail -3.241°, throttle 13.90%) within 2%, and the flight path matches NASA's trajectories |
| Aero method | Baseline lift slope within 10% of NASA data, or the gap is explained and corrected |
| Modified aircraft | Same method and conditions as the baseline, with uncertainty stated |
| Structures | No yield at limit load; no failure at 1.5 x limit load; mesh-converged |
| Load relief | At least 15% lower peak wing-root bending in a standard gust, with stability margins of 6 dB and 45° |
| CAD | Rebuilds with no errors, no part interference, and mass within 5% of the weight estimate |

The 15% figure is a target, not a prediction. If a modification does not help, the report will say so.

## 4. Stages

Each stage ends with something you can open and a review before the next one starts.

| # | Stage | What you get |
|---|---|---|
| 0 | Sources and tools | Checked reference data with citations and licences; working toolchain |
| 1 | Baseline flight model | Python six-degree-of-freedom simulation, checked against published trim results and JSBSim |
| 2 | Baseline CAD | Parametric SolidWorks outer shape, driven by one shared dimensions file |
| 3 | Wing comparison | Both wings scored on lift, drag, turning, range, stability and weight. **You choose the winner** |
| 4 | Detailed aerodynamics | CFD on the baseline and the winner at subsonic, transonic and supersonic points |
| 5 | Structures | Flight loads; spars, ribs and skins sized; stress and buckling checks; weight build-up |
| 6 | Autopilot | Stability control, load relief, gust and manoeuvre tests, simulated missions |
| 7 | Full CAD | Assembly with internal structure, moving surfaces, engine and gear envelopes, drawings, renders |
| 8 | Final package | Technical report, before/after results, clean code repository, portfolio page |

## 5. Tools

| Job | Tool | State on this PC |
|---|---|---|
| CAD, drawings | SolidWorks 2026 SP2.1 | In use: scripts build and update the baseline part. Student licence |
| Code | Python 3.13, NumPy, SciPy | Installed and tested |
| Flight simulation cross-check | JSBSim | Installed and tested |
| Fast aerodynamics | AeroSandbox | Installed and tested |
| CFD | SU2 8.6.0 | Installed in `solvers/` (OpenMP build, 29.4 MB) and tested against exact answers |
| Meshing | Gmsh | Installed and tested |
| Structures | CalculiX 2.24 | Installed in `solvers/` (46.5 MB) and tested against exact answers. SolidWorks Simulation loads, but scripts cannot reach it |

OpenVSP has no package for this Python version. It is optional, because SolidWorks holds the geometry.

## 6. Known risks

| Risk | What we do about it |
|---|---|
| I found no official open F-16 CAD | Build the shape from published dimensions and drawings. Call it "F-16-class", not an exact replica |
| NASA simulation data covers low speed only | Use it for low-speed simulation; get high-speed trends from CFD, checked against NASA TP-3355 F-16C tunnel data at Mach 1.6 to 2.16 |
| CFD puts the low-speed neutral point 8% of chord too far aft; cause not found | Use NASA's low-speed stability data; design the autopilot for a margin of −3.9% to −5.1% |
| Data does not cover the new wings | Apply calculated changes to the baseline data and carry the uncertainty through |
| Cranked-arrow has no tail and strong vortex lift | Compare with NASA F-16XL papers. If it wins, stages 4 to 6 grow |
| 16 GB memory limits CFD | Half-aircraft models, mostly inviscid CFD, with friction drag added separately |
| Real F-16 internal structure is only partly public | Our own representative structure, checked against the weight, bending and vibration figures General Dynamics published for one F-16 wing |
| Flutter, fatigue and the body frames are not analysed | The weight range includes an allowance for the frames; the rest is stated as not covered |

## 7. Approval needed

None now. Settled on 2026-12-25: thicker skin and webs for fast rolls at high g, 38 lb. Stage 7 takes the wing thicknesses from `data/stage6_wing.json`, not from stage 5.
