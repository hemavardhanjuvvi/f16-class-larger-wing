# Sources, checks and corrections

Every number lives in `data/aircraft.yaml`. `tests/` checks that the numbers agree with each other and
that each tool gives a known answer.

## 1. Corrections to the first draft

| Item | Draft said | Source says |
|---|---|---|
| Cranked-arrow span | about 34 ft | **32.4 ft** (NTRS 20070003727, Table 1) |
| Cranked-arrow aspect ratio | about 1.8 | **1.75**, but on a 600 ft² reference area, not the 646 ft² actual area |
| High-speed data | None available | NASA TP-3355 tested an **F-16C model at Mach 1.6 to 2.16** |
| Tail and fin sizes | Not listed | Complete set in TP-3355, Table II |

Baseline area, span, aspect ratio and mass were right.

## 2. Verified baseline

| Quantity | Value | Source | Cross-check |
|---|---|---|---|
| Wing area, span, mean chord | 300 ft², 30 ft, 11.32 ft | TP-1538 Table I | TP-3355 model x 15 gives the same |
| Taper, sweep, section | 0.2275, 40°, NACA 64A204 | TP-3355 Table II | Area, taper and aspect ratio imply 40.0° |
| Horizontal tail, exposed | 63.7 ft² | TP-3355, scaled | JSBSim uses 63.7 ft² |
| Vertical tail | 54.7 ft² | TP-3355, scaled | JSBSim uses 54.75 ft² |
| Total wetted area | 1,404 ft² | TP-3355, scaled | None |
| Length, height | 15.09 m, 5.01 m | TP-1538 Fig. 2 | None |
| Weight | 20,500 lb | TP-1538 Table I | NESC model: 637.16 slug |
| Ixx, Iyy, Izz, Ixz | 9,496 / 55,814 / 63,100 / 982 slug·ft² | TP-1538 Table I | NESC model: same values |

**Span has two values.** 30 ft is the theoretical wing used in all calculations. 9.45 m (31 ft) in the
TP-1538 drawing includes the tip-mounted stores, which this project leaves off.

**25% larger wing (calculated here, not published):** 375 ft², 33.54 ft span, 18.22 ft root chord,
4.14 ft tip chord, 12.66 ft mean chord.

## 3. Sources

| File in `refs/` | What it is | Used for |
|---|---|---|
| `nasa/TP-1538_F16_stall_simulation.pdf` | [NTRS 19800005879](https://ntrs.nasa.gov/citations/19800005879) | Low-speed aero data, mass, geometry |
| `nasa/TP-3355_F16_wing.pdf` | [NTRS 19930022544](https://ntrs.nasa.gov/api/citations/19930022544/downloads/19930022544.pdf) | F-16C geometry, supersonic data |
| `nasa/TM-2003-212145_F16_sim.pdf` | [NTRS 20030013626](https://ntrs.nasa.gov/api/citations/20030013626/downloads/20030013626.pdf) | Simulation method, engine model |
| `nasa/TM-2015-218675_*.pdf` | [NASA flight simulation check cases](https://nescacademy.nasa.gov/flightsim/2015) | Verification |
| `nesc/f16_model`, `case11`, `case12` | Model and trajectories for the report above | Trim and flight-path checks |
| `nesc/case13p1`, `case13p3` | Climb and turn trajectories, same report | Autopilot flight-path checks |
| `f16model_jl/` | [F16Model.jl](https://github.com/isrlab/F16Model.jl), commit 06b6bf0 | Digital copy of the TP-1538 tables, corrected before use |
| `nasa/F16XL_20070003727.pdf` | [NTRS 20070003727](https://ntrs.nasa.gov/api/citations/20070003727/downloads/20070003727.pdf) | Cranked-arrow geometry |
| `nasa/F16XL_review_20090017796.pdf` | [NTRS 20090017796](https://ntrs.nasa.gov/api/citations/20090017796/downloads/20090017796.pdf) | Cranked-arrow flight and CFD review |
| `nasa/F16XL_dynamic_19980007406.pdf` | [NTRS 19980007406](https://ntrs.nasa.gov/archive/nasa/casi.ntrs.nasa.gov/19980007406.pdf) | Cranked-arrow stability data, 10% model |
| `nasa/TM-85776_cranked_arrow_lowspeed.pdf` | [NTRS 19840015586](https://ntrs.nasa.gov/api/citations/19840015586/downloads/19840015586.pdf) | Low-speed data, early research shape |
| `nasa/TM-1999-209703_F16XL_lowspeed.pdf` | [NTRS 20000021569](https://ntrs.nasa.gov/citations/20000021569) | F-16XL low-speed forces, controls, model dimensions |
| `nasa/TM-81237_AEROX_drag.pdf` | [NTRS 19810021544](https://ntrs.nasa.gov/citations/19810021544) | Read as a possible drag check; no numbers used |
| Not kept in `refs/` | [Elegance in Flight, NASA, 2014](https://www.nasa.gov/sites/default/files/atoms/files/elegance_in_flight.pdf) | F-16XL weights, fuel, stretch, flight-test comparisons (printed pages 60-61, 69, 84, 116-117, 121) |

Stage 5 sources, read online and not kept in `refs/`:

| Source | Used for |
|---|---|
| [AFWAL-TR-88-3041](https://archive.org/stream/DTIC_ADA200289/DTIC_ADA200289_djvu.txt) (machine-read text) | F-16 wing: joint positions, skin thickness, weight, test deflection, vibration frequencies |
| [MIL-HDBK-5J, chapter 3.7, as transcribed by KasperCalc](https://kaspercalc.com/Chapter3.7(aluminum).html) | 7050-T7451 aluminium strengths. Titanium: see `data/materials.yaml` |
| [14 CFR 25.303](https://www.law.cornell.edu/cfr/text/14/25.303) | The 1.5 safety factor (civil rule; used here as the common standard) |
| [U.S. Air Force F-16 fact sheet](https://www.af.mil/About-Us/Fact-Sheets/Display/Article/104505/f-16-fighting-falcon/) | 9 g with full internal fuel. Seen only in search results; the page itself did not open |
| [AGARD-R-746](https://archive.org/stream/DTIC_ADA194869/DTIC_ADA194869_djvu.txt) (machine-read text) | −3 g, a figure for this class of aircraft, not for the F-16 itself |

Stage 6 sources, read online and not kept in `refs/`. Page numbers and every value: `data/autopilot.yaml`.

| Source | Used for |
|---|---|
| [14 CFR 25.341](https://www.law.cornell.edu/cfr/text/14/25.341) | Standard gust shape, lengths and speeds |
| [MIL-F-8785C user guide](https://archive.org/stream/DTIC_ADA119421/DTIC_ADA119421_djvu.txt), a poor scan | Flying-quality limits, turbulence. The standard itself was not opened |
| [Pitch quickness limits](https://archive.org/stream/DTIC_ADA109488/DTIC_ADA109488_djvu.txt), [roll limits](https://archive.org/stream/DTIC_AD0860856/DTIC_AD0860856_djvu.txt), [margins, MIL-F-9490D guide](https://archive.org/stream/DTIC_ADA029074/DTIC_ADA029074_djvu.txt) | Second-hand copies of the military limits |

Stage 7 sources, read online and not kept in `refs/`.

| Source | Used for |
|---|---|
| [Purdue University, F100 engine page](https://engineering.purdue.edu/AAE/research/propulsion/Info/jets/tfans/f100) | Engine length, diameters and weight |
| [Aerospaceweb, F-16](https://aerospaceweb.org/aircraft/fighter/f16/) | Tyre sizes, track, wheel base |
| [F-16.net, F-16A](https://www.f-16.net/f-16_versions_article3.html) | Empty weight, for comparison |
| [Weight methods overview](https://aircraftdesign.com/weights-methods-sources-for-aircraft-design-a-conceptual-approach/) | Background only. The Raymer equations in `cad/weights.py` are from memory and not checked against the book |

TP-3355 Fig. 30 and 31 were read by eye, to about ±3% (`wings/tp3355.py`). The F-16XL trailing edge and wing blend were traced
from the drawing in TM-1999-209703 Fig. 1, to about ±0.3 ft full scale.

## 4. Licences and reuse

| Item | Terms | What that means here |
|---|---|---|
| NASA reports | Publicly released; no reuse terms checked file by file | Cite them; do not use the NASA logo or imply endorsement |
| NESC F-16 model | Contains a copyright and no-warranty notice for E. A. Morelli's code, with no clear reuse licence | Use to check our results; build our tables from TP-1538 and do not redistribute the files |
| F16Model.jl | MIT, licence file kept in the folder | Data reused with credit. Its equations are not used: its vertical-force damping term and aileron scaling differ from NASA's report |
| JSBSim library / its F-16 file | LGPL / **GPL** | Run it as a cross-check; do not copy its F-16 tables into our code |
| SU2 8.6.0 | LGPL 2.1 or later, stated in its files. [GitHub release](https://github.com/su2code/SU2/releases/tag/v8.6.0), `SU2_v8.6.0_win64-omp.zip`, SHA-256 `4bc28b656def415b4d22c8274af2473dd719aa5ebfa6bc1c95c08b1bac26508c` | Run as a separate program; do not bundle it without its licence |
| CalculiX 2.24 | GPL 2 or later. [Download](https://www.dhondt.de/calculix_2.24_4win.zip), SHA-256 `8c22c627a2e134b988121a9028a4b0c20fa9aa834448c94040c5cefadee49905` | Run as a separate program; do not bundle it without its licence and source offer |
| Gmsh | AGPL | Fine as a tool; do not bundle it |
| PyMuPDF | AGPL or commercial | Used only to read PDFs |
| Ruff 0.17.8 | MIT | Used only to format and check the code |
| This project's own code and models | MIT (`LICENSE`) | NASA files, F16Model.jl data and the solvers keep their own terms |
| SolidWorks | **Student licence**, read from the program | Check its terms before any paid or commercial use |

## 5. Still open

| Item | Effect | When it must be settled |
|---|---|---|
| Fuselage cross-sections are not in these reports | Outline traced from TP-3355 Fig. 2; section roundness is estimated (`docs/stage2_report.md`, section 4) | Settled as an estimate in stage 2; matters for transonic drag in stage 4 |
| SolidWorks Simulation cannot be reached by scripts | CalculiX is used instead | Settled in stage 5 |
| F-16XL range: this method gives +7%, flight test +53% | Cranked arrow is probably undersold on range; both figures are shown | If the cranked arrow is chosen |
| Weight of the larger wing: now +1,055 lb, likely +840 to +1,430 lb | The body frames are an allowance, not a design | `docs/stage5_report.md`, section 2 |
| Alloy strengths come from a web transcription of MIL-HDBK-5J, not the handbook itself | Check against the handbook or MMPDS before relying on a margin | Before any use beyond this study |
| Low-speed neutral point: CFD 39%, NASA 31% of chord | Use NASA's data at low speed | Stage 6; `docs/stage4_report.md`, section 2 |
| Body frames are laid out, not sized; the wing load path round the engine and wheel bays is unsolved | The body weight and layout are provisional | Any further body design; `docs/stage7_report.md`, section 4 |
| `ΔCn,δa` is in TP-1538 Table III but not in its equations | Could change yaw from aileron by up to about a third near 10° angle of attack | Settled in stage 6: little effect (`docs/stage6_report.md`, section 5) |

Corrections to the digital TP-1538 tables, found in stage 1, are described in `docs/stage1_report.md`, section 3.

TP-3355 Fig. 2 is squashed vertically by 3.8% in NASA's scan. Heights traced from it are corrected in `data/aircraft.yaml`.
