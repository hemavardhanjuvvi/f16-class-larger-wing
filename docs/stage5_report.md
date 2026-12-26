# Stage 5: structures

**Result: the larger wing can be built strong enough, but it is heavier than stage 3 assumed. It adds about 1,020 lb to the F-16's
empty weight, not 736 lb.** The likely range is 800 to 1,400 lb. The wing still beats the F-16 in turning and range, by less:
about 4% faster turns and 6% more range, against 6% and 7% in stage 4.

In all 24 load cases the wing box stays within its limits on the design mesh: no yield at the highest load expected in flight (limit
load), and no failure or buckling at 1.5 times that load. A finer mesh shows small local spots over the limits, mostly at the bolts and
at rib and spar corners (section 2). Those need detailed design. Flutter and fatigue are not analysed.

![Wing layout](img/wing_struct_layout.png)

## 1. What the weight does to performance

Changes are relative to the F-16.

| | F-16 | Stage 4 | Stage 5 | Stage 5, lightest to heaviest |
|---|---|---|---|---|
| Empty weight | 15,586 lb | 16,322 (+4.7%) | **16,603 (+6.5%)** | 16,234 to 17,091 lb |
| Sustained turn, Mach 0.9 at 30,000 ft | 8.96°/s | 9.46 (+5.6%) | **9.33 (+4.2%)** | +6.1% to +1.8% |
| Sustained turn, Mach 0.6 at 10,000 ft | 15.7°/s | 16.7 (+6.1%) | **16.5 (+4.7%)** | +6.5% to +2.3% |
| Range on internal fuel, relative | 1.00 | 1.07 | **1.06** | 1.08 to 1.04 |
| Climb rate, Mach 0.9 at 30,000 ft | 429 ft/s | 404 (−5.9%) | **398 (−7.2%)** | −5.4% to −9.4% |
| Drag at Mach 1.4, 40,000 ft | 7,910 lb | 8,326 (+5.3%) | **8,339 (+5.4%)** | +5.2% to +5.7% |
| Load from a standard gust | 1.92 g | 2.25 (+17%) | **2.22 (+16%)** | +18% to +13% |

- **Low-speed stability gets slightly worse.** The heavier wing moves the centre of gravity aft by about 1% of the mean chord. Stage
  4's −5.1% margin still stands as the starting point, so expect about −6% unless the aircraft is rebalanced.
- **Rolling is slower to start.** Roll inertia rises 33%, from 9,496 to 12,613 slug·ft². The autopilot in stage 6 must use this.

**Where the weight comes from**, both wings:

| lb | F-16 | Larger wing | Change |
|---|---|---|---|
| Skins, spars and ribs, as calculated | 1,260 | 1,784 | +524 |
| Fasteners, fittings and other box parts | 420 | 595 | +175 |
| Flaps and edges | 396 | 520 | +124 |
| **Both wings** | **2,076** | **2,899** | **+823** |
| Heavier body frames (allowance) | | | +194 |
| **Added to empty weight** | | | **+1,017** |

![Weight build-up](img/wing_struct_weight.png)

- The F-16 total is not a prediction. I scaled the calculated box by 1.33 to match the 840 lb per side that General Dynamics published,
  then used the same factor on the larger wing. Only the change between the two is a result.
- **The body frames are an estimate, not a design.** The bending moment at the wing joint rises 35%, and the frames must carry it. The
  allowance runs from 70 to 332 lb.
- With every assumption at its worst or best end together, the added weight is 648 to 1,505 lb.
- **Fuel fits.** The larger wing needs 76% of the space inside its box, against 82% for the F-16 by the same sum.

## 2. Can you trust it?

**The solver:** CalculiX 2.24 agrees with 29 textbook answers (bending, twisting, buckling, vibration, pressure) to within 2.1%. It
sometimes gave wrong answers without warning when solving on four processor threads. I fixed it to one and now check the energy balance
of every load case. Its buckling search also failed on the full wing, so that step uses my own solver, which matches CalculiX to four
digits on two small wings where both work.

**The model against a real F-16 wing.** I gave the F-16 box the published skin thickness and compared it with
[General Dynamics' model and test](https://archive.org/stream/DTIC_ADA200289/DTIC_ADA200289_djvu.txt):

| | This project | General Dynamics model | Measured |
|---|---|---|---|
| Box weight, one side | 775 lb, bare shell | 840 lb | |
| Bend under 30,000 lb | 2.0 in | 2.7 in | about 5.0 in |
| First bending frequency | 15.0 Hz | 10.5 Hz | |

![Check against the F-16](img/wing_struct_f16.png)

**My model is too stiff**, and the published model is too stiff as well. Real deflection could be two or more times mine. Stress and
weight depend much less on this than deflection, twist and vibration do.

**The sized wing in all 24 cases.** 1.00 means at the limit. I aimed for 0.985, because the loads were worked out for a slightly
lighter aircraft.

| Check | Worst value | Where |
|---|---|---|
| Yield, limit load | 0.94 | Rear spar near the tip |
| Tension, 1.5 × limit | 0.78 | Rear spar, inboard |
| Compression, 1.5 × limit | 0.86 | Inner spars, inboard |
| Shear, 1.5 × limit | 0.99 | Spar webs beside the joint |
| Panel buckling, 1.5 × limit | 0.95 | Upper skin, outboard |
| Durability, skins at 30 ksi, limit load | 0.98 | Upper skin near the root |

**Whole-wing buckling:** passes, with little to spare. My best estimate is 1.59 times limit load; 1.5 is needed. The critical case is
the Mach 0.9 roll, in an upper skin panel near the front, 15% of the way out. The design mesh was too coarse for this and gave 2.12.
Finer meshes brought it down to 1.67, and 1.59 is where the trend points. The simple panel rule used for sizing also gives 1.59. I ran this on the five
conditions with the most compression, not all 24.

**Mesh check:** four times as many elements, on the three governing cases. Overall stresses hold, local peaks do not.

| Design mesh to fine mesh | Result |
|---|---|
| Tip deflection and twist | Change by 2% or less |
| Skin stress, 95th percentile, inner 80% of the span | Changes by 2.5% or less |
| Skin stress near the tip, where it is low | Rises by up to 11% |
| Spar shear | Changes by up to 6%, and 11% in one region |
| Strength checks, averaged over one design-mesh element | All pass, except shear in the webs beside the joint: 3% over |
| Durability, averaged the same way | 5% over near the root, 8% over beside the joint |
| Highest single-point values | Over the limit in small spots, mostly where skins and webs meet ribs, the rear spar and the bolts: up to 31% over on durability and 16% on strength away from the joint, and 51% on durability beside it. They cover 1.8% of the skin and 0.4% of the webs |

**One real shortfall came out of this.** The rear spar web near the tip would yield locally at limit load, 20% over. Making three webs
slightly thicker fixes it: rear spar near the tip 0.065 to 0.080 in, inboard spars 0.160 to 0.180, spars beside the joint 0.355 to 0.390.
Then nothing yields at limit load, even on the fine mesh. That adds 5 lb per side before fasteners. It is saved in
`data/stage5_local_fix.json` for the CAD and is not in the weight tables. The other small spots need local pads or gentler thickness
steps, which the 1.33 weight factor is meant to cover but which I have not designed.
The panel buckling rule also reads high at single points, but it applies to whole panels, and there it passes.

![Share of the limit used](img/wing_struct_used.png)

**Corrected during this stage.** My first sizing skipped the root rib and the row of skin beside the bolts. The detailed check showed
the root rib would buckle at about a seventh of the required load and that skin was up to 70% over its durability limit. Both are now
sized like everything else, and both wings were resized. With the 1.5% margin above, this added 63 lb of bare structure per side.

**Two inputs to treat with care:**

- **Alloy strengths come from a web transcription** of the handbook MIL-HDBK-5J, not from the handbook itself.
- **The 30 ksi durability limit is inferred.** It is the stress that the F-16's published skins see in my model at 9 g. It is not a
  fatigue analysis. Without it both wings come out lighter before scaling, but the added weight barely moves: +858 lb instead of +823.

## 3. The structure

**Loads.** They come from the stage 4 pressures at +9 g and −3 g, rolling at 7.2 g, and in gusts. Nothing is reduced for load relief.

| Limit load on one wing, 3 ft from the centreline | F-16 | Larger wing | Set by |
|---|---|---|---|
| Bending, up | 476,000 ft-lb | 638,000 (+34%) | 7.2 g rolling pull-up, Mach 0.9, sea level |
| Bending, down | 118,000 ft-lb | 142,000 (+20%) | −3 g push-over, Mach 1.4 |
| Twist, nose down | 97,000 ft-lb | 143,000 (+47%) | 7.2 g rolling pull-up, Mach 1.4, 800 knots |

![Loads](img/wing_struct_loads.png)

**Layout.** Aluminium 7050-T7451: 13 spars, 6 ribs and thick machined skins. Four joints bolt it to the body, as on the F-16. Every
second spar stops part-way out. Skins are 0.40 to 1.24 in beside the joint and 0.11 to 0.17 in near the tip.

![Skin thickness](img/wing_struct_thickness.png)

**Number of spars.** Twelve bays between spars is the lightest of the three I tried. Bare structure, one side: 918 lb with 10 bays,
**892 lb with 12**, 932 lb with 14. The joints could not sit in exactly the same place in each.

**Bolts, by hand calculation.** Titanium lugs and steel bolts of assumed strength (180 ksi), 1.5 × limit and a further 1.15.

- The largest joint force is 384,000 lb at limit load, at the rearmost lower fitting.
- One bolt per face is too big for the wing's depth at most fittings. Two bolts of 1⅜ to 1¾ in fit at the front three.
- **The rearmost fitting needs three bolts per face**, 1⅜ to 1½ in. The stack is 3.5 in deep in 3.65 in of space, which is tight.

**Bending and vibration.** At 9 g the tip rises up to 14 in and twists up to 4.6° nose down. That twist sheds lift outboard, which the
loads ignore, so bending is probably overstated. The first bending frequency is 11.5 Hz with flaps and 9.4 Hz with full wing fuel. Given
the stiffness gap above, the real wing would bend and twist more and vibrate more slowly.

## 4. Not covered

- **Flutter**, control reversal and other effects of a flexible wing in the airflow. For a thin, larger wing this is the biggest gap.
- **Fatigue and crack growth**, beyond the inferred stress limit.
- **The body frames, the tail** and anything hung on the wing. The aircraft carries no stores or tip launchers here.
- **Detailed fittings.** Stress in the row beside the bolts depends on the mesh, so those thicknesses are provisional.
- **Slow, tight 9 g turns** (332 to 451 knots). They need 10° to 25° angle of attack, beyond the CFD range.
- Fuel pressure, skin crushing from bending, landing loads and heating.

## 5. For you to review

1. The larger wing still helps, but the gain is small: about 4% in turning and 6% in range, for 6.5% more empty weight, 7% less climb
   and a 16% stronger response to gusts. At the heavy end, the Mach 0.9 turning gain falls to about 2%.
2. The "mesh-converged" pass condition is met for overall stress, deflection and buckling, but not for local peaks. I suggest accepting
   that, and designing the joint and corner details in stage 7.
3. Is it acceptable to go on without a flutter analysis? I suggest yes for a design study, as long as every report says so.

Next is stage 6, the autopilot: stability control and load relief, using the new weight and inertia.

## 6. Files

| Run | Does |
|---|---|
| `python -m structures.loads` | The 24 load cases, in `data/stage5_loads.json` |
| `python -m structures.ccx_known`, `python -m structures.f16_check` | Solver and F-16 wing checks |
| `python -m structures.size l_dur b_dur` | Sizes the larger and the F-16 wing, about 7 minutes each, in `data/stage5_sizing.json`; four more variants by name |
| `python -m structures.verify` | All cases, buckling, mesh, vibration, bolts and twist, in `data/stage5_verify.json` |
| `python -m structures.local_fix` | The three thicker webs on the fine mesh |
| `python -m structures.weight`, then `python -m tools.stage5_figures` | Weight and performance in `data/stage5_weight.json`, and the figures |

Material strengths are in `data/materials.yaml`. Sources and licences are in `SOURCES.md`.
