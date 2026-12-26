# Stage 4: detailed aerodynamics

**Result: CFD supports the larger wing's gains, which are modest. It turns about 6% faster than the F-16 and flies about
7% farther on internal fuel, but has about 5% more drag at Mach 1.4.** That is close to the stage 3 estimate.

**One problem is open.** At low speed the CFD puts the F-16's neutral point about 8% of the mean chord too far aft compared with
NASA's tunnel data. I did not find the cause. The autopilot should therefore use NASA's low-speed data, not the CFD.

![Pressure on both aircraft](img/cfd_pressure.png)

## 1. What the larger wing does

Changes are relative to the F-16. Stage 4 takes the F-16's measured data and applies the change that CFD finds between the wings.

| | F-16 | Larger wing, stage 3 | Larger wing, stage 4 | Same, coarse mesh |
|---|---|---|---|---|
| Sustained turn, Mach 0.9 at 30,000 ft | 8.96°/s | 9.50 (+6.1%) | **9.46 (+5.6%)** | +7.4% |
| Sustained turn, Mach 0.6 at 10,000 ft | 15.7°/s | 16.8 (+6.5%) | **16.7 (+6.1%)** | +7.1% |
| Range on internal fuel, relative | 1.00 | 1.08 | **1.07** | 1.12 |
| Best cruise lift/drag | 9.88 | 10.46 (+5.9%) | **10.41 (+5.4%)** | +10.4% |
| Drag at Mach 1.4, 40,000 ft | 7,910 lb | 8,256 (+4.4%) | **8,326 (+5.3%)** | +2.5% |
| Climb rate, Mach 0.9 at 30,000 ft | 429 ft/s | 404 (−5.7%) | **404 (−5.9%)** | −4.1% |
| Low-speed static margin (negative = unstable) | −4.3% | −3.9% | **−5.1%** | not run |

- Use the stage 4 column. The coarse-mesh column shows how far the answer moves with a poorer mesh. The gains come from small
  differences between large numbers, so a percent or two either way means little; range is the least certain.
- **Low-speed stability changed direction.** Stage 3 said the new wing makes the aircraft slightly less unstable. CFD says slightly
  more. Given the open problem above, stage 6 should design for the whole range, −3.9% to −5.1%.
- Not recalculated here: maximum lift, instantaneous turn, yaw stability and gust response. Those still rest on stage 3.
- The cranked arrow was not run in CFD, so the wing comparison itself is still stage 3's.

![Drag against lift](img/cfd_polars.png)

## 2. Can you trust it?

F-16 against NASA tunnel data. The low-speed data is [TP-1538](https://ntrs.nasa.gov/citations/19800005879); Mach 1.6 is the F-16C
model in [TP-3355](https://ntrs.nasa.gov/api/citations/19930022544/downloads/19930022544.pdf), read from its plots to about ±3%.

| Check | CFD | NASA | Gap |
|---|---|---|---|
| Lift slope, low speed | 0.0618 per degree | 0.0652 | −5%, passes the 10% target |
| Lift slope, Mach 1.6 | 0.0645 per degree | 0.0680 | −5%, passes |
| Neutral point, Mach 1.6 | 62.0% of chord | 59.8% | 2.2% of chord |
| **Neutral point, low speed** | **39.0%** | **30.7%** | **8.3% of chord; changes unstable to stable** |
| Drag due to lift, Mach 1.6 | 0.252 | 0.233 | +8% |
| **Drag due to lift, low speed**, to 5° / 10° | 0.177 / 0.215 | 0.119 / 0.182 | **+49% / +18%** |
| Minimum drag, Mach 1.6, with friction added | 0.042 | 0.051 | −17% |

![Checks against NASA](img/cfd_checks.png)

The low-speed tunnel points are drawn at Mach 0.15 only to place them on the chart.

**What this means:**

- **Lift is good at both ends of the speed range.** The lift change between the two wings also agrees with stage 3 to within 1.2%
  at every Mach number.
- **Drag totals are not good enough to use directly.** Only the difference between the two aircraft is used, added to NASA's F-16 data.
- **There is no NASA check between Mach 0.6 and 1.4 in this project.** Those points rest on the method alone.

### The low-speed neutral point

I tested two explanations. Neither closes the gap.

| Test, F-16 at Mach 0.3 | Neutral point |
|---|---|
| Standard run | 39.0% |
| Engine jet removed | 39.3% |
| Finer mesh with a sharp strake edge | 37.9% |
| NASA | 30.7% |

What remains, as possibilities and not findings: vortex lift from the strakes that this mesh and frictionless method miss, tail
effects, and strake or body shapes that I had to estimate in stage 2. Settling it would need viscous CFD, which is heavy for this PC.

## 3. Method

- **Solver:** SU2 8.6.0, frictionless flow (Euler), half the aircraft, tail and flaps at zero. Friction comes from stage 3's method.
- **Engine:** the inlet swallows air at a set rate and the nozzle blows a jet at outside pressure. Forces are on the outer skin only.
- **Points:** Mach 0.3, 0.6, 0.9, 1.4 and 1.6, three angles each, both aircraft: 30 runs, 1.2 hours, all settled.
- **Shapes:** both come from SolidWorks. The larger wing is a new part, `cad/f16_class_larger_wing.SLDPRT`: one solid body, no errors.
- **Solver check:** drag of a 10° wedge at Mach 2 is within 2% of the exact answer. A subsonic aerofoil, which should have
  no drag here, gives 0.00003.

**Mesh check**, F-16 at Mach 0.9:

| Mesh | Points | Lift slope | Neutral point | Drag due to lift | Drag at 0° |
|---|---|---|---|---|---|
| Coarse | 66,000 | 0.0773 | 34.7% | 0.140 | −0.0076 |
| **Medium, used** | 119,000 | 0.0786 | 34.9% | 0.134 | −0.0044 |
| Fine | 199,000 | 0.0792 | 34.1% | 0.132 | −0.0029 |

Lift and drag due to lift change by 2% or less from medium to fine. Drag at zero angle does not settle. It is also negative below
Mach 1, because the inlet and nozzle insides are left out and the mesh error is as large as the drag itself. That is why I do not
use it. I stopped a second study with another numerical scheme after three of its six runs.

## 4. For you to review

1. The larger wing's gain is real but small: about 6% in turning, paid for with 5% more empty weight and more supersonic drag.
2. Is it acceptable to carry the low-speed stability gap forward? I suggest yes, because NASA's own data covers that speed range.

Next is stage 5, structures: loads, spars, ribs, skins and weight. Its weight figure could shift these gains by a few percent.

## 5. Files

| Run | Does |
|---|---|
| `python -m cad.variant` | Builds the larger-wing part (SolidWorks closed) |
| `python -m cfd.campaign` | Meshes and runs all 30 points; skips finished ones |
| `python -m cfd.increment`, `python -m cfd.studies grid` or `stability`, `python -m cfd.known` | Coarse-mesh, mesh, stability and exact-answer checks |
| `python -m cfd.analyse`, then `python -m tools.stage4_figures` | Results in `data/stage4_results.json`, and the figures |
