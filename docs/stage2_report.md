# Stage 2: baseline CAD

**Result: pass for the outer shape.** The aircraft is one solid SolidWorks part, driven by `data/aircraft.yaml`. It rebuilds
with no errors when dimensions change. The wing matches NASA to within 0.01% and total wetted area (outer skin
area) to within 1.5%. 77 automated tests pass. Mass and part interference are not checked yet, because there is no internal structure or assembly.

![The part in SolidWorks](img/cad_iso.png)

## 1. What was built

| File | What it is |
|---|---|
| `cad/f16_class_baseline.SLDPRT` | The part: 1 solid body, 331 linked variables driving 1,414 dimensions, every sketch fully defined |
| `cad/f16_class_baseline.step` | The same shape for CFD and other CAD programs |
| `data/aircraft.yaml` | **The one file to edit.** Its new `outer_shape` section holds the body shape |
| `cad/dimensions.txt` | Generated from the YAML; SolidWorks is linked to this file. Do not edit it by hand |
| `cad/build.py`, `update.py`, `check.py` | Build the part from nothing, refresh it, and check it without SolidWorks |

To change the aircraft: edit `data/aircraft.yaml`, save and close SolidWorks, then run `python -m cad.update`. It takes about two
minutes and refuses to save if a feature fails. Also run it if the project folder moves, because the link stores a full path.

Left out: wing-tip launchers and missiles, control-surface gaps, landing gear, antennas, and the internal structure
(stages 5 and 7).

## 2. Does it follow the dimensions file?

Each row changed the source file only, rebuilt the part, and measured it.

| Change | Span | Volume | Skin area, with ducts | Errors |
|---|---|---|---|---|
| Baseline | 360.00 in | 734.61 ft³ | 1,607.0 ft² | 0 |
| Wing area +25% | 402.49 in | 758.49 ft³ | 1,726.1 ft² | 0 |
| Wing sweep 40° to 45° | 360.00 in | 734.30 ft³ | 1,606.2 ft² | 0 |
| Tail span and area +10% | 360.00 in | 736.35 ft³ | 1,619.7 ft² | 0 |
| Spine raised 2.25 in | 360.00 in | 739.48 ft³ | 1,608.4 ft² | 0 |
| Inlet area +10% | 360.00 in | 733.65 ft³ | 1,606.9 ft² | 0 |
| Back to baseline | 360.00 in | 734.61 ft³ | 1,607.0 ft² | 0 |

A 25% larger wing at the same aspect ratio should span 360 × √1.25 = 402.49 in, and it does. To check that errors are really
noticed, I also moved the tail off the body: the rebuild failed and three features were flagged.

The cranked-arrow delta is a different planform. It needs its own wing feature, not just new numbers.

## 3. Does it match NASA?

Overall size and wing are measured from the STEP file with Gmsh, a separate program. The inlet opening is calculated from its
curve, and wetted areas are mostly SolidWorks face areas, regrouped to NASA's components. NASA values are the 1/15-scale
model figures in TP-3355, scaled up.

| Quantity | NASA | This model | Difference |
|---|---|---|---|
| Overall length, with probe | 49.34 ft | 49.34 ft | 0.00% |
| Wing span | 30.00 ft | 30.00 ft | 0.00% |
| Wing area | 300.0 ft² | 300.0 ft² | 0.00% |
| Wing mean chord | 11.32 ft | 11.32 ft | 0.01% |
| Wing sweep | 40.0° | 40.0° | 0.00% |
| Inlet opening | 5.74 ft² | 5.77 ft² | 0.4% |
| Wetted area: fuselage | 775.8 ft² | 791.3 ft² | 2.0% |
| Wetted area: wing | 341.1 ft² | 345.0 ft² | 1.2% |
| Wetted area: horizontal tails | 127.8 ft² | 133.8 ft² | 4.7% |
| Wetted area: vertical tail | 128.7 ft² | 124.3 ft² | -3.5% |
| Wetted area: ventral fins | 30.6 ft² | 30.2 ft² | -1.2% |
| **Wetted area: total** | **1,404 ft²** | **1,425 ft²** | **1.5%** |

The first six rows were inputs, so they show the CAD was built correctly. The wetted areas were not used to shape the
model, so they are the real test of the traced body.

NASA does not say where one component ends and the next begins. I inferred two boundaries from its numbers: the fin includes the
fairing below it, and the wing starts at the widest point of the strake. The total does not depend on either choice.

![The solid under NASA's drawing](img/cad_vs_nasa.png)

At the 59 places compared, the CAD outline is on average 0.2 to 0.3 in (full scale) from NASA's drawn line, and at most 1.4 in. The
shape was traced from this drawing, so this shows careful tracing, not independent proof.

## 4. What is published, traced and estimated

| Basis | Items |
|---|---|
| **Published by NASA** | Wing planform and section name, tail areas, spans, sweeps and thickness, overall length, wing position, inlet area |
| **Traced** from TP-3355 Fig. 2, about ±0.75 in full scale | Body, canopy, inlet and strake outlines; tail positions; ventral fin shape |
| **Estimated by me** | Cross-section roundness between the traced top, bottom and side; strake and shelf thickness; the duct behind the inlet lip; nozzle opening and depth; probe thickness |

- **This is an F-16-class shape, not a replica.** Cross-sections are the weakest part. They matter most for transonic drag,
  which depends on how cross-section area changes along the body, so treat stage 4 transonic drag with that in mind.
- **Wing section.** I had no published coordinates for the NACA 64A204, so it is derived from two related sections: thickness from
  the 64A010 scaled to 4%, camber from the 64A210. The trailing edge is 0.16% of chord thick so that it can be built and meshed.
- **Wing twist.** None is given in the reports used, so the wing is flat.
- **Nozzle.** NASA's 4.32 ft² exit area belongs to its tunnel model. The nozzle here is sized from the drawing and does not match it.

## 5. Problems found and fixed

| Problem | Fix |
|---|---|
| NASA's scanned drawing is squashed vertically by 3.8%, so my first heights were too small. The printed span and sweep angles showed it | All traced heights corrected. The nozzle then came out round, as it should |
| One variable was defined twice and referred to itself | Fixed; duplicate or undefined names now stop the build |
| The horizontal tail only touched the body, so it would not join | Its root now starts 1.5 in inside |
| Gmsh's own volume figure was 1.4% below SolidWorks' | A finer mesh converges to SolidWorks' value, so that Gmsh figure is not used |

The file was saved with a **Student licence**, which SolidWorks records in the part.
