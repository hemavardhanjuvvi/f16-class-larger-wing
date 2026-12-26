# Stage 7: full CAD

**Result: the whole aircraft is built in SolidWorks from the project data, with no overlapping parts in any of the four positions checked.** It has
63 components: wing structure, body frames, moving surfaces, engine, landing gear, and spaces for fuel, cockpit and avionics. All 11 hinged
surfaces reach their limits.

**It weighs 15,931 lb, 4.3% below the 16,641 lb estimate.** That is inside the 5% target, but partly by luck: some groups are heavy and others
light (section 2).

**The body is laid out, not designed for strength.** Only the wing box and the wing joint were sized, in stages 5 and 6.

![On the ground](stage7/ground.png)

## 1. Checks

| Check | Result |
|---|---|
| Parts built with a geometry fault | 0 |
| Overlaps: flight, ground, surfaces at one limit, surfaces at the other | 0, 0, 0, 0 |
| Hinge angles, 11 surfaces | All correct |
| Wing skins drawn, per side | 792.7 lb; stage 6 sized 793.0 lb |
| Second program (Gmsh) reading the STEP file | 139 bodies, as in SolidWorks; volume differs by 0.02% |
| Space for fuel in the body | 164 ft³; 139 ft³ after 15% for tank walls and pumps. 119 ft³ needed |
| Trial change: rudder hinge 72% to 68% of chord, flaperon hinge 79% to 75% | Both rebuilt from the data without a fault; the flaperon front moved 7.29 in, as calculated |

The overlap check covers the end positions, not the landing gear or surfaces part-way through their travel.

## 2. Weight

| Group | Drawn, lb | Statistical estimate, lb |
|---|---|---|
| Wing | 2,523 | 2,670 |
| Body | 3,898 | 2,903 |
| Horizontal tail | 378 | 215 |
| Fin and rudder | 250 | 451 |
| Engine | 3,234 | published weight |
| Landing gear | 769 | same figure, not weighed from the drawing |
| Systems, fasteners and other items not drawn | 4,880 | statistical |
| **Total** | **15,931** | **16,641** (stage 5 estimate) |

The body and horizontal tail are simple, heavy shapes that a strength design would lighten. The fin lacks its detail structure. The statistical
equations are Raymer's, written from memory. I could not check their coefficients against the book.

## 3. Drawings

Six sheets, 34 × 22 in: [drawings.pdf](stage7/drawings.pdf). They cover general arrangement, inside layout, wing structure, wing joint, moving
surfaces and body frames.

- The views are live. The dimensions are drawn by script from the same data, so rerun the script after a change.
- The SolidWorks student licence prints "Educational Product" on every sheet.

![Inside](stage7/flight_inside.png)

![Fuel, cockpit and avionics spaces](stage7/flight_spaces.png)

![Wing joint](stage7/wing_joint.png)

## 4. What it is not

- **Wing load path through the body.** Only 1 to 2 in of frame remains above the engine, and the wheel bays cut the lower half of the four frames that
  carry the wing. A real design has to solve this first.
- **Wing joint to frames.** The lugs and pins are sized. Their fastening to the frames is not designed.
- **Last body frame (z 560).** Its ring has a gap at the bottom, where there is no room between the nozzle and the skin.
- **Wing skin.** It still needs thicker pads beside the joint bolts and near the tip, as found in stage 6.
- **Landing gear.** Legs, wheels, swing and doors are drawn. Shock struts, braces, locks and actuators are not, and nothing is sized for landing.
- **Moving surfaces.** Hollow skins only: no ribs, hinge fittings or actuators.
- **Pictures.** Thin green dashes on the body are the frames showing through in the display. The overlap check finds none there.

## 5. Files

| File | Content |
|---|---|
| `cad/full/aircraft.SLDASM` | The aircraft: positions Flight, Ground, Travel_A, Travel_B, Layout |
| `cad/full/wing_joint.SLDASM`, `cad/full/*.SLDPRT` | Wing joint; single parts |
| `cad/full/aircraft.step` | Neutral file for other CAD programs |
| `cad/full/drawings.SLDDRW`, `docs/stage7/drawings.pdf` | Drawings |
| `data/aircraft.yaml`, section `full_cad` | The dimensions to change |

To rebuild, close SolidWorks and delete the parts to be redone from `cad/full`. Then run `bash cad/run_stage7.sh`: about 15 min, or 35 with many parts.
For the trial change, run `python -m cad.trial_change`.
