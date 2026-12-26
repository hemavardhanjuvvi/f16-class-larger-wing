# F-16-class jet with a larger wing and gust load relief

A complete aircraft design study from public data: flight simulation, CFD, structure, autopilot and SolidWorks CAD.
It compares an F-16-class baseline with a version that has a 25% larger wing and an autopilot that softens gusts.

![The final aircraft](docs/stage7/flight.png)

**Result:** about 4% faster sustained turns and 6% more range, for 7% more empty weight. Below Mach 1 the autopilot cuts peak wing bending in a standard
gust by 15% to 19%. The full story, including what fell short, is in **[docs/report.md](docs/report.md)** ([PDF](docs/report.pdf)).

**Author:** [Hemavardhan Juvvi](https://github.com/hemavardhanjuvvi). **Website:** [portfolio page](https://hemavardhanjuvvi.github.io/f16-class-larger-wing/portfolio/).

This is a study of an unarmed research aircraft. It is not cleared to build or fly.

## Start here

| I want to | Open |
|---|---|
| See the result in one page | `portfolio/index.html` |
| Read the technical report | [docs/report.md](docs/report.md) |
| Look at the aircraft | `cad/full/aircraft_step.zip`, which opens in SolidWorks and other CAD programs |
| See the drawings | [docs/stage7/drawings.pdf](docs/stage7/drawings.pdf) |
| Check a number or a source | [SOURCES.md](SOURCES.md), `data/` |

## Set up

Python 3.13 on Windows. In PowerShell, from this folder:

```powershell
py -3.13 -m venv .venv
.venv\Scripts\python -m pip install -r requirements.lock.txt
.venv\Scripts\python -m pytest
```

The 313 tests take about 3 minutes. On a fresh copy, tests that need `refs/`, `runs/` or `solvers/` are skipped. Those folders hold third-party files and
large results; [SOURCES.md](SOURCES.md) says where to get them.

**Native SolidWorks files** are not included, because SolidWorks writes the private folder path of the computer into each one. The scripts in `cad/` rebuild
them.

## Layout

| Folder | What it does | Report |
|---|---|---|
| `f16sim/` | Six-degree-of-freedom flight simulation, checked against NASA and JSBSim | [Stage 1](docs/stage1_report.md) |
| `cad/` | SolidWorks models built by script, assembly, drawings | [Stage 2](docs/stage2_report.md), [Stage 7](docs/stage7_report.md) |
| `wings/` | Lift, drag, weight and performance; the wing comparison | [Stage 3](docs/stage3_report.md) |
| `cfd/` | Meshes and SU2 runs | [Stage 4](docs/stage4_report.md) |
| `structures/` | Loads, wing sizing, stress and buckling with CalculiX | [Stage 5](docs/stage5_report.md) |
| `autopilot/` | Control law, load relief, margins, failures, missions | [Stage 6](docs/stage6_report.md) |
| `data/` | `aircraft.yaml` is the file to edit; the rest are recorded results | |
| `tools/` | Figures, tables and imports | |
| `tests/` | Automated checks | |

## Run it again

Each command reads the results of the ones above it. The recorded results are included, so you can start anywhere that does not need a missing folder.

| Command | Needs | Result |
|---|---|---|
| `python -m f16sim.nasa_cases` | `refs/` | Comparison with NASA's flights |
| `python -m wings.compare` | | Wing comparison |
| `python -m cfd.campaign`, then `python -m cfd.analyse` | SU2 | CFD, about 1.2 hours |
| `python -m structures.loads`, then `python -m structures.resize` | CFD results, CalculiX | Loads and wing sizing |
| `python -m autopilot.evaluate` | | Gust, turn, turbulence and mission flights |
| `bash cad/run_stage7.sh` | SolidWorks, closed | Full CAD and drawings, up to 35 min |
| `python -m tools.before_after` | | Before/after table and figures |
| `python -m tools.report_pdf` | Microsoft Edge | `docs/report.pdf` |

Use `.venv\Scripts\python` in place of `python`. Code style: `python -m ruff format .` and `python -m ruff check .`

## Licence

Own code and models: © 2026 Hemavardhan Juvvi, [MIT](LICENSE). The F-16 aerodynamic tables in `data/tp1538_aero.npz` are corrected from F16Model.jl, also MIT
([notice](licenses/F16Model.jl-MIT.txt)). NASA files and the solvers keep their own terms and are not included. The CAD was made with a SolidWorks **student
licence**: check its terms before any commercial use.
