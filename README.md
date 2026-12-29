# Vortex

**Rotor CFD for hover and axial flight** · 0.5.16 engineering preview

Vortex solves the axisymmetric incompressible flow around one rotor or a coaxial pair.
Blade elements apply thrust and torque to the grid, and the local flow feeds
back into each section's angle of attack. Use it to compare operating points,
inspect the mean wake, and identify cases worth a blade-resolved run.

Choose **Workflow** in the workbench to see the active rotor, data sources
and appropriate analysis paths. The [workflow map](docs/workflow.md)
explains where KATANA, the Vortex solvers, ANVIL and OpenFOAM fit together.

The [blade engineering guide](docs/engineering.md) covers nonlinear 3D solids,
ply stress and joint contact, Campbell diagrams and variable-speed blade
response. The [four DF-01 comparisons](validation/README.md) are numerical
screens with illustrative material, preload and operating inputs.

Enable **Track tip vortices** to compute a time history of each blade's loads
and inspect the modeled trajectories. Try **Counter-rotating hover** for
an interacting pair. Use [Coaxial interaction](docs/coaxial.md#compare-with-isolated-rotors)
to separate upper and lower thrust, shaft power and swirl changes. Try
**Nagashima · 80 mm coaxial** for a two-stage measurement check.
Use **Wake loads** to inspect time histories, frequency
spectra and shaft orders. See [wake dynamics and refinement results](docs/wake.md).

![Vortex 3D speed slice below counter-rotating blades and their modeled tip filaments](docs/wake-3d.png)

The browser reconstructs the mean field in 3D. The optional [VTK viewer](docs/viewer.md)
also reads **volumetric OpenFOAM and VTK results** directly.

Open **Results** to [compare steady runs and signed blade motion](docs/results.md).
Start Vortex with a saved case or [exchange portable VALINOR project copies](integration/valinor/README.md).
The [engineering plan](docs/roadmap.md) separates numerical checks from measurement needs.
The [main audit](docs/main-audit.md) records the PR 1–80 baseline,
measured discrepancies, regression scope and follow-up corrections.

### Check a prediction

For a [KATANA handoff ZIP](docs/katana.md#check-an-entire-handoff-zip), verify
the source and posed sections before running a [Reynolds study](docs/reynolds.md).
For coaxial rotors, [compare starting conditions](docs/coaxial.md#diagnose-slow-convergence)
before drawing conclusions about either stage. [Local acceleration](docs/acceleration.md)
is optional for longer runs.

Open [isolated hover maps](docs/hover-map.md) in Results to compare RPM and
collective. Check the reason for each withheld point before transferring
loads to the corresponding ANVIL blade meshes. The [blade root report](docs/anvil.md#add-centrifugal-and-acceleration-loads)
separates aerodynamic and inertial loads and checks the complete rotor at the shaft.

Evaluate [centrifugal stiffening with finite rotations](docs/rotating.md)
at the same strip loads with and without rotation.
Compare [spanwise laminate schedules](docs/rotating.md#spanwise-laminate-schedules),
[KATANA grip compliance](docs/rotating.md#spindle-grip-and-root-attachment),
[mesh and gauge checks](docs/rotating.md#check-structural-refinement-and-measurements)
and [two-way sectional feedback](docs/rotating.md#feed-deformation-back-to-the-flow).
Inspect [combined blade loads in 3D](docs/viewer.md#inspect-combined-blade-loads)
or review reactions and spanwise section loads in CSV. Both DF-01 main
blade screens require nonlinear follow-up. See the [main audit](docs/main-audit.md)
for the baseline checks and outstanding comparison errors.

The [study archive](validation/README.md) contains thirteen ZIPs, including measured
comparisons, numerical studies and their limitations. Run `python -m tools.check_studies --replay`
to verify the archive and repeat the NASA hover, static APC power, blade stiffness
and coaxial checks.

Replay [blade motion and disk measurements](docs/flight.md#offset-hinge-and-independent-measurements)
or [reduce wind-tunnel forces](docs/sections.md#low-reynolds-reference-and-balance-data).
Check [blade compliance, grip rotation and torsion](docs/beam.md#static-blade-and-material-checks)
with a pose-matched KATANA test sheet.
Explore [grip stiffness and directional materials](docs/beam.md#grip-flexibility-and-directional-stiffness)
on an ANVIL solid and inspect the incremental displacement in 3D.

Use the [APC pitch audit](docs/verification.md#apc-station-and-pitch-audit)
to compare manufacturer geometry with measured blade stations. Generate
[KATANA section requests](docs/sections.md#katana-station-measurements) at the
Reynolds numbers observed in your own runs. Check the sensitivity of
[forward-flight thrust to flapping](docs/flight.md#nonuniform-inflow-and-flapping)
or [tip deflection to mesh refinement](docs/beam.md#mesh-refinement-and-solver-check).

Compare [propeller thrust and power](docs/verification.md#isolating-the-zero-lift-assumption)
with and without section camber, import [measured low-Reynolds polars](docs/sections.md#measured-low-reynolds-polars)
or [check prescribed cyclic controls](docs/flight.md#compare-measured-controls) against rotor data.
For a KATANA blade, [compare beam and solid tip deflections](docs/beam.md)
and [inspect the 3D response](docs/viewer.md#blade-deflection).
Use [power uncertainty](docs/optimization.md#power-uncertainty) to see whether an
equal-thrust improvement survives changes in grid resolution and measurement error.

### From a blade design to an operating point

[Schedule RPM and collective](docs/optimization.md#schedule-rpm-and-collective)
over an ordered set of thrust requirements. [Compare blade designs](docs/optimization.md#compare-blade-designs)
by shaft energy and mass, subject to loading, stress and deflection constraints.

Use [Optimize rotor](docs/optimization.md) to search chord, twist, speed and pitch
at a required thrust. [Minimize worst-case power](docs/optimization.md#operating-envelope)
at several airspeeds and densities. Check the selected design on a finer grid and compare
[power at equal thrust](docs/optimization.md#equal-thrust-comparison). Use
[Forward flight & ground effect](docs/flight.md) for a separate single-rotor
comparison with advancing and retreating blade loads.
[Cyclic pitch and hub trim](docs/flight.md#cyclic-pitch-and-hub-trim) balance mean
hub bending moments at fixed collective.

Open a [KATANA project](docs/katana.md) with its posed blade sections or import a station table.
The [airfoil polar builder](docs/sections.md#reynolds-dependent-generation) accepts section
coordinates, four-digit NACA codes and fixed-Reynolds XFOIL tables.

Use **Check blades** to examine geometry and **Trim to a target** for thrust or
torque. On counter-rotating pairs, [balance both targets](docs/controls.md#simultaneous-thrust-and-torque-balance)
with independent pitches. Use **Study** to compare one or two variables.
Grid, domain and wake sampling sweeps automatically report
[numerical sensitivity](docs/studies.md#numerical-sensitivity) at matched operating points.
Open a point with **Re-run** for the field view. [Operating studies](docs/studies.md)
describes the screening rules, limits, exports and repeatable command-line workflow.

Check [shaft torque and power](docs/verification.md#shaft-torque-and-power)
with signed tare, measurement bands and optional dynamometer readings.
Use [Compare measurements](docs/verification.md#comparing-measured-runs) for a test stand CSV or the three NASA hover points.
Compare [UIUC propeller measurements](docs/verification.md#propeller-measurements)
at static and wind tunnel conditions. Check [section data coverage](docs/sections.md#section-data-coverage)
to see how much thrust and torque come from strips at a data limit.

Transfer a converged run to an [ANVIL structural case](docs/anvil.md) with an equilibrium check
for each blade strip and for the complete set of applied loads.
Include optional [centrifugal and inertial loads](docs/anvil.md#combined-rotating-loads)
using solid density. Estimate [rotating blade bending](docs/beam.md) with section
polygons from the matching KATANA export. For time-varying aerodynamic reactions, inspect
[blade-root spectra and rainflow counts](docs/wake.md#root-histories-and-fatigue-preparation).

At 1,250 rpm and 8° collective the reference case predicts a thrust coefficient
of **0.004895**, 6.65% above the measured 0.00459. At 5° the bias grows to
15.78%. [Review the comparison and assumptions](docs/verification.md) before
using the numbers. The example uses a generic section polar.

## Run locally

Use Python 3.10 or newer with NumPy. From a checkout on Windows, run these
commands in PowerShell. The launcher prefers the local virtual environment.

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\Launch-Vortex.cmd
```

On any supported platform with NumPy installed, run `python -m vortex serve`
from the repository root. The server binds to 127.0.0.1 and opens a local
browser tab. Use `--no-browser` to print the address without opening it.
Stop the server with Ctrl+C. No remote services, CAD license, WSL or OpenFOAM
installation are needed.

1. The first run solves the two-blade reference rotor. Choose **Three-blade axial**
   to load a smaller illustrative propeller. Edit RPM, pitch, inflow or blade stations.
2. **Import geometry** accepts KATANA station CSVs and pyHyp rotor-generator
   planforms. Check the cutout and section polar. See [input conventions](docs/model.md).
   Use **Check blades** before solving to inspect the posed assembly and
   **Export STL** to download the [geometry bundle](docs/geometry.md).
3. Choose **Run simulation**. In **3D wake**, drag to orbit, scroll to zoom,
   move the slice, switch fields and press **Play** to follow each blade.
   Use **2D section** to probe the original meridional field. In the 2D plot,
   the segments mark the active disk and flow is positive to the right.
4. **Save case** writes reusable JSON. **Export run** downloads a ZIP with
   the case, run summary, station loads, history and a ParaView field.
   Changing an input clears the previous solution. A step-limited run is marked
   unconverged in the view and export.

## Run studies from a terminal

Use an unused output directory for each command. Multiple values generate the
Cartesian product of RPM, collective and mesh resolution.

```sh
python -m vortex run examples/propeller.json --out results/axial
python -m vortex.wake examples/coaxial.json --out results/pair
# Optional viewer requires vtk
python -m vortex.view results/pair
python -m vortex run examples/hover.json --collective 5 8 12 --out results/pitch
python -m vortex run examples/hover.json --cells 8 12 16 24 --out results/mesh
python -m vortex run examples/propeller.json --rpm 3800 4800 5800 --inflow 4 --out results/rpm
python -m tools.hover_check
python -m unittest discover -v
```

Each sweep produces `sweep.csv` and one directory per point. Exit code 0 means
every point met the numerical stopping criteria, 2 means a step limit was
reached or the command line was malformed, and 1 indicates a case or file
error. Review warnings even for converged cases.

| File | Use |
| --- | --- |
| `case.json` | Reopen the exact normalized inputs |
| `summary.json` | Thrust, torque, shaft power, rotor coefficients, diagnostics, warnings and model version |
| `blade-loads.json`, `blade-*.csv` | [Mean blade reactions](docs/blade-loads.md), shear, bending and individual root resultants on converged runs |
| `rings.csv` | Integrate or compare loads, flow angles, local Mach and Reynolds numbers |
| `history.csv` | Inspect the approach to steady flow |
| `field.vtk` | Open the positive-radius meridional plane in ParaView. The axes are axial distance and radius in metres. |
| `wake.json`, `wake.vtk`, `trajectories.csv`, `loads-*.csv` | Inspect filament paths and time histories when wake tracking is enabled |

## Scope

The disk solver predicts mean thrust, torque, swirl and coaxial interaction.
The filament model estimates azimuthal changes in blade loads on that mean flow.
Neither resolves blade surface pressures. The separate OpenFOAM workflow
still needs a native rotor run and validation. Power, torque and wake paths
have no experimental validation here. Ground effect, cyclic pitch, descent
and airframe interference are outside the current model.

- [Model, units, import formats and numerical limits](docs/model.md)
- [Section polar grids, NeuralFoil and CCBlade comparisons](docs/sections.md)
- [Coaxial cases and signed stage balances](docs/coaxial.md)
- [Independent rotor controls, linked speeds and target trim](docs/controls.md)
- [Operating studies and comparison files](docs/studies.md)
- [3D fields and playback](docs/viewer.md)
- [Time-resolved wake model](docs/wake.md)
- [OpenFOAM and KATANA blade surfaces](docs/mrf.md)
- [Computed hover field and measured thrust plot](docs/hover.png)
- [Checks against NASA data and mesh sensitivity](docs/verification.md)
- [Development plan and relevant open-source projects](docs/roadmap.md)
