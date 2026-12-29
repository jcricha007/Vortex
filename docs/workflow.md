# How Vortex fits together

Start in **Workflow** at the top of the workbench. It reads the active
case, shows which section model is attached and links to relevant controls.
For a coaxial pair it directs you to spacing and speed studies. The external
blade-resolved path currently accepts only an isolated rotor.

```mermaid
flowchart TD
    K["KATANA project or station table"] --> C["Vortex case and blade inspection"]
    P["Measured or computed section polars"] --> C
    C --> D["Axisymmetric disk CFD"]
    C --> F["Flight and blade motion"]
    D --> S["Trim, schedules and design"]
    D --> W["3D mean field and tip paths"]
    S --> E["Rebuild selected rigid pose"]
    E --> R["Converged steady Vortex run"]
    R --> A["Strip loads to ANVIL"]
    E --> A
    E --> O["Optional OpenFOAM MRF"]
    O --> V["3D flow and integrated loads"]
    R --> Q["Compare with test data"]
    V --> Q
```

## Choose the calculation

| Question | Method | Read the result |
| --- | --- | --- |
| What thrust, torque and shaft power does this rotor produce? | [Axisymmetric flow](model.md) with blade forces and swirl, plus an independent blade-element momentum calculation | Mean field, strip loads, convergence and section coverage |
| How do two coaxial rotors interact? | [Two disks](coaxial.md), with optional [time-dependent tip filaments](wake.md) | Stage totals, wake trajectories and load histories |
| How does a blade move around the disk? | [Flight analysis](flight.md) with cyclic pitch and harmonic motion | Azimuth histories, hub moments and measured comparisons |
| Which blade and controls meet the duty cycle? | [Schedule and design](optimization.md) with structural limits and optional static torsion | Energy, mass, control path, rejected trials and finer-grid verification |
| Can the drive track those commands? | [Rigid schedule replay](optimization.md#replay-actuator-response) with lag, inertia, drive torque and uniform dynamic inflow | Tracking, thrust deficit, saturation and signed shaft work |
| What does the blade carry? | [Beam](beam.md) or [ANVIL transfer](anvil.md) with matched CAD and steady strip loads | Reactions, stress estimates, incremental deformation and equilibrium |
| What does flow around the blade surface look like? | [Experimental OpenFOAM case](mrf.md) for one isolated rotor | Volume velocities, pressure, wall checks and surface-integrated loads |

The disk solver iterates blade loading against a two-dimensional axial and
radial grid with swirl. The [workbench](viewer.md) revolves the mean field
for display in 3D. Tip paths add a separate wake model. The forward-flight
and drive tools use their own reduced inflow equations. Their thrust values
can differ at the same command. Compare like quantities from matched cases.

## From a design to separate engineering checks

1. Import the [KATANA project](katana.md), inspect units, scale, rotation and
   posed pitch, and select an appropriate [section model](sections.md).
   Keep profile and test provenance. CAD alone cannot supply lift or drag.
2. Run the disk solver. Check convergence, thrust and torque signs,
   reversed flow and polar coverage. Refine the grid and domain and compare
   with a measured baseline. Withhold invalid points from the search.
3. Run schedules and design comparisons. Static torsion updates incidence
   inside the flow iteration. The beam checks bending separately. For a
   deformed selection, recreate the unloaded candidate and run a separate
   rigid comparison before exporting CAD. A loaded twist field is specific
   to one condition.
4. Rebuild each selected rigid pose. Preserve the new project, case,
   posed section rings and STEP. Repeat the steady analysis at the same
   command and confirm the rebuilt loads. A new pose needs matching meshes.
5. For structural review, mesh the STEP as a solid in ANVIL. Transfer
   the steady Vortex strip forces and check six-component balance before
   applying centrifugal preload. Vortex can solve incremental displacement
   on the ANVIL mesh and export quadratic VTU results. The ANVIL transfer
   is one way. The solid solution does not move the fluid mesh.

## Where OpenFOAM fits

The built-in studies run without an OpenFOAM installation. Use the external
path on a shortlist of matched cases when pressure distribution, viscous
torque or three-dimensional flow around the blade matters. The fluid mesh
is the air surrounding the blade. The structural mesh is the blade itself.

```mermaid
flowchart TD
    G["Case plus posed blade rings"] --> B["Closed rotor surface"]
    B --> M["Fluid mesh and rotating zone"]
    M --> X{"Mesh and zone checks pass?"}
    X -->|No| H["Review geometry and mesh settings"]
    H --> M
    X -->|Yes| U["Steady MRF with simpleFoam"]
    U --> T["Pressure and viscous thrust and torque"]
    U --> L["Open 3D fields in VTK"]
    T --> J["Check loads and compare with measurements"]
```

The existing adapter targets OpenCFD v2312. It prepares a fresh case with
blade surfaces lofted from posed rings, a rotating cell zone and a
stationary outer domain. The fixed-mesh, multiple reference frame (MRF)
approximation targets steady hover and axial flow. The default **Run
simulation** button invokes the built-in disk calculation. Native OpenFOAM
execution is a separate command-line operation on a configured host.

Use [the MRF procedure](mrf.md) when native work resumes. Check layer
coverage, y+, the rotating wall and zone, residuals, load stability, domain
and mesh sensitivity. Review the pressure and viscous force and moment
components across matching rotor axes and units. Preserve the external run
directory, including rotor.foam, mrf-history.csv and mrf-summary.json.
See the [OpenFOAM steady solver](https://doc.openfoam.com/2312/tools/processing/solvers/rtm/incompressible/simpleFoam/)
and [forces documentation](https://doc.openfoam.com/2312/tools/post-processing/function-objects/forces/forces/).

**Current boundary.** Native rotor acceptance is pending. RIPTIDE can
inform installation and execution checks on the same host. Its marine
validation cannot establish rotor accuracy. Vortex still needs isolated
rotor comparisons against thrust, torque and pressure measurements.
The OpenFOAM totals are for comparison. There is no automatic pressure
and shear mapping from OpenFOAM to ANVIL, moving-mesh blade passage,
blade-resolved coaxial solve or two-way fluid–structure coupling.
