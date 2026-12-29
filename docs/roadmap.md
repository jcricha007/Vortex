# Vortex development plan

The workbench supports isolated and coaxial screening. Version 0.5.1 adds
[surface inspection](geometry.md), [3D probing](viewer.md), [rotor controls and trim](controls.md)
and [repeatable operating studies](studies.md). These workflows run locally while native
OpenFOAM qualification proceeds separately.

Version 0.5.2 adds [simultaneous thrust and torque trim](controls.md#simultaneous-thrust-and-torque-balance),
[steady blade reactions](blade-loads.md), [load histories and spectra](wake.md#load-variation-and-shaft-orders)
and [matched numerical comparisons](studies.md#numerical-sensitivity). Use these tools
to check load signs, operating constraints and sensitivity before comparing results
with test data. Measured coaxial loads, wake trajectories and section-specific
polar coverage remain priorities.

Version 0.5.3 adds [measured point comparisons](verification.md#comparing-measured-runs),
[section polar generation](sections.md), [native KATANA projects](katana.md)
and [steady load transfer to ANVIL](anvil.md). The local helicopter example checks the
chain from CAD pose to discrete nodal equilibrium. Independent airfoil data, measured
rotor torque and a supported structural benchmark are still needed to assess accuracy.

Version 0.5.4 adds [combined body and aerodynamic loading](anvil.md#combined-rotating-loads),
[Reynolds-dependent polar generation](sections.md#reynolds-dependent-generation),
[root histories and rainflow counts](wake.md#root-histories-and-fatigue-preparation),
[uniform inflow and ground proximity](flight.md) and [bounded design searches](optimization.md).

Version 0.5.5 adds [propeller benchmarks](verification.md#propeller-measurements),
[section data coverage](sections.md#section-data-coverage), [rotating beam response](beam.md),
[cyclic pitch and hub trim](flight.md#cyclic-pitch-and-hub-trim) and
[automated equal-thrust comparisons](optimization.md#equal-thrust-comparison).

Version 0.5.6 adds [paired propeller comparisons](verification.md#isolating-the-zero-lift-assumption),
[measured section polars](sections.md#measured-low-reynolds-polars),
[prestressed solid comparisons](beam.md) with [3D deflection](viewer.md#blade-deflection),
[forward-flight measurements](flight.md#compare-measured-controls) and
[uncertainty estimates at equal thrust](optimization.md#power-uncertainty).

Version 0.5.7 adds [linear inflow and blade flapping](flight.md#nonuniform-inflow-and-flapping),
[APC geometry audits](verification.md#apc-station-and-pitch-audit),
[station-specific polar requests](sections.md#katana-station-measurements),
[structural mesh and solver comparisons](beam.md#mesh-refinement-and-solver-check)
and [multi-condition optimization](optimization.md#operating-envelope).

Version 0.5.8 adds [offset hinges and per-point measurements](flight.md#offset-hinge-and-independent-measurements),
[balance reduction](sections.md#low-reynolds-reference-and-balance-data),
[directional blade stiffness and flexible grips](beam.md#grip-flexibility-and-directional-stiffness),
[speed and pitch scheduling](optimization.md#schedule-rpm-and-collective)
and [structurally constrained design studies](optimization.md#compare-blade-designs).

Version 0.5.9 adds [higher harmonic motion and dynamic inflow](flight.md#higher-harmonics-and-time-response),
[computed station polars](sections.md#compute-katana-station-polars),
[layered beams and distributed support](beam.md#composite-section-and-distributed-grip),
[actuator replay](optimization.md#replay-actuator-response) and
[static twist feedback](optimization.md#static-aeroelastic-trim).
The [workflow map](workflow.md) separates the workbench, external checks and
future connections.

Version 0.5.10 adds [tip and pitch diagnostics](discrepancies.md),
[matched UIUC campaign checks](verification.md#reproduce-all-eight-apc-tables),
[layered solid comparisons](beam.md#nested-materials-on-a-quadratic-solid),
[blade count and section choices](optimization.md#compare-blade-counts-and-aerodynamic-profiles),
[results comparisons](results.md) and [VALINOR exchange](../integration/valinor/README.md).

Version 0.5.11 adds [low-Re interpolation comparisons](sections.md#low-reynolds-interpolation-check),
[shaft measurements](verification.md#shaft-torque-and-power),
[static blade tests](beam.md#static-blade-and-material-checks) and
[matched coaxial studies](coaxial.md#compare-with-isolated-rotors).
The [study archive](../validation/README.md) separates numerical timings,
measurement errors and demonstrations. Keep the generic and measured
options available until the actual blade and profile set has independent checks.

Version 0.5.12 adds [KATANA archive verification](katana.md#check-an-entire-handoff-zip),
[DF-01 section checks](reynolds.md#df-01-hover-screens), [optional acceleration](acceleration.md)
and [independent coaxial starts](coaxial.md#diagnose-slow-convergence).
The 40 cells/R pair and its isolates passed both starts. The 10 cells/R
control exceeded the illustrative 0.3% limit, so its ratios remain withheld.

Version 0.5.13 adds [matched operating maps](hover-map.md), finer tip
integration, low-Re sensitivity tests and full-rotor ANVIL load checks.
The [study archive](../validation/README.md) retains 25 of 36 illustrative
points in the original matrix. A separate extension of the incidence
table covers the three-blade tail at 2,400 rpm and +6°. All nine blade
meshes balance static aerodynamic loads. The study assumes ideal root
clamps and demonstration material properties.

Version 0.5.14 adds [combined blade loads](anvil.md#add-centrifugal-and-acceleration-loads),
clamp reactions, spanwise sections and [3D fields](viewer.md#inspect-combined-blade-loads).
The [DF-01 records](../validation/README.md) include nine solid load cases
in reduced form. All nine close numerically. The main blades exceed the
linear motion screen. Keep their original load cases for comparison with
rotating, geometrically nonlinear solutions.

Version 0.5.15 adds [finite-rotation beam studies](rotating.md) with
centrifugal loading on the displaced sections, balanced laminate zones,
KATANA spindle and grip compliance, refinement and measured gauge checks,
and steady two-way feedback on the disk. All four matched rigid baselines
replayed. The model still needs measured rotating loads and material data.

Version 0.5.16 adds [five blade engineering studies](engineering.md) with
verified nonlinear solid displacements, first-ply screens, local grip
contact, spin-dependent frequencies and transient sectional feedback.
The next comparisons need rotating measurements and measured joint
preload. Resolve low-speed polar coverage before interpreting ramp loads.

## Next engineering checks

1. Measure the two common outer DF-01 tail sections. Start with the
   [110 conditions](hover-map.md#request-tip-measurements) targeting +12°.
   Confirm RPM, collective, rotation and axial flow, then measure thrust
   and shaft torque. Check near-root flow on the mains against the actual
   hub and cutout before accepting the four withheld +8° points.
2. Obtain the coaxial test's root geometry, section behavior and stage
   inflow or wake profiles. The 19, 38 and 57 cells/R nominal cases pass
   the two-start check at 40 radii. The upper and lower stage errors still
   have opposite signs. Keep the default model until an independent case
   can discriminate between section, mixing and root effects.
3. Compare independent ROBIN motion and inflow records with the new fit.
   [Check omitted samples](flight.md#check-the-measured-trace-before-fitting)
   and compare the higher modes with measured blade motion.
   The 50.8 mm offset alone leaves the CT/σ bias near +0.0415. Measure blade
   mass moments and check pitch and lift references before revising the model.
4. Match a particular APC blade revision to its own tunnel measurements.
   The historical UIUC dataset now has a pinned comparison. Review the excluded
   static and high advance-ratio points and confirm the production revision.
5. Measure the actual KATANA profiles at 47% and 81% span. Investigate
   predicted tip reversal and mesh sensitivity before accepting FPV results.
6. Measure individual blade mass and center of mass, root restraint and
   spanwise stiffness. Repeat the rotating comparison on refined solid
   meshes with geometric nonlinearity and supported root contact. Check
   grip rotation and bending against
   measured loads, coupon constants and deflections. Compare the layered
   beam with independent three-dimensional composite analysis.
7. Compare schedules against measured power, transient torque and actuator
   rate limits. [Regenerate candidate poses](katana.md#rebuild-a-scheduled-blade),
   then verify unsampled conditions and refined solids.

Further VALINOR hosting work is deferred while rotor verification proceeds.
Native OpenFOAM qualification remains a separate effort.

## Development and verification

The 0.5 series implements [section physics](sections.md), [coaxial disks](coaxial.md),
[OpenFOAM case preparation and execution tooling](mrf.md) and [prescribed wake motion](wake.md).
Native MRF runs and experimental wake validation remain open. Release labels track available
code. They do not certify the analysis methods.

| Build | Deliverable | Check before advancing |
| --- | --- | --- |
| 0.1 · implemented | Projected blade geometry, coupled axisymmetric flow, case editor, sweeps, VTK export and hover comparison | Reproduce the three NASA points and retain the measured bias alongside the solution |
| 0.2 · section physics | Multiple polars by span and Reynolds number, data provenance, blade-element reference calculation and grid/domain studies | Check Cl and Cd interpolation and out-of-range handling. Compare thrust, torque and radial loading against an independent method and measured cases. |
| 0.3 · interactions | Coaxial actuator disks with explicit shaft axes, swirl signs, spacing and separate stage balances | Recover the isolated solution with one stage disabled. Check summed angular momentum, rotation direction and thrust sign. |
| 0.4 · blade-resolved baseline | KATANA blade surfaces, rotating zones, OpenFOAM steady MRF runs, mesh reports and pressure/shear integration | Verify scale, handedness, normals, clean volume meshes, wall resolution, domain sensitivity and measured pressure distributions on an isolated rotor first. |
| 0.5 · wake dynamics | Time-resolved wake comparison, phase, counter-rotation and blade passage | Establish time-step and revolution independence. Compare vortex trajectories and per-rotor loads against measured or independently reproduced runs. |

Use the tip-filament model for exploratory phase and vortex studies. Keep the
forward-flight cyclic model separate from the wake until an isolated rotor has
independent validation. Full unsteady wake coupling and acoustics remain open.

## Open-source projects reviewed

| Project | Concrete use for Vortex | Current boundary |
| --- | --- | --- |
| [pyHyp rotor overset generator](https://github.com/SEUNGHYUN-JOO/pyhyp-rotor-overset-generator) | Read the planform used for a future structured grid. Reuse the same input for mesh and screening studies. | Text importer implemented and exercised. No grid generator is run. |
| [CCBlade.jl](https://github.com/byuflowlab/CCBlade.jl) | Compare annular loading and integrated thrust and torque against a blade-element momentum solution with identical polars and loss conventions. | BEMT reference implemented with an optional Julia comparison. Compare raw SI loads before normalizing. |
| [NeuralFoil](https://github.com/peterdsharpe/NeuralFoil) and [Bora](https://github.com/chrislupp/Bora) | Evaluate Python and Rust options for offline polar generation. Carry geometry, model version and confidence into a polar record. | Polar grids implemented with an optional NeuralFoil generator. No learned model dependency. |
| [FLOWUnsteady](https://github.com/byuflowlab/FLOWUnsteady) and [its hover example](https://flow.byu.edu/FLOWUnsteady/examples/rotorhover-aero/) | Compare wake contraction and time-varying loads against a vortex-particle approach. | Future external reference for unsteady wakes. |
| [Schenk rotor geometries](https://github.com/byuflowlab/schenk2020-rotor-geometries) | Investigate traceable rotor–rotor geometries and matching test definitions. | Identify the corresponding experiments before drawing conclusions. |
| [Coaxial OpenFOAM workflow](https://github.com/ZhuangHT-1201/coaxial-rotor-cfd) | Review the CAD handoff, rotating regions, shaft sign checks and independent pressure/shear integration. | Reproduce the sign and torque checks on a single rotor first. |
| [Coaxial DUST study](https://github.com/TheMahaanOne/coaxial-rotor-dust) | Define separate spacing and phase campaigns for co-rotating and counter-rotating pairs. | Initial angle and spacing sweeps implemented with tip filaments. |
| [MITRotor](https://github.com/Howland-Lab/MITRotor) | Review modular induction and loss closures for comparison tooling. | Confirm turbine and propulsive sign conventions before comparing. |
| [preCICE OpenFOAM adapter](https://github.com/precice/openfoam-adapter) | Explore structural coupling after distributed blade loads and geometry transfer have independent checks. | Deferred until blade-resolved results are available. |

These projects are references or optional comparisons. The mean and wake solvers run
on Python and NumPy alone, with no third-party rotor code or data bundled.
Keep external solver input files, versions and raw logs with future reference
runs. Record the redistribution terms of any imported code, geometry and data
before packaging them.
