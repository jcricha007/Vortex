# KATANA project import

Use an installed KATANA package or pass a trusted local checkout containing `katana_app`. The direct importer runs KATANA's own document migrations, effective station calculation, section generator and assembly transforms. The workbench never accepts an executable path from a project or an HTTP request.

```sh
python -m vortex serve --katana-root ../Katana
python -m vortex.katana ../Katana/samples/helicopter-blade.katana --katana-root ../Katana --collective 6 --cad --out results/heli
python -m vortex run results/heli/case.json --out results/heli-run
```

In **Rotor → Import geometry**, choose a `.katana` file. A successful import replaces the case with the project's rotor, RPM, pitch, axial velocity, density and any attached polar. The initial solver configuration is 12 cells/R and up to 6,500 steps. The blade preview uses the sampled KATANA profiles, with station twist and collective applied once. **Check blades** resamples the project after pitch changes. **Detach KATANA preview** keeps the projected case and returns to the assumed section for geometry checks. A saved case or a study replay contains projected stations. Reopen the original project to recover CAD inspection after reopening a case.

## Check an entire handoff ZIP

For a prepared multi-rotor package, run the following from Vortex.

```sh
python -m vortex.handoff DF-01-KATANA-Vortex.zip --katana-root ../Katana --out results/import
python -m vortex.katana results/import/DF-01-Straight/source.katana --katana-root ../Katana --collective 6 --cad --out results/main-screen
```

The first command checks every SHA256SUMS member, then verifies the STEP,
assembly, station projections and normalized sections against their receipts
and original millimetre profiles. A trusted checkout also rebuilds the case
and posed rings from each source project. Use `--native` for an installed
KATANA. Without either option, the check uses only prepared data and does
not verify source projects. The checks guard against mismatched files.
They do not authenticate the publisher.

Each folder contains the isolated case, source project and checked geometry
inputs. Open its case.json for a projected model or source.katana for editing.
Archive utilities and converters stay in the ZIP. If a project rejects
tubular grips, use the KATANA revision recorded by the exporter.

Keep the supplied import settings separate from aerodynamic studies.
The second command creates a separate illustrative 6° main pose. A new
collective requires a new pose receipt even when the unposed profiles match.
Do not combine main and tail cases as coaxial disks.

## Handoff for validation

For a computed check before collecting measurements, use the
[Reynolds refinement study](reynolds.md). It reports interpolation error
and the share of thrust and torque attributable to low-Re sections.

Start with the original .katana project per blade revision. The commands
above generate the full CAD and case directory. Preserve the unposed
profiles, posed assembly, STEP, manifest and KATANA receipt together. Keep
station numbers and the authored reference for collective, twist and
rotation. A STEP file by itself cannot supply the section measurements.

```sh
python -m vortex.sectionstudy results/heli results/heli-run --out results/section-request
python -m vortex.stiffness results/heli examples/static-blade.json --out results/static-request
```

| Record | Use in Vortex |
| --- | --- |
| Normalized unposed coordinates and profile digests | Match each Cl/Cd sweep to the exact station. Keep measured and computed sources separate. |
| RPM, collective, axial speed, air properties and blade revision | Reconstruct operating points. At the same pitch, additional steady runs can share one section request. |
| Signed drive torque, tare and absolute bounds | Fill the [shaft template](../examples/shaft-template.csv). Include independent mechanical watts only when available. |
| Material revision, layup, clamp radius and support | Replace the illustrative properties with coupon data. Keep known loads and signed grip, bending and torsion readings on the [pose-specific test sheet](beam.md#static-blade-and-material-checks). |

If only geometry is available, generate the blank requests and retain the
numerical predictions as screening data. Repeat the section and static
requests after a pose or blade change. Use the [section workflow](sections.md#katana-station-measurements)
to verify Reynolds and incidence coverage after the new solution.

## Rebuild a scheduled blade

Use the helicopter CAD export above for a [design comparison](optimization.md#compare-blade-designs).
The example uses two 2,800–3,000 rpm options, 45 seconds of hover and 75 seconds of
axial flow. Its illustrative beam has a 70 GPa span modulus, density of 1,600 kg/m³
and rotational grip stiffnesses of 500 and 1,000 N m/rad.

```sh
python -m vortex.design results/heli/case.json examples/helicopter-schedule.json examples/helicopter-designs.json --katana results/heli --out results/heli-design
python -m vortex.rebuild ../Katana/samples/helicopter-blade.katana results/heli-design/design.json --condition 1 --katana-root ../Katana --out results/rebuilt
```

Repeat with condition 2 and another output folder for the second pose. Use
the same KATANA release and the source project that generated the initial export.
The rebuild checks the base case, geometry and pose, selected controls, station
mapping and centered section contours. It requires directly authored radial
stations without root offset, precone or attached polars. Re-establish
profile evidence for changed geometry. The original project stays untouched.

Open the new **blade.katana** for editing. Its operating point holds the
selected command. The old results stay with the original project. Review
**check.json** for the input report digest, differences in the new aerodynamic
and beam solutions and modeling warnings. Mesh **rotor/cad/geometry.step**
afresh. In the [ANVIL transfer](anvil.md) use **run** for the source solution
and **rotor** for the matching export. Pass the same grip and density to
[the solid calculation](beam.md#grip-flexibility-and-directional-stiffness).

With KATANA 0.7.0 the selected example reduced tip chord by 10% and tip
twist by 0.5°. Both rebuilt poses reproduced the predicted shaft power and
thrust. At 2,800 rpm, with the same grip and a solid Poisson ratio of 0.30,
the transverse tip responses were as follows.

| Condition | Pitch | Beam | Solid at 5.25 mm mesh setting |
| --- | ---: | ---: | ---: |
| Hover | 7.290° | 3.151 mm | 3.202 mm |
| Axial 1 m/s | 7.517° | 2.950 mm | 2.998 mm |

Solid values use the mean tip displacement under incremental air loads with
centrifugal preload. The 6.25 mm hover mesh gave 3.210 mm. These comparisons
check software consistency. Both models share the load prediction, assumed
material and grip. The example still uses generic section aerodynamics.

## Geometry and units

The Vortex frame in metres is (Y, −X, −Z) of the KATANA assembly in mm divided by 1,000. A local +Y span maps to +X at zero clocking. Positive KATANA lift maps upstream in Vortex. The nominal disk radius is the root offset plus span times cosine of precone. The same affine projection places each station and polar radius. The active root starts at the largest of 0.05 R, the hub radius and the first authored station. Inspect the actual grip location before a structural analysis.

The steady model projects out sweep, dihedral and tip shaping. The STL preview includes the sampled blade surfaces and omits hub, grips and fasteners. Loop blades require a different aerodynamic model and are rejected. If a project includes negative total pitch, enter a **KATANA pitch override** before importing. This changes the operating point in the imported copy only. An imported polar may be synthetic. Coverage and provenance still matter.

## Outputs and checks

The CLI writes the projected case, station report, closed blade skins, `geometry.json` and a `katana.json` receipt. The optional **--cad** route needs KATANA's CAD dependencies. It also generates the full KATANA handoff under `cad/`, compares the posed assembly rings to the sampled preview, and records the STEP digest for structural transfer. Use the generated STEP for matching even when another export looks identical.

Local KATANA 0.7.0 checks included the following sample projects.

| Project | Nominal radius | Check |
| --- | ---: | --- |
| FPV tri-blade | 64.75 mm | Three posed blades, five stations, native and browser import |
| Helicopter blade | 325 mm | 6° collective override, CAD handoff, closed skin and steady solution |
| Tail rotor | 113 mm | 95 mm span plus 18 mm root offset, 7° override |
| Curved swept blade | 325 mm | 38 effective stations in the projected model |
| Tabulated FPV prop | 64.75 mm | Embedded synthetic polar and fluid data |

These are geometry and software checks. For local integration tests, put the KATANA checkout on `PYTHONPATH`, set `VORTEX_KATANA_SAMPLES` to its samples directory and run `python -m unittest tests.test_katana tests.test_workflow.ServerTests.test_workbench_http`.
