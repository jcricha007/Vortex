# Steady blade loads for ANVIL

This one-way workflow builds an ANVIL solid case from a converged Vortex run. It uses ANVIL's own solid mesh, material, support and load models. Run the bridge from the Vortex checkout using a Python environment that can import the structural application `anvil.solids`. The base Vortex solver still only needs NumPy.

## Reproduce the helicopter example

The first two commands use the [KATANA importer](katana.md) and a local sample project. KATANA CAD dependencies are required for the STEP export. Keep the complete export folder.

```sh
python -m vortex.katana ../Katana/samples/helicopter-blade.katana --katana-root ../Katana --collective 6 --cad --out results/heli
python -m vortex run results/heli/case.json --out results/heli-run
python -m anvil mesh-solid examples/anvil-helicopter-mesh.json --cad results/heli/cad/geometry.step --output results/meshes --timeout 240
```

Inspect the new ANVIL mesh. In the example the blade extends along +Y, the root is the face group `ymin` and the shaft is at the origin. Substitute the generated path to `mesh.json` below. The ideal clamp, 70 GPa isotropic modulus and 0.30 Poisson ratio are **illustrative inputs for checking the transfer**. Confirm the actual mounting and material for each part.

```sh
python -m vortex.anvil results/heli-run --katana results/heli --mesh PATH/TO/mesh.json --support ymin --young-pa 70e9 --poisson .30 --max-distance .010 --out results/heli-transfer
```

For an existing unloaded ANVIL solid case use `--template PATH/TO/solid-case.json` in place of the mesh, support and material options. The bridge preserves the template restraints and material. It rejects existing point forces and surface loads. Results go to a new directory.

- `solid-case.json` is a native SI ANVIL solid case. Review the model, constrained faces and applied nodal forces in ANVIL before solving.
- `transfer.json` lists the selected stage and blade, source and target hashes, frame, support count, load counts, strip distances, force amplification and six-component balance after ANVIL readback. Keep the warnings with the model.

ANVIL can also generate a CalculiX input deck for review without starting a solver.

```sh
python -m anvil export-calculix results/heli-transfer/solid-case.json --output results/decks
```

## Combined rotating loads

Append these options to the transfer command to include the entire rotating mesh in a rigid-body snapshot.

```sh
--body-density 1600 --angular-accel 40 --gravity 0 0 -9.80665 --acceleration 2 0 1
```

The density in kg/m³ must be supplied explicitly. Choose the actual solid density or justify a homogeneous equivalent. The whole mesh rotates about the stage shaft. Keep stationary hardware out. Enter gravity and hub acceleration in target XYZ in m/s². Positive angular acceleration in rad/s² means increasing speed in the selected direction. Omitted accelerations default to zero. Without density the transfer stays aerodynamic only.

At each quadratic tetrahedron quadrature point the applied acceleration is gravity minus hub acceleration, plus the outward centrifugal term and minus angular acceleration crossed with position relative to the shaft. The bridge integrates these forces with ANVIL's element shape functions and a 125-point rule, including the curved geometry Jacobian. It checks mass properties and reports separate resultants for each contribution and their combined balance after readback. The support exclusion applies to aerodynamic patches. Consistent body loads also act at constrained nodes and can have negative nodal weights.

The example inputs above gave 0.041996 kg and 0.001256 kg m² shaft inertia on the sample mesh. At 3,000 rpm the centrifugal component along +Y was 621.94 N. These are illustrative inputs. This static snapshot omits precession, structural motion and stress stiffening. Do not reapply the same accelerations as solver body forces.

## Source and target checks

Use the complete run directory or extract a workbench run ZIP. The bridge rebuilds [integrated strip loads](blade-loads.md) from the solved rings, checks the chord, pitch, stage geometry, convergence, thrust, torque and exported strip vectors, and verifies the input digests. Older 0.5.2 runs lack digests and carry an extra warning. Never add the equivalent blade-root resultants to the same case.

The default is stage 1 and all its blades. Use `--stage 2` for the second disk and `--blade 1` for the first blade. Blade order follows positive azimuth in the saved case. ANVIL 0.40.0 meshes one connected solid at a time. For a multi-body STEP select the corresponding body when meshing and the matching blade when transferring. Inspect the body positions since CAD body IDs need not follow blade order.

- **KATANA** requires matching STEP content, millimetre source units, project geometry, CAD pose, clocking and projected sections. The bridge subtracts the stage origin, then maps Vortex positions and air-on-blade forces to KATANA axes as (-y, x, -z). Positions are already in metres. The transform reverses handedness, so moments are recomputed by the cross product in the target frame.
- **Other meshes** require `--vortex-frame` instead of `--katana`. Align the mesh to the global Vortex axes in metres, including any stage offset. Confirm alignment independently because these meshes have no KATANA identity check.

## Mapping and limits

Each strip represents a point force at a straight radial reference line. By default the candidate set is the union of named exterior face groups, excluding all nodes with any restraint. Use `--region NAME` to limit it to a blade surface. Inspect the regions and choose `--max-distance` in metres small enough to exclude adjacent parts.

For each strip, the nearest 128 eligible nodes within that distance form a patch. A weighted minimum-norm solve constrains the three force components and zero added moment about the strip point. Weights are 1 / (1 + 4 d² / L²), where L is the farthest patch distance. The bridge rejects fewer than three nodes, singular or poorly conditioned patches, and a sum of nodal force magnitudes above three times the strip force magnitude. It checks equilibrium for each patch and the accumulated case about the target origin.

This distribution preserves resultant forces and moments. Local stress near load patches and supports depends on the chosen distribution and restraint. The aerodynamic model omits chordwise pressure, sectional pitching moments, sweep and coning effects on the load line, unsteady forces, deformation feedback and fatigue. A structural solution requires a separate solver run and engineering review.

## Transfer all blades of a hover point

Start with an eligible [hover map](hover-map.md) point. Mesh each
physical blade separately from the original STEP at that collective.
Inspect the body list before selecting ANVIL's zero-based body index.
Exclude the hub, grips, linkages and all non-blade bodies.

```sh
python -m anvil mesh-solid blade-recipe.json --cad straight-6/cad/geometry.step --body 0 --output mesh-a --timeout 540
python -m anvil mesh-solid blade-recipe.json --cad straight-6/cad/geometry.step --body 1 --output mesh-b --timeout 540
python -m vortex.rotor_transfer straight/point-004 straight-6 --meshes PATH-A/mesh.json PATH-B/mesh.json --out reactions --young-pa 70e9 --poisson .30 --max-distance .020
```

The recipe uses the same fields as examples/anvil-helicopter-mesh.json.
For DF-01 the blade bodies were 0 and 1, plus body 2 for the three-blade
tail. The thin-feature mesh settings were 7.5 mm straight, 5 mm swept and
2.2 mm for the tails. The 7.5 mm swept trial differed from CAD volume by
2.49% and failed the 2% ANVIL limit. The finer mesh passed. The maximum
patch distances were 20 mm on the mains and 6 mm on the tails.

Vortex identifies each blade from its projected root and tip and locates
the root plane in the blade's own radial direction. It checks pose,
body uniqueness, source hashes, volume and the solved strip data before
writing the complete set. The posed method interpolates the verified
quarter-chord line at each strip. Shaft torque stays fixed. The difference
from the straight reference line adds a bending moment recorded in each
transfer receipt. For a single transfer the same option is `--posed`.
An assembled reaction check also requires transverse forces and bending
moments to cancel in symmetric hover.

Open each blade's solid-case.json separately in ANVIL. The example
material and planar root clamp are illustrative. These cases apply
static aerodynamic reactions only. They omit centrifugal loading,
hub compliance, gyroscopic loads, local pitching moments and structural
feedback. They provide no strength or fatigue assessment.

### Add centrifugal and acceleration loads

Reuse the same aerodynamic point, STEP and blade meshes. Give either a
uniform density in kg/m³ or an individual blade mass in kg. The latter
assigns the same mass to each blade, scaled by its own integrated volume.
Use a separate single-blade export for different measured masses. In both
cases the distribution is homogeneous, including any unmodelled cavities.

```sh
python -m vortex.rotor_transfer straight/point-004 straight-6 --meshes PATH-A/mesh.json PATH-B/mesh.json --out combined --young-pa 70e9 --poisson .30 --max-distance .020 --body-density 1600
```

The example density is a screening assumption. Replace `--body-density 1600`
with `--blade-mass-kg 0.50` for an illustrative half-kilogram blade.
The optional `--angular-accel` is positive for spin-up in the specified
rotation direction. `--gravity` and `--acceleration` are XYZ components
in KATANA axes in m/s². All three default to zero. Nodal forces already
include the selected body loads, including those on clamped nodes.
Do not add them a second time in ANVIL.

The combined export writes `vortex.rotor-transfer/2` in `rotor.json`.
It preserves the aerodynamic balance and checks the net force from the
first mass moment and the shaft torque from the polar inertia. Small
mass differences between independent meshes can leave a net in-plane
load. Review those before interpreting a nonzero shaft load as imbalance.

In `root-loads.csv` each row represents the load the blade transmits to
the grip, reduced to the first CAD station on the radial axis. A support
reaction has the opposite sign. Force axes are radially outward, toward
increasing azimuth and along +Z. Torsion, flap and edge moments use the
same axes in that order. Only the combined row is the total. Multiply
the centrifugal N/kg column by a measured mass to rescale that component
at fixed speed and unchanged mass distribution. The common density or
blade mass does not establish actual spanwise mass or bending stiffness.

### Check the clamped response and inspect loads

The `combined` folder above contains the inputs to the following checks.
Use ANVIL and NumPy for the section report. The linear solve additionally
requires SciPy, and the optional volume export and viewer require VTK.

```sh
python -m vortex.rotor_review combined --out cuts
python -m vortex.rotor_static combined --fields --out response
python -m vortex.rotor_review combined --static response --out inspection --vtu
python -m vortex.view inspection/blade-1.vtu --deform 1
```

Each blade in `sections.csv` has 21 cuts by default. The first includes
all applied loads. Interior cuts sum the nodal loads strictly outboard
of the plane and move the moment to its intersection with the radial
axis. The last cut is just outside the tip. Use `--stations` to change
the sampling. The results follow the discrete nodal distribution.
Near a cut the signed weights of a quadratic element can produce jumps.
Do not interpret the curves as local stress or pressure.

The static check solves each C3D10 solid separately. It reads the
exported forces once, enforces the full planar clamp, evaluates elastic
forces again at the element quadrature points and subtracts any direct
loads at the supports. It performs up to three displacement corrections
using the same sparse factorization. Computing strain from relative nodal
displacements reduces cancellation on long, thin blades. The free residual
norm divided by the larger of 1 N and the free applied force norm must
be at most 1e-5. Strain energy must match half the external work within
1e-6 relative to that work, using a 1e-12 J floor. Each reaction must
balance its load to 1e-6 relative, with a 1 N or 1 N m reference floor.
The `static.json` file records these checks and the peak displacement.
Optional NPZ files preserve mesh order and zero-based support IDs.

This is a small-displacement linear check without stress stiffening,
geometric nonlinearity or fluid feedback. A peak above 5% of span
triggers a review flag. This reporting convention is an engineering
screen only. Smaller displacements do not establish accuracy or safety.
For large motion, retain the original load case and repeat with measured
mass, stiffness, attachment geometry and a suitable nonlinear model.
See [3D viewing](viewer.md#inspect-combined-blade-loads).

## Local check

With KATANA 0.7.0 and ANVIL 0.40.0 the 325 mm sample at 3,000 rpm and 6 degrees collective converged using the generic section model. A 9 mm standard mesh trial failed the native element checks. The 4.5 mm thin-feature recipe passed on the paired STEP. Mesh sizing is specific to this geometry.

| Quantity | Result |
| --- | ---: |
| Quadratic tetrahedra | 47,493 |
| Mesh nodes | 86,342 |
| Clamped nodes | 100 |
| Loaded nodes across 12 strips | 1,536 |
| Largest nearest-node distance | 2.410 mm |
| Largest force amplification | 1.037 or less |
| Axial force in KATANA axes | +5.888815 N |
| Shaft moment in KATANA axes | -0.118905 N m |
| Maximum component force discrepancy | 6.3e-15 N or less |
| Maximum component moment discrepancy | 2.3e-16 N m or less |

An independent check of the generated `model.inp` read the node coordinates, restraints and 4,608 concentrated force components. None loaded a clamped node. Summing the formatted deck entries reproduced the source forces within 1.2e-14 N and moments within 2.9e-15 N m.

These figures check software transfer for this sample. The low-Reynolds-number section data, physical loading and structural response remain unvalidated. The CalculiX solver executable was unavailable during the check.

For the optional native test set `VORTEX_ANVIL_MESH` to this mesh file, `VORTEX_ANVIL_RUN` to the solved run and `VORTEX_KATANA_EXPORT` to the matching export. Run `python -m unittest tests.test_anvil` in the ANVIL environment.
