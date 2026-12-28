# Rotating blade bending estimate

## Static blade and material checks

Create a test sheet from the exact KATANA export and a material card.
The [example](../examples/static-blade.json) contains illustrative inputs.
Each row carries the CAD pose digest. The reader also checks the STEP,
station assembly, blade hand and case before solving on blade one.

```sh
python -m vortex.stiffness results/heli examples/static-blade.json --out results/sheet
python -m vortex.stiffness results/heli material.json --readings tests.csv --source "Specimen and test revision" --out results/check
python -m tools.stiffness_study --out results/independent.json
```

Edit a copy of template.csv. Use one unique test name per reading. Radii
are in metres from the shaft. Enter the actual load and gauge locations,
including the clamp location for grip rotation. Record signed increments
from the unloaded state. Keep the band blank when the uncertainty is unknown.
A blank measurement produces a prediction only. Check the local axes before
entering data. With the first blade along +X, the positive directions are
+Z for flap and +Y for edge. Grip slope is positive toward the loaded axis.

| Channel | Load | Reading and optional absolute band |
| --- | --- | --- |
| flap_mm, edge_mm | Force in N | Displacement in mm |
| grip_flap_deg, grip_edge_deg | Force in N | Root slope in degrees |
| twist_deg | Pure spanwise torque in N·m | Rotation in degrees from a torsionally fixed clamp |

The nonrotating beam includes optional concentric bands and independent
grip stiffnesses. Torsion uses the same chord⁴ law as static elastic trim,
with a separately supplied reference GJ. The inferred GJ is a calibration
estimate. Compare a different reading after fixing the input. No bend–twist
coupling, local bearing stress or laminate failure is resolved. The 325 mm
KATANA example predicted 1.6505 mm flap and 0.1207 mm edge motion under
separate 1 N tip loads. A 0.002 N·m torque gave 0.3718° twist. No specimen
readings were supplied for this example.

### Published checks

- The glass/epoxy cantilever in [Abhinay and Rao, Table 4](https://www.ijera.com/papers/Vol4_issue9/Version%206/T4906142147.pdf)
  uses a 700 × 24 × 16 mm beam and 53 GPa. All five reported displacements
  differ from the beam calculation by less than 0.0001 mm. They track the
  closed form to the reported precision. Treat this as a consistency check.
- For the three IM7/8552 laminates in [Babuska, Table 3.2](https://digital.lib.washington.edu/bitstreams/4a6e1c2c-b732-4199-a485-271c0d6407bf/download),
  using tensile modulus in place of cantilever modulus would reduce
  predicted deflection by 14.7–18.4% under the same geometry and force.
  Identify the test method when supplying constants.
- The 75% load readings in [ECN-C-00-055, Table 5.5-8](https://publications.tno.nl/publication/34628012/vs1e80/c00055.pdf#page=70)
  provide a separate blade check. Calibrate a uniform rigidity at 7.65 m
  on blade 66 before fatigue. At the withheld 12.65 m tip the prediction
  is 380.2 vs 504 mm flap and 91.1 vs 94 mm edge. A two-zone fit splits
  the loaded span halfway and uses both blade 66 readings. On blade 67
  before fatigue it predicts 504 vs 502 mm flap and 94 vs 102 mm edge.
  The specimens share a design. No stiffness beyond the load point is
  identifiable, and the absent post-fatigue tip stays excluded. These
  results illustrate transfer within this test family only.

Use a converged steady run with its original case, summary, rings and blade-load files.
The command checks these against each other before integrating a single blade's strip loads.
Stages and blades are numbered from one. Use a fresh output directory.

```sh
python -m vortex run examples/hover.json --out results/rotor
python -m vortex.beam results/rotor --young-pa 70e9 --density 1600 --divisions 48 --out results/beam
```

The modulus in Pa and density in kg/m³ are illustrative. For a KATANA project, supply
the **matching export directory** with `--katana`. The solver checks the STEP and
assembly CSV digests, the geometry and pose, the radial planes and tip radius.
The default clamp is at the active aerodynamic root. Set `--grip-m` to a smaller
shaft radius if the section data extend inboard to the desired clamp. Mass and
centrifugal tension include only the blade outboard of that clamp.

For generic cases the fallback is the same symmetric 12% solid profile used by the
viewer, even if a different aerodynamic polar is loaded. Explicitly supplying
`--rectangle 0.02 0.04` replaces any CAD or analytic approximation with a uniform
section 20 mm wide tangentially and 40 mm high axially.

## Output and assumptions

- `beam.json` records inputs, section model, loads at the clamp, mass, maximum slope,
  displacement/span ratio, warnings and station results. `stations.csv` gives each
  station in SI units. Positive axial displacement is downstream along +Z. Positive
  tangent is toward increasing azimuth for either shaft rotation.
- Each section is filled with one isotropic material. A straight reference line
  passes through the section centroids. The full second moment matrix retains
  the coupling of tangential and axial bending from section twist. Centroid
  offsets, sweep loads and load eccentricity are omitted.
- Cubic Hermite beam elements apply strip forces at their actual radii. The
  requested division count is approximate because the grid keeps the clamp,
  tip, strip centers and distinct section breaks. Centrifugal tension at a cut
  is the integral of density times area times angular speed squared times radius
  over the remaining span. This tension adds geometric stiffness in both planes.
  The energy field includes both elastic bending and this stiffness contribution.
- Normal stress combines the section-average centrifugal stress and the bending
  stress at polygon vertices. Curvature uses the outboard element at a shared
  node and the final element at the tip. Repeat with more divisions to check
  convergence, particularly for stress. Large deflection (>5% of span) or slope
  (>0.1) triggers a review warning.
- This linear, one-way estimate excludes shear deformation, torsion, spin
  softening, dynamics, laminate construction, grip contact and stress concentrations.
  It cannot establish strength margins. For detailed modeling use the
  [ANVIL solid transfer](anvil.md) with actual supports and material data.

## Verification

The zero-speed rectangular reference is a 1 m cantilever with a −100 N tip force
and 70 GPa modulus. The 20 × 40 mm section gives −4.46429 mm displacement and
0.223214 J of strain energy. The optional ANVIL test compares all nodal slopes
and displacements, clamp force and energy with ANVIL's analytical reference.
The rotating tests check the exact tension profile of a uniform blade, reversal
of rotation, bending about rotated axes and mesh sensitivity. These checks cover
the equations and data transfer.

## Full solid comparison

Use the [ANVIL aerodynamic transfer](anvil.md) of a single blade at zero phase,
in KATANA coordinates with a full ymin clamp at the origin and ymax tip.
Supply the **aerodynamic-only** transfer so the comparison can apply the
centrifugal field exactly once. Install SciPy in an environment with ANVIL.

```sh
python -m vortex.solid results/heli-run results/heli results/heli-transfer --density 1600 --speeds 0 1500 3000 --out results/response
```

The command checks the transfer and CAD fingerprints, six aerodynamic resultants,
clamp and tip. It reads ANVIL's SolidCase, loads, material matrix, C3D10 shape
functions, Gauss rule and face quadrature. Vortex assembles the full 3D stiffness
and SciPy solves the sparse systems. No external CalculiX process is involved.
The first solve finds the displacement from centrifugal loading. Initial stresses
at the integration points provide geometric stiffness proportional to RPM squared.
The second solve at each speed applies the **same** aerodynamic forces to the
prestressed solid. The outputs are incremental displacements averaged over tip
face area. The beam comparison uses the same clamp, density and elastic modulus.
The command writes comparison.json and tips.csv. A full mesh needs several GB
of memory. For the optional integration test set VORTEX_SOLID_TRANSFER to the
original transfer alongside the run and export paths. To [view deformation
in 3D](viewer.md#blade-deflection), add `--vtk`. Set VORTEX_SOLID_RESULT to the
resulting directory to check the saved case and volume digests in the integration
test without repeating the solve.

For the KATANA helicopter example the source loads came from 3,000 rpm at
6° collective. The mesh had 47,493 quadratic tetrahedra, 86,342 nodes and
258,726 free translations. Material assumptions were E = 70 GPa, Poisson
ratio 0.30 and density 1,600 kg/m³. The largest relative free-DOF residual
under the aerodynamic loads was 3.44e−7.

| Preload rpm | Solid axial tip (mm) | Beam axial tip (mm) | Absolute difference relative to solid |
| ---: | ---: | ---: | ---: |
| 0 | −6.40554 | −6.21030 | 3.05% |
| 1,500 | −4.61078 | −4.50049 | 2.39% |
| 3,000 | −2.51018 | −2.46826 | 1.67% |

This is a numerical comparison for one discretization and an ideal homogeneous
blade. The preload sweep isolates stiffness. It does not predict flight loads at
the lower speeds. Spin softening, large-deformation equilibrium, laminate behavior,
grip compliance and aerodynamic feedback are omitted. Check solid mesh convergence
and measured deflections before drawing conclusions about hardware.

## Grip flexibility and directional stiffness

Both `vortex.beam` and `vortex.solid` accept `--grip FLAP EDGE` in N m/rad.
Translations and torsion remain fixed. Each bending rotation has a spring.
The solid ties the whole root face to two rotations about X and Z through
the KATANA origin. It projects the force vector, elastic stiffness and
initial-stress stiffness onto the same displacement basis. The results
include rotations for both preload and aerodynamic increment. Omit the
option to retain the original clamp. The beam's separate `--grip-m`
specifies the radial support position.

```sh
python -m vortex.solid results/rotor results/blade results/transfer --density 1600 --speeds 0 1500 3000 --grip 500 1000 --orthotropic examples/blade-orthotropic.json --vtk --out results/flexible
```

The optional engineering constants use the KATANA frame, with Y spanwise.
`E_pa` gives X, Y, Z moduli. `G_pa` and `nu` give XY, XZ, YZ values in
that order. The first axis in each Poisson ratio is the loading direction.
The [symmetric compliance matrix](https://abaqus.uclouvain.be/English/SIMACAEMATRefMap/simamat-c-linearelastic.htm)
must be positive definite. The solid uses its inverse for preload, stress
and displacement. The beam uses spanwise E only. Material axes are constant
through the whole solid. This approximation omits ply stacking, contact,
bolt preload, slip, large rotations and dynamic spin effects.

With the illustrative constants above, fixed 3000 rpm aerodynamic loads
and the coarsest helicopter mesh below, axial tip response changed as follows.

| Support and material | 0 rpm preload (mm) | 3000 rpm preload (mm) |
| --- | ---: | ---: |
| Clamped, isotropic | −6.4343 | −2.5203 |
| Flexible, isotropic | −7.3685 | −2.6739 |
| Clamped, orthotropic | −6.6206 | −2.5614 |
| Flexible, orthotropic | −7.5549 | −2.7093 |

The inputs describe a sensitivity exercise. Measure grip moment versus
angle and directional coupon properties before comparing a real assembly.
Mesh comparisons require identical settings. The separate band solver
currently supports the fixed isotropic configuration only.

## Composite section and distributed grip

For the [rebuilt KATANA example](katana.md#rebuild-a-scheduled-blade), try
an illustrative low-density core, two reinforcement bands and a 15 mm grip.

```sh
python -m vortex.beam results/rebuilt/run --katana results/rebuilt/rotor --grip-m 0 --young-pa 3e9 --density 550 --layup examples/blade-layup.json --divisions 64 --out results/layered
```

In a design study, place `shells` and `contact` inside the beam object.
Supply a grip origin before the active root. The contact extends outward
from that origin and must fit inside the inactive span. Remove point
rotational springs when using distributed contact.

Each band is a scaled copy of the outer contour about its centroid.
Provide inner scales in decreasing order, starting from an outer scale
of one. The last inside contour bounds the core. Use convex sections or
check nesting independently. The specified fiber angle is relative to
the blade span. Uniaxial off-axis compliance follows the [plane stress
transformation](https://ocw.mit.edu/courses/3-11-mechanics-of-materials-fall-1999/f193c908ec10d95c0bc67c904b65397a_MIT3_11F99_laminates.pdf).
Area, mass and axial stiffness use differences of squared scales. Bending
stiffness uses fourth powers. Axial strain is shared across the bonded
section and each band contributes its own extreme longitudinal stress.

The root rests on transverse line springs in N/m², integrated over the
contact length with cubic element shape functions. Root translation and
slope are both free. Reactions include all nodal forces and couples about
the inner edge of the contact. Axial retention remains implicit.

For the selected 2,800 rpm hover blade, this example gave 26.75 g modeled
mass, 55.42 GPa effective axial modulus and 74.11 GPa effective bending
modulus. The predicted axial tip displacement changed from −3.408 to
−3.410 mm over 16 to 128 nominal beam divisions. This is a sensitivity
study. It omits ply-level failure, shear transfer, anisotropic coupling,
friction and contact lift-off. The solid model requires separate material
and support inputs.

## Mesh refinement and solver check

Repeat the same mesh, transfer and solid workflow with different target
sizes. Preserve the original STEP, clamp, load strips, speeds and material.
Supply at least three transfer and result directory pairs in any order.

```sh
python -m vortex.convergence --level coarse/transfer coarse/response --level middle/transfer middle/response --level fine/transfer fine/response --cross-check --out results/mesh-study
```

The command checks provenance and equilibrium residuals. It sorts by target
size, requires increasing node and element counts, then saves mesh-study.json
and refinement.csv. Changes are relative to the finer prediction. A near-zero
denominator leaves the percentage empty. Check the trend at every speed.

| Target size (mm) | C3D10 elements | Nodes | 0 rpm (mm) | 1500 rpm (mm) | 3000 rpm (mm) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 6.25 | 23,135 | 44,527 | −6.43427 | −4.63050 | −2.52034 |
| 5.25 | 34,246 | 63,980 | −6.41322 | −4.61672 | −2.51369 |
| 4.50 | 47,493 | 86,342 | −6.40554 | −4.61078 | −2.51018 |
| 4.00 | 63,048 | 112,157 | −6.39516 | −4.60435 | −2.50732 |

In the helicopter study, the last axial change was 0.162%, 0.140% and 0.114%
respectively. All three sequences were monotone. The last change was larger
than the previous change at zero and 1500 rpm. These values measure sensitivity
to remeshing and load redistribution. They give no formal continuum error bound.

The optional cross-check uses the coarsest mesh at zero and maximum preload.
It differentiates quadratic cardinal polynomials, assembles isotropic stiffness
directly from tensor products and factors the reordered band with LAPACK
Cholesky. It shares the ANVIL geometry, constraints, load vectors, four-point
integration rule and tip averaging with the main sparse solve. Element forces
are reassembled to check free-node equilibrium. The largest difference between
the two axial tip results was below 0.000001 mm. Both methods use the same
physical assumptions. No independent experimental deflection is available.

The example required 4.88 GiB for the factor band alone. The default 6 GiB
allocation guard applies only to this band. Leave additional memory for
the mesh, load integration and solver workspace. Omit `--cross-check` for the
refinement report alone. Set `--band-gib` to adjust that allocation limit.

## Nested materials on a quadratic solid

Use the same verified run, KATANA export and aero-only transfer as the uniform
comparison. Supply the core density and a layered specification. Both models
use the same clamp or the same two rotational springs. Distributed contact is
not part of this solid comparison.

```sh
python -m vortex.solid results/run results/katana results/transfer --density 550 --speeds 0 1500 3000 --layered examples/solid-bands.json --out results/bands
```

Each band has a spanwise effective modulus from the beam layup. Specify
the remaining engineering constants separately in KATANA axes, with span
along Y. E_xz_pa is the common transverse modulus. G_pa uses XY, YZ, ZX.
The Poisson ratios use XY, XZ, YZ. The core uses core_E_pa and core_nu.
These illustrative equivalent properties omit off-axis coupling, interfaces
and ply failure. A full laminate law would require additional constants.

The solid evaluates stiffness at four integration points per tetrahedron.
Interpolate corresponding CAD vertices along the span. Scale about the
section area centroid and use edge crossings to identify each band. The
outer material extends to the actual mesh surface if it exceeds the linear
interpolation. Inspect outside_section_points, the population of each band,
beam and solid mass and the signed tip components across several refinements.
An unsampled band stops analysis. Centrifugal forces use the element mean
of the four sampled densities. The implementation retains the normal
quadratic shape function mass integration within that element. Use
conforming band meshes for local stresses before attempting a strength check.
