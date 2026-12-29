# Rotating blade bending estimate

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
the equations and data transfer. A comparison against a rotating solid solve or
measured deflections remains outstanding.
