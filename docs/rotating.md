# Rotating blade equilibrium

Start with one converged steady run and the KATANA export at that collective.
A hover map point must also pass its eligibility checks. The example uses
the first blade of a symmetric rotor. The same method covers either rotation.

```sh
python -m vortex.rotating straight/point-004 straight-6 examples/rotating-isotropic.json --divisions 64 --steps 4 --out rotating
```

The stationary and rotating cases hold the same aerodynamic strip forces
at the quarter chord. Stationary means zero centrifugal preload with the
running aerodynamic load retained. It is a numerical control. The example
specifies 70 GPa Young's modulus, 0.30 Poisson ratio through the equivalent
shear modulus and 1600 kg/m³ solid density. All are illustrative.

## How to read the results

Review `report.json`, `stationary.csv` and `rotating.csv`. Axes follow
Vortex at azimuth zero, radial outward, tangential toward increasing
azimuth and axial positive downstream. Lift therefore gives negative
axial displacement. Moments are about the radial line at the CAD root.
Positive pitch change increases aerodynamic pitch. Distances are metres.
The peak fraction uses centroid motion divided by the original radial span.

- The mesh preserves all authored section stations. It follows the
  reference centroid curve, including offsets and sweep. Forces split
  between adjacent quarter-chord points with conserved force and moment.
- Each radial interval has two rigid half links with a finite XYZ joint
  at their midpoint. Four-point integration supplies distributed mass,
  transverse mass moments and integrated inverse bending and torsional
  rigidity. Torsion uses an ellipse approximation based on section moments.
- Joint rotations accumulate along the span. The speed-dependent potential
  is minus half the squared speed times the change of polar mass moment.
  Its derivative updates centrifugal force at the displaced mass points.
  Four points per station preserve the transverse mass second moments.
  Aerodynamic forces keep their original direction as their arms move.
- The Newton solve ramps strip load and speed squared together. It checks
  a positive definite tangent at each accepted equilibrium, backtracks
  large steps and fails on residuals above 1e-9 N m or an unresolved joint
  rotation over 0.5 rad. Repeat with finer divisions and more load steps.

This reduced beam assumes inextensible links and rigid sections. It omits
shear deformation, radial elongation, gyroscopic transients and local
contact stresses. Its zero-speed response can differ from the small-motion
[solid calculation](anvil.md). The beam and solid use different kinematics,
mass discretizations and geometry approximations. Compare the two fixed
loads within this study to isolate rotation. No strength rating follows.

## Spanwise laminate schedules

```sh
python -m vortex.rotating straight/point-004 straight-6 examples/rotating-laminate.json --divisions 64 --out laminate
```

The optional [material card](../examples/rotating-laminate.json) is an
illustrative balanced skin over a light core. Zone ends use fractions of
structural span from the first CAD section to the tip. Every break is
inserted in the mesh. Within each zone, bands run from the exterior
inward. Each inner scale shrinks the polygon about its area centroid.
The remaining central polygon uses the core material.

Ply thickness sets the relative contributions to each band's membrane
stiffness and density. The scale boundaries set the actual band area.
This is a homogenized model, so doubling all ply thicknesses in one band
without changing the boundaries leaves that band unchanged. Angles are
degrees from the span direction. The solver transforms the plane-stress
stiffness for each ply, sums by thickness and eliminates the free transverse
membrane strain. It rejects extension-shear coupling. Band area weights
use squared scales. Bending, approximate torsion and transverse mass
moments use fourth powers. The report lists the resulting coefficients.

The calculation omits local ply bending, stacking-order effects, warping,
delamination and failure. Inspect those separately before using a layup
as a manufacturing specification. No DF-01 material measurements were
provided with the geometry.
