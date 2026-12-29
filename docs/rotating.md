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

## Spindle, grip and root attachment

```sh
python -m vortex.rotating straight/point-004 straight-6 examples/rotating-laminate.json --grip examples/rotating-grip.json --katana-root ../Katana --divisions 64 --out attached
```

Choose a trusted KATANA checkout or omit `--katana-root` with the package
installed. The importer verifies the CAD project file, geometry and pose.
It reads the service spindle dimensions from KATANA and requests the
turned profile for a tubular grip. The support includes journal bending,
grip bending and a seated pin with independently specified pitch, flap
and edge stiffnesses. The [example](../examples/rotating-grip.json) has
illustrative stiffnesses and elastic constants. Replace them with fixture data.

Journal and grip bending are condensed at the midpoints of their radial
intervals. The barrel integration includes its bore, rounded slot back,
flats and the pin hole up to the pin center. It omits side recesses and the
pitch horn. The tail uses two rectangular plates with a reduced width near
the pin. The captured length through the jaw end moves rigidly. Aerodynamic
loads and blade mass inside it are retained. Hardware mass is excluded.

The pin report resolves force transverse to the current pin axis and
moment about its displaced center. Double shear and projected bearing
are nominal averages. The model assumes seated contact. It records
clearance without simulating slip, impacts, bolt preload, local pressure
or fretting. Pitch reaching the service stop prevents release of a result.
The grip stiffness inputs describe a sensitivity case. No attachment
allowables are implied.

## Check structural refinement and measurements

```sh
python -m vortex.rotating_study straight/point-004 straight-6 examples/rotating-laminate.json --grip examples/rotating-grip.json --katana-root ../Katana --levels 32 64 128 256 --out refinement
python -m tools.rotating_reference --out ecn.json
```

Refinement keeps the aerodynamic grid, material breaks and CAD sections
fixed. Each comparison evaluates the coarse prediction at all fine
stations. The last two refinements must each change displacement by at
most 0.5% of the finer peak, radial pull by 0.1%, and both projected
pitch and support joint angles by 0.01°. These numerical reporting
thresholds are independent of the 5% linear motion flag.

Use a copy of `template.csv` for actual blade 1 measurements from the
same pose and operating condition. Add signed readings relative to the
unloaded state, an absolute nonnegative uncertainty band and a specimen
or test identifier. Positions are shaft radii in metres. Use mm in
the axial and tangent channels and degrees of pitch change in the pitch
channel. Repeat the command with `--readings samples.csv` and a new output
folder. Without data the result explicitly remains unmeasured.

The separate [ECN check](https://publications.tno.nl/publication/34628012/vs1e80/c00055.pdf#page=70)
reuses the [two-zone stiffness fit](beam.md#published-checks) on blade 66
before fatigue. The finite-rotation model uses the same pull forces at
zero rpm and compares both gauges against blade 67 before fatigue. The
128-division tip predictions are 503.04 mm flap and 93.99 mm edge for
measurements of 502 and 102 mm respectively. This checks static bending
transfer between related specimens. It cannot validate the DF-01
attachment, layup, centrifugal loading or operating conditions.

## Feed deformation back to the flow

```sh
python -m vortex.coupled straight/point-004 straight-6 examples/rotating-laminate.json --grip examples/rotating-grip.json --katana-root ../Katana --divisions 64 --relaxation .55 --out coupled
```

Use the original steady, single-rotor solution with the separate wake
model disabled. The coupled calculation starts a fresh Vortex flow.
After the first radius of flow travel, each half-radius checkpoint
maps air reactions to the beam, solves its nonlinear equilibrium and
relaxes the joint coordinates toward the new shape. The next flow
samples use the updated quarter-chord velocity and section axes.
The solver resolves lift and drag into the rotor frame and computes
signed shaft torque about the displaced pressure points.

Flow annuli and the disk plane stay fixed. The fluid receives axial force
and shaft torque. Radial reaction is retained by the blade but omitted
from the axisymmetric flow forcing. The model cannot resolve a moving
wake, azimuthal dynamics or flutter. Steady numerical convergence does
not demonstrate dynamic stability.

Inspect `checkpoints.csv`, `stations.csv` and `strips.csv`. The report
distinguishes baseline rigid thrust and torque, the fixed-load rotating
response, and the final coupled solution. At three consecutive flow
checkpoints the relative load change must be below 0.001 and field
change below 0.003. Both the angular correction and the pressure-point
motion divided by rotor radius must be no larger than 0.0001° expressed
in radians. The history column `twist_residual_deg` is the larger of those
two corrections in degree equivalents. The angular and positional
corrections are also recorded separately.

Step exhaustion or a grip stop prevents export. Check the review reasons
for force imbalance, reversed flow, section limits and excessive motion.
A screen retains the uncertainties of the source polars and support
properties. A coupled record cannot replace its original operating map or
be reused as an undeformed ANVIL transfer.
