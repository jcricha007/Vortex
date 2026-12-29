# DF-01 blade engineering studies

The five command-line tools use SI units and existing KATANA poses. The
[study archive](../validation/README.md) gives the comparison results.
These are isolated hover screens on one representative blade. Both main
cases use 500 rpm and +6 degrees. Both tails use 3000 rpm and +9 degrees.
The example strengths, pressure laws, damping and maneuvers are illustrative.
There are no measured rotating responses or approved operating limits.

## Start with the same pose and loads

Use a converged steady point, the matching KATANA export, Python with NumPy
and SciPy, and the trusted KATANA checkout for grip geometry. Use a fresh
output folder for every run. The examples assume a straight main. Replace
the two source paths together to change configurations.

```sh
python -m vortex.coupled straight/point-004 straight-6 examples/rotating-laminate.json --grip examples/rotating-grip.json --katana-root ../Katana --divisions 64 --relaxation .55 --out coupled
```

See [rotating equilibrium](rotating.md) for strip forces and conventions.
Ply and contact studies reconstruct this solution from the coupled report,
check the pose and file identities, and compare the resulting tip and
station motions, force and root moment. They reject unresolved coupled runs.
The Campbell study isolates spin. The time solver starts at rest with
the steady point as its nominal wake reference.

## Nonlinear solid and 3D fields

Use the aerodynamic-only [ANVIL transfer](anvil.md) with a complete
rotor.json in the original shaft frame, ANVIL installed, and a trusted
CalculiX executable. VTK is needed only for the optional field export.

```sh
python -m vortex.nonlinear transfer straight-solid --blade 1 --ccx /path/to/ccx --density 1600 --controls 1e-6 --threads 1 --vtk
```

The solid is an independent fixed-root comparison. It uses an illustrative
70 GPa isotropic material with Poisson ratio 0.30 and density 1600 kg/m³.
Clamp the designated root in all three translations. The C3D10 deck first
applies a centrifugal body force about the shaft with geometric nonlinearity,
then adds the original mapped aerodynamic forces as dead loads. Combined
transfers are rejected to prevent duplicate spin. The model excludes contact,
in-flight redistribution of the air loads, plasticity and laminate effects.

The reader checks both end times, full node numbering and the fixed root.
It reconstructs the centrifugal forces with reference-volume quadrature
at the displaced positions. Loads on fixed nodes are removed from the
printed external forces before summing support reactions. Each component
of the balance and the printed force sum must be within 0.001 plus
0.0005 times the larger of one or the absolute applied component in N
or N·m. Free-node residuals have a separate check. The archived runs also
meet an absolute 0.001 bound. Use `--collect` instead of `--ccx PATH`
to inspect a finished job with the same deck and no existing report.

Both main runs completed under solver defaults but missed the independent
balance test. Use `--controls 1e-6` for straight and `--controls 1e-5`
for swept. The latter is the CLI default. At 1e-6 the swept case exhausted
cutbacks during spin. The tails passed with `--controls solver`.
See the [CalculiX 2.23 manual](https://www.dhondt.de/ccx_2.23.pdf) under
DLOAD, CONTROLS and NODE PRINT. Changing field convergence changes the
solver iteration. All runs face the same postprocessing checks.

Open response.vtu in ParaView, color by magnitude_mm and apply Warp By
Vector to combined_m at scale 1. Use spin_m for the preload state and
aero_increment_m for the difference. The original mesh is undeformed.
These are displacement fields. Mesh convergence and independent strain
measurements are still needed.

## Ply recovery and grip contact

```sh
python -m vortex.failure straight/point-004 straight-6 coupled/report.json examples/rotating-strengths.json --katana-root ../Katana --out strength
python -m vortex.contact straight/point-004 straight-6 coupled/report.json examples/rotating-contact.json --katana-root ../Katana --panels 24 --out contact
```

The ply screen uses the balanced bands in the coupled solution, with
listed plies ordered outside to inside. Relative ply thickness sets the
fractions of each band. The section strain combines axial pull divided by
EA, interval bending and equivalent elliptical torsion. A free transverse
membrane resultant sets the in-plane transverse strain. The code transforms
both faces into the material axes. Read the maximum-stress component and
Tsai-Wu peak independently. Their controlling locations can differ.
The interaction parameter is F12 divided by the square root of F11 times
F22. All strengths use positive magnitudes. A ratio or index reaching
one is an exceedance of the supplied illustrative criterion.

The interface estimate differences the axial force in the outer stack
between corresponding perimeter sectors, adds axial centrifugal loading
and divides by the interface arc length. It excludes circumferential load
transfer, peel and progressive damage. The code skips comparisons across
ply drops and through the captured root. Local testing and independent
3D laminate analysis are needed there.

The contact screen balances two nominal rectangular jaw lands and a
clearance-fit cylindrical pin against the coupled load about the pin.
It solves six rigid motions plus normal approach at fixed mean retained
clamp load. Elastic normal tractions are unilateral. Tangential tractions
are capped at the specified friction coefficient times local pressure.
The KATANA bore is 3 mm and radial clearance is 0.05 mm, giving a
2.9 mm pin. Pressure slopes are in Pa/m. Inspect contact.csv for the
loaded area, opening and friction limit. At 1000 N and friction 0.24
all loaded face panels reach the cap on both mains. This is a local
static screen. It excludes torque-to-preload calibration, unloading
history, wear and feedback to grip stiffness.

## Campbell diagrams and variable speed

```sh
python -m vortex.dynamics straight/point-004 straight-6 examples/rotating-laminate.json --grip examples/rotating-grip.json --katana-root ../Katana --divisions 48 --steps 48 --retained 20 --out modes
python -m vortex.blade_transient straight/point-004 straight-6 examples/rotating-laminate.json examples/rotating-program.json --grip examples/rotating-grip.json --katana-root ../Katana --samples 384 --count 6 --out maneuver
```

At each speed the beam solves for spin equilibrium. The tangent includes
centrifugal effects. Velocity Jacobians of section masses supply inertia
and skew gyroscopic coupling. Solving the inverse eigenproblem removes
zero-inertia directions. Complex modal assurance matches the mass-weighted
shapes between adjacent speeds. Review values below 0.8. Open campbell.svg
or use campbell.csv and the crossing brackets in report.json. A sign
change interpolates a candidate order intersection. The grid can miss
grazing or unresolved crossings. Mode labels follow the tracked branch
as its dominant direction changes. Inspect radial, edge and flap fractions.
The tails share a structural blade. Their different blade counts change
the applicable excitation orders.

The transient uses a separate small-motion modal model linearized at
the undeformed blade. Stiffness varies with speed squared. The equations
include gyroscopic velocity, Euler acceleration, axial base acceleration
and 2% nominal modal damping in the example. Newmark average acceleration
iterates moving-section aerodynamic loads at each step. Inspect the
inertial and air load resultants in history.csv. Positive axial motion
is downstream. The existing `vortex.transient` actuator replay remains
a separate [drive workflow](optimization.md).

Each time_rev is one period at nominal rpm. The example ramps from
rest in six periods, adds collective and cyclic offsets plus axial
inflow and hub acceleration, removes them, brakes and records coast.
The commands interpolate by half cosine. Pitch adds cosine and sine
components of signed azimuth to collective. Motion beyond the grip
stop or the reduced model's range stops the run. The induction field
scales with rotor speed. The model excludes wake memory, dynamic stall,
hub coupling and actuator limits. Polar and reversed-flow flags remain
in the histories. All four ramp studies require review. Compare four
modes at 128 and 256 samples per nominal period on the mains, 192 and
384 on the tails, then six modes at 384 and 768 respectively.

Run `python -m tools.check_studies --replay` for archive integrity,
cross-study comparisons and order reconstruction. This verifies saved
numerical evidence. A fresh full solve also needs the matching private
geometry, transfer and solver installation.
