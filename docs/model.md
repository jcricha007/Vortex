# Model and input conventions

## Case definition

The versioned JSON input is the complete solver input. Start with
[hover.json](../examples/hover.json) or [propeller.json](../examples/propeller.json).
The browser displays dimensions in millimetres. JSON and solver quantities use SI,
with rpm and angles in degrees at input.

| Key | Meaning |
| --- | --- |
| `schema`, `name` | `vortex.case/1` and a study name |
| `radius_m`, `blade_count` | Shaft center to tip in metres, and number of identical blades |
| `sections` | Ordered triples of r/R, chord in metres and twist in degrees. Include a tip at exactly 1. |
| `root_cutout` | Minimum active r/R, between 0.05 and 0.70. The larger of this and the first station sets the start. |
| `collective_deg`, `rpm` | Uniform additional blade pitch and positive speed |
| `axial_m_s` | Nonnegative freestream in the downstream direction. Zero gives hover. |
| `density_kg_m3`, `viscosity_m2_s` | Constant density and molecular kinematic viscosity |
| `speed_of_sound_m_s` | Used for Mach diagnostics only |
| `eddy_viscosity_ratio` | Prescribed extra viscosity divided by ΩR². Zero disables this term. |
| `polar` | Optional triples of angle of attack in degrees, lift coefficient and drag coefficient |
| `cells_per_radius`, `max_steps` | Integer resolution from 8 to 60, and step cap from 1 to 20,000 per grid |
| `tip_subdivisions` | 1 for a midpoint per active flow cell, or 2, 4 or 8 midpoints per outer blade interval |
| `source_notes` | Optional import assumptions carried into the run |

The active pitch is twist plus collective, constrained to 0–60°. Chord and twist
are interpolated linearly. The solver rejects locally overlapping chord coverage
in the active region. A section inside the cutout can set the interpolation at
the root but carries no force inside that radius. This is a radial projection.
There is no solid hub or rotating wall.

### KATANA stations

Use the CAD handoff's `stations.csv` with `radius_fraction`, `chord_mm` and
`twist_deg` columns. Vortex converts chord to metres. Keep the unposed section
twist and enter collective once. KATANA's station CSV omits the physical radius,
blade count, hub cutout and operating point. Supply those from the rotor design.
A project showing one CAD blade can represent a rotor with multiple blades.

```sh
python -m vortex run examples/hover.json --stations stations.csv --radius-mm 325 --blades 2 --root-cutout 0.12 --rpm 2400 --collective 8 --out results/stations
```

The browser keeps the current operating point and polar when importing. Inspect
them before running. The importer flags nonzero sweep and dihedral. Thickness,
precone, root offsets, profile shape and hub hardware do not enter the equations.
Use a single conventional radial blade. Loops and toroidal blades are outside
the model. The importer follows the [KATANA CAD handoff](https://github.com/jcricha007/Katana/blob/78ee594cac50be3abfaa1e58976e80675b423de5/katana_app/cad_handoff.py).

### pyHyp rotor generator

The [rotor generator input](https://github.com/SEUNGHYUN-JOO/pyhyp-rotor-overset-generator/blob/69dc41fdac1d1f68cee68d47a2e34fb93f37ee08/examples/caradonna_tung/caradonna_tung.dat)
is a text planform. Select its rotor `.dat` file. A standalone airfoil file or
PLOT3D volume is a different input. Vortex reads `R` in metres, `nBlades`,
optional `rootCut` and the five-column `SECTIONS` table. Those columns are
r/R, chord in metres, pitch in degrees, leading-edge offset and airfoil name.
The last two columns and meshing options are ignored. The importer never opens
a referenced airfoil path. It keeps the fluid, RPM, inflow and polar from the
base case. The section angles include pitch, so additional collective starts at
zero. An explicit `--collective` adds to those angles.

```sh
python -m vortex run examples/hover.json --pyhyp caradonna_tung.dat --out results/import
```

The generator example starts at 0.19 R and supplies 8° in both rows. The
bundled reference case starts at 1/6 R and supplies 8° through collective.
The two cases intentionally retain their different root definitions.

## Blade forces

Positive axial flow points downstream. Positive torque is the torque supplied
by the shaft to the air. At the disk each ring uses the axial face velocity
$u$ and the average swirl $w$ of the adjacent cells. With section pitch
$\theta$ and blade count $B$,

$$
\phi=\operatorname{atan2}(u,\Omega r-w),\quad
\alpha=\theta-\phi,\quad W^2=u^2+(\Omega r-w)^2.
$$

Each active annulus uses its actual radial width, including a partial root
cell. At its midpoint, take $K=\rho W^2 Bc\,\Delta r\,F/2$ and compute

$$
\Delta T=K(C_l\cos\phi-C_d\sin\phi),\qquad
\Delta Q=Kr(C_l\sin\phi+C_d\cos\phi).
$$

$F=(2/\pi)\arccos[\exp(-B(R-r)/(2r|\sin\phi|))]$ is a
[Prandtl-type finite-blade factor](https://wes.copernicus.org/articles/8/363/2023/).
Here it tapers both distributed force components. The sine magnitude has a
numerical floor of $10^{-9}$. This is an engineering approximation. There is
no separate hub-loss correlation or wake induction multiplier.

The default section model uses $C_l=2\pi\alpha$ with radians, capped at ±1.2,
and $C_d=0.012+0.018C_l^2$. It describes a generic symmetric section. A supplied
table replaces both laws with linear interpolation. Use one row per angle in
ascending order. Values outside the table use the nearest endpoint. The final
ring flags and warnings identify clipping at the reported condition. Use a
polar covering the full operating range. There is no post-stall model,
Reynolds interpolation, compressibility correction or automatic link from
profile coordinates to a polar.

## Flow solve

The solver marches the axisymmetric incompressible momentum equations including
swirl on a uniform cylindrical grid. The domain spans $-3R$ to $6R$ axially
and $0$ to $3R$ radially. With $n$ cells per radius, it contains $27n^2$ cells.
The computation starts from uniform axial flow with no swirl.

- Axial and radial velocity use staggered faces. Cell centers hold pressure
  and specific angular momentum $rw$. The radial equation includes centrifugal
  acceleration. Angular momentum uses conservative fluxes, with radial viscous
  stress proportional to $\partial_r w-w/r$.
- Each ring's axial force acts on one disk face. Torque is split equally between
  its two adjacent cells. Each source uses the full associated control-volume
  mass, preserving the integrated thrust and torque even at the root.
- First-order upwind convection, centered diffusion and an explicit Euler
  predictor use an adaptive step. The scale accounts for velocity, forcing
  and diffusion. A projection removes the predictor's divergence. A radial
  eigensystem and axial cosine basis solve the separable pressure equation.
- The axis has zero normal flux. Upstream axial speed is fixed, with zero
  radial flow and swirl. At hover fluid enters from the cylindrical side.
  Gauge pressure is zero at the side and downstream end. The normal predictor
  damps side inflow with a kinetic-head term and limits reverse outlet flow.
  The projection then adjusts both fluxes. These finite boundaries affect the wake.
- Diffusion uses $\nu_{eff}=\nu+\epsilon\Omega R^2$. The default
  $\epsilon=0.0005$ supplies uniform mixing to damp unresolved wake shear.
  This is a modeling choice, with no turbulence transport equation or calibration
  to a given rotor. It affects the wake and the time required to settle.
  Reported Reynolds numbers use molecular viscosity.

### Stopping criteria

The monitor accumulates $\max(|u|,0.01\Omega R)\Delta t/R$ using the peak
axial speed over the grid. It samples after each additional 0.5 units. The
relative changes below must pass at three successive checkpoints after the
accumulated travel reaches 10.

- The larger relative change in thrust or torque against each of the last
  three checkpoints must be below 0.001. Each ratio uses the current magnitude
  with a $10^{-12}$ floor.
- The largest absolute change in any velocity component since the previous
  checkpoint divided by peak axial speed must be below 0.003.

The field diagnostic is a change over a sampling interval. It is distinct
from the maximum discrete divergence in the summary. The initial transient
is a path toward a steady solution. Do not treat it as a time-accurate startup.
The run ends at the step limit with an explicit warning if the criteria fail.

## Interpreting outputs

For full disk area $A=\pi R^2$, $P=Q\Omega$, and
$C_T=T/(\rho A(\Omega R)^2)$, the torque and power normalizations give
$C_Q=Q/(\rho A R(\Omega R)^2)=C_P=P/(\rho A(\Omega R)^3)$.
Convert any propeller data based on diameter and revolutions per second before
comparing coefficients. The ideal induced speed is
$\sqrt{(V/2)^2+T/(2\rho A)}-V/2$ for positive thrust. Hover figure of merit
is ideal power divided by shaft power. For positive axial flow the efficiency
is $TV/P$. Inapplicable metrics are null.

The browser mirrors the radial half-plane and shows signed in-plane and
out-of-plane components across the shaft. Probe values refer to the nearest
cell. Arrows show the meridional direction with nonlinear length scaling.
The VTK export uses cell-center samples as points with axes ordered axial,
radial and azimuthal on the positive-radius slice. Pressure is gauge pressure
in Pa. A disk pressure jump cannot give a blade surface pressure coefficient.
