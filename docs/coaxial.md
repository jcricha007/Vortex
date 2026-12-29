# Coaxial flow

Enable the second rotor in the workbench or add `--spacing 0.25 0.4 --rotation -1` to a run. Spacing is axial separation divided by radius. The two disks share a cylindrical domain and radius. Both impart axial momentum and signed angular momentum. For fractional axial locations Vortex uses the same linear weights to sample and distribute forces. The steady solver does not resolve phase.

The primary axis points along +Z for rotation +1. Each stage's signed angular velocity follows the right-hand rule about +Z. Flow is positive downstream. Pitch is positive for propulsive loading in the stage's own frame. A downstream rotor inherits its parent's geometry and operating point unless overridden. It defaults to opposite rotation. The following optional case field places it at 0.35 R.

```json
"secondary": {
  "enabled": true, "spacing_R": 0.35, "rotation": -1,
  "rpm": 1250, "collective_deg": 8, "phase_deg": 30
}
```

Set enabled to false to reproduce isolated flow. Optional secondary fields include blade_count, root_cutout, sections, polar and polar_grid. Positive torque is torque imparted to the air about +Z. System torque adds signed torques. Shaft power sums each signed torque times that stage's signed angular speed. System coefficients use the primary tip speed and one disk area. Individual stages use their own speed. The BEMT reference always represents the isolated primary.

The output contains stage summaries, signed loads in the history, upper rings in rings.csv and lower rings in rings-2.csv. The convergence check requires every stage's thrust and torque to settle. A negative downstream shaft power or flow reversal requires review.

## Compare with isolated rotors

Select **Nagashima · 80 mm coaxial** or enable two stages. Under **Coaxial
interaction**, leave spacing blank for the current gap or enter up to 12
comma-separated z/R values. Choose **Compare isolated rotors**. The
optional direction comparison reverses the downstream rotation while
preserving pitch in the local propulsive frame. It assumes the
corresponding handed blade is available.

```sh
python -m vortex.interaction examples/nagashima.json --out results/nagashima
python -m vortex.interaction examples/nagashima.json --spacing 0.21052631578947367 .3 .4 .6 .8 1 --hands -1 1 --cells 12 --out results/gaps
```

The first isolate removes R2. The second uses R2's resolved profile,
speed, geometry, collective and hand at the common disk origin. Both
isolates use the pair's absolute effective viscosity, including when
the two speeds differ. Isolates are reused across gaps. Six spacings
in both directions require 15 solves.

Thrust and power ratios divide the paired total by the sum of the two
isolated values. R1 share divides upper thrust by pair thrust. A smaller
power ratio alone cannot establish a saving at equal thrust. Review
stages.csv for separate controls, loads and changes. Profiles.csv
compares signed swirl and torque, axial speed, incidence and thrust
at corresponding annuli. Positive swirl is about +Z. Review flags on
any of the three solves suppress the ratios and scored differences.
Use the wake model separately for phase and passage timing.

## Diagnose slow convergence

Set **Optional starting grid** to a smaller resolution in the workbench.
For example, compare two initializations at the same target resolution.

```sh
python -m vortex.interaction examples/nagashima.json --cells 40 --max-steps 18000 --out results/uniform
python -m vortex.interaction examples/nagashima.json --cells 40 --seed-cells 16 --max-steps 18000 --out results/nested
python -m vortex.interaction examples/nagashima.json --cells 40 --seed-cells 16 --max-steps 18000 --start-tolerance-pct .3 --out results/cross-check
```

The Nagashima preset now allows 18,000 steps. Each pair and isolate
gets a separate starting solution at its exact
controls. Vortex interpolates both staggered velocities and angular momentum
onto the target grid, restores the prescribed inlet and axis, then projects
the field to enforce continuity. A starting grid that hits its step limit
falls back to uniform initialization. A numerical failure stops that trial.
The per-grid step ceiling is 20,000. Existing input limits are honored.

Every target run starts at step zero with an empty history. After at
least ten radii of flow travel, three consecutive half-radius checks must
pass. Each stage's thrust and torque must change by less than 0.1% against
each of the previous three samples. The largest field change relative to
peak axial speed must be below 0.3% since the previous sample. A partial
interval logged at the step limit cannot qualify a solution.

Use `trials` in interaction.json for per-solve histories, initialization
and the component and location of the largest field change. The rows CSV
retains the final diagnostics even when ratios are withheld. Compare
uniform and coarse starts and still check several grid spacings. Settled
loads alone do not imply that the downstream flow has settled.

To compare the two starts in one study, use **Check both starts within %**
or the third command. Vortex solves each target twice. It compares each
stage's thrust and signed torque change relative to the magnitude of its
uniform-start value. Ratios are withheld if any check exceeds your limit,
a coarse start could not be used, or either target failed its normal checks.
This study uses 0.3% as an illustrative sensitivity limit. It does not
define a measurement uncertainty or extend the standard stop test.

The 10 cells/R pair started from 8 cells/R differed by 0.463% in upper
thrust. Both starts individually met the stopping conditions. The separate
start check caught the disagreement and withheld interaction ratios.

## Nagashima hover comparison

[NASA TP 3675, Figure 27](https://ntrs.nasa.gov/api/citations/19970015550/downloads/19970015550.pdf)
reports CT of 0.0059 and 0.0038 at 80 mm spacing and about 123 m/s tip speed.
[Lee, Yee and Oh, Figure 7](https://www.jstage.jst.go.jp/article/tjsass/52/177/52_177_168/_pdf)
describe the 9° upper and 10° lower test settings. Vortex holds these
settings fixed without trimming to the measurements. Each rotor has two
untwisted blades with 60 mm chord, 380 mm radius and 3,100 rpm. A generic
section law represents NACA 0012. The 21% root cutout and air properties
are assumptions. At tip Mach 0.363, compressibility is a limitation.

Only the measured direction, geometry, spacing and operating point receive
reference values. At 12 cells/R, counter-rotation retained 77.68% of summed
isolated thrust and 88.37% of power. Co-rotation retained 74.85% and 85.44%.
These ratios come from the model. Only the counter-rotating rotor thrust
coefficients have a measured comparison here.

At 32 cells/R, upper CT was 0.005190 (−12.03%) and lower CT was
0.004061 (+6.86%). Together they were 4.63% low. The smaller combined
error masks the stage disagreement. The lower CT rose between 24 and 32
cells/R after falling from 8 to 24. The original 40 cells/R isolates
hit the step limit at 9,500 and again at 10,000. Extending the calculation
with unchanged criteria gave the following results.

| Isolated rotor | Uniform start, steps | 16 cells/R start, target steps | Thrust difference |
| --- | ---: | ---: | ---: |
| Upper | 10,611 | 5,884 | +0.206% |
| Lower | 10,377 | 5,729 | +0.191% |

Coarse initialization also took 3,534 upper and 3,525 lower steps on
the smaller grid. At the last full checks under the old cap, peak
field changes were 0.340% and 0.325%. These exceeded the 0.3% limit
although both sets of loads were stable. Do not infer grid independence
or select an optimum gap from this sweep.

The 40 cells/R pair needed 8,725 steps from uniform flow and 5,192
target steps after the coarse solve. The largest relative stage difference
across the pair and both controls was 0.241%. With the 16 cells/R start,
the pair produced 78.50 N at 1,050.87 W. These are 76.39% of summed
isolated thrust and 86.83% of summed isolated shaft power.

| Grid, cells/R | Start | Lower disk offset from nearest face, cells | Upper CT bias | Lower CT bias | Total CT bias |
| ---: | --- | ---: | ---: | ---: | ---: |
| 19 | Uniform | 0 | −12.78% | +5.49% | −5.62% |
| 38 | Uniform | 0 | −11.84% | +5.06% | −5.22% |
| 40 | Uniform | 0.421 | −11.84% | +6.81% | −4.54% |
| 40 | 16 cells/R | 0.421 | −11.63% | +7.06% | −4.31% |

At 19 and 38 cells/R the 80 mm gap spans exactly four and eight cells.
The lower-stage error rose by 1.75 percentage points between the 38
and 40 uniform runs. Both resolution and alignment changed, so these
data cannot separate their effects. The opposite signs of the two stage
errors persist even on the aligned meshes. See the [archived histories](../validation/README.md)
for the stopping checks and the start-sensitive 10 cells/R case.

## Separate numerical and section assumptions

The paired audit runs the same 80 mm geometry on aligned meshes. Use
the [optional accelerated backend](acceleration.md) for the finer grids.
Install NeuralFoil 0.4.9 to include the computed section. Skip the
computed flag to use only the generic section law.

```sh
python -m vortex.stage_audit --cells 19 38 --computed --jobs 4 --out results/coaxial-audit
python -m vortex.stage_audit --cells 57 --alignment-only --computed --max-steps 20000 --jobs 3 --out results/coaxial-fine
```

At 19, 38 and 57 cells/R the gap spans 4, 8 and 12 cells. Shifting
both disks half a cell relative to the grid keeps the physical gap,
mesh pitch and source weights consistent. The two signs also move the
open boundaries by half a cell relative to the disks. Compare the two
shifts with each other and with the nominal case at the same resolution.
Separate runs halve or double the eddy-viscosity coefficient, change
the assumed rectangular cutout to 18% or 24%, or use the closed 12%
symmetric profile from the surface model. The last option uses a
Mach-zero Reynolds grid with 24 levels and 26 angles.

Inspect stages.csv for the uniform and seeded CT on both stages. Bias
uses the uniform solution at the published controls. A changed root
receives only a difference from the nominal simulation. The comparison
requires both starts to pass and every signed stage load to agree within
0.3%. Check audit.json for both histories, any reversed flow, polar
limits and starting-grid failures. A low combined CT error alone is
insufficient evidence for a new section law.

## Compare longer integrations

Set **Minimum flow travel in radii** to 40 in the interaction panel
or append `--min-travel 40` to either stage audit command or to
`python -m vortex.interaction`. Use a new output folder. The default
is 10. The starting grid still uses the normal stop test. Each target,
including the independent uniform start, must pass three consecutive
checks after the requested minimum. A step cap still takes precedence.
Flow travel integrates peak speed over time in units of rotor radius.
It is a numerical settling diagnostic, separate from physical wake age.

At 57 cells/R the original maximum start differences were 0.327% on
the nominal grid and 0.388% for the computed section. Both exceeded
the 0.3% screening threshold. With 40 radii minimum, the nominal pair
reached 0.230%, the two offset checks stayed below 0.232% and the
computed section still differed by 0.323%. Leave the latter unscored.
The nominal upper and lower CT biases were −11.72% and +5.22%.
The paired audit does not substitute for the isolated control runs
required for thrust and power ratios.

## Earlier hover example

An exploratory 8-cell/R comparison used the 1,250 rpm hover case. At 0.25 R separation, the co-rotating pair gave 770.16 N and the counter-rotating pair 800.57 N. At 0.40 R these became 776.02 N and 807.44 N. All four passed the numerical stopping criteria. This is a sensitivity example, with no experimental validation. The [DUST study](https://github.com/TheMahaanOne/coaxial-rotor-dust) informed the choice of spacing and phase variables. Its hardware and measured numbers are different.
